#!/usr/bin/env python3
"""Prong 2: a layout proposer (autoregressive pointer network over Jastrow modes).

Builds an ordering site by site: at chain position p it points to one of the
remaining modes. Trained by distillation from the scorer's exhaustive top-k
(soft targets weighted by the scorer's own scores). On square an ordering and
its reverse induce the same mask, so the likelihood of a target counts both.

Evaluation: beam search yields K proposals per geometry; the scorer ranks
them; we measure how often the scorer's exhaustive argmax is recovered and
the scorer-value gap, as a function of K. For norb = 8 exhaustive search is
cheap, so this measures readiness for larger active spaces, where it is not.

Run:  python proposer.py --topo heavy-hex --teacher runs/heavy-hex_full_s0 --gpu 4
"""
import argparse
import json
import math
import time
from pathlib import Path

import h5py
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

from scorer import AB_SITES, TOPOS, PairBiasLayer, Scorer, build_features, standardize


class Proposer(nn.Module):
    def __init__(self, fn, fe, fg, d=128, layers=4, heads=8):
        super().__init__()
        self.d = d
        self.node_in = nn.Sequential(nn.Linear(fn + fg, d), nn.GELU(), nn.Linear(d, d))
        self.enc = nn.ModuleList(PairBiasLayer(d, heads, fe) for _ in range(layers))
        self.pos_emb = nn.Embedding(8, d)
        self.start = nn.Parameter(torch.zeros(d))
        self.cell = nn.GRUCell(d, d)
        self.q, self.k = nn.Linear(d, d), nn.Linear(d, d)

    def encode(self, node, pair, glob):
        x = self.node_in(torch.cat([node, glob[:, None].expand(-1, 8, -1)], -1))
        for layer in self.enc:
            x = layer(x, pair)
        return x

    def step_logits(self, x, h, inp, p, chosen):
        h = self.cell(inp + self.pos_emb.weight[p], h)
        logits = torch.einsum("bd,bkd->bk", self.q(h), self.k(x)) / math.sqrt(self.d)
        return h, logits.masked_fill(chosen, float("-inf"))

    def log_prob(self, x, orders):
        """log P(order) for orders (B, K, 8): teacher forcing, batched over K."""
        b, k, _ = orders.shape
        xs = x[:, None].expand(-1, k, -1, -1).reshape(b * k, 8, -1)
        o = orders.reshape(b * k, 8)
        h = xs.mean(1)
        inp = self.start.expand(b * k, -1)
        chosen = torch.zeros(b * k, 8, dtype=torch.bool, device=x.device)
        ar = torch.arange(b * k, device=x.device)
        lp = torch.zeros(b * k, device=x.device)
        for p in range(8):
            h, logits = self.step_logits(xs, h, inp, p, chosen)
            a = o[:, p]
            lp = lp + logits.log_softmax(-1)[ar, a]
            chosen = chosen.clone()
            chosen[ar, a] = True
            inp = xs[ar, a]
        return lp.view(b, k)

    @torch.no_grad()
    def beam(self, x, width):
        """Beam search; returns (B, width, 8) orderings and their log-probs."""
        b = x.shape[0]
        dev = x.device
        seqs = torch.zeros(b, 1, 0, dtype=torch.long, device=dev)
        lps = torch.zeros(b, 1, device=dev)
        h = x.mean(1)[:, None]
        inp = self.start.expand(b, 1, -1)
        chosen = torch.zeros(b, 1, 8, dtype=torch.bool, device=dev)
        for p in range(8):
            w = seqs.shape[1]
            xs = x[:, None].expand(-1, w, -1, -1).reshape(b * w, 8, -1)
            hh, logits = self.step_logits(xs, h.reshape(b * w, -1), inp.reshape(b * w, -1),
                                          p, chosen.reshape(b * w, 8))
            cand = (lps[..., None] + logits.log_softmax(-1).view(b, w, 8)).view(b, w * 8)
            kk = min(width, int(torch.isfinite(cand).sum(1).min()))
            top, ti = cand.topk(kk, dim=1)
            src, a = ti // 8, ti % 8
            bi = torch.arange(b, device=dev)[:, None]
            seqs = torch.cat([seqs[bi, src], a[..., None]], -1)
            lps = top
            h = hh.view(b, w, -1)[bi, src]
            chosen = chosen[bi, src].clone()
            chosen.scatter_(-1, a[..., None], True)
            inp = x[bi, a]
        return seqs, lps


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="/tmp/oo/consolidated.h5")
    ap.add_argument("--topo", default="heavy-hex", choices=TOPOS)
    ap.add_argument("--teacher", required=True, help="scorer run dir with exhaustive_*.npz")
    ap.add_argument("--epochs", type=int, default=30)
    ap.add_argument("--bs", type=int, default=128)
    ap.add_argument("--lr", type=float, default=3e-4)
    ap.add_argument("--tau", type=float, default=0.5, help="softmax temperature on teacher scores")
    ap.add_argument("--gpu", type=int, default=4)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    torch.manual_seed(args.seed)
    dev = torch.device(f"cuda:{args.gpu}")
    teacher = Path(args.teacher)

    with h5py.File(args.data, "r") as h:
        split = h["split"][:]
        node, pair, glob = build_features(h)
        node, pair, glob = standardize(split == 0, node, pair, glob)
    G = lambda a: torch.from_numpy(np.ascontiguousarray(a)).to(dev)
    node, pair, glob = G(node), G(pair), G(glob)

    tr = np.load(teacher / "exhaustive_train.npz", allow_pickle=True)
    va = np.load(teacher / "exhaustive_val.npz", allow_pickle=True)
    tr_idx, va_idx = G(tr["idx"]), G(va["idx"])
    tr_ord, tr_sc = G(tr["topk_order"].astype(np.int64)), G(tr["topk_score"])
    print(f"distilling from {teacher.name}: {len(tr_idx)} train / {len(va_idx)} val geometries",
          flush=True)

    model = Proposer(node.shape[-1], pair.shape[-1], glob.shape[-1]).to(dev)
    opt = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=1e-4)
    steps = args.epochs * (len(tr_idx) // args.bs)
    sched = torch.optim.lr_scheduler.OneCycleLR(opt, args.lr, total_steps=steps, pct_start=0.05)
    out = teacher / "proposer"
    out.mkdir(exist_ok=True)

    def lp_equiv(x, orders):
        lp = model.log_prob(x, orders)
        if args.topo == "square":                    # reverse = same mask
            lp = torch.logaddexp(lp, model.log_prob(x, orders.flip(-1)))
        return lp

    for ep in range(args.epochs):
        perm = torch.randperm(len(tr_idx), device=dev)
        tl, t0 = 0.0, time.time()
        for s in range(0, len(perm) - args.bs + 1, args.bs):
            j = perm[s:s + args.bs]
            g = tr_idx[j]
            x = model.encode(node[g], pair[g], glob[g])
            w = (tr_sc[j] / args.tau).softmax(-1)
            loss = -(w * lp_equiv(x, tr_ord[j])).sum(-1).mean()
            opt.zero_grad(set_to_none=True)
            loss.backward()
            nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            opt.step()
            sched.step()
            tl += loss.item()
        # recall of the teacher's exhaustive argmax among K beam proposals (val)
        model.eval()
        hits = {k: 0 for k in (1, 5, 10, 50)}
        with torch.no_grad():
            for s in range(0, len(va_idx), 512):
                g = va_idx[s:s + 512]
                x = model.encode(node[g], pair[g], glob[g])
                seqs, _ = model.beam(x, 50)
                tgt = G(va["topk_order"][s:s + 512, 0].astype(np.int64))
                same = (seqs == tgt[:, None]).all(-1)
                if args.topo == "square":
                    same = same | (seqs == tgt.flip(-1)[:, None]).all(-1)
                for k in hits:
                    hits[k] += same[:, :k].any(1).sum().item()
        model.train()
        rec = {k: v / len(va_idx) for k, v in hits.items()}
        print(f"ep {ep + 1:2d} loss {tl / max(1, len(perm) // args.bs):.4f} | val recall of "
              f"scorer argmax @1 {100 * rec[1]:.1f}% @5 {100 * rec[5]:.1f}% "
              f"@10 {100 * rec[10]:.1f}% @50 {100 * rec[50]:.1f}% ({time.time() - t0:.0f}s)",
              flush=True)
    torch.save({"model": model.state_dict(), "args": vars(args),
                "dims": (node.shape[-1], pair.shape[-1], glob.shape[-1])}, out / "proposer.pt")

    # ---- proposer + scorer vs exhaustive + scorer, on val and test ----------
    ck = torch.load(teacher / "best.pt", map_location=dev)
    sa = ck["args"]
    scorer = Scorer(*ck["dims"], sa["model"], d=sa["d"], layers=sa["layers"]).to(dev).eval()
    scorer.load_state_dict(ck["model"])
    model.eval()
    report = {"val_recall_of_argmax": rec}
    for split in ("val", "test"):
        ex = np.load(teacher / f"exhaustive_{split}.npz", allow_pickle=True)
        idx = G(ex["idx"])
        props, pscores = [], []
        with torch.no_grad():
            for s in range(0, len(idx), 256):
                g = idx[s:s + 256]
                seqs, _ = model.beam(model.encode(node[g], pair[g], glob[g]), 50)
                sc = scorer(node[g], pair[g], glob[g], seqs, AB_SITES[args.topo], chunk=50)
                props.append(seqs.cpu().numpy().astype(np.int8))
                pscores.append(sc.float().cpu().numpy())
        props, pscores = np.concatenate(props), np.concatenate(pscores)
        best_ex = ex["topk_score"][:, 0]
        top10 = ex["topk_order"]
        stats = {}
        for k in (1, 5, 10, 50):
            j = pscores[:, :k].argmax(1)
            chosen = props[np.arange(len(props)), j]
            gap = best_ex - pscores[np.arange(len(props)), j]
            in10 = (chosen[:, None] == top10).all(-1)
            if args.topo == "square":
                in10 = in10 | (chosen[:, None, ::-1] == top10).all(-1)
            stats[k] = dict(score_gap_median=float(np.median(gap)),
                            score_gap_mean=float(np.mean(gap)),
                            in_exhaustive_top10=float(in10.any(1).mean()))
            print(f"[{split}] proposer top-{k:2d} ranked by scorer: gap to exhaustive argmax "
                  f"median {stats[k]['score_gap_median']:.4f}, in exhaustive top-10 "
                  f"{100 * stats[k]['in_exhaustive_top10']:.1f}%", flush=True)
        report[split] = stats
        np.savez(out / f"proposals_{split}.npz", idx=ex["idx"], names=ex["names"],
                 proposals=props, scorer_scores=pscores)
    json.dump(report, open(out / "proposer_eval.json", "w"), indent=1)


if __name__ == "__main__":
    main()
