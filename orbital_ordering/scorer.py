#!/usr/bin/env python3
"""Prong 1 of the ordering pipeline: a learned quality scorer.

score = f(geometry, ordering, topology), trained per topology with a
listwise ranking loss over each geometry's 400 library orderings.

Tokens are the 8 LUCJ Jastrow modes (the space the interaction mask acts on),
not MOs. An ordering enters only through the mask it induces, so orderings
with the same mask get the same score by construction:
  - which modes are adjacent on the chain (same-spin pairs)
  - which modes sit on alpha-beta sites (heavy-hex: positions 0 and 4)

Two heads share one mode encoder:
  factorized  score = sum_{adjacent k,l} E_kl + sum_{k on ab site} N_k
              (scores all 8! orderings by gathers; for larger norb the argmax
               is a max-weight Hamiltonian path, solvable by DP)
  full        per-ordering attention over the masked mode graph (non-additive)

Run:  python scorer.py --topo heavy-hex --model factorized --gpu 0
"""
import argparse
import itertools
import json
import math
import time
from pathlib import Path

import h5py
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

TOPOS = ("heavy-hex", "square")
AB_SITES = {"heavy-hex": [0, 4], "square": list(range(8))}


# ----------------------------------------------------------------- features

def build_features(h):
    """Mode-space node / pair / global features for every geometry."""
    w = h["w"][:]                                  # (N, 8) ascending
    absw = np.abs(w)
    lam0 = h["lam"][:, 0]
    mh, mJ, mK = h["mode_h"][:], h["mode_J"][:], h["mode_K"][:]
    ecorr = h["e_ccsd"][:] - h["e_hf"][:]
    rank = np.argsort(np.argsort(-absw, 1), 1) / 7.0
    node = np.stack([
        w, absw, absw ** 2 / (absw ** 2).sum(1, keepdims=True), np.sign(w), rank,
        mh - mh.mean(1, keepdims=True), np.einsum("nkk->nk", mJ),
    ], -1)
    ww = w[:, :, None] * w[:, None, :]
    eye = np.broadcast_to(np.eye(8), ww.shape)
    pair = np.stack([ww, np.abs(ww), mJ, mK, eye], -1)
    sig = np.sort(absw[:, 4:], 1)[:, ::-1]
    glob = np.concatenate([
        lam0[:, None], np.abs(lam0)[:, None], sig, ecorr[:, None],
        h["natoms"][:].astype(np.float64)[:, None],
    ], 1)
    return node.astype(np.float32), pair.astype(np.float32), glob.astype(np.float32)


def standardize(train_mask, *arrays):
    out = []
    for a in arrays:
        flat = a[train_mask].reshape(-1, a.shape[-1])
        mu, sd = flat.mean(0), flat.std(0) + 1e-6
        out.append(((a - mu) / sd).astype(np.float32))
    return out


# -------------------------------------------------------------------- model

class PairBiasLayer(nn.Module):
    """Transformer layer over mode tokens with pair features as attention bias."""

    def __init__(self, d, heads, de, dropout=0.0):
        super().__init__()
        self.h, self.dk = heads, d // heads
        self.ln1, self.ln2 = nn.LayerNorm(d), nn.LayerNorm(d)
        self.qkv, self.out = nn.Linear(d, 3 * d), nn.Linear(d, d)
        self.bias = nn.Sequential(nn.Linear(de, 32), nn.GELU(), nn.Linear(32, heads))
        self.ff = nn.Sequential(nn.Linear(d, 4 * d), nn.GELU(), nn.Linear(4 * d, d))
        self.drop = nn.Dropout(dropout)

    def forward(self, x, e):
        b, n, d = x.shape
        q, k, v = self.qkv(self.ln1(x)).view(b, n, 3, self.h, self.dk).unbind(2)
        att = torch.einsum("bihd,bjhd->bhij", q, k) / math.sqrt(self.dk)
        att = att + self.bias(e).permute(0, 3, 1, 2)
        y = torch.einsum("bhij,bjhd->bihd", att.softmax(-1), v).reshape(b, n, d)
        x = x + self.drop(self.out(y))
        return x + self.drop(self.ff(self.ln2(x)))


class Scorer(nn.Module):
    def __init__(self, fn, fe, fg, model="factorized", d=128, layers=4, heads=8,
                 mask_layers=2, dropout=0.0):
        super().__init__()
        self.model = model
        self.node_in = nn.Sequential(nn.Linear(fn + fg, d), nn.GELU(), nn.Linear(d, d))
        self.enc = nn.ModuleList(PairBiasLayer(d, heads, fe, dropout) for _ in range(layers))
        if model == "factorized":
            self.edge = nn.Sequential(nn.Linear(2 * d + fe, d), nn.GELU(), nn.Linear(d, 1))
            self.site = nn.Sequential(nn.Linear(d, d), nn.GELU(), nn.Linear(d, 1))
        else:
            self.ab_emb = nn.Embedding(2, d)
            # mask-dependent edge features: pair features + adjacency + path distance
            self.mask_layers = nn.ModuleList(
                PairBiasLayer(d, heads, fe + 2, dropout) for _ in range(mask_layers))
            self.readout = nn.Sequential(nn.Linear(2 * d, d), nn.GELU(), nn.Linear(d, 1))

    def encode(self, node, pair, glob):
        n = node.shape[1]
        x = self.node_in(torch.cat([node, glob[:, None].expand(-1, n, -1)], -1))
        for layer in self.enc:
            x = layer(x, pair)
        return x

    def edge_site_values(self, x, pair):
        """Factorized head: E (B,8,8) symmetric, N (B,8)."""
        xi, xj = x[:, :, None], x[:, None, :]
        feats = torch.cat([(xi + xj).expand(-1, -1, 8, -1),
                           (xi * xj).expand(-1, -1, 8, -1), pair], -1)
        E = self.edge(feats).squeeze(-1)
        E = 0.5 * (E + E.transpose(1, 2))
        return E, self.site(x).squeeze(-1)

    def forward(self, node, pair, glob, orders, ab_sites, chunk=None):
        """orders: (B, K, 8) long, order[b, k, p] = mode at position p."""
        x = self.encode(node, pair, glob)
        if self.model == "factorized":
            E, N = self.edge_site_values(x, pair)
            return score_factorized(E, N, orders, ab_sites)
        return self.score_full(x, pair, orders, ab_sites, chunk)

    def score_full(self, x, pair, orders, ab_sites, chunk=None):
        b, k, n = orders.shape
        chunk = chunk or k
        outs = []
        for s in range(0, k, chunk):
            o = orders[:, s:s + chunk]                                  # (B, k', 8)
            kk = o.shape[1]
            pos = torch.argsort(o, -1)                                  # pos[mode]
            ab = torch.zeros_like(pos)
            for site in ab_sites:
                ab.scatter_(-1, o[:, :, site:site + 1], 1)
            dist = (pos[..., :, None] - pos[..., None, :]).abs().float()
            adj = (dist == 1).float()
            e = torch.cat([pair[:, None].expand(-1, kk, -1, -1, -1),
                           adj[..., None], (dist / 7.0)[..., None]], -1)
            h = x[:, None].expand(-1, kk, -1, -1) + self.ab_emb(ab)
            h, e = h.reshape(b * kk, n, -1), e.reshape(b * kk, n, n, -1)
            for layer in self.mask_layers:
                h = layer(h, e)
            out = self.readout(torch.cat([h.mean(1), h.amax(1)], -1)).view(b, kk)
            outs.append(out)
        return torch.cat(outs, 1)


def score_factorized(E, N, orders, ab_sites):
    b = torch.arange(E.shape[0], device=E.device)[:, None, None]
    s = E[b, orders[:, :, :-1], orders[:, :, 1:]].sum(-1)
    return s + N[b, orders[:, :, ab_sites]].sum(-1)


# ---------------------------------------------------------------- training

def listwise_loss(s, y, tau_frac):
    """ListNet: cross-entropy between softmax(y / tau) and softmax(s).
    tau is a fraction of each geometry's label spread (std), so the target
    concentrates on the top of every list regardless of absolute scale."""
    valid = ~torch.isnan(y)
    y0 = torch.where(valid, y, torch.zeros_like(y))
    cnt = valid.sum(1, keepdim=True).clamp_min(1)
    mu = y0.sum(1, keepdim=True) / cnt
    sd = (((y0 - mu) ** 2) * valid).sum(1, keepdim=True).div(cnt).sqrt().clamp_min(1e-3)
    tgt = torch.where(valid, y0 / (tau_frac * sd), torch.full_like(y0, -1e9)).softmax(1)
    logp = torch.where(valid, s, torch.full_like(s, -1e9)).log_softmax(1)
    return -(tgt * logp).sum(1).mean()


@torch.no_grad()
def rerank_metrics(scores, y):
    """Pick the top-scored library ordering per geometry; true quality known."""
    scores, y = scores.copy(), y.copy()
    nan = np.isnan(y)
    scores[nan] = -np.inf
    yf = np.where(nan, -np.inf, y)
    pick = np.argmax(scores, 1)
    v = y[np.arange(len(y)), pick]
    best = np.nanmax(y, 1)
    pctile = (yf <= v[:, None]).sum(1) / (~nan).sum(1)
    # within-geometry Spearman over the 400
    rs = np.argsort(np.argsort(np.where(nan, -1e9, scores), 1), 1).astype(float)
    ry = np.argsort(np.argsort(np.where(nan, -1e9, y), 1), 1).astype(float)
    rs -= rs.mean(1, keepdims=True)
    ry -= ry.mean(1, keepdims=True)
    rho = (rs * ry).sum(1) / np.sqrt((rs ** 2).sum(1) * (ry ** 2).sum(1))
    return dict(pick_mean=float(v.mean()), regret=float((best - v).mean()),
                beats_identity=float(np.mean(v > y[:, 0] + 1e-9)),
                percentile=float(pctile.mean()), spearman=float(np.median(rho)),
                top1_hit=float(np.mean(best - v < 1e-6)))


def predict_library(model, data, idx, topo, dev, bs=256):
    model.eval()
    node, pair, glob, order = data
    out = []
    with torch.no_grad():
        for s in range(0, len(idx), bs):
            j = torch.as_tensor(idx[s:s + bs], device=dev)
            out.append(model(node[j], pair[j], glob[j], order[j].long(),
                             AB_SITES[topo], chunk=100).float().cpu())
    model.train()
    return torch.cat(out).numpy()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="/tmp/oo/consolidated.h5")
    ap.add_argument("--topo", default="heavy-hex", choices=TOPOS)
    ap.add_argument("--model", default="factorized", choices=["factorized", "full"])
    ap.add_argument("--epochs", type=int, default=20)
    ap.add_argument("--bs", type=int, default=64)
    ap.add_argument("--lr", type=float, default=3e-4)
    ap.add_argument("--wd", type=float, default=1e-4)
    ap.add_argument("--d", type=int, default=128)
    ap.add_argument("--layers", type=int, default=4)
    ap.add_argument("--tau-frac", type=float, default=0.3)
    ap.add_argument("--image-stride", type=int, default=1,
                    help="train on every k-th NEB image (neighbors are near-duplicates)")
    ap.add_argument("--gpu", type=int, default=0)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default="runs")
    args = ap.parse_args()
    torch.manual_seed(args.seed)
    np.random.seed(args.seed)
    dev = torch.device(f"cuda:{args.gpu}")
    t = TOPOS.index(args.topo)

    t0 = time.time()
    with h5py.File(args.data, "r") as h:
        split = h["split"][:]
        image = h["image"][:]
        node, pair, glob = build_features(h)
        order = h["order"][:]                               # int8
        y = h["pct"][:, :, t].astype(np.float32)
    train = (split == 0) & (image % args.image_stride == 0)
    node, pair, glob = standardize(split == 0, node, pair, glob)
    print(f"loaded {len(y)} geometries in {time.time() - t0:.0f}s; "
          f"train {train.sum()} val {(split == 1).sum()} test {(split == 2).sum()}", flush=True)

    # everything lives on the GPU (orderings as int8, ~0.5 GB)
    G = lambda a: torch.from_numpy(np.ascontiguousarray(a)).to(dev)
    data = (G(node), G(pair), G(glob), G(order))
    y_t = G(y)
    tr_idx = np.where(train)[0]
    va_idx = np.where(split == 1)[0]

    model = Scorer(node.shape[-1], pair.shape[-1], glob.shape[-1], args.model,
                   d=args.d, layers=args.layers).to(dev)
    print(f"{args.model} scorer, {sum(p.numel() for p in model.parameters()):,} params",
          flush=True)
    opt = torch.optim.AdamW(model.parameters(), lr=args.lr, weight_decay=args.wd)
    steps = args.epochs * (len(tr_idx) // args.bs)
    sched = torch.optim.lr_scheduler.OneCycleLR(opt, args.lr, total_steps=steps,
                                                pct_start=0.05)
    run = Path(args.out) / f"{args.topo}_{args.model}_s{args.seed}"
    run.mkdir(parents=True, exist_ok=True)
    json.dump(vars(args), open(run / "args.json", "w"), indent=1)
    log = open(run / "log.jsonl", "w")

    best_regret, step = float("inf"), 0
    for ep in range(args.epochs):
        perm = np.random.permutation(tr_idx)
        tl, te = 0.0, time.time()
        for s in range(0, len(perm) - args.bs + 1, args.bs):
            j = torch.as_tensor(perm[s:s + args.bs], device=dev)
            sc = model(data[0][j], data[1][j], data[2][j], data[3][j].long(),
                       AB_SITES[args.topo])
            loss = listwise_loss(sc, y_t[j], args.tau_frac)
            opt.zero_grad(set_to_none=True)
            loss.backward()
            nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            opt.step()
            sched.step()
            tl += loss.item()
            step += 1
        t_train = time.time() - te
        sv = predict_library(model, data, va_idx, args.topo, dev)
        t_pred = time.time() - te - t_train
        m = rerank_metrics(sv, y[va_idx])
        t_metric = time.time() - te - t_train - t_pred
        n_batches = max(1, len(perm) // args.bs)
        print(f"ep {ep + 1:2d} loss {tl / n_batches:.4f} | val pick {m['pick_mean']:.2f} "
              f"regret {m['regret']:.2f} beats-id {100 * m['beats_identity']:.1f}% "
              f"pctile {m['percentile']:.3f} rho {m['spearman']:.3f} "
              f"top1 {100 * m['top1_hit']:.1f}% "
              f"(train {t_train:.0f}s, val-pred {t_pred:.0f}s, metrics {t_metric:.0f}s)",
              flush=True)
        log.write(json.dumps({"epoch": ep + 1, "loss": tl / n_batches, **m}) + "\n")
        log.flush()
        if m["regret"] < best_regret:
            best_regret = m["regret"]
            torch.save({"model": model.state_dict(), "args": vars(args),
                        "dims": (node.shape[-1], pair.shape[-1], glob.shape[-1])},
                       run / "best.pt")
    print(f"best val regret {best_regret:.2f}; saved {run / 'best.pt'}")


if __name__ == "__main__":
    main()
