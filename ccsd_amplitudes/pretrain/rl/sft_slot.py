#!/usr/bin/env python3
"""Supervised fine-tuning (bootstrapping) of a GRPO slot policy on exact-energy teacher actions.

Teacher actions come from ucj_init/opt_policy_family.py: exact L-BFGS of the LUCJ energy started from this policy's own
mean action and kept inside its action family (runs_ot/sft_teacher/<name>.npz: a0, a_star).  The policy is trained as
in GRPO (the frozen recycle prefix stays pretrained; the slot model as used in the final step and the Z head are
trained), here by regression of its mean action onto a_star.  Loss per molecule: mean squared error over the rotation
entries plus --wz times that over the masked Z entries.  The best checkpoint by validation loss is saved in the GRPO
checkpoint format, so pretrain.rl.policy_dump reads it.

    CUDA_VISIBLE_DEVICES=4 python -m pretrain.rl.sft_slot --train runs_ot/sft_teacher/train_n1516.txt \
        runs_ot/sft_teacher/train_n17.txt --val runs_ot/sft_teacher/val_n17.txt --out rl_runs/sft_slot_v1
"""
from __future__ import annotations

import argparse
import copy
import json
import sys
import time
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from pretrain.opt_true.eval_slot import load_slot  # noqa: E402
from pretrain.rl.grpo_slot import Mol, Policy, to_flat  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
TEACHER = ROOT / "runs_ot" / "sft_teacher"


def names_from(files):
    out = []
    for f in files:
        out += [ln.strip() for ln in open(ROOT / f) if ln.strip()]
    return [n for n in out if (TEACHER / f"{n}.npz").exists()]


class Item:
    def __init__(self, name, idx, dev, lam, frozen, prefix_T, R=2):
        self.m = Mol(name, idx, dev, lam, frozen, prefix_T)
        d = np.load(TEACHER / f"{name}.npz")
        self.a0 = torch.as_tensor(d["a0"], dtype=torch.float32, device=dev)
        self.target = torch.as_tensor(d["a_star"], dtype=torch.float32, device=dev)
        self.nkR = R * self.m.nk
        self.step0 = float(((self.target - self.a0) ** 2).sum())


def losses(pol, it, lam, wz):
    dK, dZ = pol(it.m.x, lam)
    a = to_flat(dK, dZ, it.m.fi)
    err = (a - it.target) ** 2
    lk, lz = err[:it.nkR].mean(), err[it.nkR:].mean()
    return lk + wz * lz, float(err.sum()) / it.step0, a


@torch.no_grad()
def evaluate(pol, items, lam, wz):
    pol.eval()
    out = [losses(pol, it, lam, wz)[:2] for it in items]
    pol.train()
    return float(np.mean([float(l) for l, _ in out])), float(np.median([r for _, r in out]))


def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--policy", default="rl_runs/grpo_n29_tn/policy_last.pt")
    ap.add_argument("--train", nargs="+", required=True)
    ap.add_argument("--val", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--lam", type=float, default=0.005)
    ap.add_argument("--wz", type=float, default=1.0)
    ap.add_argument("--lr", type=float, default=1e-4)
    ap.add_argument("--zhead-lr", type=float, default=1e-3)
    ap.add_argument("--batch", type=int, default=4)
    ap.add_argument("--steps", type=int, default=300)
    ap.add_argument("--eval-every", type=int, default=10)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    torch.manual_seed(a.seed)
    rng = np.random.default_rng(a.seed)
    dev = torch.device("cuda", 0)
    ck = torch.load(ROOT / a.policy, map_location=dev, weights_only=False)
    init, prefix_T = ck["args"]["init"], ck["args"].get("prefix_T", 0)
    slot, sa, _, _ = load_slot(ROOT / init, dev)
    frozen = copy.deepcopy(slot).eval() if prefix_T else None
    pol = Policy(slot, sa["d"]).to(dev)
    pol.load_state_dict(ck["policy"])
    pol.train()
    idx = json.load(open(ROOT / "rhf_dataset" / "_index.json"))
    train = [Item(n, idx, dev, a.lam, frozen, prefix_T) for n in names_from(a.train)]
    val = [Item(n, idx, dev, a.lam, frozen, prefix_T) for n in names_from(a.val)]
    print(f"train {len(train)} molecules, val {len(val)}", flush=True)
    opt = torch.optim.AdamW([{"params": pol.slot.parameters(), "lr": a.lr},
                             {"params": pol.zhead.parameters(), "lr": a.zhead_lr}], weight_decay=0.0)
    out = ROOT / a.out
    out.mkdir(parents=True, exist_ok=True)
    args = dict(vars(a), init=init, prefix_T=prefix_T, base_policy=a.policy)
    json.dump(args, open(out / "args.json", "w"), indent=1)
    log = open(out / "log.jsonl", "w")

    def record(step, extra=None):
        tl, tr = evaluate(pol, train, a.lam, a.wz)
        vl, vr = evaluate(pol, val, a.lam, a.wz)
        rec = dict(step=step, train_loss=tl, train_resid_frac=tr, val_loss=vl, val_resid_frac=vr, time=time.time(),
                   **(extra or {}))
        log.write(json.dumps(rec) + "\n")
        log.flush()
        print(json.dumps({k: (round(v, 5) if isinstance(v, float) else v) for k, v in rec.items()}), flush=True)
        return vl

    best = record(0)
    torch.save({"policy": pol.state_dict(), "args": args, "step": 0}, out / "policy_best.pt")
    for step in range(1, a.steps + 1):
        batch = rng.choice(len(train), min(a.batch, len(train)), replace=False)
        opt.zero_grad(set_to_none=True)
        total = 0.0
        for i in batch:
            loss = losses(pol, train[i], a.lam, a.wz)[0] / len(batch)
            loss.backward()
            total += float(loss)
        gn = float(torch.nn.utils.clip_grad_norm_(pol.parameters(), 1.0))
        opt.step()
        if step % a.eval_every == 0 or step == a.steps:
            vl = record(step, dict(batch_loss=total, grad_norm=gn))
            if vl < best:
                best = vl
                torch.save({"policy": pol.state_dict(), "args": args, "step": step}, out / "policy_best.pt")
    torch.save({"policy": pol.state_dict(), "args": args, "step": a.steps}, out / "policy_last.pt")
    print(f"best val loss {best:.5f}", flush=True)


if __name__ == "__main__":
    main()
