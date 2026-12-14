#!/usr/bin/env python3
"""Exact-gradient energy fine-tuning of a GRPO slot policy (amortized LUCJ energy minimization).

Same trainable parts as GRPO (the slot model as used in the final recycle step, and the Z head; the recycle prefix stays
pretrained), but the policy's mean action follows the exact gradient of the LUCJ energy instead of a group-relative
policy gradient.  For each molecule in a batch the driver realizes (U, Z) with autograd (U = U_start expm(K),
Z = Z*(U) + dZ as in grpo_slot.Mol.realize), gradient workers (pretrain.rl.reward_queue worker --kind grad) return E
and dE/d(U, Z), and the driver backpropagates the surrogate 2 Re tr(M U) + gJaa.Jaa + gJab.Jab, whose gradient
equals the energy's.  Loss per molecule: -(E_HF - E)/(E_HF - E_CCSD), the GRPO reward, averaged over the batch.

    python -m pretrain.rl.gradft_slot --train runs_ot/sft_teacher/train_n1516_clean.txt --queue-root rl_queue/gradft \
        --out rl_runs/gradft_v1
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
from pretrain.opt_true import varpro as V  # noqa: E402
from pretrain.opt_true.eval_slot import load_slot  # noqa: E402
from pretrain.rl import reward_queue as RQ  # noqa: E402
from pretrain.rl.grpo_slot import Mol, Policy, from_flat, to_flat  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]


def realize(m, a):
    """Differentiable (U complex128 (R,n,n), Z float64 (R,n,n)) for a flat action a (float64 tensor)."""
    K, dZ = from_flat(a, m.n, m.fi)
    U = m.U0_64 @ torch.linalg.matrix_exp(K.to(torch.complex128))
    x = m.x
    Zs = V.solve_z(U[None], x["t2"].double(), x["mask"].double(), m.lam, x["zref"].double())[0]
    return U, (Zs + dZ) * x["mask"].double()


def surrogate(U, Z, info, dev):
    """Scalar whose gradient w.r.t. (U, Z) is the energy gradient returned by the worker."""
    n = Z.shape[-1]
    p = torch.arange(n - 1, device=dev)
    M = torch.as_tensor(info["M"], device=dev)
    gaa = torch.as_tensor(info["gJaa"], device=dev)
    gab = torch.as_tensor(info["gJab"], device=dev)
    return (2.0 * torch.einsum("rij,rji->", M, U).real + (gaa * Z[:, p, p + 1]).sum()
            + (gab * torch.diagonal(Z, dim1=1, dim2=2)).sum())


def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--policy", default="rl_runs/grpo_n29_tn/policy_last.pt")
    ap.add_argument("--train", nargs="+", required=True)
    ap.add_argument("--queue-root", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--lam", type=float, default=0.005)
    ap.add_argument("--lr", type=float, default=1e-5)
    ap.add_argument("--zhead-lr", type=float, default=1e-3)
    ap.add_argument("--batch", type=int, default=6)
    ap.add_argument("--steps", type=int, default=100)
    ap.add_argument("--save-every", type=int, default=10)
    ap.add_argument("--max-grad-norm", type=float, default=1.0)
    ap.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--objective", default="energy", choices=["energy", "krylov2"],
                    help="variational energy, or the two-vector Krylov energy (lowest Ritz value on {psi, H psi})")
    a = ap.parse_args()
    torch.manual_seed(a.seed)
    rng = np.random.default_rng(a.seed)
    dev = torch.device(a.device)
    ck = torch.load(ROOT / a.policy, map_location=dev, weights_only=False)
    init, prefix_T = ck["args"]["init"], ck["args"].get("prefix_T", 0)
    slot, sa, _, _ = load_slot(ROOT / init, dev)
    frozen = copy.deepcopy(slot).eval() if prefix_T else None
    pol = Policy(slot, sa["d"]).to(dev)
    pol.load_state_dict(ck["policy"])
    pol.train()
    idx = json.load(open(ROOT / "rhf_dataset" / "_index.json"))
    names = []
    for f in a.train:
        names += [ln.strip() for ln in open(ROOT / f) if ln.strip()]
    mols = [Mol(n, idx, dev, a.lam, frozen, prefix_T) for n in names]
    print(f"{len(mols)} training molecules", flush=True)
    opt = torch.optim.AdamW([{"params": pol.slot.parameters(), "lr": a.lr},
                             {"params": pol.zhead.parameters(), "lr": a.zhead_lr}], weight_decay=0.0)
    out = ROOT / a.out
    out.mkdir(parents=True, exist_ok=True)
    args = dict(vars(a), init=init, prefix_T=prefix_T, base_policy=a.policy)
    json.dump(args, open(out / "args.json", "w"), indent=1)
    log = open(out / "log.jsonl", "a")
    torch.save({"policy": pol.state_dict(), "args": args, "step": 0}, out / "policy_step0.pt")
    for step in range(1, a.steps + 1):
        t0 = time.time()
        batch = rng.choice(len(mols), min(a.batch, len(mols)), replace=False)
        held, tasks = [], []
        for i in batch:
            m = mols[i]
            dK, dZ = pol(m.x, a.lam)
            U, Z = realize(m, to_flat(dK.double(), dZ.double(), m.fi))
            held.append((m, U, Z))
            tasks.append({"name": m.name, "U": U.detach().cpu().numpy(), "Z": Z.detach().cpu().numpy(), "t1": m.t1,
                          "norb": m.n, "nelec": (m.no, m.no), "kind": "grad", "objective": a.objective})
        ids = RQ.submit(ROOT / a.queue_root, tasks)
        res = RQ.collect(ROOT / a.queue_root, ids, stale_s=1800.0)
        t_wait = time.time() - t0
        loss, rec, rec1 = 0.0, {}, {}
        for (m, U, Z), tid in zip(held, ids):
            E, info = res[tid]
            if not np.isfinite(E) or "M" not in info:
                print(f"  step {step}: {m.name} failed ({info.get('error')})", flush=True)
                continue
            w = 1.0 / (m.e_hf - m.e_ccsd)
            loss = loss + w * surrogate(U, Z, info, dev) / len(held)
            rec[m.name] = round(100.0 * w * (m.e_hf - E), 3)
            if "E1" in info:
                rec1[m.name] = round(100.0 * w * (m.e_hf - info["E1"]), 3)
        if not rec:
            continue
        opt.zero_grad(set_to_none=True)
        loss.backward()
        gn = float(torch.nn.utils.clip_grad_norm_(pol.parameters(), a.max_grad_norm))
        opt.step()
        r = dict(step=step, corr_mean=float(np.mean(list(rec.values()))), per_mol=rec, grad_norm=gn,
                 t_wait=t_wait, t_step=time.time() - t0, time=time.time())
        if rec1:
            r.update(corr1_mean=float(np.mean(list(rec1.values()))), per_mol_e1=rec1)
        log.write(json.dumps(r) + "\n")
        log.flush()
        print(f"step {step:3d}  batch corr {r['corr_mean']:.2f}%  grad {gn:.3e}  wait {t_wait:.0f}s", flush=True)
        if step % a.save_every == 0 or step == a.steps:
            torch.save({"policy": pol.state_dict(), "args": args, "step": step}, out / f"policy_step{step}.pt")


if __name__ == "__main__":
    main()
