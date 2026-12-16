#!/usr/bin/env python3
"""Ranker pilot: can a learned model rank GRPO candidates by energy on new molecules, and what happens when the
policy follows it?

GRPO uses only the order of the rewards inside a group of G = 8 candidates around the policy mean (antithetic
Gaussian perturbations, sigma_k 0.01 / sigma_z 0.005 as in the 29-orbital stage).  To first order a candidate's
energy change is g . delta with g = dE/da the energy gradient in action space, so a ranker of these groups is a
model of g.  The pilot fits such a model on molecules with exact gradients and tests it on held-out ones.

  --stage data  (GPU)  per molecule: mean action, pair features of the frozen policy, exact energy gradient at the mean
                       (adjoint + autograd through Mol.realize); for held-out molecules also n_groups groups of
                       candidates with exact energies and the HF weight |<HF|psi>|^2 of every candidate
  --stage fit   (CPU)  gradient head on the final pair state (antisymmetric for K entries, symmetric for Z), trained on
                       the training molecules' gradients with a cosine loss
  --stage test  (GPU)  held-out molecules: within-group Spearman of the true-gradient linear model, the learned head and
                       the HF-weight proxy; pre-screening (top 8 of 64 by the head vs 8 random); line searches along
                       -g_head and -g_true with exact energies (what following the ranker does to the true energy)

    CUDA_VISIBLE_DEVICES=5 python -m pretrain.rl.ranker_pilot --stage data --names-file pretrain/rl/small_val.txt --groups 16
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
import torch.nn as nn

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from pretrain.opt_true.eval_slot import load_slot  # noqa: E402
from pretrain.rl.gradft_slot import realize, surrogate  # noqa: E402
from pretrain.rl.grpo_slot import Mol, Policy, to_flat  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
WORK = ROOT / "runs_ot" / "ranker_pilot"
RES = ROOT / "pretrain" / "opt_true" / "results" / "followups" / "ranker_pilot"
POLICY = "rl_runs/grpo_n29_tn/policy_last.pt"
SIG_K, SIG_Z, G = 0.01, 0.005, 8


def load_policy(dev):
    ck = torch.load(ROOT / POLICY, map_location=dev, weights_only=False)
    init, prefix_T = ck["args"]["init"], ck["args"].get("prefix_T", 0)
    slot, sa, _, _ = load_slot(ROOT / init, dev)
    frozen = copy.deepcopy(slot).eval() if prefix_T else None
    pol = Policy(slot, sa["d"]).to(dev).eval()
    pol.load_state_dict(ck["policy"])
    return pol, frozen, prefix_T, float(ck["args"].get("lam", 0.005))


@torch.no_grad()
def mean_and_pairs(pol, m, lam):
    from pretrain.opt_true.slotnet import features
    x = m.x
    pair, node, _, _ = features(x["Ustart"], x["t2"], x["mask"], lam, x["zref"])
    dK, z = pol.slot.step(pair, node, x.get("prev"), x.get("t_start", 0), x["chem"])
    a = to_flat(dK.real.double(), pol.zhead(z).double(), m.fi)
    return a, z[0].float().cpu().numpy()


def sig_vec(m, dev):
    return torch.cat([torch.full((2 * m.nk,), SIG_K), torch.full((2 * len(m.fi[1][0]),), SIG_Z)]).double().to(dev)


class Energies:
    """Exact LUCJ energy (complex64 state vector) and the HF weight of the final state."""

    def __init__(self, name, dev):
        from pretrain.rl.gpu_energy import LUCJEnergyGPU
        self.eng = LUCJEnergyGPU.from_npz(name, ham_dir=ROOT / "rhf_hamiltonians", device=dev,
                                          dtype=torch.complex64)

    def __call__(self, m, a):
        U, Z, _ = m.realize(a)
        E = float(self.eng.energy(U, Z, t1=m.t1, connectivity="square"))
        c = complex(self.eng.psi[0, 0])
        return E, abs(c) ** 2

    def release(self):
        self.eng.release()


def exact_gradient(m, a, dev):
    """(E, dE/da) at action a: adjoint gradient w.r.t. (U, Z) on the GPU, then autograd through realize."""
    from ucj_init.lucj_grad_gpu import LUCJGradGPU
    eng = LUCJGradGPU.from_npz(m.name, t1=m.t1, dtype=torch.complex64, wtile=32, device=dev)
    at = a.detach().clone().requires_grad_(True)
    U, Z = realize(m, at)
    Un, Zn = U.detach().cpu().numpy(), Z.detach().cpu().numpy()
    W, _, Vh = np.linalg.svd(Un)
    n = Zn.shape[-1]
    E, M, gJaa, gJab = eng.energy_grad_u(list(W @ Vh), Zn[:, np.arange(n - 1), np.arange(1, n)],
                                         np.diagonal(Zn, axis1=1, axis2=2))
    s = surrogate(U, Z, {"M": np.stack(M), "gJaa": gJaa, "gJab": gJab}, dev)
    s.backward()
    del eng
    torch.cuda.empty_cache()
    return float(E), at.grad.detach().cpu().numpy()


def stage_data(names, n_groups, with_groups, seed):
    dev = torch.device("cuda")
    pol, frozen, prefix_T, lam = load_policy(dev)
    idx = json.load(open(ROOT / "rhf_dataset" / "_index.json"))
    rng = np.random.default_rng(seed)
    WORK.mkdir(parents=True, exist_ok=True)
    for name in names:
        t0 = time.time()
        m = Mol(name, idx, dev, lam, frozen, prefix_T)
        a, z = mean_and_pairs(pol, m, lam)
        E0, g = exact_gradient(m, a, dev)
        out = dict(a=a.cpu().numpy(), z=z, g=g, E0=E0, n=m.n, nk=m.nk, e_hf=m.e_hf, e_ccsd=m.e_ccsd,
                   ku=m.fi[0][0], kv=m.fi[0][1], zu=m.fi[1][0], zv=m.fi[1][1])
        if with_groups:
            ev = Energies(name, dev)
            sig = sig_vec(m, dev)
            D = a.numel()
            eps = rng.standard_normal((n_groups, G // 2, D))
            eps = np.concatenate([eps, -eps], 1)                                   # antithetic pairs
            E = np.empty((n_groups, G))
            w = np.empty((n_groups, G))
            for i in range(n_groups):
                for j in range(G):
                    E[i, j], w[i, j] = ev(m, a + sig * torch.as_tensor(eps[i, j], device=dev))
            E0e, w0 = ev(m, a)
            ev.release()
            out.update(eps=eps, sig=sig.cpu().numpy(), E=E, w=w, E0e=E0e, w0=w0)
        np.savez(WORK / f"{name}.npz", **out)
        print(f"[{name}] |g| {np.linalg.norm(g):.3e}  E0 {E0:.6f}" +
              (f"  group dE std {np.std(E - E0e) * 1e3:.3f} mHa" if with_groups else "") +
              f"  ({time.time() - t0:.0f}s)", flush=True)


# ====================================================================== the learned ranker

class GradHead(nn.Module):
    """g_hat laid out like the action: K entries (2 reps, p<q) antisymmetric, Z entries (2 reps) symmetric in (p, q)."""

    def __init__(self, d, hidden=64, R=2):
        super().__init__()
        self.k = nn.Sequential(nn.LayerNorm(d), nn.Linear(d, hidden), nn.GELU(), nn.Linear(hidden, R))
        self.z = nn.Sequential(nn.LayerNorm(d), nn.Linear(d, hidden), nn.GELU(), nn.Linear(hidden, R))

    def forward(self, z, ku, kv, zu, zv):
        zt = z.transpose(0, 1)
        gk = 0.5 * (self.k(z) - self.k(zt))                       # (n, n, R)
        gz = 0.5 * (self.z(z) + self.z(zt))
        return torch.cat([gk[ku, kv].T.reshape(-1), gz[zu, zv].T.reshape(-1)])


def load_mol(path):
    f = np.load(path)
    return {k: f[k] for k in f.files}


def head_pred(head, d):
    return head(torch.as_tensor(d["z"]), torch.as_tensor(d["ku"]), torch.as_tensor(d["kv"]),
                torch.as_tensor(d["zu"]), torch.as_tensor(d["zv"]))


def stage_fit(train, val, epochs, seed):
    torch.manual_seed(seed)
    tr = [load_mol(WORK / f"{n}.npz") for n in train]
    va = [load_mol(WORK / f"{n}.npz") for n in val]
    head = GradHead(tr[0]["z"].shape[-1])
    opt = torch.optim.AdamW(head.parameters(), lr=3e-3, weight_decay=1e-2)
    cos = lambda p, d: float(torch.nn.functional.cosine_similarity(p, torch.as_tensor(d["g"]).float(), 0))  # noqa: E731
    log = []
    best, best_state = -2.0, None
    for ep in range(epochs):
        head.train()
        loss = 0.0
        for d in tr:
            p = head_pred(head, d)
            loss = loss + (1 - torch.nn.functional.cosine_similarity(p, torch.as_tensor(d["g"]).float(), 0))
        loss = loss / len(tr)
        opt.zero_grad()
        loss.backward()
        opt.step()
        if ep % 20 == 0 or ep == epochs - 1:
            head.eval()
            with torch.no_grad():
                ctr = float(np.mean([cos(head_pred(head, d), d) for d in tr]))
                cva = float(np.mean([cos(head_pred(head, d), d) for d in va]))
            log.append(dict(epoch=ep, cos_train=ctr, cos_val=cva))
            if cva > best:
                best, best_state = cva, copy.deepcopy(head.state_dict())
            print(f"epoch {ep:4d}  cos train {ctr:+.3f}  val {cva:+.3f}", flush=True)
    WORK.mkdir(parents=True, exist_ok=True)
    torch.save({"head": best_state, "d": tr[0]["z"].shape[-1], "log": log, "train": train, "val": val},
               WORK / "head.pt")


def spearman(x, y):
    from scipy.stats import spearmanr
    return float(spearmanr(x, y).statistic)


def stage_test(names, steps, seed):
    ck = torch.load(WORK / "head.pt", weights_only=False)
    head = GradHead(ck["d"])
    head.load_state_dict(ck["head"])
    head.eval()
    rng = np.random.default_rng(seed)
    dev = torch.device("cuda")
    pol, frozen, prefix_T, lam = load_policy(dev)
    idx = json.load(open(ROOT / "rhf_dataset" / "_index.json"))
    rows = {}
    for name in names:
        d = load_mol(WORK / f"{name}.npz")
        with torch.no_grad():
            gh = head_pred(head, d).double().numpy()
        g = d["g"]
        delta = d["eps"] * d["sig"][None, None, :]                         # (groups, G, D)
        dE = d["E"] - d["E0e"]
        r = dict(cos_head=float(gh @ g / np.linalg.norm(gh) / np.linalg.norm(g)),
                 group_dE_std_mha=float(np.std(dE) * 1e3))
        for tag, score in (("oracle_linear", delta @ g), ("head", delta @ gh), ("hf_weight", -d["w"])):
            r[f"spearman_{tag}"] = float(np.median([spearman(score[i], dE[i]) for i in range(len(dE))]))
        # pre-screening: pools of 64 candidates, the head's top 8 (lowest predicted energy) vs 8 random
        flat_dE, flat_sc = dE.reshape(-1), (delta @ gh).reshape(-1)
        sel_mean, rnd_mean, sel_best, rnd_best = [], [], [], []
        for _ in range(200):
            pool = rng.choice(len(flat_dE), 64, replace=False)
            top = pool[np.argsort(flat_sc[pool])[:8]]
            rnd = rng.choice(pool, 8, replace=False)
            sel_mean.append(flat_dE[top].mean())
            rnd_mean.append(flat_dE[rnd].mean())
            sel_best.append(flat_dE[top].min())
            rnd_best.append(flat_dE[rnd].min())
        r.update(prescreen_mean_dE_mha=dict(head=float(np.mean(sel_mean) * 1e3), random=float(np.mean(rnd_mean) * 1e3)),
                 prescreen_best_dE_mha=dict(head=float(np.mean(sel_best) * 1e3), random=float(np.mean(rnd_best) * 1e3)))
        # following the ranker: exact energies along -g_head and -g_true (unit directions, growing step)
        m = Mol(name, idx, dev, lam, frozen, prefix_T)
        a = torch.as_tensor(d["a"], device=dev)
        ev = Energies(name, dev)
        E0 = ev(m, a)[0]
        line = {}
        for tag, vec in (("head", gh), ("true", g)):
            u = -vec / np.linalg.norm(vec)
            line[tag] = [dict(step=float(s), dE_mha=(ev(m, a + float(s) * torch.as_tensor(u, device=dev))[0] - E0) * 1e3,
                              first_order_mha=float(s * (u @ g)) * 1e3) for s in steps]
        ev.release()
        r["line"] = line
        rows[name] = r
        print(f"[{name}] cos(head, true) {r['cos_head']:+.3f}  Spearman oracle {r['spearman_oracle_linear']:+.3f}  "
              f"head {r['spearman_head']:+.3f}  HF weight {r['spearman_hf_weight']:+.3f}  "
              f"prescreen mean dE {r['prescreen_mean_dE_mha']['head']:+.3f} vs {r['prescreen_mean_dE_mha']['random']:+.3f} mHa",
              flush=True)
        for tag in ("true", "head"):
            print(f"   along -g_{tag}: " + "  ".join(f"{x['step']:.2f}: {x['dE_mha']:+.2f}" for x in line[tag]) + "  (mHa)",
                  flush=True)
    RES.mkdir(parents=True, exist_ok=True)
    json.dump(dict(train=ck["train"], val=ck["val"], rows=rows), open(RES / "summary.json", "w"), indent=1)


def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--stage", choices=["data", "fit", "test"], required=True)
    ap.add_argument("--names-file", nargs="+", default=[])
    ap.add_argument("--groups", type=int, default=0, help="data: candidate groups per molecule (0 = gradient only)")
    ap.add_argument("--train", default="runs_ot/sft_teacher/train_n1516_clean.txt")
    ap.add_argument("--val-frac", type=float, default=0.2)
    ap.add_argument("--epochs", type=int, default=400)
    ap.add_argument("--steps", type=float, nargs="+", default=[0.02, 0.05, 0.1, 0.2, 0.4, 0.8])
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    rd = lambda f: [ln.strip() for ln in open(ROOT / f) if ln.strip()]  # noqa: E731
    names = [n for f in a.names_file for n in rd(f)]
    if a.stage == "data":
        stage_data(names, a.groups, a.groups > 0, a.seed)
    elif a.stage == "fit":
        tr = rd(a.train)
        rng = np.random.default_rng(a.seed)
        rng.shuffle(tr)
        nv = max(2, int(a.val_frac * len(tr)))
        stage_fit(tr[nv:], tr[:nv], a.epochs, a.seed)
    else:
        stage_test(names, a.steps, a.seed)


if __name__ == "__main__":
    main()
