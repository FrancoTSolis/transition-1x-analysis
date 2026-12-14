#!/usr/bin/env python3
"""Exact LUCJ energy minimization inside a GRPO slot policy's action family (teacher targets for SFT).

The policy realizes U_r = U_start,r expm(A_r), A_r real antisymmetric (U_start: polar factor of the frozen recycle
prefix), and Z = Z*(U) + dZ on the square mask (pretrain.rl.grpo_slot.Mol.realize).  Starting from the policy's mean
action, L-BFGS-B minimizes the exact energy (ucj_init.lucj_grad_gpu adjoint gradient) over (A_r, J_aa, J_ab).  The
U-gradient goes through U_start expm(A) with the adjoint Frechet derivative, as in LUCJGradGPU.energy_grad.  The
optimum is saved as an action in the policy's flat layout (A entries, then dZ* = Z - Z*(U) on the mask), so it is a
target the policy can represent exactly.

    CUDA_VISIBLE_DEVICES=2 python -m ucj_init.opt_policy_family --names C2H3N_rxn2858_P --max-evals 60
    CUDA_VISIBLE_DEVICES=2 python -m ucj_init.opt_policy_family --names C2H3N_rxn2858_P --check-grad
"""
from __future__ import annotations

import argparse
import copy
import json
import time
from pathlib import Path

import numpy as np
import scipy.linalg
import scipy.optimize
import torch

from pretrain.opt_true import varpro as V
from pretrain.opt_true.eval_slot import load_slot
from pretrain.rl.grpo_slot import Mol, Policy, from_flat, to_flat
from ucj_init.lucj_grad_gpu import LUCJGradGPU

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "runs_ot" / "sft_teacher"


def load_policy(path, dev):
    ck = torch.load(ROOT / path, map_location=dev, weights_only=False)
    init, prefix_T = ck["args"]["init"], ck["args"].get("prefix_T", 0)
    slot, a_, _, _ = load_slot(ROOT / init, dev)
    frozen = copy.deepcopy(slot).eval() if prefix_T else None
    pol = Policy(slot, a_["d"]).to(dev)
    pol.load_state_dict(ck["policy"])
    return pol.eval(), frozen, prefix_T


class Family:
    """theta = (A_r upper-triangular entries for each layer, J_aa (R, n-1), J_ab (R, n)) <-> (U, Z, action)."""

    def __init__(self, m, eng, R=2):
        self.m, self.eng, self.R, n = m, eng, R, m.n
        self.n = n
        self.ku, self.kv = m.fi[0]
        self.nk = len(self.ku)
        zu, zv = m.fi[1]
        square = {(p, p) for p in range(n)} | {(p, p + 1) for p in range(n - 1)}
        if set(zip(zu.tolist(), zv.tolist())) != square:
            raise ValueError(f"{m.name}: mask is not the square connectivity the energy engine assumes")
        self.Us = m.U0_64.cpu().numpy()                                    # (R, n, n) complex128

    def tensor(self, a):
        return torch.as_tensor(a, dtype=torch.float64, device=self.m.U0_64.device)

    def theta_from_action(self, a):
        K, _ = from_flat(self.tensor(a), self.n, self.m.fi, self.R)
        U, Z, _ = self.m.realize(self.tensor(a))
        A = K.cpu().numpy()
        p = np.arange(self.n - 1)
        th = [A[:, self.ku, self.kv].reshape(-1), Z[:, p, p + 1].reshape(-1),
              np.diagonal(Z, axis1=1, axis2=2).reshape(-1)]
        return np.concatenate(th), U, Z

    def unpack(self, th):
        R, n, nk = self.R, self.n, self.nk
        A = np.zeros((R, n, n))
        A[:, self.ku, self.kv] = th[:R * nk].reshape(R, nk)
        A = A - A.transpose(0, 2, 1)
        i = R * nk
        Jaa = th[i:i + R * (n - 1)].reshape(R, n - 1)
        Jab = th[i + R * (n - 1):].reshape(R, n)
        return A, Jaa, Jab

    def realize(self, th):
        A, Jaa, Jab = self.unpack(th)
        U = np.stack([self.Us[r] @ scipy.linalg.expm(A[r]) for r in range(self.R)])
        Z = np.zeros((self.R, self.n, self.n))
        p = np.arange(self.n - 1)
        Z[:, p, p + 1] = Jaa
        Z[:, p + 1, p] = Jaa
        Z[:, np.arange(self.n), np.arange(self.n)] = Jab
        return A, U, Z, Jaa, Jab

    def __call__(self, th):
        A, U, _, Jaa, Jab = self.realize(th)
        E, M, gJaa, gJab = self.eng.energy_grad_u(list(U), Jaa, Jab)
        gA = []
        for r in range(self.R):
            N = scipy.linalg.expm_frechet(A[r], M[r] @ self.Us[r], compute_expm=False)
            gA.append(2.0 * (N[self.kv, self.ku] - N[self.ku, self.kv]).real)
        return E, np.concatenate(gA + [gJaa.reshape(-1), gJab.reshape(-1)])

    def action(self, th):
        """Optimized point as a policy action: A entries, then dZ = Z - Z*(U) on the mask."""
        A, U, Z, _, _ = self.realize(th)
        x = self.m.x
        Ut = torch.as_tensor(U, dtype=torch.complex128, device=x["t2"].device)
        Zs = V.solve_z(Ut[None], x["t2"].double(), x["mask"].double(), self.m.lam, x["zref"].double())[0]
        dZ = torch.as_tensor(Z, device=Zs.device) - Zs
        a = to_flat(torch.as_tensor(A, device=Zs.device)[None], dZ[None], self.m.fi)
        return a.cpu().numpy()


def check_grad(fam, th0, n_dirs=6, h=1e-3, seed=0):
    rng = np.random.default_rng(seed)
    _, g = fam(th0)
    for i in rng.choice(len(th0), n_dirs, replace=False):
        e = np.zeros_like(th0)
        e[i] = h
        fd = (fam(th0 + e)[0] - fam(th0 - e)[0]) / (2 * h)
        print(f"  param {i:4d}: analytic {g[i]:+.6e}  central difference {fd:+.6e}", flush=True)


def run_molecule(name, pol, frozen, prefix_T, idx, a, dev):
    m = Mol(name, idx, dev, a.lam, frozen, prefix_T)
    with torch.no_grad():
        dK, dZ = pol(m.x, a.lam)
        a0 = to_flat(dK.double(), dZ.double(), m.fi).cpu().numpy()
    eng = LUCJGradGPU.from_npz(name, t1=m.t1)
    fam = Family(m, eng)
    th0, U0, Z0 = fam.theta_from_action(a0)
    _, U0b, Z0b, _, _ = fam.realize(th0)
    if np.abs(U0b - U0).max() > 1e-10 or np.abs(Z0b - Z0).max() > 1e-10:
        raise ValueError(f"{name}: theta does not reproduce the policy's (U, Z)")
    if a.check_grad:
        check_grad(fam, th0)
        return
    log = []
    best = [np.inf, None]
    t0 = time.time()

    def f(th):
        if len(log) >= a.max_evals:
            raise StopIteration
        E, g = fam(th)
        log.append(dict(i=len(log) + 1, E=E, pct=eng.corr_pct(E), gnorm=float(np.linalg.norm(g)), t=time.time() - t0))
        if E < best[0]:
            best[:] = [E, th.copy()]
        return E, g

    status = "max_evals"
    try:
        res = scipy.optimize.minimize(f, th0, jac=True, method="L-BFGS-B",
                                      options=dict(maxfun=a.max_evals, maxiter=10 * a.max_evals, maxcor=20,
                                                   gtol=1e-6, ftol=1e-13))
        status = f"scipy:{res.status}:{res.message}"
    except StopIteration:
        pass
    E0, Eb, thb = log[0]["E"], best[0], best[1]
    a_star = fam.action(thb)
    _, Ub, Zb, _, _ = fam.realize(thb)
    U_chk, Z_chk, _ = m.realize(fam.tensor(a_star))
    rep = float(max(np.abs(U_chk - Ub).max(), np.abs(Z_chk - Zb).max()))
    if rep > 1e-8:
        raise ValueError(f"{name}: target action does not reproduce the optimized (U, Z) ({rep:.1e})")
    rec = dict(name=name, policy=a.policy, n_evals=len(log), status=status, seconds=time.time() - t0,
               norb=m.n, E0=E0, pct0=eng.corr_pct(E0), E_best=Eb, pct_best=eng.corr_pct(Eb),
               action_step=float(np.linalg.norm(a_star - a0)), reproduce_err=rep, log=log)
    OUT.mkdir(parents=True, exist_ok=True)
    np.savez(OUT / f"{name}.npz", a0=a0, a_star=a_star, theta0=th0, theta_best=thb)
    json.dump(rec, open(OUT / f"{name}.json", "w"), indent=1)
    print(f"[{name}] norb {m.n}: {rec['pct0']:.2f}% -> {rec['pct_best']:.2f}% in {len(log)} evals "
          f"({rec['seconds']:.0f}s), |a*-a0| {rec['action_step']:.3f}", flush=True)
    del eng
    torch.cuda.empty_cache()


def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--names", nargs="*", default=[])
    ap.add_argument("--names-file", default=None)
    ap.add_argument("--policy", default="rl_runs/grpo_n29_tn/policy_last.pt")
    ap.add_argument("--max-evals", type=int, default=60)
    ap.add_argument("--lam", type=float, default=0.005)
    ap.add_argument("--check-grad", action="store_true")
    ap.add_argument("--skip-done", action="store_true")
    a = ap.parse_args()
    names = list(a.names) + ([ln.strip() for ln in open(ROOT / a.names_file) if ln.strip()] if a.names_file else [])
    dev = torch.device("cuda", 0)
    pol, frozen, prefix_T = load_policy(a.policy, dev)
    idx = json.load(open(ROOT / "rhf_dataset" / "_index.json"))
    for name in names:
        if a.skip_done and (OUT / f"{name}.json").exists():
            continue
        run_molecule(name, pol, frozen, prefix_T, idx, a, dev)


if __name__ == "__main__":
    main()
