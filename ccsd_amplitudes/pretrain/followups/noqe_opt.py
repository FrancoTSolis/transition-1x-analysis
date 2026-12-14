#!/usr/bin/env python3
"""NOQE ceiling: optimize the LUCJ correlators of all NOQE references jointly for the exact NOQE energy.

References and starting correlators as in noqe.py (ground: a stored start; excited: the label-type fits of
runs_ot/noqe/<name>.npz).  E = lowest eigenvalue of the pencil (H_ij, S_ij) on span{Phi_r}; with its eigenvector c
(c^H S c = 1) and Psi = sum_j c_j Phi_j, dE = sum_r 2 Re <dPhi_r | conj(c_r) (H - E) Psi>, so each reference's
gradient is one adjoint sweep through its own circuit (in its own orbital order) with that cotangent.  L-BFGS-B
over all references' parameters; the single-reference L-BFGS ceiling (results/ucj_init/exact_opt) is the baseline.

    CUDA_VISIBLE_DEVICES=4 python -m pretrain.followups.noqe_opt --names C2H4O_rxn0724_TS --ground rl4n29f --n-ex 3
"""
from __future__ import annotations

import argparse
import json
import pickle
import sys
import time
from pathlib import Path

import numpy as np
import scipy.linalg
import scipy.optimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from pretrain.followups.noqe import WORK, string_map  # noqa: E402
from pretrain.followups.qsd_fidelity import CANDS_PKL  # noqa: E402

RES = ROOT / "pretrain" / "opt_true" / "results" / "followups" / "noqe_opt"


class NOQE:
    def __init__(self, name, ground, n_ex, device="cuda"):
        import torch
        from ffsim.variational.util import orbital_rotation_from_t1_amplitudes
        from ucj_init.lucj_grad_gpu import LUCJGradGPU, x_from_uz
        self.torch = torch
        tasks = pickle.load(open(CANDS_PKL, "rb"))["tasks"]
        U0, Z0, t10 = next((U, Z, t1) for k, n, U, Z, t1 in tasks if n == name and k[1] == ground)
        f = np.load(WORK / f"{name}.npz")
        self.eng = eng = LUCJGradGPU.from_npz(name, dtype=torch.complex128, wtile=32, device=device)
        n, k = eng.norb, eng.k
        self.refs = [dict(perm=np.arange(n), t1=np.asarray(t10), x0=x_from_uz(np.asarray(U0), np.asarray(Z0)))]
        for j in range(n_ex):
            self.refs.append(dict(perm=f[f"perm{j}"], t1=f[f"t1_{j}"], x0=x_from_uz(f[f"U{j}"], f[f"Z{j}"])))
        for r in self.refs:
            r["F"] = orbital_rotation_from_t1_amplitudes(np.asarray(r["t1"], dtype=np.float64))
            addr, sign = string_map(n, k, r["perm"])
            r["addr"] = torch.as_tensor(addr, device=eng.device)
            r["sign"] = torch.as_tensor(sign, device=eng.device, dtype=torch.float64)
        self.np_ = eng.n_params
        dim, cd = eng.dim, eng.cdtype
        R = len(self.refs)
        self.Phi = [torch.empty((dim, dim), device=eng.device, dtype=cd) for _ in range(R)]
        self.HPhi = [torch.empty((dim, dim), device=eng.device, dtype=cd) for _ in range(R)]
        self.shift = eng.const + eng.E0
        self.n_eval = 0

    def to_orig(self, r, X, out):
        s = r["sign"].to(X.dtype)
        out[r["addr"][:, None], r["addr"][None, :]] = X * s[:, None] * s[None, :]

    def to_ref(self, r, X, out):
        s = r["sign"].to(X.dtype)
        out.copy_(X[r["addr"][:, None], r["addr"][None, :]] * s[:, None] * s[None, :])

    def build(self, r, x):
        """Phi_r' (its own orbital order) into eng.phi; returns (Ws, Us, Jaa, Jab)."""
        from ucj_init.lucj_grad_gpu import unpack_x
        eng = self.eng
        Ks, Jaa, Jab = unpack_x(x, eng.norb, eng.n_reps)
        Us = [scipy.linalg.expm(K) for K in Ks]
        R_ = eng.n_reps
        eng.F = r["F"]
        Ws = [Us[0].conj().T] + [Us[i].conj().T @ Us[i - 1] for i in range(1, R_)] + [eng.F @ Us[-1]]
        eng._slater(eng.phi, Ws[0])
        for i in range(R_):
            eng._phase(eng.phi, Jaa[i], Jab[i])
            eng._rotate(eng.phi, Ws[i + 1])
        eng.be.symmetrize(eng.be.arr(eng.phi), eng.dim)
        return Ks, Ws, Us, Jaa, Jab

    def __call__(self, xall, want_grad=True):
        torch = self.torch
        eng, R, P = self.eng, len(self.refs), self.np_
        xs = [xall[i * P:(i + 1) * P] for i in range(R)]
        with torch.no_grad():
            for i, r in enumerate(self.refs):
                self.build(r, xs[i])
                self.to_orig(r, eng.phi, self.Phi[i])
                eng.sigma(self.Phi[i], self.HPhi[i])
            S = np.array([[complex(torch.vdot(a.reshape(-1), b.reshape(-1))) for b in self.Phi] for a in self.Phi])
            Hm = np.array([[complex(torch.vdot(a.reshape(-1), b.reshape(-1))) for b in self.HPhi] for a in self.Phi])
            Hm = 0.5 * (Hm + Hm.conj().T)
            lam, V = np.linalg.eigh(0.5 * (S + S.conj().T))
            keep = lam > 1e-8
            X = V[:, keep] / np.sqrt(lam[keep])
            ev, Y = np.linalg.eigh(X.conj().T @ Hm @ X)
            E, c = float(ev[0]), X @ Y[:, 0]
            self.n_eval += 1
            if not want_grad:
                return E + self.shift
            G = eng.sig                                     # (H - E) Psi in the original order
            G.zero_()
            for j in range(R):
                G.add_(self.HPhi[j], alpha=complex(c[j]))
                G.add_(self.Phi[j], alpha=complex(-E * c[j]))
            grad = []
            for i, r in enumerate(self.refs):
                Ks, Ws, Us, Jaa, Jab = self.build(r, xs[i])
                self.to_ref(r, G, eng.lam)
                eng.lam.mul_(complex(np.conj(c[i])))
                M, gJaa, gJab = eng._adjoint(Ws, Us, Jaa, Jab)
                from ucj_init.lucj_grad_gpu import grad_params_from_N
                for q in range(eng.n_reps):
                    N = scipy.linalg.expm_frechet(Ks[q], M[q], compute_expm=False)
                    grad += [grad_params_from_N(N), gJaa[q], gJab[q]]
        return E + self.shift, np.concatenate(grad)


def run(name, a):
    nq = NOQE(name, a.ground, a.n_ex)
    x0 = np.concatenate([r["x0"] for r in nq.refs])
    e_start = nq(x0, want_grad=False)
    hist = []
    P = nq.np_ if a.freeze_ground else 0       # with a frozen ground reference only the excited ones move

    def fun(x):
        E, g = nq(np.concatenate([x0[:P], x]))
        hist.append(E)
        return E, g[P:]

    if a.check_grad:
        E, g = nq(x0)
        rng = np.random.default_rng(0)
        d = rng.normal(size=x0.shape)
        d /= np.linalg.norm(d)
        h = 1e-4
        fd = (nq(x0 + h * d, want_grad=False) - nq(x0 - h * d, want_grad=False)) / (2 * h)
        print(f"[{name}] gradient check: FD {fd:+.6e} adjoint {float(g @ d):+.6e}", flush=True)
    t0 = time.time()
    r = scipy.optimize.minimize(fun, x0[P:], jac=True, method="L-BFGS-B",
                                options=dict(maxiter=a.maxiter, maxfun=a.maxiter + 20, maxcor=20))
    d = np.load(ROOT / "rhf_hamiltonians" / f"{name}.npz")
    fid = json.load(open(ROOT / "pretrain" / "opt_true" / "results" / "followups" / "qsd_fidelity" / f"{name}.json"))
    e_fci, e_cc = fid["e_fci"], float(d["e_ccsd"])
    cei = json.load(open(ROOT / "pretrain" / "opt_true" / "results" / "followups" / "qsd_ceiling" / f"{name}.json"))
    e_single_opt = cei["starts"][f"opt_{a.ground}"]["e_start"]
    rec = dict(name=name, ground=a.ground, freeze_ground=a.freeze_ground, n_refs=len(nq.refs), e_fci=e_fci,
               e_ccsd=e_cc, e_noqe_start=e_start,
               e_noqe_opt=float(r.fun), n_evals=nq.n_eval, history=hist, e_single_opt=e_single_opt,
               t=time.time() - t0, message=str(r.message))
    ratio = lambda E: (E - e_fci) / (e_cc - e_fci)  # noqa: E731
    print(f"[{name}] NOQE start {ratio(e_start):.2f} -> optimized {ratio(r.fun):.2f} x CCSD error "
          f"({nq.n_eval} evals, {rec['t']:.0f}s); single-reference L-BFGS ceiling {ratio(e_single_opt):.2f}", flush=True)
    RES.mkdir(parents=True, exist_ok=True)
    json.dump(rec, open(RES / f"{name}__{a.ground}{'__exonly' if a.freeze_ground else ''}.json", "w"), indent=1)


def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--names", nargs="+", required=True)
    ap.add_argument("--ground", default="rl4n29f")
    ap.add_argument("--n-ex", type=int, default=3)
    ap.add_argument("--maxiter", type=int, default=100)
    ap.add_argument("--check-grad", action="store_true")
    ap.add_argument("--freeze-ground", action="store_true", help="optimize only the excited references")
    a = ap.parse_args()
    for name in a.names:
        run(name, a)


if __name__ == "__main__":
    main()
