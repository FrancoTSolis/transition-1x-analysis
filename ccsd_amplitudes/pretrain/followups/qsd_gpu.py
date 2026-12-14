#!/usr/bin/env python3
"""Long GPU Lanczos from every LUCJ start of a molecule (fci_gpu.FCIGPU, complex128).

Per start one run of m steps gives the exact ground-state energy (lowest converged Ritz value; it must agree
across starts), the ground-state fidelity (Gauss weight), the power-Krylov energies, and the Lanczos coefficients
from which qsd_realtime.py builds the real-time (time-evolution) Krylov matrices.

Starts: hf; candidates from policy_dump-format pickles (--cands, tags --tags, renamed with --alias old=new); the
L-BFGS ceiling opt_<init> (results/ucj_init/exact_opt/<name>__<init>__lbfgs) for each --ceiling init present.
Results: results/followups/<--res>/<name>.json, rewritten after every start.

    CUDA_VISIBLE_DEVICES=4 python -m pretrain.followups.qsd_gpu --names C3H4_rxn2391_TS \
        --cands runs_ot/energy_tasks/task1_sqd_vs_lin/cands_smallval.pkl rl_runs/gradft_v1_eval/fci9_gft.pkl \
        --tags truncated cdf_lin label pre4 rl4L rl4n29f gft --ceiling rl4n29f --m 80
"""
from __future__ import annotations

import argparse
import json
import pickle
import socket
import sys
import time
from pathlib import Path

import numpy as np
import torch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from pretrain.followups.fci_gpu import FCIGPU, ground_state, krylov_energies  # noqa: E402

OPT = ROOT / "pretrain" / "opt_true" / "results" / "ucj_init" / "exact_opt"
RESULTS = ROOT / "pretrain" / "opt_true" / "results" / "followups"


def save(path, rec):
    tmp = path.with_suffix(".json.tmp")
    json.dump(rec, open(tmp, "w"), indent=1)
    tmp.replace(path)


def candidates(paths, tags, alias):
    """{name: {tag: (U, Z, t1)}} from policy_dump-format pickles."""
    out = {}
    for p in paths:
        for key, n, U, Z, t1 in pickle.load(open(ROOT / p, "rb"))["tasks"]:
            tag = alias.get(key[1], key[1])
            if tag in tags:
                out.setdefault(n, {})[tag] = (np.asarray(U), np.asarray(Z), np.asarray(t1))
    return out


def lucj_states(name, items, ceiling, e_tol=2e-5):
    """{tag: (E, psi complex64 (dim, dim))} on the CPU, built with the complex64 energy engine.  E is None except
    for the ceiling (checked against the optimizer); the Lanczos run gives every start's energy as alpha_0."""
    from pretrain.rl.gpu_energy import LUCJEnergyGPU
    from ucj_init.lucj_grad_gpu import uz_from_x
    eng = LUCJEnergyGPU.from_npz(name, ham_dir=ROOT / "rhf_hamiltonians", device=torch.device("cuda", 0),
                                 dtype=torch.complex64)
    out = {}
    for tag, (U, Z, t1) in items.items():
        out[tag] = (None, eng.state(U, Z, t1=t1, connectivity="square").detach().cpu().numpy().copy())
    t1 = next(iter(items.values()))[2]
    for init in ceiling:
        run = OPT / f"{name}__{init}__lbfgs"
        if not run.with_suffix(".npz").exists():
            continue
        U, Z = uz_from_x(np.load(run.with_suffix(".npz"))["x_best"], eng.norb, 2)
        E = float(eng.energy(U, Z, t1=t1, connectivity="square"))
        e_log = json.load(open(run.with_suffix(".json")))["E_best"]
        if abs(E - e_log) > e_tol:
            raise SystemExit(f"{name} opt_{init}: rebuilt energy {E:.8f} differs from the optimizer's {e_log:.8f}")
        out[f"opt_{init}"] = (E, eng.psi.detach().cpu().numpy().copy())
    eng.release()
    del eng
    torch.cuda.empty_cache()
    return out


def run_molecule(name, items, a, res):
    path = res / f"{name}.json"
    rec = json.load(open(path)) if path.exists() else {}
    rec.setdefault("starts", {})
    p = lambda *s: print(f"[{name}]", *s, flush=True)  # noqa: E731
    t0 = time.time()
    states = lucj_states(name, items, a.ceiling)
    p(f"{len(states)} LUCJ states in {time.time() - t0:.0f}s")
    t0 = time.time()
    fg = FCIGPU(name, wtile=a.wtile)
    p(f"H tables in {time.time() - t0:.0f}s (dim {fg.dim})")
    rec.update(name=name, norb=fg.norb, nelec=[fg.k, fg.k], e_hf=fg.e_hf, e_ccsd=fg.e_ccsd, shift=fg.shift,
               host=socket.gethostname(), m=a.m)
    starts = {"hf": (fg.e_hf, None)}
    starts.update(states)
    for tag, (E, psi) in starts.items():
        if len(rec["starts"].get(tag, {}).get("alphas", [])) >= a.m:
            continue
        t0 = time.time()
        v0 = fg.hf() if psi is None else fg.tensor(psi)
        lz = fg.lanczos(v0, a.m)
        del v0
        e0, fid = ground_state(lz)
        E = lz["alphas"][0] + lz["shift"] if E is None else E
        rec["starts"][tag] = dict(e_start=float(E), e0=e0, fidelity=fid, krylov_e=krylov_energies(lz, a.kmax),
                                  alphas=lz["alphas"], betas=lz["betas"], t_lanczos=time.time() - t0)
        p(f"  {tag:12s} E {E:.6f}  E0 {e0:.8f}  F {fid:.5f}  ({time.time() - t0:.0f}s)")
        save(path, rec)
    e0s = [s["e0"] for s in rec["starts"].values()]
    rec.update(e_fci=float(min(e0s)), e0_spread=float(max(e0s) - min(e0s)))
    save(path, rec)
    p(f"E_FCI {rec['e_fci']:.8f}  spread over starts {1e3 * rec['e0_spread']:.2e} mHa")
    fg.release()
    del fg, states
    torch.cuda.empty_cache()


def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--names", nargs="+", required=True)
    ap.add_argument("--cands", nargs="*", default=[])
    ap.add_argument("--tags", nargs="*", default=[])
    ap.add_argument("--alias", nargs="*", default=[], help="old=new tag renames")
    ap.add_argument("--ceiling", nargs="*", default=[])
    ap.add_argument("--m", type=int, default=80)
    ap.add_argument("--kmax", type=int, default=12)
    ap.add_argument("--res", default="qsd_gpu")
    ap.add_argument("--wtile", type=int, default=64, help="H psi row tile (16 fits norb 17 on a 40 GB card)")
    a = ap.parse_args()
    alias = dict(s.split("=") for s in a.alias)
    cands = candidates(a.cands, set(a.tags), alias)
    res = RESULTS / a.res
    res.mkdir(parents=True, exist_ok=True)
    for name in a.names:
        run_molecule(name, cands.get(name, {}), a, res)


if __name__ == "__main__":
    main()
