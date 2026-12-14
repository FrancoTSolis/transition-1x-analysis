#!/usr/bin/env python3
"""Krylov QSD from exactly optimized LUCJ parameters: the ceiling for any amortized parameter predictor.

The 9 FCI molecules of small_val (norb 15-16) were optimized by exact L-BFGS from several starts (ucj_init/opt_exact.py,
400 gradient evaluations, n_reps = 2, square connectivity, fixed t1 final rotation). This rebuilds each optimized state
with the same GPU engine as qsd_fidelity.py, checks its energy against the optimizer's log, and runs the same exact
Lanczos (power-Krylov) as qsd_fidelity.py, so the numbers compare directly with the network starts.

Per molecule and init tag: fidelity |<FCI|psi>|^2, energy error, Ritz energies for Krylov dimensions 1..K.
Results: RES/<name>.json (separate from qsd_fidelity's results, which feed the poster figures).
With --cands, the states come from a policy_dump pickle (tags in --tags) instead of the optimizer's outputs, and the
results go to results/followups/<--res>.

    CUDA_VISIBLE_DEVICES=2 python -m pretrain.followups.qsd_ceiling --names C2H3N_rxn2858_P --threads 8
    CUDA_VISIBLE_DEVICES=2 python -m pretrain.followups.qsd_ceiling --names C2H3N_rxn2858_P --cands <dump.pkl> \
        --tags sft1 --res qsd_sft
"""
from __future__ import annotations

import argparse
import json
import pickle
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from pretrain.followups.qsd_fidelity import CANDS_PKL, Ham, lanczos  # noqa: E402
from pretrain.followups.qsd_fidelity import RES as FID_RES  # noqa: E402
from pretrain.followups.qsd_fidelity import WORK as FID_WORK  # noqa: E402
from pretrain.followups.task1_sqd_lin import load_ham, set_threads  # noqa: E402

OPT = ROOT / "pretrain" / "opt_true" / "results" / "ucj_init" / "exact_opt"
RES = ROOT / "pretrain" / "opt_true" / "results" / "followups" / "qsd_ceiling"


def save(name, rec):
    RES.mkdir(parents=True, exist_ok=True)
    tmp = RES / f"{name}.json.tmp"
    json.dump(rec, open(tmp, "w"), indent=1)
    tmp.replace(RES / f"{name}.json")


def pickle_states(name, tags, cands):
    import torch
    from pretrain.rl.gpu_energy import LUCJEnergyGPU
    items = {k[1]: (np.asarray(U), np.asarray(Z), np.asarray(t1)) for k, n, U, Z, t1 in cands if n == name and k[1] in tags}
    eng = LUCJEnergyGPU.from_npz(name, ham_dir=ROOT / "rhf_hamiltonians", device=torch.device("cuda", 0),
                                 dtype=torch.complex64)
    out = {}
    for tag in tags:
        U, Z, t1 = items[tag]
        E = float(eng.energy(U, Z, t1=t1, connectivity="square"))
        psi = eng.psi.detach().to("cpu").numpy().astype(np.complex128)
        out[tag] = (E, psi / np.linalg.norm(psi), None)
    eng.release()
    del eng
    torch.cuda.empty_cache()
    return out


def optimized_states(name, inits, t1, norb):
    import torch
    from pretrain.rl.gpu_energy import LUCJEnergyGPU
    from ucj_init.lucj_grad_gpu import uz_from_x
    eng = LUCJEnergyGPU.from_npz(name, ham_dir=ROOT / "rhf_hamiltonians", device=torch.device("cuda", 0),
                                 dtype=torch.complex64)
    out = {}
    for init in inits:
        run = OPT / f"{name}__{init}__lbfgs"
        log = json.load(open(f"{run}.json"))
        x = np.load(f"{run}.npz")["x_best"]
        U, Z = uz_from_x(x, norb, 2)
        E = float(eng.energy(U, Z, t1=t1, connectivity="square"))
        psi = eng.psi.detach().to("cpu").numpy().astype(np.complex128)
        out[init] = (E, psi / np.linalg.norm(psi), log)
    eng.release()
    del eng
    torch.cuda.empty_cache()
    return out


def run_molecule(name, inits, t1, a, cands=None):
    h = load_ham(name)
    fid = json.load(open(FID_RES / f"{name}.json"))
    e_fci = fid["e_fci"]
    civec = np.load(FID_WORK / "fci_vecs" / f"{name}.npy")
    prev = RES / f"{name}.json"
    rec = json.load(open(prev)) if prev.exists() else {}
    rec.update(name=name, norb=h["norb"], nelec=list(h["nelec"]), e_fci=e_fci, e_hf=h["e_hf"], e_ccsd=h["e_ccsd"])
    rec.setdefault("starts", {})
    p = lambda *s: print(f"[{name}]", *s, flush=True)  # noqa: E731

    if cands is None:
        states = {f"opt_{k}": v for k, v in optimized_states(name, inits, t1, h["norb"]).items()}
    else:
        states = pickle_states(name, inits, cands)
    pct = lambda E: 100.0 * (h["e_hf"] - E) / (h["e_hf"] - h["e_ccsd"])  # noqa: E731
    for tag, (E, psi, log) in states.items():
        r = rec["starts"].setdefault(tag, {})
        r.update(e_start=E, err_start_mha=1e3 * (E - e_fci), fidelity=abs(complex(np.vdot(civec, psi))) ** 2,
                 pct_start=pct(E))
        if log is not None:
            de = E - log["E_best"]
            if abs(de) > a.e_tol:
                raise SystemExit(f"{name} {tag}: rebuilt energy {E:.8f} differs from the optimizer's {log['E_best']:.8f}")
            r.update(pct_init=log["pct0"], n_evals=log["n_evals"], de_vs_log=de)
        p(f"  {tag:12s} F {r['fidelity']:.4f}  E err {r['err_start_mha']:8.2f} mHa  ({r['pct_start']:.1f}%)")
    save(name, rec)
    del civec

    H = Ham(h)
    for tag, (_, psi, _) in states.items():
        r = rec["starts"][tag]
        if len(r.get("krylov_err_mha", [])) >= a.K:
            continue
        sym = float(np.linalg.norm(psi - psi.T) / np.linalg.norm(psi)) < 1e-5
        v0 = 0.5 * (psi + psi.T) if sym else psi
        t0 = H.t
        es, al, be = lanczos(H, v0, a.K, sym,
                             log=lambda k, e: p(f"    {tag:12s} Krylov dim {k:2d}: err {1e3 * (e - e_fci):9.3f} mHa "
                                                f"({H.t - t0:.0f}s)"))
        r.update(krylov_e=es, krylov_err_mha=[1e3 * (e - e_fci) for e in es], krylov_sym=sym, t_krylov=H.t - t0)
        save(name, rec)
    p(f"done ({H.n_calls} contractions, {H.t:.0f}s)")


def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--names", nargs="+", required=True)
    ap.add_argument("--inits", nargs="+", default=["rl4n29f", "label"])
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--K", type=int, default=12)
    ap.add_argument("--e-tol", type=float, default=2e-5, help="max |rebuilt - logged| optimized energy (Ha)")
    ap.add_argument("--cands", default=None, help="policy_dump pickle; states for --tags instead of optimizer outputs")
    ap.add_argument("--tags", nargs="*", default=[])
    ap.add_argument("--res", default="qsd_ceiling", help="results subdirectory of results/followups")
    a = ap.parse_args()
    global RES
    RES = RES.parent / a.res
    set_threads(a.threads)
    tasks = pickle.load(open(CANDS_PKL, "rb"))["tasks"]
    cands = pickle.load(open(ROOT / a.cands, "rb"))["tasks"] if a.cands else None
    for name in a.names:
        t1 = next(t for key, n, U, Z, t in tasks if n == name)
        run_molecule(name, a.tags if cands else a.inits, np.asarray(t1), a, cands)


if __name__ == "__main__":
    main()
