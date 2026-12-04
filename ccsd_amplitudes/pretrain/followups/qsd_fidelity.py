#!/usr/bin/env python3
"""Ground-state fidelity and noiseless Krylov QSD of LUCJ starts on the 9 FCI molecules of small_val (norb 15-16).

Question (Brandon, 3 Dec 2026): QSCI does not need a physically good initial state; Krylov QSD does, through the
overlap of the start with the ground state.  Is the HF amplitude |<HF|psi>| -- an MPS contraction with a bond-1
product state -- a cheap proxy for that overlap and for the QSD error?

Per molecule:
  1. PySCF FCI ground state (direct_spin0, task1 `fci` settings; energy checked against fci_refs.json), vector
     saved to WORK/fci_vecs/<name>.npy (gitignored);
  2. exact LUCJ states of the task1 candidates (gpu_energy.LUCJEnergyGPU, as in task1 `sample`);
  3. per start (HF + candidates): fidelity |<FCI|psi>|^2, HF amplitudes, <H>, energy variance;
  4. per start in --krylov-cands: Lanczos (power-Krylov) Ritz energies for Krylov dimensions 1..K, i.e. the
     idealized noiseless Krylov QSD (no time-step or shot error), three-term recurrence in float64.
Results: RES/<name>.json, rewritten after every stage so partial results survive.

    CUDA_VISIBLE_DEVICES=2 python -m pretrain.followups.qsd_fidelity --names C2H3N_rxn2858_P --threads 8 --K 12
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

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from pretrain.followups.task1_sqd_lin import load_ham, set_threads  # noqa: E402

TASK = "qsd_fidelity"
WORK = ROOT / "runs_ot" / "energy_tasks" / TASK
RES = ROOT / "pretrain" / "opt_true" / "results" / "followups" / TASK
CANDS_PKL = ROOT / "runs_ot" / "energy_tasks" / "task1_sqd_vs_lin" / "cands_smallval.pkl"
FCI_REFS = ROOT / "pretrain" / "opt_true" / "results" / "followups" / "task1_sqd_vs_lin" / "fci_refs.json"
CANDS = ["truncated", "cdf_lin", "label", "pre4", "rl4L", "rl4n29f"]
KRYLOV_DEFAULT = ["hf", "rl4n29f", "label", "cdf_lin", "truncated", "rl4L"]


def save(name, rec):
    RES.mkdir(parents=True, exist_ok=True)
    tmp = RES / f"{name}.json.tmp"
    json.dump(rec, open(tmp, "w"), indent=1)
    tmp.replace(RES / f"{name}.json")


def fci_ground_state(h, threads, conv_tol, max_memory_mb):
    from pyscf import fci, lib
    lib.num_threads(threads)
    solver = fci.direct_spin0.FCI()
    solver.max_memory = max_memory_mb
    solver.conv_tol = conv_tol
    solver.max_cycle = 200
    t0 = time.time()
    e, civec = solver.kernel(h["h1"], h["h2"], h["norb"], h["nelec"], ecore=h["const"])
    return float(e), np.asarray(civec), time.time() - t0, bool(np.all(solver.converged))


def lucj_states(name, items):
    import torch
    from pretrain.rl.gpu_energy import LUCJEnergyGPU
    eng = LUCJEnergyGPU.from_npz(name, ham_dir=ROOT / "rhf_hamiltonians", device=torch.device("cuda", 0),
                                 dtype=torch.complex64)
    out = {}
    for cand, U, Z, t1 in items:
        t0 = time.time()
        E = eng.energy(U, Z, t1=t1, connectivity="square")
        psi = eng.psi.detach().to("cpu").numpy().astype(np.complex128)
        psi /= np.linalg.norm(psi)
        out[cand] = (float(E), psi.astype(np.complex64), time.time() - t0)
    eng.release()
    del eng
    torch.cuda.empty_cache()
    return out


class Ham:
    """H|v> on FCI vectors (na, nb) with PySCF; real and imaginary parts contracted separately (H is real).
    Uses direct_spin0 (half the work) when every vector is alpha<->beta symmetric, which spin-balanced LUCJ
    states with nelec_a == nelec_b are; checked per start."""

    def __init__(self, h):
        from pyscf.fci import direct_spin1
        self.norb, self.nelec, self.const = h["norb"], h["nelec"], h["const"]
        self.h2e = direct_spin1.absorb_h1e(h["h1"], h["h2"], self.norb, self.nelec, 0.5)
        self.n_calls, self.t = 0, 0.0

    def __call__(self, v, sym):
        from pyscf.fci import direct_spin0, direct_spin1
        mod = direct_spin0 if sym else direct_spin1
        t0 = time.time()
        if np.iscomplexobj(v):
            w = mod.contract_2e(self.h2e, np.ascontiguousarray(v.real), self.norb, self.nelec).astype(np.complex128)
            if np.abs(v.imag).max() > 0:
                w += 1j * mod.contract_2e(self.h2e, np.ascontiguousarray(v.imag), self.norb, self.nelec)
                self.n_calls += 1
        else:
            w = mod.contract_2e(self.h2e, v, self.norb, self.nelec)
        self.n_calls += 1
        self.t += time.time() - t0
        return w


def lanczos(H, v0, K, sym, log=None):
    """Ritz energies (incl. constant) for Krylov dimensions 1..K from v0; also returns alpha, beta."""
    import scipy.linalg
    v = v0 / np.linalg.norm(v0)
    v_prev, beta, alphas, betas, energies = None, 0.0, [], [], []
    for k in range(K):
        w = H(v, sym)
        a = float(np.vdot(v, w).real)
        alphas.append(a)
        e = scipy.linalg.eigvalsh_tridiagonal(np.array(alphas), np.array(betas))[0] if k else a
        energies.append(float(e) + H.const)
        if log:
            log(k + 1, energies[-1])
        if k == K - 1:
            break
        w -= a * v
        if v_prev is not None:
            w -= beta * v_prev
        beta = float(np.linalg.norm(w))
        betas.append(beta)
        if beta < 1e-12:
            break
        v_prev, v = v, w / beta
        del w
    return energies, alphas, betas


def run_molecule(name, items, a):
    h = load_ham(name)
    refs = json.load(open(FCI_REFS))
    prev = RES / f"{name}.json"
    rec = json.load(open(prev)) if prev.exists() else {}
    rec.update(name=name, norb=h["norb"], nelec=list(h["nelec"]), e_hf=h["e_hf"], e_ccsd=h["e_ccsd"],
               host=socket.gethostname(), threads=a.threads)
    rec.setdefault("starts", {})
    p = lambda *s: print(f"[{name}]", *s, flush=True)  # noqa: E731

    vec_path = WORK / "fci_vecs" / f"{name}.npy"
    if vec_path.exists() and "e_fci" in rec:
        civec = np.load(vec_path)
        p(f"FCI vector loaded, E {rec['e_fci']:.10f}")
    else:
        e, civec, dt, conv = fci_ground_state(h, a.threads, a.conv_tol, a.max_memory_mb)
        de = e - refs[name]["e_fci"] if name in refs else float("nan")
        rec.update(e_fci=e, t_fci=dt, fci_converged=conv, de_fci_vs_task1=de, c_hf_fci=float(abs(civec[0, 0])))
        vec_path.parent.mkdir(parents=True, exist_ok=True)
        np.save(vec_path, civec)
        p(f"FCI E {e:.10f} (task1 {de:+.1e})  c_HF {abs(civec[0, 0]):.4f}  {dt:.0f}s  converged {conv}")
        save(name, rec)
    e_fci = rec["e_fci"]

    t0 = time.time()
    states = lucj_states(name, items)
    p(f"{len(states)} LUCJ states on the GPU in {time.time() - t0:.0f}s")
    hf = np.zeros_like(civec)
    hf[0, 0] = 1.0
    starts = {"hf": (h["e_hf"], hf)}
    starts.update({c: (E, psi) for c, (E, psi, _) in states.items()})
    for c, (E, psi) in starts.items():
        ov = complex(np.vdot(civec, psi))
        sym_err = float(np.linalg.norm(psi - psi.T) / np.linalg.norm(psi))
        r = rec["starts"].setdefault(c, {})
        r.update(e_start=float(E), err_start_mha=1e3 * (float(E) - e_fci), fidelity=abs(ov) ** 2,
                 c_hf=float(abs(psi[0, 0])), p_hf=float(abs(psi[0, 0]) ** 2), sym_err=sym_err,
                 proxy_dc0=abs(float(abs(psi[0, 0])) - rec["c_hf_fci"]))
        p(f"  {c:10s} F {abs(ov) ** 2:.4f}  c_HF {abs(psi[0, 0]):.4f}  E err {1e3 * (float(E) - e_fci):8.2f} mHa  "
          f"sym_err {sym_err:.1e}")
    save(name, rec)
    del civec

    H = Ham(h)
    for c in (a.krylov_cands if a.K > 0 else []):
        if c not in starts:
            continue
        r = rec["starts"][c]
        if len(r.get("krylov_e", [])) >= a.K:
            continue
        psi = starts[c][1]
        sym = r["sym_err"] < 1e-5
        v0 = (0.5 * (psi + psi.T) if sym else psi).astype(np.complex128 if np.iscomplexobj(psi) else np.float64)
        n0, t0 = H.n_calls, H.t
        es, al, be = lanczos(H, v0, a.K, sym,
                             log=lambda k, e: p(f"    {c:10s} Krylov dim {k:2d}: err {1e3 * (e - e_fci):9.3f} mHa  "
                                                f"({H.t - t0:.0f}s)"))
        r.update(krylov_e=es, krylov_err_mha=[1e3 * (e - e_fci) for e in es], lanczos_alpha=al, lanczos_beta=be,
                 e_rayleigh=es[0], variance=(be[0] ** 2 if be else None), krylov_sym=sym,
                 krylov_contractions=H.n_calls - n0, t_krylov=H.t - t0)
        save(name, rec)
        del v0
    p(f"done ({H.n_calls} contractions, {H.t:.0f}s)")


def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--names", nargs="+", required=True)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--K", type=int, default=12, help="largest Krylov dimension")
    ap.add_argument("--krylov-cands", nargs="*", default=KRYLOV_DEFAULT)
    ap.add_argument("--conv-tol", type=float, default=1e-10)
    ap.add_argument("--max-memory-mb", type=int, default=40000)
    a = ap.parse_args()
    set_threads(a.threads)
    tasks = pickle.load(open(CANDS_PKL, "rb"))["tasks"]
    for name in a.names:
        items = [(key[1], U, Z, t1) for key, n, U, Z, t1 in tasks if n == name and key[1] in CANDS]
        run_molecule(name, items, a)


if __name__ == "__main__":
    main()
