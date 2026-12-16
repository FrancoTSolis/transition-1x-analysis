#!/usr/bin/env python3
"""12-orbital (24-qubit) versions of the molecules, for data-rich NOQE experiments (amortization).

From a molecule's active-space Hamiltonian (rhf_hamiltonians/<name>.npz, canonical RHF orbitals, k doubly occupied)
keep the 6 highest occupied and 6 lowest virtual orbitals and fold the other occupied orbitals into the core:

  h1'[p,q] = h1[p,q] + sum_c (2 (pq|cc) - (pc|cq)),   E_core = sum_c 2 h1[c,c] + sum_{c,d} (2 (cc|dd) - (cd|dc)).

The RHF determinant and its energy are unchanged (checked).  CCSD and FCI then run in the 12 orbitals (FCI dimension
924^2).  Output, in the layout noqe_v2.py reads with NOQE_V2_SPACE=_a12:
  rhf_hamiltonians_a12/<name>.npz   one_body, two_body, constant, norb, nelec_a, nelec_b, e_hf, e_ccsd
  rhf_dataset_a12/<name>.npz        t1, t2 (CCSD in the 12 orbitals), e_hf, e_ccsd
  results/followups/noqe_v2_a12/fci/<name>.json   e_fci

    python -m pretrain.followups.noqe_small --names-file pretrain/rl/small_val.txt --procs 9
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

NACT, SPACE = 12, "_a12"
HAM_OUT = ROOT / f"rhf_hamiltonians{SPACE}"
DS_OUT = ROOT / f"rhf_dataset{SPACE}"
FCI_OUT = ROOT / "pretrain" / "opt_true" / "results" / "followups" / f"noqe_v2{SPACE}" / "fci"


def truncate(h1, h2, const, k, nact=NACT):
    half = nact // 2
    core = np.arange(0, k - half)
    act = np.arange(k - half, k + half)
    h1p = h1[np.ix_(act, act)] + 2 * np.einsum("pqcc->pq", h2[np.ix_(act, act, core, core)]) \
        - np.einsum("pccq->pq", h2[np.ix_(act, core, core, act)])
    e_core = 2 * np.trace(h1[np.ix_(core, core)]) + 2 * np.einsum("ccdd->", h2[np.ix_(core, core, core, core)]) \
        - np.einsum("cddc->", h2[np.ix_(core, core, core, core)])
    return h1p, np.ascontiguousarray(h2[np.ix_(act, act, act, act)]), const + e_core


def ccsd_fci(h1, h2, const, k):
    from pyscf import ao2mo, cc, fci, gto, scf
    if not hasattr(np.linalg, "linalg"):
        np.linalg.linalg = np.linalg
    n = h1.shape[0]
    mol = gto.M(verbose=0)
    mol.nelectron = 2 * k
    mol.incore_anyway = True
    mf = scf.RHF(mol)
    mf.get_hcore = lambda *a: h1
    mf.get_ovlp = lambda *a: np.eye(n)
    mf.energy_nuc = lambda *a: const
    mf._eri = ao2mo.restore(8, h2, n)
    mf.mo_coeff = np.eye(n)
    mf.mo_occ = np.array([2.0] * k + [0.0] * (n - k))
    dm = mf.make_rdm1()
    mf.mo_energy = np.diag(mf.get_fock(dm=dm)).copy()
    e_hf = float(mf.energy_tot(dm=dm))
    mycc = cc.CCSD(mf)
    mycc.conv_tol, mycc.max_cycle = 1e-9, 300
    mycc.kernel()
    solver = fci.direct_spin0.FCI()
    solver.conv_tol = 1e-10
    e_fci, _ = solver.kernel(h1, h2, n, (k, k), ecore=const)
    return e_hf, float(mycc.e_tot), bool(mycc.converged), np.asarray(mycc.t1), np.asarray(mycc.t2), float(e_fci)


def build(name):
    t0 = time.time()
    d = np.load(ROOT / "rhf_hamiltonians" / f"{name}.npz")
    k = int(d["nelec_a"])
    h1, h2, const = truncate(d["one_body"], d["two_body"], float(d["constant"]), k)
    e_hf, e_cc, conv, t1, t2, e_fci = ccsd_fci(h1, h2, const, NACT // 2)
    dhf = e_hf - float(d["e_hf"])
    np.savez(HAM_OUT / f"{name}.npz", one_body=h1, two_body=h2, constant=const, norb=NACT, nelec_a=NACT // 2,
             nelec_b=NACT // 2, e_hf=e_hf, e_ccsd=e_cc)
    np.savez(DS_OUT / f"{name}.npz", t1=t1, t2=t2, e_hf=e_hf, e_ccsd=e_cc)
    json.dump(dict(name=name, e_fci=e_fci, e_hf=e_hf, e_ccsd=e_cc, ccsd_converged=conv, dhf_vs_full=dhf),
              open(FCI_OUT / f"{name}.json", "w"), indent=1)
    return name, dhf, (e_cc - e_fci) * 1e3, (e_hf - e_fci) * 1e3, conv, time.time() - t0


def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--names-file", nargs="+", default=[])
    ap.add_argument("--names", nargs="*", default=[])
    ap.add_argument("--procs", type=int, default=8)
    a = ap.parse_args()
    names = list(a.names) + [ln.strip() for f in a.names_file for ln in open(ROOT / f) if ln.strip()]
    for p in (HAM_OUT, DS_OUT, FCI_OUT):
        p.mkdir(parents=True, exist_ok=True)
    with Pool(a.procs) as pool:
        for name, dhf, ecc, ehf, conv, t in pool.imap_unordered(build, names):
            print(f"[{name}] HF check {dhf:+.1e}  CCSD error {ecc:6.2f} mHa  correlation {ehf:7.2f} mHa  "
                  f"CCSD converged {conv}  ({t:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
