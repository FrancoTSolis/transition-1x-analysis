#!/usr/bin/env python3
"""Reproduce Brandon's stored LUCJ energies from the stored chemistry.

For a few systems and orderings, rebuild the LUCJ (L=1) operator with ffsim
from the stored t1/t2 and interaction pairs, evaluate the energy with the
stored active-space Hamiltonian, and compare against results/<topo>/e_lucj.
This pins down the exact label semantics (which settings generated them).

Run:  .venv/bin/python reproduce_labels.py data_raw/t1x_000000_000200.h5
"""
import sys
import time

import ffsim
import h5py
import numpy as np


def load_system(g):
    ch = g["chemistry"]
    return dict(
        one_body=ch["one_body"][:],
        two_body=ch["two_body"][:],
        eri=ch["eri"][:],
        core=float(ch.attrs["core_energy"]),
        e_hf=float(ch.attrs["e_hf"]),
        e_ccsd=float(ch.attrs["e_ccsd"]),
        t1=ch["t1"][:],
        t2=ch["t2"][:],
        norb=int(ch.attrs["norb"]),
        nocc=int(ch.attrs["nocc"]),
    )


def energy(op, ham, norb, nelec):
    vec = ffsim.apply_unitary(ffsim.hartree_fock_state(norb, nelec), op, norb, nelec)
    lin = ffsim.linear_operator(ham, norb=norb, nelec=nelec)
    return float(np.real(np.vdot(vec, lin @ vec)))


def main(path, n_systems=2):
    f = h5py.File(path, "r")
    root = f["orbital_ordering"]
    for name in list(root.keys())[:n_systems]:
        g = root[name]
        s = load_system(g)
        norb, nocc = s["norb"], s["nocc"]
        nelec = (nocc, nocc)
        print(f"\n=== {name}  norb={norb} nelec={nelec} ===")

        for key in ("two_body", "eri"):
            ham = ffsim.MolecularHamiltonian(s["one_body"], s[key], s["core"])
            hf = ffsim.hartree_fock_state(norb, nelec)
            lin = ffsim.linear_operator(ham, norb=norb, nelec=nelec)
            e = float(np.real(np.vdot(hf, lin @ hf)))
            print(f"  HF energy with {key:8s}: {e:.10f}   stored e_hf: {s['e_hf']:.10f}"
                  f"   diff {e - s['e_hf']:+.2e}")
        ham = ffsim.MolecularHamiltonian(s["one_body"], s["two_body"], s["core"])

        rs = g["results"]
        for topo in ("heavy-hex", "square"):
            tg = rs[topo]
            stored = tg["e_lucj"][:]
            paa_all, pab_all = tg["pairs_aa"][:], tg["pairs_ab"][:]
            pct = tg["pct_ccsd"][:]
            picks = [0, 1, 25, int(np.nanargmax(pct)), int(np.nanargmin(pct))]
            print(f"  -- {topo}")
            for i in picks:
                paa = [tuple(map(int, p)) for p in paa_all[i]]
                pab = [tuple(map(int, p)) for p in pab_all[i]]
                out = {}
                for tag, kw in [
                    ("opt,maxiter=0", dict(optimize=True, regularization=0.01,
                                           options=dict(maxiter=0))),
                    ("opt,default  ", dict(optimize=True, regularization=0.01)),
                    ("no-opt       ", dict(optimize=False)),
                ]:
                    t0 = time.time()
                    op = ffsim.UCJOpSpinBalanced.from_t_amplitudes(
                        s["t2"], t1=s["t1"], n_reps=1,
                        interaction_pairs=(paa, pab), **kw)
                    out[tag] = (energy(op, ham, norb, nelec), time.time() - t0)
                line = "  ".join(f"{t}: {e - stored[i]:+.2e} ({dt:.2f}s)"
                                 for t, (e, dt) in out.items())
                print(f"    #{i:3d} pct={pct[i]:7.2f}  stored E={stored[i]:.8f} | {line}")
    f.close()


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "data_raw/t1x_000000_000200.h5")
