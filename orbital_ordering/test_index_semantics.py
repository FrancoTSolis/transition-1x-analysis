#!/usr/bin/env python3
"""Do the ordering's orbital indices refer to MOs or to LUCJ Jastrow modes?

Relabel the MOs (a random permutation within the occupied block and within
the virtual block), transform t1/t2 and the Hamiltonian accordingly, and
re-evaluate the LUCJ energy with the SAME interaction pairs.

  - indices = MO indices        -> the pairs now couple different MOs -> energy changes
  - indices = Jastrow eigenmodes -> eigh sorts the modes by eigenvalue,
                                    independent of MO labels -> energy unchanged

Run:  .venv/bin/python test_index_semantics.py data_raw/t1x_000000_000200.h5
"""
import sys

import ffsim
import h5py
import numpy as np


def lucj_energy(t1, t2, h1, h2, core, paa, pab, norb, nelec):
    op = ffsim.UCJOpSpinBalanced.from_t_amplitudes(
        t2, t1=t1, n_reps=1, interaction_pairs=(paa, pab),
        optimize=True, regularization=0.01)
    ham = ffsim.MolecularHamiltonian(h1, h2, core)
    vec = ffsim.apply_unitary(ffsim.hartree_fock_state(norb, nelec), op, norb, nelec)
    lin = ffsim.linear_operator(ham, norb=norb, nelec=nelec)
    return float(np.real(np.vdot(vec, lin @ vec)))


def main(path):
    rng = np.random.default_rng(0)
    f = h5py.File(path, "r")
    root = f["orbital_ordering"]
    for name in list(root.keys())[:2]:
        g = root[name]
        ch, rs = g["chemistry"], g["results"]
        t1, t2 = ch["t1"][:], ch["t2"][:]
        h1, h2, core = ch["one_body"][:], ch["two_body"][:], float(ch.attrs["core_energy"])
        nocc, norb = int(ch.attrs["nocc"]), int(ch.attrs["norb"])
        nvirt, nelec = norb - nocc, (nocc, nocc)

        po = rng.permutation(nocc)
        pv = rng.permutation(nvirt)
        p = np.concatenate([po, nocc + pv])          # new orbital q = old orbital p[q]
        t1p = t1[np.ix_(po, pv)]
        t2p = t2[np.ix_(po, po, pv, pv)]
        h1p = h1[np.ix_(p, p)]
        h2p = h2[np.ix_(p, p, p, p)]
        print(f"\n=== {name}   occ perm {po}, virt perm {pv} ===")
        for topo in ("heavy-hex", "square"):
            tg = rs[topo]
            pct = tg["pct_ccsd"][:]
            for i in [0, 25, int(np.nanargmax(pct))]:
                paa = [tuple(map(int, q)) for q in tg["pairs_aa"][i]]
                pab = [tuple(map(int, q)) for q in tg["pairs_ab"][i]]
                e0 = lucj_energy(t1, t2, h1, h2, core, paa, pab, norb, nelec)
                e1 = lucj_energy(t1p, t2p, h1p, h2p, core, paa, pab, norb, nelec)
                ecorr = float(ch.attrs["e_ccsd"]) - float(ch.attrs["e_hf"])
                print(f"  {topo:9s} #{i:3d}: original {e0:.8f}  MO-relabeled {e1:.8f}"
                      f"  diff {e1 - e0:+.2e} Eh = {100 * (e1 - e0) / ecorr:+.3f} pct pts")
    f.close()


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "data_raw/t1x_000000_000200.h5")
