"""Ground-truth LUCJ scoring of arbitrary orderings, matching Brandon's labels.

Label recipe (verified against the stored e_lucj, see reproduce_labels.py):
  ffsim.UCJOpSpinBalanced.from_t_amplitudes(t2, t1=t1, n_reps=1,
      interaction_pairs=(pairs_aa, pairs_ab), optimize=True, regularization=0.01)
  energy of the resulting state under the stored active-space Hamiltonian;
  pct = 100 (E_HF - E) / (E_HF - E_CCSD).

An ordering maps to pairs as order[p] = Jastrow mode placed on chain site p:
  pairs_aa = {(order[p], order[p+1])},   pairs_ab = {(order[s], order[s]) : s in ab_sites}
"""
import glob
import json
import os

import numpy as np

AB_SITES = {"heavy-hex": [0, 4], "square": list(range(8))}
INDEX_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "name_index.json")
DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data_raw")


def pairs_from_order(order, topo):
    o = [int(x) for x in order]
    paa = [tuple(sorted((o[p], o[p + 1]))) for p in range(len(o) - 1)]
    pab = [(o[s], o[s]) for s in AB_SITES[topo]]
    return paa, pab


def name_index():
    """geometry name -> raw HDF5 file (built once, cached)."""
    if os.path.exists(INDEX_PATH):
        return json.load(open(INDEX_PATH))
    import h5py
    idx = {}
    for p in sorted(glob.glob(os.path.join(DATA_DIR, "t1x_*.h5"))):
        with h5py.File(p, "r") as f:
            for name in f["orbital_ordering"].keys():
                idx[name] = p
    json.dump(idx, open(INDEX_PATH, "w"))
    return idx


def load_chemistry(path, name):
    import h5py
    with h5py.File(path, "r") as f:
        ch = f["orbital_ordering"][name]["chemistry"]
        return dict(t1=ch["t1"][:], t2=ch["t2"][:], h1=ch["one_body"][:],
                    h2=ch["two_body"][:], core=float(ch.attrs["core_energy"]),
                    e_hf=float(ch.attrs["e_hf"]), e_ccsd=float(ch.attrs["e_ccsd"]))


def relabel(chem, seed):
    """Physically exact MO relabeling within the occupied and virtual blocks."""
    if seed < 0:
        return chem
    nocc, nvirt = chem["t1"].shape
    rng = np.random.default_rng(seed)
    po, pv = rng.permutation(nocc), rng.permutation(nvirt)
    p = np.concatenate([po, nocc + pv])
    out = dict(chem)
    out["t1"] = chem["t1"][np.ix_(po, pv)]
    out["t2"] = chem["t2"][np.ix_(po, po, pv, pv)]
    out["h1"] = chem["h1"][np.ix_(p, p)]
    out["h2"] = chem["h2"][np.ix_(p, p, p, p)]
    return out


def lucj_pct(chem, order, topo):
    import ffsim
    nocc, nvirt = chem["t1"].shape
    norb, nelec = nocc + nvirt, (nocc, nocc)
    paa, pab = pairs_from_order(order, topo)
    op = ffsim.UCJOpSpinBalanced.from_t_amplitudes(
        chem["t2"], t1=chem["t1"], n_reps=1, interaction_pairs=(paa, pab),
        optimize=True, regularization=0.01)
    ham = ffsim.MolecularHamiltonian(chem["h1"], chem["h2"], chem["core"])
    vec = ffsim.apply_unitary(ffsim.hartree_fock_state(norb, nelec), op, norb, nelec)
    e = float(np.real(np.vdot(vec, ffsim.linear_operator(ham, norb=norb, nelec=nelec) @ vec)))
    return 100.0 * (chem["e_hf"] - e) / (chem["e_hf"] - chem["e_ccsd"])
