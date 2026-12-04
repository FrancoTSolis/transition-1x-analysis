#!/usr/bin/env python3
"""Consolidate Brandon's per-slice HDF5 files into one aligned training file.

Input : data_raw/t1x_*.h5   (853 files, one group per geometry)
Output: consolidated.h5     (fixed-shape arrays, one row per geometry)

Besides Brandon's MO-basis features, this computes the LUCJ Jastrow-mode
features. The orderings index Jastrow modes, not MOs (see
test_index_semantics.py): ffsim masks the diagonal-Coulomb matrix, whose rows
are the columns of the orbital rotation. For L = 1 the initial guess of that
rotation is the eigenbasis of the "+" quadrature of the top eigenvector of
the reshaped t2 matrix, in ascending-eigenvalue order. Per geometry:

  lam      (16,)    eigenvalues of T[(i,a),(j,b)] = t2[i,j,a,b], by |.| desc.
  w        (8,)     quadrature eigenvalues (ascending): +-sigma_k / sqrt 2
  U        (8,8)    quadrature eigenvectors, columns = Jastrow modes (MO basis)
  mode_occ (8,)     Hartree-Fock occupation of each mode (sum over occupied |U|^2)
  mode_h   (8,)     one-body energy of each mode, (U^dag h U)_kk
  mode_J   (8,8)    Coulomb integrals between modes, (kk|ll)
  mode_K   (8,8)    exchange integrals between modes, (kl|lk)

Run:  python3 consolidate.py --workers 40
"""
import argparse
import glob
import json
import time
from multiprocessing import Pool

import h5py
import numpy as np

HEURISTICS = [
    "identity", "reversed", "fiedler_qmi", "fiedler_exchange", "fiedler_t2",
    "genetic_qmi", "genetic_exchange", "annealing_qmi", "annealing_exchange",
    "agglomerative_qmi", "agglomerative_exchange", "inertial_projection",
    "hilbert_curve", "rcm_exchange", "sloan_exchange", "tsp_exchange", "tsp_qmi",
    "mst_dfs_exchange", "mst_dfs_qmi", "noon", "noon_centered", "amplitude_norm",
    "orbital_energy_alternating", "symmetry_block", "symmetry_block_noon",
]
HEUR_INDEX = {h: i for i, h in enumerate(HEURISTICS)}
FAMILY = {"heuristic": 0, "random": 1, "perturbed": 2}
TOPOS = ("heavy-hex", "square")
NORB, NOCC = 8, 4

MO_VEC = ["mo_energy", "occupations", "natural_occupations", "amplitude_weights",
          "entropies"]
MO_MAT = ["qmi", "exchange", "t2_coupling", "pair_occ", "rdm1", "one_body"]


def jastrow_modes(t2, h1, eri):
    nocc, _, nvirt, _ = t2.shape
    T = t2.transpose(0, 2, 1, 3).reshape(nocc * nvirt, nocc * nvirt)
    eigs, vecs = np.linalg.eigh(T)
    idx = np.argsort(np.abs(eigs))[::-1]
    lam, v0 = eigs[idx], vecs[:, idx[0]]
    M = np.zeros((nocc + nvirt, nocc + nvirt))
    M[nocc:, :nocc] = v0.reshape(nocc, nvirt).T
    Q = 0.5 * (1 - 1j) * (M + 1j * M.T)
    w, U = np.linalg.eigh(Q)
    mode_occ = np.sum(np.abs(U[:nocc]) ** 2, axis=0)
    mode_h = np.real(np.einsum("pk,pq,qk->k", U.conj(), h1, U))
    # (kk|ll) and (kl|lk) in the mode basis
    A = np.einsum("pk,qk->pqk", U.conj(), U)          # density of mode k
    Jm = np.real(np.einsum("pqk,pqrs,rsl->kl", A, eri, A))
    B = np.einsum("pk,ql->pqkl", U.conj(), U)          # transition density k->l
    Km = np.real(np.einsum("pqkl,pqrs,rslk->kl", B, eri, B))
    return lam, w, U, mode_occ, mode_h, Jm, Km


def process_file(path):
    out = {k: [] for k in [
        "name", "formula", "reaction", "image", "natoms", "e_hf", "e_ccsd", "core",
        *MO_VEC, *MO_MAT, "centroids", "t1", "t2",
        "lam", "w", "U", "mode_occ", "mode_h", "mode_J", "mode_K",
        "order", "family", "source", "temperature", "pct", "e_lucj"]}
    with h5py.File(path, "r") as f:
        root = f["orbital_ordering"]
        for name in root.keys():
            g = root[name]
            if not g.attrs.get("complete", False):
                continue
            ch, rs = g["chemistry"], g["results"]
            if int(ch.attrs["norb"]) != NORB or int(ch.attrs["nocc"]) != NOCC:
                continue
            out["name"].append(name)
            out["formula"].append(str(g.attrs["formula"]))
            out["reaction"].append(str(g.attrs["reaction"]))
            out["image"].append(int(g.attrs["image"]))
            out["natoms"].append(int(g.attrs["natoms"]))
            out["e_hf"].append(float(ch.attrs["e_hf"]))
            out["e_ccsd"].append(float(ch.attrs["e_ccsd"]))
            out["core"].append(float(ch.attrs["core_energy"]))
            for k in MO_VEC + MO_MAT + ["centroids", "t1", "t2"]:
                out[k].append(ch[k][:])
            lam, w, U, mocc, mh, Jm, Km = jastrow_modes(
                ch["t2"][:], ch["one_body"][:], ch["two_body"][:])
            out["lam"].append(lam)
            out["w"].append(w)
            out["U"].append(U)
            out["mode_occ"].append(mocc)
            out["mode_h"].append(mh)
            out["mode_J"].append(Jm)
            out["mode_K"].append(Km)

            out["order"].append(rs["order"][:].astype(np.int8))
            fam = [x.decode() if isinstance(x, bytes) else x for x in rs["family"][:]]
            src = [x.decode() if isinstance(x, bytes) else x for x in rs["source"][:]]
            lab = [x.decode() if isinstance(x, bytes) else x for x in rs["label"][:]]
            out["family"].append(np.array([FAMILY[x] for x in fam], np.int8))
            # heuristic index of the heuristic itself, or of the perturbed source;
            # -1 for random orderings
            src_idx = []
            for fa, s, l in zip(fam, src, lab):
                if fa == "heuristic":
                    src_idx.append(HEUR_INDEX[l])
                elif fa == "perturbed":
                    src_idx.append(HEUR_INDEX[s])
                else:
                    src_idx.append(-1)
            out["source"].append(np.array(src_idx, np.int8))
            out["temperature"].append(rs["temperature"][:].astype(np.float32))
            out["pct"].append(np.stack([rs[t]["pct_ccsd"][:] for t in TOPOS], -1)
                              .astype(np.float32))
            out["e_lucj"].append(np.stack([rs[t]["e_lucj"][:] for t in TOPOS], -1))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="data_raw")
    ap.add_argument("--out", default="consolidated.h5")
    ap.add_argument("--workers", type=int, default=40)
    args = ap.parse_args()

    files = sorted(glob.glob(f"{args.data_dir}/t1x_*.h5"))
    split_of = {}
    for s, forms in json.load(open("t1x_formula_split.json")).items():
        for fm in forms:
            split_of[fm] = {"train": 0, "val": 1, "test": 2}[s]

    t0 = time.time()
    parts = []
    with Pool(args.workers) as pool:
        for i, part in enumerate(pool.imap(process_file, files, chunksize=4)):
            parts.append(part)
            if (i + 1) % 100 == 0:
                print(f"  {i + 1}/{len(files)} files ({time.time() - t0:.0f}s)", flush=True)

    merged = {k: [x for p in parts for x in p[k]] for k in parts[0]}
    n = len(merged["name"])
    print(f"{n} geometries from {len(files)} files ({time.time() - t0:.0f}s)")

    with h5py.File(args.out, "w") as h:
        h.attrs["heuristics"] = json.dumps(HEURISTICS)
        h.attrs["topologies"] = json.dumps(list(TOPOS))
        h.attrs["family_codes"] = json.dumps(FAMILY)
        h.attrs["split_codes"] = json.dumps({"train": 0, "val": 1, "test": 2})
        for k in ["name", "formula", "reaction"]:
            h.create_dataset(k, data=np.array(merged[k], dtype="S"))
        h.create_dataset("split", data=np.array(
            [split_of.get(fm, -1) for fm in merged["formula"]], np.int8))
        h.create_dataset("image", data=np.array(merged["image"], np.int32))
        h.create_dataset("natoms", data=np.array(merged["natoms"], np.int8))
        for k in ["e_hf", "e_ccsd", "core"]:
            h.create_dataset(k, data=np.array(merged[k], np.float64))
        for k in MO_VEC + MO_MAT + ["centroids", "t1", "t2", "mode_occ", "mode_h",
                                    "mode_J", "mode_K"]:
            h.create_dataset(k, data=np.array(merged[k], np.float32))
        h.create_dataset("lam", data=np.array(merged["lam"], np.float64))
        h.create_dataset("w", data=np.array(merged["w"], np.float64))
        h.create_dataset("U", data=np.array(merged["U"], np.complex64))
        h.create_dataset("order", data=np.array(merged["order"], np.int8),
                         chunks=(256, 400, 8), compression="gzip", compression_opts=1)
        for k, dt in [("family", np.int8), ("source", np.int8),
                      ("temperature", np.float32), ("pct", np.float32)]:
            h.create_dataset(k, data=np.array(merged[k], dt))
        h.create_dataset("e_lucj", data=np.array(merged["e_lucj"], np.float64))
    print(f"wrote {args.out} ({time.time() - t0:.0f}s)")


if __name__ == "__main__":
    main()
