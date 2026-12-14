#!/usr/bin/env python3
"""Real-time (time-evolution) Krylov QSD with sampling noise, from the GPU Lanczos runs of qsd_gpu.py.

Basis psi_k = exp(-i (H - c) k dt) psi0, k = 0..K-1, with c the centre of the spectrum and dt = pi / (E_max - E_min)
(phases stay injective over the spectrum).  The Toeplitz matrices S_jk = s_{k-j}, H_jk = h_{k-j} come from the
Gauss quadrature of psi0's spectral measure (exact once 2m exceeds the spectral spread times the longest time,
checked against the m/2-point quadrature).  No Trotter error: exact time evolution is assumed.

Noise: every measured element gets complex Gaussian noise, s_d += eps xi, h_d += eps R xi (R = half the spectral
width, so eps is relative to ||H - c||; s_0 = 1 is known exactly, h_0 is real).  A Hadamard test with N shots
gives eps ~ 1/sqrt(N) on s_d; h_d needs about (lambda/R)^2 times more shots (lambda: Pauli 1-norm).  The pencil is
solved on the eigenvectors of S above eta = c_thr * eps (c_thr chosen once per eps, shared by all starts).

    python -m pretrain.followups.qsd_realtime --res qsd_gpu [--res qsd_gpu_n17] --out qsd_realtime
"""
from __future__ import annotations

import argparse
import glob
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from pretrain.followups.fci_gpu import gauss, realtime_elements, thresholded_ground, toeplitz_herm  # noqa: E402

RESULTS = ROOT / "pretrain" / "opt_true" / "results" / "followups"
EPS = [0.0, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2]
C_THR = [1.0, 3.0, 10.0, 30.0, 100.0, 300.0]


def abs_ratio(m, t, eps, cthr):
    """Median over noise draws of |E - E_FCI|, per K, in units of the CCSD error (noise breaks the variational
    bound, so signed errors would reward collapse below the ground state)."""
    return np.nanmedian(np.abs(m["curves"][t][eps][cthr] - m["e_fci"]), 1) / m["ccsd_err"]


def spectrum_bounds(rec):
    lo, hi = rec["e_fci"], -np.inf
    for s in rec["starts"].values():
        th, _ = gauss({"alphas": s["alphas"], "betas": s["betas"], "shift": rec["shift"]})
        hi = max(hi, th.max() + rec["shift"])
    return lo, hi


def molecule_curves(rec, kmax, n_draw, rng):
    """{start: {eps: {c_thr: (kmax, n_draw) energies}}} plus diagnostics."""
    lo, hi = spectrum_bounds(rec)
    c, R = 0.5 * (lo + hi), 0.5 * (hi - lo)
    dt = np.pi / (hi - lo)
    out, quad_err = {}, 0.0
    for tag, s in rec["starts"].items():
        lz = {"alphas": s["alphas"], "betas": s["betas"], "shift": rec["shift"]}
        sd, hd = realtime_elements(lz, dt, kmax, c)
        m = len(s["alphas"])
        sd2, hd2 = realtime_elements(lz, dt, kmax, c, m=m // 2)
        quad_err = max(quad_err, float(np.abs(sd - sd2).max()), float(np.abs(hd - hd2).max() / R))
        res = {}
        for eps in EPS:
            res[eps] = {}
            for cthr in (C_THR if eps > 0 else [0.0]):
                E = np.empty((kmax, n_draw if eps > 0 else 1))
                for t in range(E.shape[1]):
                    if eps > 0:
                        ns = eps * (rng.normal(size=kmax) + 1j * rng.normal(size=kmax)) / np.sqrt(2)
                        nh = eps * R * (rng.normal(size=kmax) + 1j * rng.normal(size=kmax)) / np.sqrt(2)
                        ns[0] = 0.0
                        nh[0] = nh[0].real
                        s_n, h_n = sd + ns, hd + nh
                        thr = cthr * eps
                    else:
                        s_n, h_n, thr = sd, hd, 1e-12
                    S, Hm = toeplitz_herm(s_n), toeplitz_herm(h_n)
                    for K in range(1, kmax + 1):
                        E[K - 1, t] = thresholded_ground(S[:K, :K], Hm[:K, :K], thr) + c
                res[eps][cthr] = E
        out[tag] = res
    return out, dict(e_min=lo, e_max=hi, dt=dt, quad_err=quad_err)


def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--res", nargs="+", default=["qsd_gpu"])
    ap.add_argument("--out", default="qsd_realtime")
    ap.add_argument("--kmax", type=int, default=10)
    ap.add_argument("--draws", type=int, default=200)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    recs = []
    for r in a.res:
        for f in sorted(glob.glob(str(RESULTS / r / "*.json"))):
            rec = json.load(open(f))
            if "e_fci" in rec:
                recs.append((r, rec))
    print(f"{len(recs)} molecules")
    per_mol, diag = {}, {}
    for r, rec in recs:
        curves, d = molecule_curves(rec, a.kmax, a.draws, rng)
        cc = rec["e_ccsd"] - rec["e_fci"]
        per_mol[rec["name"]] = {"set": r, "ccsd_err": cc, "curves": curves, "e_fci": rec["e_fci"],
                                "fidelity": {t: s["fidelity"] for t, s in rec["starts"].items()},
                                "power_krylov": {t: s["krylov_e"] for t, s in rec["starts"].items()}}
        diag[rec["name"]] = d
        print(f"  {rec['name']:20s} dt {d['dt']:.4f}  spectral width {d['e_max'] - d['e_min']:.1f} Ha  "
              f"quadrature check {d['quad_err']:.1e}", flush=True)
    starts = sorted({t for m in per_mol.values() for t in m["curves"]})
    # one threshold factor per eps, shared by all starts: the one with the lowest pooled median ratio
    best_c = {}
    for eps in EPS[1:]:
        score = {}
        for cthr in C_THR:
            v = [np.nanmin(abs_ratio(m, t, eps, cthr)) for m in per_mol.values() for t in m["curves"]]
            score[cthr] = float(np.nanmedian(v))
        best_c[eps] = min(score, key=score.get)
    summary = {"eps": EPS, "c_thr": {str(k): v for k, v in best_c.items()}, "diagnostics": diag, "starts": {}}
    print("\nmedian over molecules of |error| / CCSD error; 'to CCSD' = first K with ratio <= 1")
    for eps in EPS:
        cthr = best_c.get(eps, 0.0)
        print(f"\neps = {eps:g}" + (f"  (threshold {cthr:g} eps)" if eps else "  (noiseless)"))
        print(f"{'start':12s} {'F':>6s}  " + " ".join(f"K={k:<4d}" for k in range(1, a.kmax + 1)) + "  to CCSD  best")
        for t in starts:
            mols = [m for m in per_mol.values() if t in m["curves"]]
            if not mols:
                continue
            rat = np.array([abs_ratio(m, t, eps, cthr) for m in mols])
            med = np.nanmedian(rat, 0)
            hit = np.nonzero(med <= 1.0)[0]
            kc = int(hit[0]) + 1 if len(hit) else None
            fid = float(np.median([m["fidelity"][t] for m in mols]))
            print(f"{t:12s} {fid:6.3f}  " + " ".join(f"{v:6.2f}" for v in med) + f"  {kc!s:>7s}  {np.nanmin(med):5.2f}")
            summary["starts"].setdefault(t, {})[str(eps)] = {"median_ratio": med.tolist(), "k_to_ccsd": kc,
                                                             "n": len(mols), "median_fidelity": fid}
    out = RESULTS / a.out
    out.mkdir(parents=True, exist_ok=True)
    json.dump(summary, open(out / "summary.json", "w"), indent=1)
    per = {n: {t: {str(e): abs_ratio(m, t, e, best_c.get(e, 0.0)).tolist() for e in EPS} for t in m["curves"]}
           for n, m in per_mol.items()}
    json.dump(per, open(out / "per_molecule_ratios.json", "w"))
    print(f"\n-> {out / 'summary.json'}")


if __name__ == "__main__":
    main()
