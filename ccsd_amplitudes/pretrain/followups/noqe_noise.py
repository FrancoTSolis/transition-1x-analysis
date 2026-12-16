#!/usr/bin/env python3
"""Sampling noise on NOQE matrices, with the noise model of the time-evolution Krylov study (qsd_realtime.py).

Every measured overlap S_ij (i < j; S_ii = 1 is known) gets complex Gaussian noise of size eps, every Hamiltonian
element (H - c S)_ij (i <= j, real on the diagonal) gets eps R, with c and R the centre and half-width of the
spectrum; the generalized eigenproblem keeps the eigenvectors of S above c_thr eps, with one c_thr per eps (the best
pooled median over all NOQE models, as for Krylov).  Error metric: median over draws of |E - E_FCI| / CCSD error.

Inputs: the NOQE matrices from noqe_v2.py --stage mats and the Krylov per-molecule ratios of qsd_realtime.py.

    python -m pretrain.followups.noqe_noise
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from pretrain.followups.fci_gpu import thresholded_ground  # noqa: E402
from pretrain.followups.noqe_v2 import RES, WORK  # noqa: E402
from pretrain.followups.qsd_realtime import C_THR, EPS, spectrum_bounds  # noqa: E402

FOL = ROOT / "pretrain" / "opt_true" / "results" / "followups"
TS = ["C2H3N_rxn2858_TS", "C2H4O_rxn0724_TS", "C2H4O_rxn2507_TS", "C3H4_rxn2391_TS"]
KRYLOV_STARTS = ("hf", "rl4n29f", "opt_rl4n29f")


def noisy_energies(S, H, c, R, eps, cthr, n_draw, rng):
    n = len(S)
    H0 = H - c * S
    if eps == 0:
        return np.array([thresholded_ground(S, H0, 1e-12) + c])
    iu = np.triu_indices(n, 1)
    out = np.empty(n_draw)
    for t in range(n_draw):
        nS = np.zeros((n, n), dtype=complex)
        nS[iu] = eps * (rng.normal(size=len(iu[0])) + 1j * rng.normal(size=len(iu[0]))) / np.sqrt(2)
        nS = nS + nS.conj().T
        nH = np.zeros((n, n), dtype=complex)
        nH[iu] = eps * R * (rng.normal(size=len(iu[0])) + 1j * rng.normal(size=len(iu[0]))) / np.sqrt(2)
        nH = nH + nH.conj().T + np.diag(eps * R * rng.normal(size=n) / np.sqrt(2))
        out[t] = thresholded_ground(S + nS, H0 + nH, cthr * eps) + c
    return out


def main(n_draw=200, seed=0):
    rng = np.random.default_rng(seed)
    models = {}
    for name in TS:
        rec = json.load(open(FOL / "qsd_gpu" / f"{name}.json"))
        lo, hi = spectrum_bounds(rec)
        c, R = 0.5 * (lo + hi), 0.5 * (hi - lo)
        e_fci, cc = rec["e_fci"], rec["e_ccsd"] - rec["e_fci"]
        for f in sorted(WORK.glob(f"{name}__mats__*.npz")):
            d = np.load(f)
            cfg = f.stem.split("__mats__")[1].replace("greedy_dnoci_", "")
            for tag in ("start", "opt"):
                models[(name, f"{cfg}_{tag}")] = dict(S=d[f"S_{tag}"], H=d[f"H_{tag}"], c=c, R=R, e_fci=e_fci, cc=cc)
    ratios = {}
    for key, m in models.items():
        ratios[key] = {}
        for eps in EPS:
            for cthr in (C_THR if eps > 0 else [0.0]):
                E = noisy_energies(m["S"], m["H"], m["c"], m["R"], eps, cthr, n_draw, rng)
                ratios[key][(eps, cthr)] = float(np.nanmedian(np.abs(E - m["e_fci"])) / m["cc"])
    # a threshold that discards every eigenvector of some model counts as a failure there, not as a missing value
    best_c = {eps: min(C_THR, key=lambda ct: np.median([r[(eps, ct)] if np.isfinite(r[(eps, ct)]) else np.inf
                                                         for r in ratios.values()])) for eps in EPS[1:]}
    best_c[0.0] = 0.0
    kry = json.load(open(FOL / "qsd_realtime" / "per_molecule_ratios.json"))
    cfgs = sorted({k[1] for k in models})
    table = {}
    print("median over the 4 TSs of |error| / CCSD error under sampling noise")
    print(f"{'model':22s} " + " ".join(f"{('eps=' + format(e, 'g')):>10s}" for e in EPS))
    for cfg in cfgs:
        row = [float(np.median([ratios[(n, cfg)][(e, best_c[e])] for n in TS if (n, cfg) in ratios])) for e in EPS]
        nmol = sum((n, cfg) in ratios for n in TS)
        table[f"noqe_{cfg}"] = dict(ratio=row, n=nmol)
        print(f"NOQE {cfg:17s} " + " ".join(f"{v:10.2f}" for v in row) + f"   (n={nmol})")
    for t in KRYLOV_STARTS:
        row = [float(np.median([min(kry[n][t][str(e)]) for n in TS])) for e in EPS]
        table[f"krylov_best_K10_{t}"] = dict(ratio=row, n=len(TS))
        print(f"Krylov best K<=10 {t:11s}" + " ".join(f"{v:10.2f}" for v in row))
    print("threshold factors (x eps): " + "  ".join(f"{e:g}: {best_c[e]:g}" for e in EPS[1:]))
    RES.mkdir(parents=True, exist_ok=True)
    json.dump(dict(eps=EPS, c_thr={str(k): v for k, v in best_c.items()}, table=table, n_draw=n_draw,
                   per_model={f"{n}|{cfg}": {str(e): ratios[(n, cfg)][(e, best_c[e])] for e in EPS}
                              for (n, cfg) in ratios}),
              open(RES / "noise_summary.json", "w"), indent=1)


if __name__ == "__main__":
    main()
