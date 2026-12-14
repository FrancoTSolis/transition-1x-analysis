"""Inputs for the December briefing figures; no training or simulation."""

import json
from collections import defaultdict
from pathlib import Path

import numpy as np


SLIDES = Path(__file__).resolve().parent
CCSD = SLIDES.parent
ROOT = CCSD.parent
RES = CCSD / "pretrain" / "opt_true" / "results"
ORDERING = ROOT / "orbital_ordering"
QSCI = RES / "followups" / "task1_sqd_vs_lin"
SNAPSHOT = SLIDES / "brief_measurements.json"
STARTS = ("rl4n29f", "label", "truncated", "cdf_lin", "hf")


def selection_times():
    """Median seconds per geometry to choose a heavy-hex layout (orbital_ordering/time_selection.py)."""
    t = load(ORDERING / "time_selection.json")
    scorer = t["scorer_cuda"]["median_s"]
    return {"top1": scorer, "top5": scorer + t["lucj_total_top5"]["median_s"],
            "heuristic": t["lucj_total_heuristic"]["median_s"],
            "library": t["lucj_total_library"]["median_s"]}


def load(path):
    return json.loads(path.read_text())


def names(path):
    return (CCSD / path).read_text().split()


def small_qsci():
    rows = load(QSCI / "summary_smallval.json")["rows"].values()
    return {(r["name"], r["cand"]): r for r in rows}


def parameters():
    """Matched means (percent) at each size: baseline, pretrained, energy-tuned."""
    tags = ("label", "pre4", "rl4n29f")
    val = small_qsci()
    small = names("pretrain/rl/small_val.txt")
    sets = [np.array([[val[(n, tag)]["corr_lucj"] for tag in tags] for n in small])]
    groups = [
        ("pretrain/rl/large_val.txt", "largeval_base", "largeval_pre4_rl4L", "largeval_rl4n29", "largeval_rl4n29_C2H6O"),
        ("gauge_study/names_norb19.txt", "n19_all", "n19_rl4n29"),
        ("pretrain/rl/n29_test24.txt", "n29test_base_chi256", "n29test_rl4n29_chi256"),
    ]
    for path, *files in groups:
        rows = {n: {} for n in names(path)}
        for fname in files:
            for n, data in load(RES / f"energy_{fname}.json")["per_molecule"].items():
                if n in rows:
                    rows[n].update({k: v["corr_frac"] for k, v in data.items() if not v.get("error")})
        sets.append(100 * np.array([[r[tag] for tag in tags] for r in rows.values()]))
    return sets


def warm_start():
    root = CCSD / "rl_runs" / "ucj_init" / "exact_opt"
    out = {}
    for tag in STARTS[:-1]:
        path = root / f"C2H4O_rxn0724_TS__{tag}__lbfgs.jsonl"
        records = [json.loads(line) for line in path.read_text().splitlines() if line.strip()]
        out[tag] = ([r["i"] - 1 for r in records], np.maximum.accumulate([r["pct"] for r in records]))
    return out


def qsci_points(snapshot):
    """Start error and mean QSCI error (mHa), in small_val.txt order."""
    val = small_qsci()
    out = defaultdict(list)
    for n in names("pretrain/rl/small_val.txt"):
        for tag in STARTS[:-1]:
            r = val[(n, tag)]
            err = r["refs"]["fci"]
            out[tag].append([1000 * (r["e_lucj"] - err),
                             1000 * (np.mean([s["lin"]["mean"] for s in r["seeds"].values()]) - err)])
        out["fci"].append([0, np.mean(snapshot["qsci_exact_start_mha"][n])])
    return {tag: np.array(values) for tag, values in out.items()}


def snapshot_krylov():
    data = {}
    for n in names("pretrain/rl/small_val.txt"):
        ref = load(RES / "followups" / "qsd_fidelity" / f"{n}.json")
        if not ref["fci_converged"] or ref["e_ccsd"] <= ref["e_fci"]:
            raise ValueError(f"{n}: invalid FCI or CCSD reference.")
        values = {}
        for tag in STARTS:
            rec = ref["starts"][tag]
            e = np.array(rec.get("krylov_e", []))
            if len(e) < 12 or min(e) <= ref["e_fci"] or max(np.diff(e)) > 1e-8:
                raise ValueError(f"{n}/{tag}: incomplete or invalid power-Krylov trajectory.")
            values[tag] = {"fidelity": round(rec["fidelity"], 8),
                           "err_mha": np.round(1000 * (e[:12] - ref["e_fci"]), 9).tolist()}
        data[n] = {"ccsd_err_mha": round(1000 * (ref["e_ccsd"] - ref["e_fci"]), 9), "starts": values}
    return data


def snapshot_qsci_exact():
    refs = load(QSCI / "fci_refs.json")
    diag = CCSD / "runs_ot" / "energy_tasks" / "task1_sqd_vs_lin" / "diag"
    out = {}
    for n in names("pretrain/rl/small_val.txt"):
        values = []
        for seed in range(5):
            batches = load(diag / f"{n}__fci__s{seed}__lin.json")["batches"]
            if len(batches) != 10:
                raise ValueError(f"{n}, seed {seed}: incomplete FCI-start QSCI run.")
            values.append(round(1000 * (np.mean([b["energy"] for b in batches]) - refs[n]["e_fci"]), 9))
        out[n] = values
    return out


def snapshot_layout():
    import h5py

    with h5py.File(ORDERING / "consolidated.h5") as h:
        rxn_of = {n.decode(): r.decode() for n, r in zip(h["name"][:], h["reaction"][:])}
        mode_mean = h["w"][:].mean(0).round(8).tolist()
    top = [f"heavy-hex_full_s0:top{k}" for k in range(1, 6)]
    methods = ["best_heuristic", "library_best", *top]
    val = {m: defaultdict(dict) for m in methods}
    for (n, topology, m, _, seed), v in load(ORDERING / "rescore_test_full.json")["raw"]:
        if topology == "heavy-hex" and m in val:
            val[m][n][int(seed)] = v
    shared = sorted(set.intersection(*(set(val[m]) for m in methods)))
    rows = defaultdict(list)
    for n in shared:
        if any(len(val[m][n]) != 4 for m in methods):
            raise ValueError(f"{n}: expected four rescored bases per layout.")
        avg = {m: np.mean(list(val[m][n].values())) for m in methods}
        chosen = max(top, key=lambda m: val[m][n][-1])
        rows[rxn_of[n]].append([avg[top[0]] - avg["best_heuristic"], avg[chosen] - avg["library_best"]])
    if len(shared) != 2500 or len(rows) != 9:
        raise ValueError("The per-reaction layout rows don't cover the held-out comparison.")
    return mode_mean, {r: {"n": len(v), "gain_points": np.round(np.mean(v, axis=0), 8).tolist()}
                       for r, v in sorted(rows.items())}


def refresh_snapshot():
    mode_mean, reactions = snapshot_layout()
    data = {
        "notes": {
            "mode_eigenvalue_mean": "Mean w from orbital_ordering/consolidated.h5 (157,968 geometries).",
            "layout_reactions": "rescore_test_full.json: robust gains [scorer only minus best heuristic, "
                                "top-five verified minus library best]; selection in original basis, "
                                "quality averaged over four equivalent bases.",
            "krylov": "qsd_fidelity per-geometry JSON: five shared complete starts, dimensions 1–12; "
                      "errors above FCI in mHa and squared ground-state overlaps.",
            "qsci_exact_start_mha": "task1 diag/*__fci__s*__lin.json, means of ten batch energies at each "
                                    "of five seeds, minus FCI; 100,000 samples in the Lin protocol.",
        },
        "mode_eigenvalue_mean": mode_mean,
        "layout_reactions": reactions,
        "krylov": snapshot_krylov(),
        "qsci_exact_start_mha": snapshot_qsci_exact(),
    }
    SNAPSHOT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
