#!/usr/bin/env python3
"""Wall time to choose a heavy-hex layout: one scorer pass vs LUCJ evaluations.

Both parts use the same held-out test geometries.
  scorer  one forward pass of the full mode transformer over all 8! layouts
          (the 0-evaluation pick; the top five come from the same pass)
  lucj    LUCJ evaluations (constrained t2 fit plus the 16-qubit energy) with
          fast_lucj (fit compiled once per topology): the scorer's top five, every
          distinct heuristic ordering, and every distinct library ordering, summed
          per geometry; plus a few stock ffsim calls (recompiles for every new mask)

Run the parts separately so each gets its own thread settings, e.g.
  CUDA_VISIBLE_DEVICES=3 python time_selection.py scorer --device cuda
  python time_selection.py scorer --device cpu --threads 1
  OMP_NUM_THREADS=1 XLA_FLAGS="--xla_cpu_multi_thread_eigen=false intra_op_parallelism_threads=1" \
      python time_selection.py lucj
Results are merged into time_selection.json.
"""
import argparse
import itertools
import json
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RUN = HERE / "runs" / "heavy-hex_full_s0"
OUT = HERE / "time_selection.json"


def test_geometries(n):
    d = np.load(RUN / "exhaustive_test.npz", allow_pickle=True)
    pick = np.linspace(0, len(d["idx"]) - 1, n).astype(int)
    names = [x.decode() if isinstance(x, bytes) else str(x) for x in d["names"][pick]]
    return d["idx"][pick], names, d["topk_order"][pick].astype(int), d["lib_order"][pick].astype(int)


def distinct(orders):
    return list(dict.fromkeys(tuple(int(v) for v in o) for o in orders))


def summary(seconds):
    s = np.asarray(seconds)
    return dict(median_s=float(np.median(s)), min_s=float(s.min()), max_s=float(s.max()), n=len(s))


def time_scorer(args, idx):
    import h5py
    import torch

    from scorer import AB_SITES, Scorer, build_features, standardize

    if args.device == "cpu":
        torch.set_num_threads(args.threads)
    dev = torch.device(args.device)
    ck = torch.load(RUN / "best.pt", map_location="cpu", weights_only=False)
    with h5py.File(args.data, "r") as h:
        split = h["split"][:]
        node, pair, glob = build_features(h)
    node, pair, glob = (torch.from_numpy(a[idx]).to(dev)
                        for a in standardize(split == 0, node, pair, glob))
    a = ck["args"]
    model = Scorer(*ck["dims"], a["model"], d=a["d"], layers=a["layers"]).to(dev).eval()
    model.load_state_dict(ck["model"])
    perms = torch.tensor(list(itertools.permutations(range(8))), device=dev)

    def sync():
        if dev.type == "cuda":
            torch.cuda.synchronize()

    def one(g):
        x = model.encode(node[g:g + 1], pair[g:g + 1], glob[g:g + 1])
        sc = model.score_full(x, pair[g:g + 1], perms[None], AB_SITES["heavy-hex"], chunk=4096)
        return sc.topk(5, dim=1).indices

    times = []
    with torch.no_grad():
        for g in [0, 0] + list(range(len(idx))):          # two warm-up passes
            sync()
            t0 = time.perf_counter()
            one(g)
            sync()
            times.append(time.perf_counter() - t0)
    label = f"scorer_{args.device}" + (f"_{args.threads}thread" if args.device == "cpu" else "")
    info = summary(times[2:])
    if dev.type == "cuda":
        info["gpu"] = torch.cuda.get_device_name(dev)
    return {label: info}


def time_lucj(args, names, orders, lib_orders):
    import ffsim  # noqa: F401
    import h5py

    import lucj_eval as L
    from fast_lucj import Geometry

    with h5py.File(args.data, "r") as h:
        heur_slots = np.where(h["family"][0] == 0)[0]
    index = L.name_index()
    chems = [L.load_chemistry(index[n], n) for n in names]
    Geometry(chems[0]).pct(orders[0][0], "heavy-hex")     # compile the fit once
    single, setup, stock = [], [], []
    totals = {"top5": [], "heuristic": [], "library": []}
    calls = {"heuristic": [], "library": []}

    def run(geo, todo):
        total = 0.0
        for order in todo:
            t0 = time.perf_counter()
            geo.pct(order, "heavy-hex")
            single.append(time.perf_counter() - t0)
            total += single[-1]
        return total

    for g, chem in enumerate(chems):
        t0 = time.perf_counter()
        geo = Geometry(chem)
        setup.append(time.perf_counter() - t0)
        totals["top5"].append(run(geo, orders[g][:5]))
        heur = distinct(lib_orders[g][heur_slots])
        calls["heuristic"].append(len(heur))
        totals["heuristic"].append(run(geo, heur))
        if g < args.library_geoms:
            lib = distinct(lib_orders[g])
            calls["library"].append(len(lib))
            totals["library"].append(run(geo, lib))
        if g < args.stock_geoms:
            for order in orders[g][:2]:
                t0 = time.perf_counter()
                L.lucj_pct(chem, order, "heavy-hex")
                stock.append(time.perf_counter() - t0)
    out = {"lucj_fast_single": summary(single), "lucj_fast_setup_per_geometry": summary(setup),
           "lucj_stock_ffsim_single": summary(stock)}
    for k, v in totals.items():
        out[f"lucj_total_{k}"] = summary(v)
    for k, v in calls.items():
        out[f"lucj_calls_{k}"] = dict(median=float(np.median(v)), min=int(min(v)), max=int(max(v)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("part", choices=["scorer", "lucj"])
    ap.add_argument("--data", default=str(HERE / "consolidated.h5"))
    ap.add_argument("--geoms", type=int, default=10)
    ap.add_argument("--device", default="cuda")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--library-geoms", type=int, default=3)
    ap.add_argument("--stock-geoms", type=int, default=3)
    args = ap.parse_args()

    idx, names, orders, lib_orders = test_geometries(args.geoms)
    res = (time_scorer(args, idx) if args.part == "scorer"
           else time_lucj(args, names, orders, lib_orders))
    merged = json.load(open(OUT)) if OUT.exists() else {}
    merged.update(res)
    merged["geometries"] = names
    json.dump(merged, open(OUT, "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
