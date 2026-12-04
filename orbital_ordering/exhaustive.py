#!/usr/bin/env python3
"""Score all 8! orderings with a trained scorer; keep each geometry's top k.

The argmax over all 40,320 orderings usually falls outside Brandon's
400-ordering library, so its true quality must be recomputed with LUCJ
(rescore.py). Also records the scorer's rank of the library-best ordering.

Run:  python exhaustive.py runs/heavy-hex_factorized_s0/best.pt --split test --gpu 0
"""
import argparse
import itertools
import time
from pathlib import Path

import h5py
import numpy as np
import torch

from scorer import AB_SITES, TOPOS, Scorer, build_features, score_factorized, standardize


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ckpt")
    ap.add_argument("--data", default="/tmp/oo/consolidated.h5")
    ap.add_argument("--split", default="test", choices=["train", "val", "test"])
    ap.add_argument("--topk", type=int, default=10)
    ap.add_argument("--gpu", type=int, default=0)
    ap.add_argument("--max-geoms", type=int, default=0)
    args = ap.parse_args()
    dev = torch.device(f"cuda:{args.gpu}")

    ck = torch.load(args.ckpt, map_location=dev)
    a = ck["args"]
    topo = a["topo"]
    t = TOPOS.index(topo)
    with h5py.File(args.data, "r") as h:
        split = h["split"][:]
        names = h["name"][:]
        node, pair, glob = build_features(h)
        node, pair, glob = standardize(split == 0, node, pair, glob)
        sel = np.where(split == {"train": 0, "val": 1, "test": 2}[args.split])[0]
        if args.max_geoms:
            sel = sel[:: max(1, len(sel) // args.max_geoms)][: args.max_geoms]
        lib_order = h["order"][:][sel].astype(np.int64)
        y = h["pct"][:, :, t][sel]

    model = Scorer(*ck["dims"], a["model"], d=a["d"], layers=a["layers"]).to(dev)
    model.load_state_dict(ck["model"])
    model.eval()

    perms = torch.tensor(list(itertools.permutations(range(8))), device=dev)   # (40320, 8)
    if topo == "square":
        # an ordering and its reverse induce the same mask; keep one representative
        # per pair so the top-k list holds k distinct masks (identity stays first)
        perms = perms[perms[:, 0] < perms[:, -1]]
    G = lambda x: torch.from_numpy(np.ascontiguousarray(x)).to(dev)
    node, pair, glob = G(node[sel]), G(pair[sel]), G(glob[sel])
    lib = G(lib_order)

    topk_order = np.zeros((len(sel), args.topk, 8), np.int8)
    topk_score = np.zeros((len(sel), args.topk), np.float32)
    lib_score = np.zeros((len(sel), 400), np.float32)
    ident_rank = np.zeros(len(sel), np.int64)
    t0 = time.time()
    bs = 32 if a["model"] == "factorized" else 4
    with torch.no_grad():
        for s in range(0, len(sel), bs):
            j = slice(s, s + bs)
            x = model.encode(node[j], pair[j], glob[j])
            b = x.shape[0]
            if a["model"] == "factorized":
                E, N = model.edge_site_values(x, pair[j])
                sc = score_factorized(E, N, perms[None].expand(b, -1, -1), AB_SITES[topo])
                ls = score_factorized(E, N, lib[j], AB_SITES[topo])
            else:
                sc = model.score_full(x, pair[j], perms[None].expand(b, -1, -1),
                                      AB_SITES[topo], chunk=4096)
                ls = model.score_full(x, pair[j], lib[j], AB_SITES[topo], chunk=400)
            v, i = sc.topk(args.topk, dim=1)
            topk_order[j] = perms[i].cpu().numpy()
            topk_score[j] = v.cpu().numpy()
            lib_score[j] = ls.cpu().numpy()
            ident_rank[j] = (sc > sc[:, :1]).sum(1).cpu().numpy()   # perms[0] = identity
            if (s // bs) % 100 == 0:
                print(f"  {s + b}/{len(sel)} ({time.time() - t0:.0f}s)", flush=True)

    out = Path(args.ckpt).parent / f"exhaustive_{args.split}.npz"
    np.savez(out, idx=sel, names=names[sel], topk_order=topk_order, topk_score=topk_score,
             lib_score=lib_score, lib_pct=y, lib_order=lib_order.astype(np.int8),
             ident_rank=ident_rank)
    in_lib = [(topk_order[g, 0][None] == lib_order[g]).all(1).any() for g in range(len(sel))]
    print(f"saved {out}; {len(sel)} geometries in {time.time() - t0:.0f}s; "
          f"argmax inside the library for {100 * np.mean(in_lib):.1f}%")


if __name__ == "__main__":
    main()
