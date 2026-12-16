#!/usr/bin/env python3
"""Amortized NOQE correlators on the 12-orbital molecules (noqe_small.py), trained on the exact NOQE energy.

Each molecule has a model space of N = 4 closed-shell references (HF + 3 paired doubles, noqe_v2 --stage select) and,
per reference, a fitted 1-layer LUCJ correlator x0 and final orbital rotation F0 (noqe_v2 --stage fit).  A
transformer reads one token per (reference, orbital pair p <= q in that reference's orbital order) -- Fock and
Coulomb/exchange elements, the reference's (projected) amplitudes, the fitted parameters, orbital and reference
embeddings -- and outputs corrections to the LUCJ parameters and to log F of every reference, zero at
initialization, so training starts from the fitted correlators.  Loss: NOQE energy in units of the CCSD error, with
exact adjoint gradients from noqe_v2.NOQEModel (opt_f=True) backpropagated through the network.  Baselines: the
fitted correlators (start) and the per-molecule optima (noqe_v2 --stage opt, the ceilings).

Split by reaction: test = the reactions of the 9 FCI molecules (rxn2858, rxn0724, rxn2507, rxn2391), validation =
--n-val other reactions, train = the rest.

    CUDA_VISIBLE_DEVICES=2 python -m pretrain.rl.noqe_amortize --out rl_runs/noqe_amortize_v1
"""
from __future__ import annotations

import os

os.environ.setdefault("NOQE_V2_SPACE", "_a12")

import argparse  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from collections import OrderedDict  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import scipy.linalg  # noqa: E402
import torch  # noqa: E402
import torch.nn as nn  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from ffsim.variational.util import orbital_rotation_from_t1_amplitudes  # noqa: E402
from pretrain.followups import noqe_v2 as NV  # noqa: E402
from ucj_init.lucj_grad_gpu import unpack_x  # noqa: E402

KEY, NREF, SIGMA = "greedy_dnoci", 4, 1.0
TEST_RXN = ("rxn2858", "rxn0724", "rxn2507", "rxn2391")
CH = ("k_re", "k_im", "jaa", "jab", "f_re", "f_im")


def rxn(name):
    f, r, _ = name.split("_")
    return f"{f}_{r}"


# ====================================================================== per-molecule data

class Molecule:
    """Tokens, fitted parameters and references of one molecule."""

    def __init__(self, name):
        self.name = name
        d = np.load(NV.HAM / f"{name}.npz")
        h1, h2, const = d["one_body"], d["two_body"], float(d["constant"])
        n, k = int(d["norb"]), int(d["nelec_a"])
        self.n, self.k = n, k
        self.e_fci, self.e_cc = NV.fci_energy(name), float(d["e_ccsd"])
        M = NV.model_space(name, KEY, NREF)
        self.refs = NV.load_refs(name, KEY, NREF, 1)
        perms = [r["perm"] for r in self.refs]
        ds = np.load(NV.DATASET / f"{name}.npz")
        ceil = NV.RES / f"{name}__opt__{KEY}_N{NREF}_L1_F.json"
        self.ratio_ceiling = json.load(open(ceil))["ratio_opt"] if ceil.exists() else None
        p_idx, q_idx = np.triu_indices(n)
        ru, cu = np.triu_indices(n, k=1)
        T = len(p_idx)
        feats, orb_p, orb_q, refi = [], [], [], []
        e_det, x0_parts = [], []
        for a, (pair, perm) in enumerate(zip(M, perms)):
            occA, virA = perm[:k].tolist(), perm[k:].tolist()
            if pair is None:
                t2, t1 = ds["t2"].astype(np.float64), ds["t1"].astype(np.float64)
            else:
                r = NV.dressing(h1, h2, const, k, perm, SIGMA)
                t2, t1 = r["t2"], r["t1"]
            t2 = NV.project_internal_pairs(t2, occA, virA, [perms[b][:k].tolist() for b in range(len(M)) if b != a])
            h1p = h1[np.ix_(perm, perm)]
            h2p = h2[np.ix_(perm, perm, perm, perm)]
            o = np.arange(k)
            F = h1p + 2 * np.einsum("pqcc->pq", h2p[:, :, o][:, :, :, o]) - np.einsum("pccq->pq", h2p[:, o][:, :, o])
            e_det.append(float(const + np.einsum("ii->", h1p[:k, :k] + F[:k, :k])))
            J = np.einsum("ppqq->pq", h2p)
            Kx = np.einsum("pqqp->pq", h2p)
            tp = np.zeros((n, n))
            tn = np.zeros((n, n))
            t1m = np.zeros((n, n))
            tp[:k, k:] = np.einsum("iiaa->ia", t2)
            tn[:k, k:] = np.sqrt((t2 ** 2).sum(axis=(1, 3)))
            t1m[:k, k:] = t1
            Ks, Jaa, Jab = unpack_x(self.refs[a]["x0"], n, 1)
            K0 = Ks[0]
            LF = scipy.linalg.logm(orbital_rotation_from_t1_amplitudes(np.asarray(self.refs[a]["t1"], dtype=np.float64)))
            KF0 = 0.5 * (LF - LF.conj().T)
            x0_parts += [self.refs[a]["x0"], np.concatenate([KF0[ru, cu].real, KF0[p_idx, q_idx].imag])]
            jaa = np.zeros((n, n))
            jaa[np.arange(n - 1), np.arange(1, n)] = Jaa[0]
            jab = np.diag(Jab[0])
            occ = (np.arange(n) < k).astype(float)
            f = np.stack([occ[p_idx], occ[q_idx], F[p_idx, q_idx], F[p_idx, p_idx], F[q_idx, q_idx],
                          J[p_idx, q_idx], Kx[p_idx, q_idx], tp[p_idx, q_idx], tn[p_idx, q_idx], t1m[p_idx, q_idx],
                          K0[p_idx, q_idx].real, K0[p_idx, q_idx].imag, jaa[p_idx, q_idx], jab[p_idx, q_idx],
                          KF0[p_idx, q_idx].real, KF0[p_idx, q_idx].imag,
                          (p_idx == q_idx).astype(float), (q_idx == p_idx + 1).astype(float)], 1)
            feats.append(f)
            orb_p.append(perm[p_idx])
            orb_q.append(perm[q_idx])
            refi.append(np.full(T, a))
        ehf = e_det[0]
        gfeat = np.array([e - ehf for e in e_det])                 # reference determinant energies relative to HF
        for a in range(len(M)):
            feats[a] = np.concatenate([feats[a], np.full((T, 1), gfeat[a])], 1)
        self.feats = np.concatenate(feats).astype(np.float32)
        self.orb_p = np.concatenate(orb_p)
        self.orb_q = np.concatenate(orb_q)
        self.refi = np.concatenate(refi)
        self.T = T
        self.p_idx, self.q_idx = p_idx, q_idx
        self.x0 = np.concatenate(x0_parts)                         # the fitted start, NOQEModel(opt_f=True) layout
        opt = NV.WORK / f"{name}__opt__{KEY}_N{NREF}_L1_F.npy"
        self.dx_target = np.load(opt) - self.x0 if opt.exists() else None   # the ceiling's correction


XCOLS = [10, 11, 12, 13, 14, 15]   # token feature columns that hold the current parameters, in CH order


def load_molecules(names):
    """Molecules from the pickle cache in WORK (built once; feature construction runs CCSD/MP2 per reference)."""
    import pickle
    path = NV.WORK / "amortize_molecules_v2.pkl"
    cache = pickle.load(open(path, "rb")) if path.exists() else {}
    new = [n for n in names if n not in cache]
    for n in new:
        cache[n] = Molecule(n)
    if new:
        pickle.dump(cache, open(path, "wb"))
    return cache


def param_layout(n):
    """Index arrays that scatter the six token channels into one reference's parameter vector
    [K (n^2: real strict upper, then imaginary upper), Jaa (n-1), Jab (n), K_F (n^2)]."""
    p_idx, q_idx = np.triu_indices(n)
    nt = n * (n - 1) // 2
    ru, cu = np.triu_indices(n, k=1)
    pos_ku = {(int(r), int(c)): i for i, (r, c) in enumerate(zip(ru, cu))}
    pos_u = {(int(r), int(c)): i for i, (r, c) in enumerate(zip(p_idx, q_idx))}
    nK = n * n
    lay = []                                    # (channel, token, parameter index)
    for t, (p, q) in enumerate(zip(p_idx, q_idx)):
        p, q = int(p), int(q)
        if p < q:
            lay.append((0, t, pos_ku[(p, q)]))
            lay.append((4, t, nK + (n - 1) + n + pos_ku[(p, q)]))
        lay.append((1, t, nt + pos_u[(p, q)]))
        lay.append((5, t, nK + (n - 1) + n + nt + pos_u[(p, q)]))
        if q == p + 1:
            lay.append((2, t, nK + p))
        if p == q:
            lay.append((3, t, nK + (n - 1) + p))
    lay = np.array(lay)
    return lay, 2 * nK + (n - 1) + n


# ====================================================================== network

class Net(nn.Module):
    def __init__(self, n_feat, n_orb=12, n_ref=NREF, d=96, layers=4, heads=4, scale=0.1, max_steps=8):
        super().__init__()
        self.inp = nn.Linear(n_feat, d)
        self.orb = nn.Embedding(n_orb, d)
        self.ref = nn.Embedding(n_ref, d)
        self.step = nn.Embedding(max_steps, d)
        layer = nn.TransformerEncoderLayer(d, heads, 4 * d, dropout=0.0, batch_first=True, norm_first=True)
        self.enc = nn.TransformerEncoder(layer, layers)
        self.out = nn.Linear(d, len(CH))
        nn.init.zeros_(self.out.weight)
        nn.init.zeros_(self.out.bias)
        self.scale = scale

    def forward(self, feats, orb_p, orb_q, refi, step=0):
        h = self.inp(feats) + self.orb(orb_p) + self.orb(orb_q) + self.ref(refi) + self.step(torch.full_like(refi, step))
        return self.scale * self.out(self.enc(h))


# ====================================================================== training

class Evaluator:
    """LRU cache of NOQE models (one engine each; states in host memory)."""

    def __init__(self, size):
        self.size, self.cache = size, OrderedDict()

    def get(self, mol):
        if mol.name in self.cache:
            self.cache.move_to_end(mol.name)
            return self.cache[mol.name]
        while len(self.cache) >= self.size:
            _, old = self.cache.popitem(last=False)
            old.release()
        m = NV.NOQEModel(mol.name, mol.refs, 1, dtype="complex64", host=True, opt_f=True)
        self.cache[mol.name] = m
        return m


def deltas(net, batch, stats, lay, n_par, dev, recycle=1):
    """Total parameter correction per molecule after `recycle` passes; each pass reads the current parameters into the
    token features (columns XCOLS) and adds the network's output."""
    ch, tok, par = (torch.as_tensor(lay[:, j], device=dev) for j in range(3))
    mean = torch.as_tensor(stats[0], device=dev)
    std = torch.as_tensor(stats[1], device=dev)
    out = []
    for mol in batch:
        f0 = torch.as_tensor(mol.feats, device=dev).view(NREF, mol.T, -1)
        op, oq, ri = (torch.as_tensor(v, device=dev)[None] for v in (mol.orb_p, mol.orb_q, mol.refi))
        x0 = torch.as_tensor(mol.x0, device=dev, dtype=torch.float32).view(NREF, n_par)
        x = x0
        for t in range(recycle):
            cur = torch.zeros(NREF, mol.T, len(CH), device=dev)
            cur[:, tok, ch] = x[:, par]
            f = torch.cat([f0[..., :XCOLS[0]], cur, f0[..., XCOLS[-1] + 1:]], -1).reshape(NREF * mol.T, -1)
            y = net(((f - mean) / std)[None], op, oq, ri, step=t)[0].view(NREF, mol.T, len(CH))
            dx = torch.zeros(NREF, n_par, device=dev)
            dx[:, par] = y[:, tok, ch]
            x = x + dx
        out.append((x - x0).reshape(-1).double())
    return out


def ratios(ev, mols, dxs=None):
    r = []
    for i, mol in enumerate(mols):
        m = ev.get(mol)
        x = m.x0() + (dxs[i].detach().cpu().numpy() if dxs is not None else 0.0)
        E = m(x, want_grad=False)
        r.append((E - mol.e_fci) / (mol.e_cc - mol.e_fci))
    return np.array(r)


def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--epochs", type=int, default=40)
    ap.add_argument("--batch", type=int, default=8)
    ap.add_argument("--lr", type=float, default=2e-4)
    ap.add_argument("--n-val", type=int, default=12, help="validation reactions")
    ap.add_argument("--cache", type=int, default=96)
    ap.add_argument("--scale", type=float, default=0.1, help="output scale of the parameter corrections")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--threads", type=int, default=8, help="CPU threads (torch); set OMP/MKL threads to match")
    ap.add_argument("--d", type=int, default=96)
    ap.add_argument("--layers", type=int, default=4)
    ap.add_argument("--heads", type=int, default=4)
    ap.add_argument("--recycle", type=int, default=1, help="refinement passes of the network")
    ap.add_argument("--sup-epochs", type=int, default=0, help="warm start: epochs of regression on the ceilings")
    ap.add_argument("--sup-lr", type=float, default=1e-3)
    ap.add_argument("--cosine", action="store_true", help="cosine learning-rate decay within each phase")
    a = ap.parse_args()
    torch.set_num_threads(a.threads)
    torch.manual_seed(a.seed)
    rng = np.random.default_rng(a.seed)
    dev = torch.device("cuda")
    out = ROOT / a.out
    out.mkdir(parents=True, exist_ok=True)
    if (out / "log.jsonl").exists():
        sys.exit(f"{out}/log.jsonl exists; refusing to overwrite a run")
    names = [ln.strip() for ln in open(ROOT / "rl_runs" / "noqe_v2_a12" / "all.txt") if ln.strip()]
    names = [n for n in names if (NV.RES / f"{n}__opt__{KEY}_N{NREF}_L1_F.json").exists()]
    rx = sorted({rxn(n) for n in names if not any(t in n for t in TEST_RXN)})
    rng.shuffle(rx)
    val_rx = set(rx[:a.n_val])
    split = {"test": [n for n in names if any(t in n for t in TEST_RXN)],
             "val": [n for n in names if rxn(n) in val_rx],
             "train": [n for n in names if not any(t in n for t in TEST_RXN) and rxn(n) not in val_rx]}
    print({k: len(v) for k, v in split.items()}, flush=True)
    t0 = time.time()
    cache = load_molecules(names)
    mols = {s: [cache[n] for n in v] for s, v in split.items()}
    print(f"features ready ({time.time() - t0:.0f}s)", flush=True)
    allf = np.concatenate([m.feats for m in mols["train"]])
    # floor on the scales: some columns (e.g. Im K_F of the real fitted rotations) are constant at the start, and
    # recycled passes would divide the network's own corrections by ~0
    stats = (allf.mean(0), np.maximum(allf.std(0), 0.05))
    lay, n_par = param_layout(mols["train"][0].n)
    net = Net(allf.shape[1], d=a.d, layers=a.layers, heads=a.heads, scale=a.scale).to(dev)
    ev = Evaluator(a.cache)
    R = a.recycle
    steps_per_epoch = -(-len(mols["train"]) // a.batch)

    def make_opt(lr, epochs):
        o = torch.optim.AdamW(net.parameters(), lr=lr, weight_decay=1e-4)
        s = torch.optim.lr_scheduler.CosineAnnealingLR(o, max(1, epochs * steps_per_epoch), eta_min=0.05 * lr) \
            if a.cosine else None
        return o, s
    json.dump(dict(vars(a), split=split), open(out / "args.json", "w"), indent=1)
    log = open(out / "log.jsonl", "a")

    def record(rec):
        log.write(json.dumps(rec) + "\n")
        log.flush()
        print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in rec.items()}), flush=True)

    base = {s: ratios(ev, mols[s]) for s in ("val", "test")}
    ceil = {s: np.array([m.ratio_ceiling for m in mols[s]]) for s in ("val", "test")}
    record(dict(type="baseline", val_start=float(np.median(base["val"])), val_ceiling=float(np.median(ceil["val"])),
                test_start=float(np.median(base["test"])), test_ceiling=float(np.median(ceil["test"]))))

    def evaluate():
        net.eval()
        with torch.no_grad():
            rv = ratios(ev, mols["val"], deltas(net, mols["val"], stats, lay, n_par, dev, R))
            rt = ratios(ev, mols["test"], deltas(net, mols["test"], stats, lay, n_par, dev, R))
        net.train()
        return rv, rt

    # warm start: regression of the total correction onto the ceiling's correction (same orbital basis as the start)
    if a.sup_epochs:
        opt, sched = make_opt(a.sup_lr, a.sup_epochs)
        for ep in range(1, a.sup_epochs + 1):
            net.train()
            order = rng.permutation(len(mols["train"]))
            mse = []
            for b0 in range(0, len(order), a.batch):
                batch = [mols["train"][i] for i in order[b0:b0 + a.batch]]
                dxs = deltas(net, batch, stats, lay, n_par, dev, R)
                loss = sum(((dx - torch.as_tensor(mol.dx_target, device=dev)) ** 2).mean()
                           for mol, dx in zip(batch, dxs)) / len(batch)
                opt.zero_grad(set_to_none=True)
                loss.backward()
                torch.nn.utils.clip_grad_norm_(net.parameters(), 1.0)
                opt.step()
                if sched:
                    sched.step()
                mse.append(float(loss))
            if ep % 25 == 0 or ep == a.sup_epochs:
                rv, rt = evaluate()
                record(dict(type="sup", epoch=ep, mse=float(np.mean(mse)), val=float(np.median(rv)),
                            test=float(np.median(rt)), val_below=int((rv < 1).sum()), test_below=int((rt < 1).sum())))
        torch.save({"net": net.state_dict(), "stats": stats, "epoch": 0}, out / "warm.pt")
    opt, sched = make_opt(a.lr, a.epochs)
    best = np.inf
    for ep in range(1, a.epochs + 1):
        net.train()
        order = rng.permutation(len(mols["train"]))
        tr = []
        t_ep = time.time()
        for b0 in range(0, len(order), a.batch):
            batch = [mols["train"][i] for i in order[b0:b0 + a.batch]]
            dxs = deltas(net, batch, stats, lay, n_par, dev, R)
            loss = 0.0
            for mol, dx in zip(batch, dxs):
                m = ev.get(mol)
                E, g = m(m.x0() + dx.detach().cpu().numpy())
                w = 1.0 / (mol.e_cc - mol.e_fci)
                tr.append((E - mol.e_fci) * w)
                loss = loss + (torch.as_tensor(g * w, device=dev) * dx).sum() / len(batch)
            opt.zero_grad(set_to_none=True)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(net.parameters(), 1.0)
            opt.step()
            if sched:
                sched.step()
        rv, rt = evaluate()
        rec = dict(type="epoch", epoch=ep, train=float(np.median(tr)), val=float(np.median(rv)),
                   test=float(np.median(rt)), val_below=int((rv < 1).sum()), test_below=int((rt < 1).sum()),
                   t=time.time() - t_ep)
        record(rec)
        if rec["val"] < best:
            best = rec["val"]
            torch.save({"net": net.state_dict(), "stats": stats, "epoch": ep}, out / "best.pt")
            json.dump(dict(epoch=ep, test={n: float(v) for n, v in zip(split["test"], rt)},
                           test_start={n: float(v) for n, v in zip(split["test"], base["test"])},
                           test_ceiling={n: float(v) for n, v in zip(split["test"], ceil["test"])},
                           val={n: float(v) for n, v in zip(split["val"], rv)}),
                      open(out / "best_eval.json", "w"), indent=1)


if __name__ == "__main__":
    main()
