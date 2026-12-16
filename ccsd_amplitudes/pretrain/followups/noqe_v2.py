#!/usr/bin/env python3
"""NOQE model spaces chosen with a classical NOCI-RSPT proxy (Krotz, Whaley, Head-Gordon, arXiv:2611.07244).

Pool: the RHF determinant and every closed-shell paired double excitation i^2 -> a^2.  Each determinant A gets its
own first-order dressing |A1> (sigma-regularized MP2 doubles, optionally singles), computed in A's orbital order
(A's occupied orbitals first; non-canonical Fock, diagonal denominators) and stored as a sparse CI vector mapped
back to the original order with fermionic signs.  The bare determinants are orthonormal, so the model-space
projector of the paper's eq. 1 only removes the components of |A1> on the model-space determinants, and every model
space follows from pool matrices computed once, with two H applications per pool member on the GPU:

  H00[A,B] = <A0|H|B0>   H10[A,B] = <A1|H|B0>   H01[A,B] = <A0|H|B1>   H11[A,B] = <A1|H|B1>
  S11[A,B] = <A1|B1>     VC[A,C] = <C0|A1>

For a model space M, with |A1~> = |A1> - sum_{C in M} VC[A,C] |C0>:
  NOCI-RS2      H00 + (H10~ + H10~^T)/2                                (eq. 10: S00 = 1 and X(1,0) = 0)
  NOCI-RS3      H00 + H10~ + H10~^T + H11~ - (S11~ H00 + H00 S11~)/2    (eq. 11, X(1,1) = -S11~/2)
  dressed NOCI  the generalized eigenproblem on span{|A0> + |A1~>}: variational, an upper bound to FCI
In the single-reference limit RS2 is the (regularized) MP2 energy and RS3 the MP3 energy.

Amplitudes: t = -<ij||ab>/Delta * (1 - exp(-sigma |Delta|)), the sigma regularizer of Shee et al. (JPCL 2021) with
|Delta| in the exponent so that the negative denominators of non-Aufbau determinants stay bounded.

  --stage pool    (GPU)  pool matrices -> runs_ot/noqe_v2/<name>__pool.npz
  --stage select  (CPU)  greedy model spaces under each proxy, and the largest-|t2| baseline -> results/followups/noqe_v2/

    CUDA_VISIBLE_DEVICES=3 python -m pretrain.followups.noqe_v2 --stage pool --names C2H3N_rxn2858_TS
    python -m pretrain.followups.noqe_v2 --stage select --names C2H3N_rxn2858_TS
"""
from __future__ import annotations

import argparse
import json
import os
import socket
import sys
import time
from pathlib import Path

import numpy as np
import scipy.linalg
import scipy.sparse

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from pretrain.followups.noqe import string_map  # noqa: E402

# NOQE_V2_SPACE selects the active spaces: unset = the molecules' own (FCI energies from qsd_gpu); "_a12" = the
# 12-orbital truncations of noqe_small.py (Hamiltonians, CCSD amplitudes and FCI energies written by its build stage)
SPACE = os.environ.get("NOQE_V2_SPACE", "")
HAM = ROOT / f"rhf_hamiltonians{SPACE}"
DATASET = ROOT / f"rhf_dataset{SPACE}"
WORK = ROOT / "runs_ot" / f"noqe_v2{SPACE}"
RES = ROOT / "pretrain" / "opt_true" / "results" / "followups" / f"noqe_v2{SPACE}"


def fci_energy(name):
    src = RES / "fci" / f"{name}.json" if SPACE else \
        ROOT / "pretrain" / "opt_true" / "results" / "followups" / "qsd_gpu" / f"{name}.json"
    return json.load(open(src))["e_fci"]
MODES = ("noci", "rs2", "rs3", "dnoci")


# ====================================================================== determinants and their dressings (CPU)

def reference_perm(n, k, pair):
    """Orbital order of a closed-shell determinant: its occupied orbitals first.  pair = (i, a): i^2 -> (k+a)^2."""
    if pair is None:
        return np.arange(n)
    i, a = pair
    occ = [p for p in range(k) if p != i] + [k + a]
    return np.array(sorted(occ) + sorted(set(range(n)) - set(occ)))


def regularized(delta, sigma):
    """1/Delta, damped as (1 - exp(-sigma |Delta|)) / Delta (-> sigma sign(Delta) as Delta -> 0)."""
    if not sigma:
        return 1.0 / delta
    small = np.abs(delta) < 1e-12
    d = np.where(small, 1.0, delta)
    return np.where(small, sigma * np.sign(delta + 1e-300), -np.expm1(-sigma * np.abs(d)) / d)


def dressing(h1, h2, const, k, perm, sigma):
    """First-order amplitudes of the closed-shell determinant occupying perm[:k], in that orbital order."""
    from pyscf import ao2mo, cc, gto, scf
    if not hasattr(np.linalg, "linalg"):      # pyscf catches numpy.linalg.linalg.LinAlgError (numpy < 2)
        np.linalg.linalg = np.linalg
    n = h1.shape[0]
    h1p = h1[np.ix_(perm, perm)]
    h2p = h2[np.ix_(perm, perm, perm, perm)]
    mol = gto.M(verbose=0)
    mol.nelectron = 2 * k
    mol.incore_anyway = True
    mf = scf.RHF(mol)
    mf.get_hcore = lambda *a: h1p
    mf.get_ovlp = lambda *a: np.eye(n)
    mf.energy_nuc = lambda *a: const
    mf._eri = ao2mo.restore(8, h2p, n)
    mf.mo_coeff = np.eye(n)
    mf.mo_occ = np.array([2.0] * k + [0.0] * (n - k))
    dm = mf.make_rdm1()
    fock = mf.get_fock(dm=dm)
    mf.mo_energy = np.diag(fock).copy()
    e_det = float(mf.energy_tot(dm=dm))
    eris = cc.CCSD(mf).ao2mo()
    e = eris.mo_energy
    d_ia = e[None, k:] - e[:k, None]                                  # Delta_ia = e_a - e_i
    ovov = np.asarray(eris.ovov)                                      # (ia|jb)
    d_iajb = d_ia[:, :, None, None] + d_ia[None, None, :, :]
    t2 = -(ovov * regularized(d_iajb, sigma)).transpose(0, 2, 1, 3)   # t2[i,j,a,b]
    f_ia = fock[:k, k:]
    t1 = -f_ia * regularized(d_ia, sigma)
    e2 = 2 * np.einsum("ijab,iajb", t2, ovov) - np.einsum("ijab,ibja", t2, ovov)
    e1 = 2 * np.einsum("ia,ia", t1, f_ia)
    return dict(e_det=e_det, t1=t1, t2=t2, e2=float(e2), e1=float(e1), dmin=float(d_iajb.min()),
                n_neg=int((d_iajb < 0).sum()))


def first_order_sparse(t2, t1, n, k):
    """(rows, cols, vals) of the CI matrix of sum_ia t1 + sum_ijab t2 excitations of the reference string 0, in pyscf
    string order (the conventions of pyscf.ci.cisd.to_fcivec, without the c0 entry)."""
    from pyscf.ci.cisd import tn_addrs_signs
    nocc, nvir = k, n - k
    t1addr, t1sign = tn_addrs_signs(n, k, 1)
    t1addr, t1sign = np.asarray(t1addr), np.asarray(t1sign, dtype=np.float64)
    rows, cols, vals = [], [], []
    if t1 is not None:
        c1 = t1.ravel() * t1sign
        z = np.zeros(len(t1addr), dtype=np.int64)
        rows += [z, t1addr]
        cols += [t1addr, z]
        vals += [c1, c1]
    c2ab = t2.transpose(0, 2, 1, 3).reshape(nocc * nvir, -1) * t1sign[:, None] * t1sign[None, :]
    rr, cc = np.meshgrid(t1addr, t1addr, indexing="ij")
    rows.append(rr.ravel())
    cols.append(cc.ravel())
    vals.append(c2ab.ravel())
    if nocc > 1 and nvir > 1:
        c2aa = t2 - t2.transpose(1, 0, 2, 3)
        oo, vv = np.tril_indices(nocc, -1), np.tril_indices(nvir, -1)
        c2aa = c2aa[oo][:, vv[0], vv[1]]
        t2addr, t2sign = tn_addrs_signs(n, k, 2)
        t2addr = np.asarray(t2addr)
        v = c2aa.ravel() * np.asarray(t2sign, dtype=np.float64)
        z = np.zeros(len(t2addr), dtype=np.int64)
        rows += [z, t2addr]
        cols += [t2addr, z]
        vals += [v, v]
    rows, cols, vals = np.concatenate(rows), np.concatenate(cols), np.concatenate(vals)
    keep = vals != 0
    return rows[keep].astype(np.int64), cols[keep].astype(np.int64), vals[keep]


def pool_pairs(n, k):
    return [None] + [(i, a) for i in range(k) for a in range(n - k)]


# ====================================================================== stage pool (GPU)

def stage_pool(name, sigma, singles, tag=""):
    import torch
    from math import comb
    from ucj_init.lucj_grad_gpu import LUCJGradGPU
    p = lambda *s: print(f"[{name}]", *s, flush=True)  # noqa: E731
    d = np.load(HAM / f"{name}.npz")
    h1, h2, const = d["one_body"], d["two_body"], float(d["constant"])
    n, k = int(d["norb"]), int(d["nelec_a"])
    dim = comb(n, k)
    t0 = time.time()
    refs = []
    for pair in pool_pairs(n, k):
        perm = reference_perm(n, k, pair)
        r = dressing(h1, h2, const, k, perm, sigma)
        rows, cols, vals = first_order_sparse(r["t2"], r["t1"] if singles else None, n, k)
        addr, sign = string_map(n, k, perm)
        refs.append(dict(pair=pair, e_det=r["e_det"], e_d=r["e2"] + (r["e1"] if singles else 0.0),
                         dmin=r["dmin"], n_neg=r["n_neg"], det=int(addr[0]) * dim + int(addr[0]),
                         idx=addr[rows] * dim + addr[cols], val=vals * sign[rows] * sign[cols]))
    p(f"{len(refs)} dressings ({time.time() - t0:.0f}s)")
    R = len(refs)
    uniq = np.unique(np.concatenate([r["idx"] for r in refs] + [np.array([r["det"] for r in refs])]))
    det_pos = np.searchsorted(uniq, [r["det"] for r in refs])
    eng = LUCJGradGPU.from_npz(name, ham_dir=HAM, dtype=torch.complex64, alloc_buffers=False, wtile=32)
    shift = float(eng.const + eng.E0)
    dev = eng.device
    v = torch.zeros((dim, dim), device=dev, dtype=torch.complex64)
    hv = torch.empty_like(v)
    uniq_t = torch.as_tensor(uniq, device=dev)
    G0, G1 = np.empty((R, len(uniq))), np.empty((R, len(uniq)))
    t0 = time.time()
    with torch.no_grad():
        for b, r in enumerate(refs):
            v.zero_()
            v.view(-1)[r["det"]] = 1.0
            eng.sigma(v, hv)
            G0[b] = hv.reshape(-1)[uniq_t].real.double().cpu().numpy()
            v.zero_()
            v.view(-1)[torch.as_tensor(r["idx"], device=dev)] = torch.as_tensor(r["val"], device=dev).to(v.dtype)
            eng.sigma(v, hv)
            G1[b] = hv.reshape(-1)[uniq_t].real.double().cpu().numpy()
    p(f"{2 * R} H applications on the GPU ({time.time() - t0:.0f}s)")
    del v, hv, eng
    torch.cuda.empty_cache()
    rows = np.concatenate([np.full(len(r["idx"]), a) for a, r in enumerate(refs)])
    cols = np.concatenate([np.searchsorted(uniq, r["idx"]) for r in refs])
    V = scipy.sparse.csr_matrix((np.concatenate([r["val"] for r in refs]), (rows, cols)), shape=(R, len(uniq)))
    VC = V[:, det_pos].toarray()                                     # VC[A, C] = <C0|A1>
    S11 = (V @ V.T).toarray()
    H00 = G0[:, det_pos].T + shift * np.eye(R)                       # [A, B] = <A0|(H - shift)|B0> + shift <A0|B0>
    H10 = V @ G0.T + shift * VC                                      # <A1|H|B0>
    H01 = G1[:, det_pos].T + shift * VC.T                            # <A0|H|B1>
    H11 = V @ G1.T + shift * S11                                     # <A1|H|B1>
    e_det = np.array([r["e_det"] for r in refs])
    e_d = np.array([r["e_d"] for r in refs])
    checks = dict(h00_diag_vs_pyscf=float(np.abs(np.diag(H00) - e_det).max()),
                  h10_diag_vs_formula=float(np.abs(np.diag(H10) - e_d).max()),
                  hermitian_h01_h10=float(np.abs(H01 - H10.T).max()),
                  hermitian_h00=float(np.abs(H00 - H00.T).max()),
                  hermitian_h11=float(np.abs(H11 - H11.T).max()))
    p("checks " + "  ".join(f"{key} {val:.1e}" for key, val in checks.items()))
    WORK.mkdir(parents=True, exist_ok=True)
    np.savez(WORK / f"{name}__pool{tag}.npz", pairs=np.array([(-1, -1) if r["pair"] is None else r["pair"] for r in refs]),
             H00=H00, H10=H10, H01=H01, H11=H11, S11=S11, VC=VC, e_det=e_det, e_d=e_d,
             dmin=np.array([r["dmin"] for r in refs]), n_neg=np.array([r["n_neg"] for r in refs]),
             sigma=sigma, singles=singles, checks=json.dumps(checks), host=socket.gethostname())


# ====================================================================== proxies and selection (CPU)

class Pool:
    def __init__(self, path):
        f = np.load(path)
        self.pairs = [None if tuple(x) == (-1, -1) else tuple(int(y) for y in x) for x in f["pairs"]]
        for key in ("H00", "H10", "H01", "H11", "S11", "VC"):
            setattr(self, key, f[key])

    def matrices(self, M):
        M = list(M)
        ix = np.ix_(M, M)
        H00, VC, S11 = self.H00[ix], self.VC[ix], self.S11[ix]
        H10, H01, H11 = self.H10[ix], self.H01[ix], self.H11[ix]
        H10p = H10 - VC @ H00
        H11p = H11 - H10 @ VC.T - VC @ H01 + VC @ H00 @ VC.T
        S11p = S11 - VC @ VC.T
        return H00, H10p, H11p, S11p

    def energy(self, M, mode):
        H00, H10p, H11p, S11p = self.matrices(M)
        if mode == "noci":
            Hm = H00
        elif mode == "rs2":
            Hm = H00 + 0.5 * (H10p + H10p.T)
        elif mode == "rs3":
            Hm = H00 + H10p + H10p.T + H11p - 0.5 * (S11p @ H00 + H00 @ S11p)
        elif mode == "dnoci":
            Hm = H00 + H10p + H10p.T + H11p
            S = np.eye(len(H00)) + S11p
            Hm = 0.5 * (Hm + Hm.T)
            lam, U = np.linalg.eigh(0.5 * (S + S.T))
            X = U[:, lam > 1e-10] / np.sqrt(lam[lam > 1e-10])
            return float(np.linalg.eigvalsh(X.T @ Hm @ X)[0])
        else:
            raise ValueError(mode)
        return float(np.linalg.eigvalsh(0.5 * (Hm + Hm.T))[0])


def greedy(pool, mode, nmax):
    M, out = [0], []
    cand = set(range(1, len(pool.pairs)))
    while len(M) < nmax and cand:
        best = min(cand, key=lambda c: pool.energy(M + [c], mode))
        M.append(best)
        cand.remove(best)
        out.append(list(M))
    return out


def stage_select(name, nmax, tag=""):
    pool = Pool(WORK / f"{name}__pool{tag}.npz")
    d = np.load(HAM / f"{name}.npz")
    n, k = int(d["norb"]), int(d["nelec_a"])
    e_cc = float(d["e_ccsd"])
    e_fci = fci_energy(name)
    ratio = lambda E: (E - e_fci) / (e_cc - e_fci)  # noqa: E731
    t2 = np.load(DATASET / f"{name}.npz")["t2"].astype(np.float64)
    score = np.abs(np.einsum("iiaa->ia", t2))
    by_t2 = [1 + i * (n - k) + a for i, a in
             np.dstack(np.unravel_index(np.argsort(-score, axis=None), score.shape))[0]]
    rec = dict(name=name, e_fci=e_fci, e_ccsd=e_cc, e_hf=float(d["e_hf"]),
               single={m: pool.energy([0], m) for m in MODES}, sets={})
    seqs = {"t2": [[0] + by_t2[:r - 1] for r in range(2, nmax + 1)]}
    for mode in MODES:
        seqs[f"greedy_{mode}"] = greedy(pool, mode, nmax)
    for key, seq in seqs.items():
        rec["sets"][key] = [dict(n=len(M), pairs=[pool.pairs[j] for j in M[1:]],
                                 **{m: pool.energy(M, m) for m in MODES}) for M in seq]
    RES.mkdir(parents=True, exist_ok=True)
    json.dump(rec, open(RES / f"{name}__select{tag}.json", "w"), indent=1)
    p = lambda *s: print(f"[{name}]", *s, flush=True)  # noqa: E731
    p("single reference: " + "  ".join(f"{m} {ratio(rec['single'][m]):6.2f}" for m in MODES) + "   (x CCSD error)")
    for key in seqs:
        for row in rec["sets"][key]:
            if row["n"] in (2, 4, 8, nmax):
                p(f"  {key:14s} N {row['n']:2d}: " + "  ".join(f"{m} {ratio(row[m]):6.2f}" for m in MODES))


# ====================================================================== stage fit (CPU): LUCJ correlators of a model space

def model_space(name, key, N, tag=""):
    if N == 1:
        return [None]
    rec = json.load(open(RES / f"{name}__select{tag}.json"))
    row = next(r for r in rec["sets"][key] if r["n"] == N)
    return [None] + [tuple(int(x) for x in p) for p in row["pairs"]]


def project_internal_pairs(t2, occA, virA, others):
    """Zero the paired doubles of t2 (in A's orbital order) that lead to another model-space determinant; closed-shell
    determinants that differ by one orbital pair are the only ones a double excitation connects."""
    t2 = t2.copy()
    sA = set(occA)
    for occB in others:
        out_, in_ = sA - set(occB), set(occB) - sA
        if len(out_) == 1:
            o, v = occA.index(out_.pop()), virA.index(in_.pop())
            t2[o, o, v, v] = 0.0
    return t2


def fit_lucj(t2, n_reps, maxiter=500):
    """Label-type correlator (canonical init, regularized compressed DF, square pairs) with n_reps layers."""
    from gauge_study.compressed_canonical import canonical_exact_init, compress_from_init, rel_residual, z_mask
    from ucj_init.lucj_grad_gpu import x_from_uz
    norb = t2.shape[0] + t2.shape[2]
    init = canonical_exact_init(t2, phase_mode="maxabs")
    r = compress_from_init(t2, init.Z[:n_reps] * z_mask("square", norb)[None], init.U[:n_reps],
                           connectivity="square", regularization=0.005, znorm_ref=init.znorm_full, maxiter=maxiter)
    return x_from_uz(r["U"], r["Z"]), rel_residual(t2, r["Z"], r["U"])


def fit_path(name, key, N, L, project=True):
    return WORK / f"{name}__fit__{key}_N{N}_L{L}{'' if project else '_noproj'}.npz"


def stage_fit(name, key, Ns, Ls, sigma, project=True):
    p = lambda *s: print(f"[{name}]", *s, flush=True)  # noqa: E731
    d = np.load(HAM / f"{name}.npz")
    h1, h2, const = d["one_body"], d["two_body"], float(d["constant"])
    n, k = int(d["norb"]), int(d["nelec_a"])
    ds = np.load(DATASET / f"{name}.npz")
    amps = {None: (ds["t2"].astype(np.float64), ds["t1"].astype(np.float64))}     # ground: its CCSD amplitudes
    for N in Ns:
        M = model_space(name, key, N)
        for pair in M:
            if pair not in amps:
                r = dressing(h1, h2, const, k, reference_perm(n, k, pair), sigma)
                amps[pair] = (r["t2"], r["t1"])
        perms = [reference_perm(n, k, pair) for pair in M]
        for L in Ls:
            t0 = time.time()
            xs, res = [], []
            for a, pair in enumerate(M):
                occA, virA = perms[a][:k].tolist(), perms[a][k:].tolist()
                t2 = amps[pair][0]
                if project:
                    t2 = project_internal_pairs(t2, occA, virA, [perms[b][:k].tolist() for b in range(len(M)) if b != a])
                x, rr = fit_lucj(t2, L)
                xs.append(x)
                res.append(rr)
            np.savez(fit_path(name, key, N, L, project), pairs=np.array([(-1, -1) if q is None else q for q in M]),
                     perms=np.array(perms), t1s=np.array([amps[q][1] for q in M]), xs=np.array(xs),
                     residuals=np.array(res), sigma=sigma)
            p(f"fit {key} N {N} L {L}: residuals " + " ".join(f"{x:.3f}" for x in res) + f"  ({time.time() - t0:.0f}s)")


# ====================================================================== NOQE with LUCJ correlators (GPU)

class NOQEModel:
    """Exact NOQE energy (and gradient) for LUCJ-correlated closed-shell references in their own orbital orders.

    host=True keeps the reference states in pinned host memory (four device buffers), so eight references fit a
    12 GB card; opt_f adds each reference's final orbital rotation F = expm(K_F) to its parameters (free in depth:
    it merges into the circuit's last orbital rotation)."""

    def __init__(self, name, refs, n_reps, dtype="complex64", host=True, opt_f=False, device="cuda"):
        import torch
        from ffsim.variational.util import orbital_rotation_from_t1_amplitudes
        from ucj_init.lucj_grad_gpu import LUCJGradGPU
        self.torch = torch
        self.eng = eng = LUCJGradGPU.from_npz(name, ham_dir=HAM, dtype=getattr(torch, dtype), wtile=32,
                                             n_reps=n_reps, device=device)
        n, k, dim = eng.norb, eng.k, eng.dim
        self.n, self.host, self.opt_f = n, host, opt_f
        self.refs = []
        for r in refs:
            F0 = orbital_rotation_from_t1_amplitudes(np.asarray(r["t1"], dtype=np.float64))
            addr, sign = string_map(n, k, r["perm"])
            kf = scipy.linalg.logm(F0)
            self.refs.append(dict(x0=np.asarray(r["x0"]), F0=F0, kf0=0.5 * (kf - kf.conj().T),
                                  addr=torch.as_tensor(addr, device=eng.device),
                                  sign=torch.as_tensor(sign, device=eng.device, dtype=torch.float64)))
        self.np_ = eng.n_params + (n * n if opt_f else 0)
        cd = eng.cdtype
        mk = (lambda: torch.empty((dim, dim), dtype=cd, pin_memory=True)) if host else \
            (lambda: torch.empty((dim, dim), device=eng.device, dtype=cd))
        self.Phi = [mk() for _ in self.refs]
        self.HPhi = [mk() for _ in self.refs]
        self.cur = torch.empty((dim, dim), device=eng.device, dtype=cd)
        self.shift = eng.const + eng.E0
        self.n_eval = 0

    def x0(self):
        out = []
        for r in self.refs:
            out.append(r["x0"])
            if self.opt_f:
                K = r["kf0"]
                n = self.n
                ru, cu = np.triu_indices(n, k=1)
                r2, c2 = np.triu_indices(n)
                out.append(np.concatenate([K[ru, cu].real, K[r2, c2].imag]))
        return np.concatenate(out)

    def split(self, xall):
        P, Pu = self.np_, self.eng.n_params
        out = []
        for i in range(len(self.refs)):
            x = xall[i * P:(i + 1) * P]
            out.append((x[:Pu], x[Pu:] if self.opt_f else None))
        return out

    def build(self, r, x, kf):
        from ucj_init.lucj_grad_gpu import antiherm_from_params, unpack_x
        eng = self.eng
        Ks, Jaa, Jab = unpack_x(x, eng.norb, eng.n_reps)
        Us = [scipy.linalg.expm(K) for K in Ks]
        KF = antiherm_from_params(kf, eng.norb) if kf is not None else None
        eng.F = scipy.linalg.expm(KF) if KF is not None else r["F0"]
        R_ = eng.n_reps
        Ws = [Us[0].conj().T] + [Us[i].conj().T @ Us[i - 1] for i in range(1, R_)] + [eng.F @ Us[-1]]
        eng._slater(eng.phi, Ws[0])
        for i in range(R_):
            eng._phase(eng.phi, Jaa[i], Jab[i])
            eng._rotate(eng.phi, Ws[i + 1])
        eng.be.symmetrize(eng.be.arr(eng.phi), eng.dim)
        return Ks, Ws, Us, Jaa, Jab, KF

    def _dev(self, X):
        """A device view of a stored state (copied into eng.lam when the states live on the host)."""
        if not self.host:
            return X
        self.eng.lam.copy_(X, non_blocking=True)
        return self.eng.lam

    def __call__(self, xall, want_grad=True):
        torch, eng = self.torch, self.eng
        R = len(self.refs)
        parts = self.split(xall)
        S = np.zeros((R, R), dtype=complex)
        Hm = np.zeros((R, R), dtype=complex)
        with torch.no_grad():
            for i, r in enumerate(self.refs):
                self.build(r, *parts[i])
                s = r["sign"].to(eng.rdtype)
                self.cur[r["addr"][:, None], r["addr"][None, :]] = eng.phi * s[:, None] * s[None, :]
                eng.sigma(self.cur, eng.sig)
                for j in range(i):
                    pj = self._dev(self.Phi[j])
                    S[j, i] = complex(eng._dot(pj, self.cur))
                    Hm[j, i] = complex(eng._dot(pj, eng.sig))
                S[i, i] = complex(eng._dot(self.cur, self.cur))
                Hm[i, i] = complex(eng._dot(self.cur, eng.sig))
                self.Phi[i].copy_(self.cur)
                self.HPhi[i].copy_(eng.sig)
            iu = np.triu_indices(R, 1)
            S[iu[1], iu[0]] = S[iu].conj()
            Hm[iu[1], iu[0]] = Hm[iu].conj()
            lam, V = np.linalg.eigh(S)
            keep = lam > 1e-8
            X = V[:, keep] / np.sqrt(lam[keep])
            ev, Y = np.linalg.eigh(X.conj().T @ Hm @ X)
            E, c = float(ev[0]), X @ Y[:, 0]
            self.last = dict(S=S, H=Hm + self.shift * S, c=c, s_min=float(lam.min()))
            self.n_eval += 1
            if not want_grad:
                return E + self.shift
            G = self.cur                                      # (H - E) Psi in the original order
            G.zero_()
            for j in range(R):
                G.add_(self._dev(self.HPhi[j]), alpha=complex(c[j]))
                G.add_(self._dev(self.Phi[j]), alpha=complex(-E * c[j]))
            grad = []
            from ucj_init.lucj_grad_gpu import grad_params_from_N
            for i, r in enumerate(self.refs):
                Ks, Ws, Us, Jaa, Jab, KF = self.build(r, *parts[i])
                s = r["sign"].to(eng.rdtype)
                eng.lam.copy_(G[r["addr"][:, None], r["addr"][None, :]] * s[:, None] * s[None, :])
                eng.lam.mul_(complex(np.conj(c[i])))
                M, gJaa, gJab = eng._adjoint(Ws, Us, Jaa, Jab)
                for q in range(eng.n_reps):
                    N = scipy.linalg.expm_frechet(Ks[q], M[q], compute_expm=False)
                    grad += [grad_params_from_N(N), gJaa[q], gJab[q]]
                if KF is not None:
                    MF = Us[-1] @ eng.gam_f                   # dE = 2 Re tr(MF dF), F = expm(KF)
                    grad.append(grad_params_from_N(scipy.linalg.expm_frechet(KF, MF, compute_expm=False)))
        return E + self.shift, np.concatenate(grad)

    def release(self):
        del self.eng, self.Phi, self.HPhi, self.cur
        self.torch.cuda.empty_cache()


def load_refs(name, key, N, L, project=True):
    f = np.load(fit_path(name, key, N, L, project))
    return [dict(perm=f["perms"][a], t1=f["t1s"][a], x0=f["xs"][a]) for a in range(len(f["xs"]))]


def references_e(name):
    d = np.load(HAM / f"{name}.npz")
    e_fci = fci_energy(name)
    return e_fci, float(d["e_ccsd"])


def stage_eval(name, key, Ns, Ls, project=True, ground_net=None):
    """NOQE energies of the fitted correlators (no optimization)."""
    p = lambda *s: print(f"[{name}]", *s, flush=True)  # noqa: E731
    e_fci, e_cc = references_e(name)
    ratio = lambda E: (E - e_fci) / (e_cc - e_fci)  # noqa: E731
    path = RES / f"{name}__eval.json"
    rec = json.load(open(path)) if path.exists() else dict(name=name, e_fci=e_fci, e_ccsd=e_cc, rows={})
    for L in Ls:
        for N in Ns:
            refs = load_refs(name, key, N, L, project)
            variants = {"fit": refs}
            if ground_net and L == 2:
                variants["net_ground"] = [net_reference(name, ground_net)] + refs[1:]
            for var, rr in variants.items():
                t0 = time.time()
                m = NOQEModel(name, rr, L, host=True)
                E = m(m.x0(), want_grad=False)
                tagk = f"{key}_N{N}_L{L}{'' if project else '_noproj'}_{var}"
                rec["rows"][tagk] = dict(E=E, ratio=ratio(E), s_min=m.last["s_min"],
                                         weights=np.abs(m.last["c"]).tolist())
                p(f"{tagk:34s} {ratio(E):6.2f} x CCSD  (min S eig {m.last['s_min']:.1e}, {time.time() - t0:.0f}s)")
                m.release()
                del m
    RES.mkdir(parents=True, exist_ok=True)
    json.dump(rec, open(path, "w"), indent=1)


def net_reference(name, tag):
    import pickle
    from pretrain.followups.qsd_fidelity import CANDS_PKL
    from ucj_init.lucj_grad_gpu import x_from_uz
    tasks = pickle.load(open(CANDS_PKL, "rb"))["tasks"]
    U, Z, t1 = next((U, Z, t1) for kk, n_, U, Z, t1 in tasks if n_ == name and kk[1] == tag)
    n = np.asarray(U).shape[-1]
    return dict(perm=np.arange(n), t1=np.asarray(t1), x0=x_from_uz(np.asarray(U), np.asarray(Z)))


def stage_opt(name, key, N, L, opt_f, maxiter, dtype, host, project=True, check_grad=False, resume=False):
    """Per-molecule ceiling: all correlators (and optionally their final rotations) optimized for the NOQE energy.
    resume continues from the saved parameters of an earlier run (fresh L-BFGS memory) and appends its history."""
    import scipy.optimize
    p = lambda *s: print(f"[{name}]", *s, flush=True)  # noqa: E731
    e_fci, e_cc = references_e(name)
    ratio = lambda E: (E - e_fci) / (e_cc - e_fci)  # noqa: E731
    stem = f"{name}__opt__{key}_N{N}_L{L}{'_F' if opt_f else ''}"
    m = NOQEModel(name, load_refs(name, key, N, L, project), L, dtype=dtype, host=host, opt_f=opt_f)
    x0 = m.x0()
    prev = None
    if resume:
        prev = json.load(open(RES / f"{stem}{'' if project else '_noproj'}.json"))
        x0 = np.load(WORK / f"{stem}.npy")
    if check_grad:
        E, g = m(x0)
        rng = np.random.default_rng(0)
        dvec = rng.normal(size=x0.shape)
        dvec /= np.linalg.norm(dvec)
        h = 1e-4
        fd = (m(x0 + h * dvec, want_grad=False) - m(x0 - h * dvec, want_grad=False)) / (2 * h)
        p(f"gradient check: FD {fd:+.6e}  adjoint {float(g @ dvec):+.6e}")
        if opt_f:          # the final-rotation block alone
            mask = np.zeros_like(x0)
            for i in range(N):
                mask[i * m.np_ + m.eng.n_params:(i + 1) * m.np_] = 1.0
            dv = dvec * mask
            dv /= np.linalg.norm(dv)
            fd = (m(x0 + h * dv, want_grad=False) - m(x0 - h * dv, want_grad=False)) / (2 * h)
            p(f"gradient check (F block): FD {fd:+.6e}  adjoint {float(g @ dv):+.6e}")
        return
    e_start = m(x0, want_grad=False)
    hist = []
    t0 = time.time()

    def fun(x):
        E, g = m(x)
        hist.append(E)
        if len(hist) % 10 == 0:
            p(f"  eval {len(hist):4d}  {ratio(E):6.3f} x CCSD  ({time.time() - t0:.0f}s)")
        return E, g

    r = scipy.optimize.minimize(fun, x0, jac=True, method="L-BFGS-B",
                                options=dict(maxiter=maxiter, maxfun=maxiter + 20, maxcor=20))
    if prev:
        e_start, hist = prev["e_start"], prev["history"] + hist
    out = dict(name=name, key=key, N=N, L=L, opt_f=opt_f, project=project, dtype=dtype, e_fci=e_fci, e_ccsd=e_cc,
               e_start=e_start, e_opt=float(r.fun), ratio_start=ratio(e_start), ratio_opt=ratio(float(r.fun)),
               n_evals=len(hist), history=hist, s_min=m.last["s_min"], weights=np.abs(m.last["c"]).tolist(),
               t=time.time() - t0 + (prev["t"] if prev else 0.0), message=str(r.message), host=socket.gethostname(),
               restarts=(prev.get("restarts", 0) + 1) if prev else 0)
    p(f"NOQE N {N} L {L}{' +F' if opt_f else ''}: {ratio(e_start):.2f} -> {ratio(float(r.fun)):.2f} x CCSD "
      f"({len(hist)} evals, {out['t']:.0f}s)")
    RES.mkdir(parents=True, exist_ok=True)
    json.dump(out, open(RES / f"{stem}{'' if project else '_noproj'}.json", "w"), indent=1)
    np.save(WORK / f"{stem}.npy", r.x)


def stage_mats(name, key, Ns, Ls, opt_f, project=True):
    """Overlap and Hamiltonian matrices of the NOQE states before and after the ceiling optimization (for the
    sampling-noise study, noqe_noise.py) -> runs_ot/noqe_v2/<name>__mats__<key>_N<N>_L<L>[_F].npz."""
    p = lambda *s: print(f"[{name}]", *s, flush=True)  # noqa: E731
    for N in Ns:
        for L in Ls:
            stem = f"{name}__opt__{key}_N{N}_L{L}{'_F' if opt_f else ''}"
            if not (WORK / f"{stem}.npy").exists():
                p(f"no optimized parameters for {stem}")
                continue
            m = NOQEModel(name, load_refs(name, key, N, L, project), L, host=True, opt_f=opt_f)
            out = {}
            for tag, x in (("start", m.x0()), ("opt", np.load(WORK / f"{stem}.npy"))):
                E = m(x, want_grad=False)
                out[f"S_{tag}"], out[f"H_{tag}"], out[f"E_{tag}"] = m.last["S"], m.last["H"], E
            m.release()
            np.savez(WORK / stem.replace("__opt__", "__mats__"), **out)
            p(f"{stem}: E start {out['E_start']:.6f}  opt {out['E_opt']:.6f}")


def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--stage", choices=["pool", "select", "fit", "eval", "opt", "mats"], required=True)
    ap.add_argument("--names", nargs="+", required=True)
    ap.add_argument("--sigma", type=float, default=1.0, help="regularizer (1/Hartree); 0 = plain MP2")
    ap.add_argument("--singles", action="store_true", help="include the singles in the dressings (pool)")
    ap.add_argument("--nmax", type=int, default=16)
    ap.add_argument("--tag", default="", help="suffix of the pool / selection files")
    ap.add_argument("--key", default="greedy_dnoci", help="model-space sequence of the selection stage")
    ap.add_argument("--Ns", type=int, nargs="+", default=[1, 2, 4, 8])
    ap.add_argument("--Ls", type=int, nargs="+", default=[1, 2])
    ap.add_argument("--no-project", action="store_true", help="fit correlators without model-space projection")
    ap.add_argument("--ground-net", default=None, help="eval: also try this stored start as the ground correlator")
    ap.add_argument("--opt-f", action="store_true", help="opt: also optimize each reference's final orbital rotation")
    ap.add_argument("--maxiter", type=int, default=150)
    ap.add_argument("--dtype", default="complex64")
    ap.add_argument("--resident", action="store_true", help="opt: keep the states on the device")
    ap.add_argument("--check-grad", action="store_true")
    ap.add_argument("--resume", action="store_true", help="opt: continue from the saved parameters")
    a = ap.parse_args()
    for name in a.names:
        if a.stage == "pool":
            stage_pool(name, a.sigma, a.singles, a.tag)
        elif a.stage == "select":
            stage_select(name, a.nmax, a.tag)
        elif a.stage == "fit":
            stage_fit(name, a.key, a.Ns, a.Ls, a.sigma, not a.no_project)
        elif a.stage == "eval":
            stage_eval(name, a.key, a.Ns, a.Ls, not a.no_project, a.ground_net)
        elif a.stage == "mats":
            stage_mats(name, a.key, a.Ns, a.Ls, a.opt_f, not a.no_project)
        else:
            for N in a.Ns:
                for L in a.Ls:
                    stage_opt(name, a.key, N, L, a.opt_f, a.maxiter, a.dtype, not a.resident, not a.no_project,
                              a.check_grad, a.resume)


if __name__ == "__main__":
    main()
