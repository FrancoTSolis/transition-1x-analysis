#!/usr/bin/env python3
"""Nonorthogonal quantum eigensolver (NOQE, Baek et al., PRX Quantum 2023) with LUCJ-correlated references, solved
exactly in the FCI space (GPU H psi) on the FCI molecules.

References: the RHF determinant plus the closed-shell paired double excitations i^2 -> a^2 with the largest
|t2[i,i,a,a]| of the ground-state CCSD.  An excited reference D is the closed-shell determinant of a reordered
orbital basis (D's occupied orbitals first).  There, pyscf CCSD (non-canonical Fock) gives t1, t2 and the
label-type LUCJ correlator (regularized compressed double factorization, square pairs, reg 0.005, 500 iterations,
exactly as the label); the state is built in that basis and its strings are mapped back to the original order with
fermionic signs.  The ground reference takes one of the stored starts (label, rl4n29f, ...), so NOQE energies can be
compared across correlators of the ground reference.

  --stage fit    (CPU)  CCSD + correlator fits of the excited references -> runs_ot/noqe/<name>.npz
  --stage solve  (GPU)  states, overlaps, H matrix elements, generalized eigenproblem -> results/followups/noqe/

    python -m pretrain.followups.noqe --stage fit --names C3H4_rxn2391_TS --n-ex 3
    CUDA_VISIBLE_DEVICES=4 python -m pretrain.followups.noqe --stage solve --names C3H4_rxn2391_TS \
        --cands runs_ot/energy_tasks/task1_sqd_vs_lin/cands_smallval.pkl rl_runs/gradft_v1_eval/fci9_gft.pkl \
        --tags truncated cdf_lin label pre4 rl4n29f gft --ceiling rl4n29f
"""
from __future__ import annotations

import argparse
import json
import socket
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

WORK = ROOT / "runs_ot" / "noqe"
RES = ROOT / "pretrain" / "opt_true" / "results" / "followups" / "noqe"


# ====================================================================== stage 1: references and correlators (CPU)

def ccsd_in_basis(h1, h2, const, k, perm, conv_tol=1e-8, max_cycle=300):
    """CCSD of the closed-shell determinant that occupies orbitals perm[:k] (orbitals reordered by perm)."""
    from pyscf import ao2mo, cc, gto, scf
    if not hasattr(np.linalg, "linalg"):      # pyscf's DIIS catches numpy.linalg.linalg.LinAlgError (numpy < 2)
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
    mf.mo_energy = np.diag(mf.get_fock(dm=dm))
    e_det = float(mf.energy_tot(dm=dm))
    # excited determinants have small or negative orbital-energy gaps, where plain CCSD often diverges: retry with
    # a level shift and damping, and fall back to MP2 amplitudes
    for method, opts in (("ccsd", {}), ("ccsd_shift", dict(level_shift=0.3, iterative_damping=0.5, diis_space=6))):
        mycc = cc.CCSD(mf)
        mycc.conv_tol, mycc.max_cycle = conv_tol, max_cycle
        for key, val in opts.items():
            setattr(mycc, key, val)
        try:
            mycc.kernel()
        except Exception:  # noqa: BLE001
            continue
        if mycc.converged:
            return dict(e_det=e_det, e_ccsd=float(mycc.e_tot), converged=True, method=method,
                        t1=np.asarray(mycc.t1), t2=np.asarray(mycc.t2))
    mycc = cc.CCSD(mf)
    emp2, t1, t2 = mycc.init_amps()
    return dict(e_det=e_det, e_ccsd=float(e_det + emp2), converged=False, method="mp2", t1=np.asarray(t1),
                t2=np.asarray(t2))


def label_correlator(t2, maxiter=500):
    """(U, Z, znorm) of the label: regularized compressed DF (square pairs, reg 0.005), as
    generate_compressed_targets; znorm is the canonical init's norm (the network's zref input)."""
    from gauge_study.compressed_canonical import canonical_exact_init, compress_from_init, z_mask
    norb = t2.shape[0] + t2.shape[2]
    init = canonical_exact_init(t2, phase_mode="maxabs")
    r = compress_from_init(t2, init.Z * z_mask("square", norb)[None], init.U, connectivity="square",
                           regularization=0.005, znorm_ref=init.znorm_full, maxiter=maxiter)
    return np.asarray(r["U"]), np.asarray(r["Z"]), float(init.znorm_full)


def stage_fit(name, n_ex):
    d = np.load(ROOT / "rhf_hamiltonians" / f"{name}.npz")
    h1, h2, const = d["one_body"], d["two_body"], float(d["constant"])
    n, k = int(d["norb"]), int(d["nelec_a"])
    t2g = np.load(ROOT / "rhf_dataset" / f"{name}.npz")["t2"].astype(np.float64)
    # check the custom-SCF CCSD on the ground reference against the dataset
    g = ccsd_in_basis(h1, h2, const, k, np.arange(n))
    check = dict(de_ccsd=g["e_ccsd"] - float(d["e_ccsd"]), dt2=float(np.abs(np.abs(g["t2"]) - np.abs(t2g)).max()),
                 de_hf=g["e_det"] - float(d["e_hf"]))
    print(f"[{name}] ground-reference check: dE_CCSD {check['de_ccsd']:+.1e}  dE_HF {check['de_hf']:+.1e}  "
          f"max | |t2| - |t2_dataset| | {check['dt2']:.1e}", flush=True)
    score = np.abs(np.einsum("iiaa->ia", t2g))
    order = np.dstack(np.unravel_index(np.argsort(-score, axis=None), score.shape))[0][:n_ex]
    out = dict(name=name, norb=n, k=k, check=json.dumps(check), pairs=order, scores=score[tuple(order.T)])
    for j, (i, a) in enumerate(order):
        occ = [p for p in range(k) if p != i] + [k + a]
        perm = np.array(sorted(occ) + sorted(set(range(n)) - set(occ)))
        t0 = time.time()
        r = ccsd_in_basis(h1, h2, const, k, perm)
        U, Z, znorm = label_correlator(r["t2"])
        out.update({f"perm{j}": perm, f"U{j}": U, f"Z{j}": Z, f"t1_{j}": r["t1"], f"t2_{j}": r["t2"],
                    f"znorm{j}": znorm, f"e_det{j}": r["e_det"], f"e_ccsd{j}": r["e_ccsd"],
                    f"conv{j}": r["converged"], f"method{j}": r["method"]})
        print(f"[{name}] ref {j + 1}: {i}^2 -> {k + a}^2 (|t2| {score[i, a]:.3f})  E_det {r['e_det']:.6f}  "
              f"E_corr-ref {r['e_ccsd']:.6f} ({r['method']})  ({time.time() - t0:.0f}s)", flush=True)
    WORK.mkdir(parents=True, exist_ok=True)
    np.savez(WORK / f"{name}.npz", **out)


# ====================================================================== stage 2: NOQE in the FCI space (GPU)

def string_map(n, k, perm):
    """For strings of the reordered basis (orbital j is original orbital perm[j]): original address and sign."""
    from pyscf.fci import cistring
    strs = cistring.make_strings(range(n), k)
    addr = np.empty(len(strs), dtype=np.int64)
    sign = np.empty(len(strs))
    for s_idx, s in enumerate(strs):
        js = [j for j in range(n) if (int(s) >> j) & 1]
        orig = [int(perm[j]) for j in js]
        inv = sum(1 for x in range(len(orig)) for y in range(x + 1, len(orig)) if orig[x] > orig[y])
        sign[s_idx] = -1.0 if inv % 2 else 1.0
        addr[s_idx] = cistring.str2addr(n, k, sum(1 << p for p in orig))
    return addr, sign


def unpermute(psi, addr, sign):
    out = np.empty_like(psi)
    out[np.ix_(addr, addr)] = psi * sign[:, None] * sign[None, :]
    return out


def stage_solve(name, ground_items, ceiling, n_use, fci_vec_dir):
    import torch
    from pretrain.followups.fci_gpu import FCIGPU, thresholded_ground
    from pretrain.followups.qsd_gpu import lucj_states
    from pretrain.rl.gpu_energy import LUCJEnergyGPU
    f = np.load(WORK / f"{name}.npz")
    n, k = int(f["norb"]), int(f["k"])
    n_ex = min(n_use, len(f["pairs"]))
    p = lambda *s: print(f"[{name}]", *s, flush=True)  # noqa: E731
    # excited-reference states (built in their own basis, mapped back)
    eng = LUCJEnergyGPU.from_npz(name, ham_dir=ROOT / "rhf_hamiltonians", device=torch.device("cuda", 0),
                                 dtype=torch.complex64)
    ex, ex_bare, e_perm = [], [], []
    d = np.load(ROOT / "rhf_hamiltonians" / f"{name}.npz")
    for j in range(n_ex):
        perm = f[f"perm{j}"]
        h1p = d["one_body"][np.ix_(perm, perm)]
        h2p = d["two_body"][np.ix_(perm, perm, perm, perm)]
        eng.set_hamiltonian(h1p, h2p, float(d["constant"]))
        e_perm.append(float(eng.energy(f[f"U{j}"], f[f"Z{j}"], t1=f[f"t1_{j}"], connectivity="square")))
        addr, sign = string_map(n, k, perm)
        ex.append(unpermute(eng.psi.detach().cpu().numpy(), addr, sign))
        bare = np.zeros((len(addr), len(addr)), dtype=np.complex64)
        bare[addr[0], addr[0]] = sign[0] * sign[0]
        ex_bare.append(bare)
    eng.release()
    del eng
    torch.cuda.empty_cache()
    ground = lucj_states(name, ground_items, ceiling)
    fg = FCIGPU(name)
    vec = np.load(fci_vec_dir / f"{name}.npy") if (fci_vec_dir / f"{name}.npy").exists() else None

    def prep(psi):
        t = fg.tensor(psi)
        t /= torch.linalg.vector_norm(t)
        h = torch.empty_like(t)
        fg.H(t, h)
        return t, h

    def solve(states):
        R = len(states)
        S = np.empty((R, R), dtype=complex)
        Hm = np.empty((R, R), dtype=complex)
        for a_ in range(R):
            for b_ in range(R):
                S[a_, b_] = complex(torch.vdot(states[a_][0].reshape(-1), states[b_][0].reshape(-1)))
                Hm[a_, b_] = complex(torch.vdot(states[a_][0].reshape(-1), states[b_][1].reshape(-1)))
        Hm += fg.shift * S
        return thresholded_ground(S, Hm, 1e-10), S

    rec = dict(name=name, host=socket.gethostname(), n_ex=n_ex, pairs=f["pairs"][:n_ex].tolist(),
               e_hf=fg.e_hf, e_ccsd=fg.e_ccsd, check=json.loads(str(f["check"])),
               ex_e_ccsd=[float(f[f"e_ccsd{j}"]) for j in range(n_ex)],
               ex_converged=[bool(f[f"conv{j}"]) for j in range(n_ex)], variants={})
    fol = ROOT / "pretrain" / "opt_true" / "results" / "followups"
    for src in (fol / "qsd_gpu" / f"{name}.json", fol / "qsd_fidelity" / f"{name}.json"):
        if src.exists() and "e_fci" in json.load(open(src)):
            rec["e_fci"] = json.load(open(src))["e_fci"]
            break
    # bare determinants first (NOCI baseline), then free them
    bares = [prep(fg.hf().cpu().numpy())] + [prep(x) for x in ex_bare]
    rec["variants"]["noci"] = {str(r + 1): solve(bares[: r + 1])[0] for r in range(1, n_ex + 1)}
    del bares
    torch.cuda.empty_cache()
    exs = [prep(x) for x in ex]
    rec["ex_energy"] = []
    for j, (t, h) in enumerate(exs):         # the mapped state keeps its energy under the original H
        e = float(torch.vdot(t.reshape(-1), h.reshape(-1)).real) + fg.shift
        rec["ex_energy"].append(e)
        p(f"ref {j + 1}: LUCJ energy {e:.6f} (in its own basis {e_perm[j]:.6f}, diff {e - e_perm[j]:+.1e})")
    for tag, (E, psi) in ground.items():
        g = prep(psi)
        v = {"single": float(torch.vdot(g[0].reshape(-1), g[1].reshape(-1)).real) + fg.shift}
        for r in range(1, n_ex + 1):
            v[f"noqe{r + 1}"], S = solve([g] + exs[:r])
        v["overlap_ground_ex"] = [abs(complex(S[0, j])) for j in range(1, S.shape[0])]
        rec["variants"][tag] = v
        p(f"  {tag:12s} single {v['single']:.6f}  " + "  ".join(f"NOQE{r + 1} {v[f'noqe{r + 1}']:.6f}"
                                                                 for r in range(1, n_ex + 1)))
        del g
    if vec is not None:
        rec["c_ex_fci"] = [float(abs(vec.reshape(-1) @ x.reshape(-1).conj())) for x in ex]
    fg.release()
    RES.mkdir(parents=True, exist_ok=True)
    path = RES / f"{name}.json"
    if path.exists():                      # a later run with more ground correlators adds to the earlier ones
        old = json.load(open(path))
        old["variants"].update(rec["variants"])
        rec["variants"] = old["variants"]
    json.dump(rec, open(path, "w"), indent=1)


def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--stage", choices=["fit", "solve"], required=True)
    ap.add_argument("--names", nargs="+", required=True)
    ap.add_argument("--n-ex", type=int, default=3, help="excited references (fit) / used (solve)")
    ap.add_argument("--cands", nargs="*", default=[])
    ap.add_argument("--tags", nargs="*", default=[])
    ap.add_argument("--alias", nargs="*", default=[])
    ap.add_argument("--ceiling", nargs="*", default=[])
    ap.add_argument("--fci-vecs", default=str(ROOT / "runs_ot" / "energy_tasks" / "qsd_fidelity" / "fci_vecs"))
    a = ap.parse_args()
    if a.stage == "fit":
        for name in a.names:
            stage_fit(name, a.n_ex)
        return
    from pretrain.followups.qsd_gpu import candidates
    cands = candidates(a.cands, set(a.tags), dict(s.split("=") for s in a.alias))
    for name in a.names:
        stage_solve(name, cands.get(name, {}), a.ceiling, a.n_ex, Path(a.fci_vecs))


if __name__ == "__main__":
    main()
