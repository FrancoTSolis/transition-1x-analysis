#!/usr/bin/env python3
"""Two-qubit gate counts: the 2-layer LUCJ start vs the time evolution a Krylov QSD circuit needs.

LUCJ: ffsim's qiskit gates for HF + the network's UCJ operator (square interactions: alpha-alpha (p, p+1),
alpha-beta (p, p); native on a ladder, so no routing), decomposed with ffsim's PRE_INIT passes (the first orbital
rotation merges into the Slater-determinant preparation).  Time evolution: one first-order double-factorized
Trotter step (ffsim SimulateTrotterDoubleFactorizedJW); its diagonal Coulomb evolutions couple every pair of qubits,
so without all-to-all connectivity the count is a lower bound.  Both are transpiled to {cx, rz, sx, x} without a
coupling map.  Controls of a Hadamard test are not included (the same factor for every start).

    python -m pretrain.followups.qsd_resources --names C2H4O_rxn0724_TS C3H4_rxn2391_TS C2H3N_rxn2858_P
"""
from __future__ import annotations

import argparse
import json
import pickle
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from pretrain.followups.qsd_fidelity import CANDS_PKL  # noqa: E402
from pretrain.rl.energy import make_ucj_op  # noqa: E402

OUT = ROOT / "pretrain" / "opt_true" / "results" / "followups" / "qsd_resources"


def counts(circuit):
    from qiskit import transpile
    from ffsim.qiskit import PRE_INIT
    t0 = time.time()
    qc = transpile(PRE_INIT.run(circuit), basis_gates=["cx", "rz", "sx", "x"], optimization_level=1)
    ops = qc.count_ops()
    return {"cx": int(ops.get("cx", 0)), "depth_cx": int(qc.depth(lambda ins: ins.operation.num_qubits == 2)),
            "n_ops": int(sum(ops.values())), "t_transpile": time.time() - t0}


def molecule(name, tols, dt):
    import ffsim
    from ffsim.qiskit import PrepareHartreeFockJW, SimulateTrotterDoubleFactorizedJW, UCJOpSpinBalancedJW
    from qiskit import QuantumCircuit, QuantumRegister
    d = np.load(ROOT / "rhf_hamiltonians" / f"{name}.npz")
    n, nelec = int(d["norb"]), (int(d["nelec_a"]), int(d["nelec_b"]))
    ham = ffsim.MolecularHamiltonian(d["one_body"], d["two_body"], float(d["constant"]))
    tasks = pickle.load(open(CANDS_PKL, "rb"))["tasks"]
    U, Z, t1 = next((U, Z, t1) for k, nm, U, Z, t1 in tasks if nm == name and k[1] == "rl4n29f")
    op = make_ucj_op(np.asarray(Z), np.asarray(U), "square", t1=np.asarray(t1))
    q = QuantumRegister(2 * n)
    lucj = QuantumCircuit(q)
    lucj.append(PrepareHartreeFockJW(n, nelec), q)
    lucj.append(UCJOpSpinBalancedJW(op), q)
    rec = {"name": name, "norb": n, "nelec": list(nelec), "qubits": 2 * n, "lucj": counts(lucj), "trotter": {}}
    print(f"[{name}] LUCJ: {rec['lucj']}", flush=True)
    for tol in tols:
        df = ffsim.DoubleFactorizedHamiltonian.from_molecular_hamiltonian(ham, tol=tol)
        step = QuantumCircuit(q)
        step.append(SimulateTrotterDoubleFactorizedJW(df, time=dt, n_steps=1, order=0), q)
        c = counts(step)
        c["df_rank"] = int(len(df.diag_coulomb_mats))
        rec["trotter"][f"{tol:g}"] = c
        print(f"[{name}] Trotter step, DF tol {tol:g} (rank {c['df_rank']}): {c}", flush=True)
    return rec


def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--names", nargs="+", required=True)
    ap.add_argument("--tols", nargs="+", type=float, default=[1e-3, 1e-6])
    ap.add_argument("--dt", type=float, default=0.05, help="Trotter step time (the count does not depend on it)")
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    for name in a.names:
        rec = molecule(name, a.tols, a.dt)
        json.dump(rec, open(OUT / f"{name}.json", "w"), indent=1)


if __name__ == "__main__":
    main()
