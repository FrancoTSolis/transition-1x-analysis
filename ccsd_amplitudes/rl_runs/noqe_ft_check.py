"""Checks for pretrain.rl.noqe_ft on one molecule (run on a GPU with FP64):
identity excited reference == ground inputs, NOQE <= single energy, finite-difference gradient, zero-shot comparison."""
import json
import sys

import numpy as np
import torch

sys.path.insert(0, ".")
from gauge_study.compressed_canonical import canonical_exact_init  # noqa: E402
from pretrain.rl.grpo_slot import Mol, frozen_prefix  # noqa: E402
from pretrain.rl.noqe_ft import load_policy, noqe_grad, references, tasks_for  # noqa: E402
from ucj_init.lucj_grad_gpu import LUCJGradGPU  # noqa: E402

name = sys.argv[1]
dev = torch.device("cuda")
idx = json.load(open("rhf_dataset/_index.json"))
pol, frozen, init, pT = load_policy("rl_runs/grpo_n29_tn/policy_last.pt", dev)
pol.eval()
m = Mol(name, idx, dev, 0.005, frozen, pT)
# 1. identity check: an "excited" copy with the identity order and the ground amplitudes
t2g = np.load(f"rhf_dataset/{name}.npz")["t2"].astype(np.float64)
zn = canonical_exact_init(t2g, phase_mode="maxabs").znorm_full
print(f"zref stored {float(m.x['zref'][0]):.6f}  recomputed {zn:.6f}", flush=True)
e = dict(m.x)
e["Ustart"], e["prev"], e["t_start"] = e["U0"], None, 0
U_id, _ = frozen_prefix(frozen, e, 0.005, pT)
print(f"identity frozen prefix max |dU| {float((U_id - m.x['Ustart']).abs().max()):.1e}", flush=True)
# 2. NOQE energies: network ground + label-fit excited correlators, and network for all references
refs = references(m, frozen, pT, 3)
f = np.load(f"runs_ot/noqe/{name}.npz")
_, net_refs = tasks_for(pol, refs, 0.005, False)
label_refs = [net_refs[0]] + [{"U": f[f"U{j}"], "Z": f[f"Z{j}"], "t1": f[f"t1_{j}"], "perm": f[f"perm{j}"]}
                              for j in range(3)]
for r in label_refs + net_refs:
    W, _, Vh = np.linalg.svd(np.asarray(r["U"], dtype=np.complex128))
    r["U"] = W @ Vh
eng = LUCJGradGPU.from_npz(name, t1=m.t1, dtype=torch.complex128, wtile=16)
e_lucj = eng.energy_grad_u(list(net_refs[0]["U"]), net_refs[0]["Z"][:, np.arange(m.n - 1), np.arange(1, m.n)],
                           np.diagonal(net_refs[0]["Z"], axis1=1, axis2=2), want_grad=False)
for tag, rr in (("label excited", label_refs), ("network excited", net_refs)):
    E, e1, c, _ = noqe_grad(eng, rr, want_grad=False)
    rec = lambda x: 100 * (m.e_hf - x) / (m.e_hf - m.e_ccsd)  # noqa: E731
    print(f"{tag:16s}: single {rec(e1):.3f}% (LUCJ engine {rec(e_lucj):.3f}%)  NOQE {rec(E):.3f}%  |c| {np.round(np.abs(c), 3)}",
          flush=True)
# 3. finite-difference check of one excited reference's opposite-spin Jastrow entry
E, e1, c, grads = noqe_grad(eng, net_refs)
r_i, q, p, h = 1, 0, 3, 1e-5
for sgn in (+1, -1):
    rr = [dict(r) for r in net_refs]
    Z = np.array(rr[r_i]["Z"], dtype=np.float64)
    Z[q, p, p] += sgn * h
    rr[r_i]["Z"] = Z
    if sgn > 0:
        ep = noqe_grad(eng, rr, want_grad=False)[0]
    else:
        em = noqe_grad(eng, rr, want_grad=False)[0]
print(f"FD {(ep - em) / (2 * h):+.6e}  adjoint {grads[r_i][2][q][p]:+.6e}", flush=True)
