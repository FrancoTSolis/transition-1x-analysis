import json, pickle, sys, time
import numpy as np, torch
sys.path.insert(0, ".")
from ucj_init.lucj_grad_gpu import LUCJGradGPU, x_from_uz
from pretrain.followups.qsd_fidelity import CANDS_PKL
name, dt = sys.argv[1], (torch.complex128 if sys.argv[2] == "c128" else torch.complex64)
tasks = pickle.load(open(CANDS_PKL, "rb"))["tasks"]
U, Z, t1 = next((U, Z, t1) for k, n, U, Z, t1 in tasks if n == name and k[1] == "rl4n29f")
eng = LUCJGradGPU.from_npz(name, t1=np.asarray(t1), dtype=dt)
x = x_from_uz(np.asarray(U), np.asarray(Z))
E1, g1 = eng.energy_grad(x)
t0 = time.time(); E2, E1b, g = eng.krylov2_grad(x); tk = time.time() - t0
rec = json.load(open(f"pretrain/opt_true/results/followups/qsd_fidelity/{name}.json"))
print(f"{dt}: E1 {E1:.8f} (krylov2 path {E1b:.8f}); E2 {E2:.8f}; E2 - E_FCI {1e3*(E2-rec['e_fci']):.4f} mHa vs stored K=2 {rec['starts']['rl4n29f']['krylov_err_mha'][1]:.4f}; {tk:.1f}s", flush=True)
rng = np.random.default_rng(1)
for trial in range(3):
    d = rng.normal(size=x.shape); d /= np.linalg.norm(d)
    h = 1e-4
    ep = eng.krylov2_grad(x + h * d)[0]; em = eng.krylov2_grad(x - h * d)[0]
    fd = (ep - em) / (2 * h); an = float(g @ d)
    print(f"  dir {trial}: FD {fd:+.6e}  adjoint {an:+.6e}  rel {abs(fd - an) / abs(fd):.1e}", flush=True)
print(f"|grad E2| {np.linalg.norm(g):.4f}  |grad E1| {np.linalg.norm(g1):.4f}  cos {g @ g1 / np.linalg.norm(g) / np.linalg.norm(g1):.3f}")
