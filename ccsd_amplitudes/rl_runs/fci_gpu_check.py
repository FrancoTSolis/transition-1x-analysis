import json, pickle, time, sys
import numpy as np, torch
sys.path.insert(0, ".")
from pretrain.followups.fci_gpu import FCIGPU, krylov_energies, ground_state
from pretrain.followups.qsd_fidelity import CANDS_PKL
from pretrain.followups.task1_sqd_lin import load_ham
from pretrain.rl.gpu_energy import LUCJEnergyGPU
name = sys.argv[1]
t0 = time.time(); fg = FCIGPU(name); print(f"build {time.time()-t0:.1f}s dim {fg.dim}", flush=True)
from pyscf.fci import direct_spin1
h = load_ham(name)
rng = np.random.default_rng(0)
v = rng.normal(size=(fg.dim, fg.dim)) + 1j * rng.normal(size=(fg.dim, fg.dim)); v = 0.5 * (v + v.T); v /= np.linalg.norm(v)
h2e = direct_spin1.absorb_h1e(h["h1"], h["h2"], h["norb"], h["nelec"], 0.5)
ref = direct_spin1.contract_2e(h2e, v.real.copy(), h["norb"], h["nelec"]) + 1j * direct_spin1.contract_2e(h2e, v.imag.copy(), h["norb"], h["nelec"])
vt = fg.tensor(v); out = torch.empty_like(vt); fg.H(vt, out); torch.cuda.synchronize()
t0 = time.time(); fg.H(vt, out); torch.cuda.synchronize(); ts = time.time() - t0
mine = out.cpu().numpy() + (fg.shift - h["const"]) * v
print(f"sigma rel err vs pyscf {np.linalg.norm(mine - ref) / np.linalg.norm(ref):.2e}  ({ts:.2f}s per H)", flush=True)
tasks = pickle.load(open(CANDS_PKL, "rb"))["tasks"]
U, Z, t1 = next((U, Z, t1) for k, n, U, Z, t1 in tasks if n == name and k[1] == "rl4n29f")
eng = LUCJEnergyGPU.from_npz(name, dtype=torch.complex64); E = eng.energy(U, Z, t1=t1); psi = eng.psi.detach().cpu().numpy().astype(np.complex128); eng.release(); del eng
rec = json.load(open(f"pretrain/opt_true/results/followups/qsd_fidelity/{name}.json"))
st = rec["starts"]["rl4n29f"]
t0 = time.time(); lz = fg.lanczos(fg.tensor(psi), 80); tl = time.time() - t0
ka = np.array(lz["alphas"][:12]) + fg.shift - h["const"]; sa = np.array(st["lanczos_alpha"])
print(f"Lanczos 80 steps {tl:.0f}s; alpha diff (first 12) max {np.abs(ka - sa).max():.2e}, beta diff max {np.abs(np.array(lz['betas'][:11]) - np.array(st['lanczos_beta'])).max():.2e}", flush=True)
ek = krylov_energies(lz, 12)
print("Krylov err (mHa) GPU:", np.round(1e3 * (np.array(ek[:6]) - rec["e_fci"]), 4))
print("Krylov err (mHa) CPU:", np.round(np.array(st["krylov_err_mha"][:6]), 4))
for m in (40, 60, 80):
    E0, F = ground_state({**lz, "alphas": lz["alphas"][:m], "betas": lz["betas"][:m - 1]})
    print(f"m={m}: E0 diff {1e3*(E0-rec['e_fci']):+.2e} mHa; F {F:.5f} vs stored {st['fidelity']:.5f}", flush=True)
lzh = fg.lanczos(fg.hf(), 80); E0h, Fh = ground_state(lzh)
print(f"HF start m=80: E0 diff {1e3*(E0h-rec['e_fci']):+.2e} mHa; F {Fh:.5f} vs stored {rec['starts']['hf']['fidelity']:.5f}", flush=True)
