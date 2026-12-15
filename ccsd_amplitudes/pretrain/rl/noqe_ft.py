#!/usr/bin/env python3
"""NOQE-energy fine-tuning of a GRPO slot policy: one network gives the LUCJ correlators of every NOQE reference.

References per molecule (pretrain.followups.noqe, stage fit -> runs_ot/noqe/<name>.npz): the RHF determinant and the
closed-shell paired double excitations D_j, each the closed-shell determinant of a reordered orbital basis.  The
network reads an excited reference exactly like a molecule: the chemistry frame B maps fixed geometry-defined hybrids
to the MO basis, so reordering the MOs only permutes B's rows; the slot features are unchanged; t2, t1 and the
normalization zref are the excited reference's own (CCSD, or MP2 where CCSD diverges).

Objective: the NOQE energy E (lowest eigenvalue of (H_ij, S_ij) on span{Phi_r}).  With its eigenvector c (c^H S c = 1)
and Psi = sum_j c_j Phi_j, dE = sum_r 2 Re <dPhi_r | conj(c_r) (H - E) Psi>: one adjoint sweep per reference, in that
reference's orbital order, gives dE/d(U_r, Z_r), and the driver backpropagates the summed surrogates through the shared
network.  Loss per molecule: -(E_HF - E)/(E_HF - E_CCSD).

    python -m pretrain.rl.noqe_ft --train runs_ot/sft_teacher/train_n1516_clean.txt --queue-root rl_queue/noqeft \
        --out rl_runs/noqeft_v1                                            # workers: reward_queue worker --kind noqe
    python -m pretrain.rl.noqe_ft --eval --policy <ckpt> --names-file <file> --out <json>     # one GPU, complex128
"""
from __future__ import annotations

import argparse
import copy
import json
import sys
import time
from pathlib import Path

import numpy as np
import torch

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from pretrain.opt_true.eval_slot import load_slot  # noqa: E402
from pretrain.opt_true.frame_eval import real_sector_phases  # noqa: E402
from pretrain.rl.gradft_slot import realize, surrogate  # noqa: E402
from pretrain.rl.grpo_slot import Mol, Policy, frozen_prefix, to_flat  # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
NOQE_WORK = ROOT / "runs_ot" / "noqe"


# ====================================================================== network inputs of the references

def references(m, frozen, prefix_T, n_ex):
    """[ground Mol, excited copies]; each carries .perm (its orbital order) and .t1 (its final-rotation amplitudes)."""
    f = np.load(NOQE_WORK / f"{m.name}.npz")
    m.perm = np.arange(m.n)
    refs = [m]
    dev = m.x["U0"].device
    ph = real_sector_phases(m.n, m.no, dev, torch.complex64)[None, :, :, None]
    B = m.x["U0"] / ph                                                       # (1, 2, n MO, n slot), real
    for j in range(min(n_ex, len(f["pairs"]))):
        e = copy.copy(m)
        e.x = dict(m.x)
        perm = f[f"perm{j}"].astype(np.int64)
        e.perm = perm
        e.x["U0"] = ph * B[:, :, torch.as_tensor(perm, device=dev), :]
        e.x["t2"] = torch.as_tensor(f[f"t2_{j}"], device=dev, dtype=m.x["t2"].dtype)[None]
        e.x["zref"] = torch.tensor([float(f[f"znorm{j}"])], device=dev, dtype=m.x["zref"].dtype)
        e.t1 = f[f"t1_{j}"].astype(np.float64)
        e.x["Ustart"], e.x["prev"], e.x["t_start"] = e.x["U0"], None, 0
        if prefix_T:
            U, prev = frozen_prefix(frozen, e.x, m.lam, prefix_T)
            e.x["Ustart"], e.x["prev"], e.x["t_start"] = U, prev, prefix_T
        W, _, Vh = torch.linalg.svd(e.x["Ustart"][0].to(torch.complex128))
        e.U0_64 = W @ Vh
        refs.append(e)
    return refs


# ====================================================================== NOQE energy and gradient (worker side)

_MAPS = {}


def string_map_t(n, k, perm, dev):
    from pretrain.followups.noqe import string_map
    key = (n, k, tuple(int(p) for p in perm), str(dev))
    if key not in _MAPS:
        addr, sign = string_map(n, k, perm)
        _MAPS[key] = (torch.as_tensor(addr, device=dev), torch.as_tensor(sign, device=dev))
    return _MAPS[key]


@torch.no_grad()
def noqe_grad(eng, refs, want_grad=True, thr=1e-8):
    """refs: [{"U": (R,n,n) unitary, "Z": (R,n,n), "t1", "perm"}].  Returns (E, E_single, c, grads), grads[r] =
    (M_r, gJaa_r, gJab_r) with dE = sum_r 2 Re tr(M_r dU_r) + ..., as LUCJGradGPU.energy_grad_u per reference."""
    from ffsim.variational.util import orbital_rotation_from_t1_amplitudes
    dev, dim, n, R_ = eng.device, eng.dim, eng.norb, eng.n_reps
    nR = len(refs)
    if getattr(eng, "_noqe_bufs", 0) < nR:
        eng._Phi = [torch.empty((dim, dim), device=dev, dtype=eng.cdtype) for _ in range(nR)]
        eng._HPhi = [torch.empty((dim, dim), device=dev, dtype=eng.cdtype) for _ in range(nR)]
        eng._noqe_bufs = nR
    Phi, HPhi = eng._Phi, eng._HPhi
    prep = []
    for r in refs:
        Us = list(np.asarray(r["U"], dtype=np.complex128))
        Z = np.asarray(r["Z"], dtype=np.float64)
        Jaa, Jab = Z[:, np.arange(n - 1), np.arange(1, n)], np.diagonal(Z, axis1=1, axis2=2)
        F = orbital_rotation_from_t1_amplitudes(np.asarray(r["t1"], dtype=np.float64))
        Ws = [Us[0].conj().T] + [Us[i].conj().T @ Us[i - 1] for i in range(1, R_)] + [F @ Us[-1]]
        addr, sign = string_map_t(n, eng.k, r["perm"], dev)
        prep.append((Us, Jaa, Jab, F, Ws, addr, sign.to(eng.rdtype)))

    def build(i):
        Us, Jaa, Jab, F, Ws, _, _ = prep[i]
        eng.F = F
        eng._slater(eng.phi, Ws[0])
        for q in range(R_):
            eng._phase(eng.phi, Jaa[q], Jab[q])
            eng._rotate(eng.phi, Ws[q + 1])
        eng.be.symmetrize(eng.be.arr(eng.phi), dim)

    for i in range(nR):
        build(i)
        addr, sign = prep[i][5], prep[i][6]
        Phi[i][addr[:, None], addr[None, :]] = eng.phi * sign[:, None] * sign[None, :]
        Phi[i].div_(torch.linalg.vector_norm(Phi[i]))
        eng.sigma(Phi[i], HPhi[i])
    S = np.array([[complex(eng._dot(Phi[a], Phi[b])) for b in range(nR)] for a in range(nR)])
    Hm = np.array([[complex(eng._dot(Phi[a], HPhi[b])) for b in range(nR)] for a in range(nR)])
    S, Hm = 0.5 * (S + S.conj().T), 0.5 * (Hm + Hm.conj().T)
    lam, V = np.linalg.eigh(S)
    keep = lam > thr
    X = V[:, keep] / np.sqrt(lam[keep])
    ev, Y = np.linalg.eigh(X.conj().T @ Hm @ X)
    E, c = float(ev[0]), X @ Y[:, 0]
    shift = eng.const + eng.E0
    e_single = float(Hm[0, 0].real / S[0, 0].real) + shift
    if not want_grad:
        return E + shift, e_single, c, None
    G = eng.sig                                                              # (H - E) Psi, original order
    G.zero_()
    for j in range(nR):
        G.add_(HPhi[j], alpha=complex(c[j]))
        G.add_(Phi[j], alpha=complex(-E * c[j]))
    grads = []
    for i in range(nR):
        build(i)
        Us, Jaa, Jab, F, Ws, addr, sign = prep[i]
        eng.lam.copy_(G[addr[:, None], addr[None, :]] * sign[:, None] * sign[None, :])
        eng.lam.mul_(complex(np.conj(c[i])))
        eng.be.symmetrize(eng.be.arr(eng.lam), dim)
        grads.append(eng._adjoint(Ws, Us, Jaa, Jab))
    return E + shift, e_single, c, grads


def noqe_task(eng, t):
    """reward_queue worker hook: (E, extra) for a task {"refs": [...], ...}."""
    refs = [{k: r[k] for k in ("U", "Z", "t1", "perm")} for r in t["refs"]]
    for r in refs:
        W, _, Vh = np.linalg.svd(np.asarray(r["U"], dtype=np.complex128))
        r["U"] = W @ Vh
    E, e1, c, grads = noqe_grad(eng, refs, want_grad=t.get("want_grad", True))
    extra = {"E_single": e1, "c": np.asarray(c)}
    if grads is not None:
        extra.update(M=np.stack([np.stack(g[0]) for g in grads]), gJaa=np.stack([g[1] for g in grads]),
                     gJab=np.stack([g[2] for g in grads]))
    return E, extra


# ====================================================================== driver

def load_policy(path, dev):
    ck = torch.load(ROOT / path, map_location=dev, weights_only=False)
    init, prefix_T = ck["args"]["init"], ck["args"].get("prefix_T", 0)
    slot, sa, _, _ = load_slot(ROOT / init, dev)
    frozen = copy.deepcopy(slot).eval() if prefix_T else None
    pol = Policy(slot, sa["d"]).to(dev)
    pol.load_state_dict(ck["policy"])
    return pol, frozen, init, prefix_T


def tasks_for(pol, refs, lam, with_grad):
    held, task_refs = [], []
    ctx = torch.enable_grad() if with_grad else torch.no_grad()
    with ctx:
        for r in refs:
            dK, dZ = pol(r.x, lam)
            U, Z = realize(r, to_flat(dK.double(), dZ.double(), r.fi))
            held.append((U, Z))
            task_refs.append({"U": U.detach().cpu().numpy(), "Z": Z.detach().cpu().numpy(), "t1": r.t1,
                              "perm": r.perm})
    return held, task_refs


def train(a):
    from pretrain.rl import reward_queue as RQ
    if (ROOT / a.out / "log.jsonl").exists():          # a relaunch must not run a second driver on the same run
        raise SystemExit(f"{a.out}/log.jsonl exists; refusing to start a second driver on this run")
    torch.manual_seed(a.seed)
    rng = np.random.default_rng(a.seed)
    dev = torch.device(a.device)
    pol, frozen, init, prefix_T = load_policy(a.policy, dev)
    pol.train()
    idx = json.load(open(ROOT / "rhf_dataset" / "_index.json"))
    names = [ln.strip() for f in a.train for ln in open(ROOT / f) if ln.strip()]
    mols = [references(Mol(nm, idx, dev, a.lam, frozen, prefix_T), frozen, prefix_T, a.n_ex) for nm in names]
    print(f"{len(mols)} training molecules, {sum(len(r) for r in mols)} references", flush=True)
    fixed0 = {}
    if a.freeze_ground:
        # the ground reference keeps a fixed policy's correlator (--ground-policy, default the starting one), so the
        # excited references (whose NOQE weights |c_r| are ~0.03) are not swamped by the ground's energy gradient
        gpol = load_policy(a.ground_policy, dev)[0] if a.ground_policy else pol
        gpol.eval()
        for refs in mols:
            fixed0[refs[0].name] = tasks_for(gpol, refs[:1], a.lam, False)
        pol.train()
    opt = torch.optim.AdamW([{"params": pol.slot.parameters(), "lr": a.lr},
                             {"params": pol.zhead.parameters(), "lr": a.zhead_lr}], weight_decay=0.0)
    out = ROOT / a.out
    out.mkdir(parents=True, exist_ok=True)
    args = dict(vars(a), init=init, prefix_T=prefix_T, base_policy=a.policy)
    json.dump(args, open(out / "args.json", "w"), indent=1)
    log = open(out / "log.jsonl", "a")
    torch.save({"policy": pol.state_dict(), "args": args, "step": 0}, out / "policy_step0.pt")
    for step in range(1, a.steps + 1):
        t0 = time.time()
        batch = rng.choice(len(mols), min(a.batch, len(mols)), replace=False)
        helds, tasks = [], []
        for i in batch:
            refs = mols[i]
            if a.freeze_ground:
                h0, t0_ = fixed0[refs[0].name]
                held, task_refs = tasks_for(pol, refs[1:], a.lam, True)
                held, task_refs = [None] + held, t0_ + task_refs
            else:
                held, task_refs = tasks_for(pol, refs, a.lam, True)
            helds.append((refs, held))
            m = refs[0]
            tasks.append({"name": m.name, "norb": m.n, "nelec": (m.no, m.no), "kind": "noqe", "refs": task_refs,
                          "U": task_refs[0]["U"], "Z": task_refs[0]["Z"], "t1": m.t1})
        ids = RQ.submit(ROOT / a.queue_root, tasks)
        res = RQ.collect(ROOT / a.queue_root, ids, stale_s=1800.0)
        t_wait = time.time() - t0
        loss, rec, rec1 = 0.0, {}, {}
        for (refs, held), tid in zip(helds, ids):
            E, info = res[tid]
            m = refs[0]
            if not np.isfinite(E) or "M" not in info:
                print(f"  step {step}: {m.name} failed ({info.get('error')})", flush=True)
                continue
            w = 1.0 / (m.e_hf - m.e_ccsd)
            for r_i, uz in enumerate(held):
                if uz is None:                                               # frozen ground reference
                    continue
                g = {"M": info["M"][r_i], "gJaa": info["gJaa"][r_i], "gJab": info["gJab"][r_i]}
                loss = loss + w * surrogate(uz[0], uz[1], g, dev) / len(helds)
            rec[m.name] = round(100.0 * w * (m.e_hf - E), 3)
            rec1[m.name] = round(100.0 * w * (m.e_hf - info["E_single"]), 3)
        if not rec:
            continue
        opt.zero_grad(set_to_none=True)
        loss.backward()
        gn = float(torch.nn.utils.clip_grad_norm_(pol.parameters(), a.max_grad_norm))
        opt.step()
        r = dict(step=step, noqe_mean=float(np.mean(list(rec.values()))), single_mean=float(np.mean(list(rec1.values()))),
                 per_mol=rec, per_mol_single=rec1, grad_norm=gn, t_wait=t_wait, t_step=time.time() - t0, time=time.time())
        log.write(json.dumps(r) + "\n")
        log.flush()
        print(f"step {step:3d}  NOQE {r['noqe_mean']:.2f}%  single {r['single_mean']:.2f}%  grad {gn:.3e}  "
              f"wait {t_wait:.0f}s", flush=True)
        if step % a.save_every == 0 or step == a.steps:
            torch.save({"policy": pol.state_dict(), "args": args, "step": step}, out / f"policy_step{step}.pt")


def evaluate(a):
    """NOQE energies of one or more policies (complex128 engine on this GPU)."""
    from ucj_init.lucj_grad_gpu import LUCJGradGPU
    dev = torch.device(a.device)
    idx = json.load(open(ROOT / "rhf_dataset" / "_index.json"))
    names = [ln.strip() for ln in open(ROOT / a.names_file) if ln.strip()]
    out = {"per_molecule": {}, "args": vars(a)}
    path = ROOT / a.out
    if path.exists():
        out["per_molecule"] = json.load(open(path))["per_molecule"]
    pols = []
    for spec in a.policy_tags:
        p, tag = spec.split("=") if "=" in spec else (spec, Path(spec).stem)
        pols.append((tag,) + load_policy(p, dev))
    gpol = load_policy(a.ground_policy, dev)[0].eval() if a.ground_policy else None
    for nm in names:
        # no gradients here: only the state buffer is needed (17 orbitals then fit a 40 GB card in complex64)
        eng = LUCJGradGPU.from_npz(nm, dtype=getattr(torch, a.dtype), wtile=16, alloc_buffers=False)
        eng.phi = torch.empty((eng.dim, eng.dim), device=eng.device, dtype=eng.cdtype)
        for tag, pol, frozen, init, prefix_T in pols:
            pol.eval()
            refs = references(Mol(nm, idx, dev, a.lam, frozen, prefix_T), frozen, prefix_T, a.n_ex)
            if gpol is not None:          # ground reference from the fixed policy, excited ones from this policy
                task_refs = tasks_for(gpol, refs[:1], a.lam, False)[1] + tasks_for(pol, refs[1:], a.lam, False)[1]
            else:
                _, task_refs = tasks_for(pol, refs, a.lam, False)
            E, extra = noqe_task(eng, {"refs": task_refs, "want_grad": False})
            m = refs[0]
            rec = {"E": E, "E_single": extra["E_single"], "c": [abs(x) for x in extra["c"]],
                   "rec": (m.e_hf - E) / (m.e_hf - m.e_ccsd), "rec_single": (m.e_hf - extra["E_single"]) / (m.e_hf - m.e_ccsd)}
            out["per_molecule"].setdefault(nm, {})[tag] = rec
            print(f"  {nm:22s} {tag:10s} NOQE {100 * rec['rec']:7.2f}%  single {100 * rec['rec_single']:7.2f}%", flush=True)
        del eng
        torch.cuda.empty_cache()
        path.parent.mkdir(parents=True, exist_ok=True)
        json.dump(out, open(path, "w"), indent=1)


def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--eval", action="store_true")
    ap.add_argument("--policy", default="rl_runs/grpo_n29_tn/policy_last.pt")
    ap.add_argument("--policy-tags", nargs="*", default=[], help="eval: path=tag ...")
    ap.add_argument("--names-file", default=None)
    ap.add_argument("--train", nargs="*", default=[])
    ap.add_argument("--queue-root", default=None)
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-ex", type=int, default=3)
    ap.add_argument("--lam", type=float, default=0.005)
    ap.add_argument("--lr", type=float, default=3e-5)
    ap.add_argument("--zhead-lr", type=float, default=1e-3)
    ap.add_argument("--batch", type=int, default=6)
    ap.add_argument("--steps", type=int, default=100)
    ap.add_argument("--save-every", type=int, default=10)
    ap.add_argument("--max-grad-norm", type=float, default=1.0)
    ap.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--dtype", default="complex128", choices=["complex64", "complex128"], help="eval engine precision")
    ap.add_argument("--freeze-ground", action="store_true",
                    help="train: the ground reference keeps the starting policy; eval: --ground-policy gives it")
    ap.add_argument("--ground-policy", default=None, help="eval: policy for the ground reference (default: same)")
    a = ap.parse_args()
    if a.eval:
        if not a.policy_tags:
            a.policy_tags = [f"{a.policy}=base"]
        evaluate(a)
    else:
        train(a)


if __name__ == "__main__":
    main()
