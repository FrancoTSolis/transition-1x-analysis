#!/usr/bin/env python3
"""FCI-space linear algebra on one GPU for spin-balanced closed-shell molecules (symmetric CI matrices).

H psi is ucj_init.lucj_grad_gpu.LUCJGradGPU.sigma with complex128 tables.  One Lanczos run of m steps from a start
psi0 then gives, for m applications of H:
  * the power-Krylov (Lanczos) energies for Krylov dimensions 1..m;
  * the ground-state energy (lowest Ritz value once converged) and the ground-state fidelity |<Phi0|psi0>|^2,
    the Gauss weight of the Ritz values at the ground state (summed over ghost copies), without an FCI vector;
  * the Gauss quadrature of psi0's spectral measure, from which the real-time Krylov matrix elements
    <psi0| H^a exp(-i H d dt) |psi0> follow (exact up to the quadrature error, which is negligible once
    2m exceeds the spread of the spectrum times the longest time, see realtime_elements).

    fg = FCIGPU("C3H4_rxn2391_TS")
    lz = fg.lanczos(psi0, m=60)            # dict: alphas, betas (shifted H), shift
    E_k = krylov_energies(lz)              # power-Krylov energies, k = 1..m
    E0, F = ground_state(lz)
"""
from __future__ import annotations

import numpy as np
import scipy.linalg
import torch

from ucj_init.lucj_grad_gpu import LUCJGradGPU


class FCIGPU:
    """H on symmetric (dim, dim) complex128 CI matrices in pyscf/ffsim string order."""

    def __init__(self, name, device="cuda", ham_dir=None, wtile=64):
        # a fixed tile: the default sizes it from the free memory at build time, before any vector exists
        self.eng = LUCJGradGPU.from_npz(name, ham_dir=ham_dir, device=device, dtype=torch.complex128,
                                        alloc_buffers=False, wtile=wtile)
        self.name, self.norb, self.k, self.dim = name, self.eng.norb, self.eng.k, self.eng.dim
        self.device = self.eng.device
        self.shift = float(self.eng.const + self.eng.E0)
        self.e_hf, self.e_ccsd = self.eng.e_hf, self.eng.e_ccsd
        self.n_h = 0

    def H(self, v, out):
        """out <- (H - shift) v."""
        self.eng.sigma(v, out)
        self.n_h += 1
        return out

    def tensor(self, psi):
        """A symmetric complex128 CI matrix on the device from any (dim, dim) / flat array."""
        t = torch.as_tensor(np.asarray(psi), device=self.device).reshape(self.dim, self.dim)
        t = t.to(torch.complex128)
        return 0.5 * (t + t.T)

    def hf(self):
        t = torch.zeros((self.dim, self.dim), device=self.device, dtype=torch.complex128)
        t[0, 0] = 1.0
        return t

    def symmetrize(self, x):
        """x <- (x + x^T)/2 in place.  sigma is exact only on symmetric matrices; rounding leaves an
        antisymmetric part that sigma maps non-Hermitianly and that grows over many Lanczos steps."""
        self.eng.be.symmetrize(self.eng.be.arr(x), self.dim)
        return x

    @torch.no_grad()
    def lanczos(self, psi0, m, log=None, tol=1e-12):
        """m Lanczos steps from psi0 (three-term recurrence, no reorthogonalization)."""
        v = psi0.clone()
        self.symmetrize(v)
        v /= torch.linalg.vector_norm(v)
        v_prev = torch.zeros_like(v)
        w = torch.empty_like(v)
        alphas, betas = [], []
        b = 0.0
        for j in range(m):
            self.H(v, w)
            a = float(torch.vdot(v.reshape(-1), w.reshape(-1)).real)
            alphas.append(a)
            if log:
                log(j + 1, alphas, betas)
            if j == m - 1:
                break
            w.sub_(v, alpha=a)
            if j:
                w.sub_(v_prev, alpha=b)
            b = float(torch.linalg.vector_norm(w))
            if b < tol:
                break
            betas.append(b)
            v_prev, v, w = v, w, v_prev
            v.div_(b)
            self.symmetrize(v)
        del v, v_prev, w
        torch.cuda.empty_cache()
        return {"alphas": alphas, "betas": betas, "shift": self.shift}

    def release(self):
        del self.eng
        torch.cuda.empty_cache()


# ---------------------------------------------------------------------- post-processing (CPU, float64)

def tridiag(lz, m=None):
    a = np.asarray(lz["alphas"][:m], dtype=np.float64)
    b = np.asarray(lz["betas"][: len(a) - 1], dtype=np.float64)
    return a, b


def krylov_energies(lz, kmax=None):
    """Power-Krylov (Lanczos) energies for k = 1..kmax (absolute, Hartree)."""
    a_all, b_all = tridiag(lz)
    kmax = kmax or len(a_all)
    out = []
    for k in range(1, kmax + 1):
        a, b = a_all[:k], b_all[: k - 1]
        e = scipy.linalg.eigvalsh_tridiagonal(a, b, select="i", select_range=(0, 0))[0] if k > 1 else a[0]
        out.append(float(e) + lz["shift"])
    return out


def gauss(lz, m=None):
    """Nodes (shifted energies) and weights of the m-point Gauss quadrature of psi0's spectral measure."""
    a, b = tridiag(lz, m)
    theta, vecs = scipy.linalg.eigh_tridiagonal(a, b)
    return theta, vecs[0] ** 2


def ground_state(lz, tol=1e-6):
    """(E0, fidelity): lowest Ritz value and the summed Gauss weight of the Ritz values within tol of it."""
    theta, w = gauss(lz)
    e0 = theta.min()
    return float(e0 + lz["shift"]), float(w[theta < e0 + tol].sum())


def realtime_elements(lz, dt, K, center, m=None):
    """s_d = <psi0|exp(-i (H-c) d dt)|psi0>, h_d = <psi0|(H-c) exp(-i (H-c) d dt)|psi0>, d = 0..K-1,
    from the Gauss quadrature (c = center, absolute energy)."""
    theta, w = gauss(lz, m)
    x = theta + lz["shift"] - center
    d = np.arange(K)
    ph = np.exp(-1j * np.outer(d, x) * dt)
    return ph @ w, ph @ (w * x)


def toeplitz_herm(c):
    K = len(c)
    M = np.empty((K, K), dtype=complex)
    for i in range(K):
        for j in range(K):
            M[i, j] = c[j - i] if j >= i else np.conj(c[i - j])
    return M


def thresholded_ground(S, Hm, thr):
    """Lowest eigenvalue of the pencil (Hm, S) restricted to the eigenvectors of S with eigenvalue > thr."""
    lam, V = np.linalg.eigh(S)
    keep = lam > thr
    if not keep.any():
        return np.nan
    X = V[:, keep] / np.sqrt(lam[keep])
    Hp = X.conj().T @ Hm @ X
    return float(np.linalg.eigvalsh(0.5 * (Hp + Hp.conj().T))[0])
