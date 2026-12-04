"""Closed-form masked t2 fit at the fixed initial orbital rotation U0.

The labels come from fitting t2 with one LUCJ term whose Jastrow matrix Z is
restricted to the mask, then evaluating the energy. Freezing U at its initial
guess U0 makes the fit linear in the allowed Z entries:

  t2_hat = Re(i * sum_{(p,q) in mask} Z_pq * G_pq),
  G_pq[i,j,a,b] = U0[a,p] U0*[i,p] U0[b,q] U0*[j,q]   (Z symmetric)

so the best masked fit explains  b_M^T A_MM^{-1} b_M / ||t2||^2  of t2, with
b = <B, t2>, A = Gram of the symmetrized basis B. One small solve per mask.
"""
import numpy as np

NOCC = 4


def pair_basis(U, nocc=NOCC):
    """Real symmetrized basis B[(p,q)] for p <= q, shape (36, nocc, nocc, nvirt, nvirt)."""
    n = U.shape[0]
    Uo, Uv = U[:nocc], U[nocc:]
    G = np.einsum("ap,ip,bq,jq->pqijab", Uv, Uo.conj(), Uv, Uo.conj())
    B = np.real(1j * G)
    pairs = [(p, q) for p in range(n) for q in range(p, n)]
    Bs = np.stack([B[p, q] + (B[q, p] if p != q else 0) for p, q in pairs])
    return Bs, pairs


def explained_fraction(t2, U, masks):
    """masks: list of lists of (p,q) with p<=q. Returns array of explained fractions."""
    Bs, pairs = pair_basis(U)
    flat = Bs.reshape(len(pairs), -1)
    b = flat @ t2.reshape(-1)
    A = flat @ flat.T
    pos = {pq: i for i, pq in enumerate(pairs)}
    nt2 = float(t2.reshape(-1) @ t2.reshape(-1))
    out = np.empty(len(masks))
    for m, mask in enumerate(masks):
        ii = [pos[tuple(sorted(pq))] for pq in mask]
        bm = b[ii]
        sol = np.linalg.lstsq(A[np.ix_(ii, ii)], bm, rcond=None)[0]
        out[m] = float(bm @ sol) / nt2
    return out
