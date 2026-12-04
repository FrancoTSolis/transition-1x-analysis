"""Fast drop-in for ffsim's L=1 LUCJ labels: one JIT compile per topology.

ffsim's compressed t2 fit bakes the mask indices into the jitted objective as
static structure, so every new interaction mask recompiles (~2-3 s, versus
~0.2 s for the fit itself). Here the indices are runtime arrays of fixed
length per topology (heavy-hex 9, square 15). Everything else reuses ffsim's
own pieces in the same order: full double factorization as initial guess,
truncation to one term, logm-of-unitary parameterization, the same parameter
vector layout (indices in list(set(pairs_aa + pairs_ab)) order), the same
loss with its norm regularizer, scipy L-BFGS-B with default options, then the
same masking of the alpha-alpha and alpha-beta blocks and the t1 rotation.
"""
import ffsim  # noqa: F401  (enables JAX float64)
import jax
import jax.numpy as jnp
import numpy as np
import scipy.optimize
from ffsim.linalg import double_factorized_t2
from ffsim.linalg.util import (
    mask_from_indices,
    real_symmetrics_to_parameters,
    unitaries_from_parameters,
    unitaries_from_parameters_jax,
    unitaries_to_parameters,
)
from ffsim.variational.util import orbital_rotation_from_t1_amplitudes

from lucj_eval import pairs_from_order

_VG = {}


def _value_and_grad(norb, nocc):
    key = (norb, nocc)
    if key not in _VG:
        n_u = norb * norb

        def loss(x, t2, reg, init_norm, rows, cols):
            U = unitaries_from_parameters_jax(x[:n_u], dim=norb, n_mats=1)
            zp = x[n_u:][None]
            Z = jnp.zeros((1, norb, norb)).at[:, rows, cols].set(zp)
            Z = Z.at[:, cols, rows].set(zp).astype(complex)
            rec = 1j * jnp.einsum("mpq,map,mip,mbq,mjq->ijab", Z, U, U.conj(), U, U.conj(),
                                  optimize=True)[:nocc, :nocc, nocc:, nocc:]
            val = 0.5 * jnp.sum(jnp.abs(rec - t2) ** 2)
            return val + reg * jnp.abs(jnp.sum(jnp.abs(Z) ** 2) - init_norm)

        _VG[key] = jax.jit(jax.value_and_grad(loss, argnums=0))
    return _VG[key]


class Geometry:
    """Per-geometry state reused across orderings (initial guess, Hamiltonian)."""

    def __init__(self, chem, regularization=0.01):
        self.chem = chem
        t2 = chem["t2"]
        self.nocc, _, nvirt, _ = t2.shape
        self.norb = self.nocc + nvirt
        self.nelec = (self.nocc, self.nocc)
        Zs, Us = double_factorized_t2(t2)
        self.init_norm = float(np.sum(np.abs(Zs) ** 2))
        self.Z0, self.U0 = Zs[:1], Us[:1]
        self.u_params = unitaries_to_parameters(self.U0)
        self.t2j = jnp.asarray(t2)
        self.regj = jnp.asarray(regularization)
        self.normj = jnp.asarray(self.init_norm)
        self.final_rot = orbital_rotation_from_t1_amplitudes(chem["t1"])
        ham = ffsim.MolecularHamiltonian(chem["h1"], chem["h2"], chem["core"])
        self.lin = ffsim.linear_operator(ham, norb=self.norb, nelec=self.nelec)
        self.hf = ffsim.hartree_fock_state(self.norb, self.nelec)
        self.vg = _value_and_grad(self.norb, self.nocc)

    def pct(self, order, topo):
        paa, pab = pairs_from_order(order, topo)
        indices = list(set(paa + pab))                     # ffsim's parameter order
        rows = jnp.asarray([i for i, _ in indices])
        cols = jnp.asarray([j for _, j in indices])
        x0 = np.concatenate([self.u_params, real_symmetrics_to_parameters(self.Z0, indices)])

        def f(x):
            v, g = self.vg(jnp.asarray(x), self.t2j, self.regj, self.normj, rows, cols)
            return float(v), np.asarray(g)

        res = scipy.optimize.minimize(f, x0, jac=True, method="L-BFGS-B")
        n_u = self.norb ** 2
        U = unitaries_from_parameters(res.x[:n_u], self.norb, 1)
        Z = np.zeros((1, self.norb, self.norb))
        r, c = np.asarray(rows), np.asarray(cols)
        Z[:, r, c] = res.x[n_u:]
        Z[:, c, r] = res.x[n_u:]
        dc = np.stack([Z, Z], axis=1)
        dc[:, 0] *= mask_from_indices(self.norb, paa, symmetric=True)
        dc[:, 1] *= mask_from_indices(self.norb, pab, symmetric=True)
        op = ffsim.UCJOpSpinBalanced(diag_coulomb_mats=dc, orbital_rotations=U,
                                     final_orbital_rotation=self.final_rot)
        vec = ffsim.apply_unitary(self.hf, op, self.norb, self.nelec)
        e = float(np.real(np.vdot(vec, self.lin @ vec)))
        c = self.chem
        return 100.0 * (c["e_hf"] - e) / (c["e_hf"] - c["e_ccsd"])
