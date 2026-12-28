#!/usr/bin/env python3
"""Internal vacuum mutual information on a periodic Z2 ladder and an XX ring.

All quantities are computed at zero external measurement (gamma = 0).
Entropies use natural logarithms. Run:  python3 probe.py
Outputs are written next to this file.
"""
from __future__ import annotations

import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import itertools
import json
import time
from pathlib import Path

import numpy as np
import scipy
import scipy.sparse as sp
import scipy.sparse.linalg as sla
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent
L_MAIN = 14
L_CHECK = (8, 10, 12, 14, 16)
J = 1.0
COUPLINGS = (0.5, 1.0, 1.5, 2.0, 3.0)
XX_J = 1.0
GAMMA = 0.0
SEED = 20261125
FIT_D = (2, 3, 4, 5)
LOCAL_FIT_D = (2, 3, 4)
TAU_SCALED = (0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 7.5, 10.0)

PAULI = [
    np.eye(2, dtype=complex),
    np.array([[0, 1], [1, 0]], dtype=complex),
    np.array([[0, -1j], [1j, 0]], dtype=complex),
    np.array([[1, 0], [0, -1]], dtype=complex),
]


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, np.ndarray):
        return clean(o.tolist())
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating, float)):
        v = float(o)
        return v if np.isfinite(v) else None
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, complex):
        return [o.real, o.imag]
    return o


def maxabs(a):
    if sp.issparse(a):
        return float(np.max(np.abs(a.data))) if a.nnz else 0.0
    a = np.asarray(a)
    return float(np.max(np.abs(a))) if a.size else 0.0


# ---------------------------------------------------------------------------
# Pauli operators: phase * X^x Z^z. Bit i labels site i.
# ---------------------------------------------------------------------------
ID = (0, 0, 1.0 + 0j)


def PX(i):
    return (1 << i, 0, 1.0 + 0j)


def PZ(i):
    return (0, 1 << i, 1.0 + 0j)


def mul(a, b):
    s = -1.0 if ((a[1] & b[0]).bit_count() & 1) else 1.0
    return (a[0] ^ b[0], a[1] ^ b[1], a[2] * b[2] * s)


def scale(a, c):
    return (a[0], a[1], a[2] * c)


def prod(ops):
    out = ID
    for o in ops:
        out = mul(out, o)
    return out


def PY(i):
    return scale(mul(PX(i), PZ(i)), 1j)


def anti(a, b):
    return ((a[0] & b[1]).bit_count() + (a[1] & b[0]).bit_count()) & 1


def key(a, L):
    return a[0] | (a[1] << L)


class Chain:
    def __init__(self, L):
        self.L = L
        self.D = 1 << L
        self.a = np.arange(self.D, dtype=np.int64)

    def apply(self, op, v):
        x, z, ph = op
        if z:
            sgn = 1 - 2 * (np.bitwise_count(np.uint64(0) | (self.a & z).astype(np.uint64)) & 1).astype(np.int8)
            v = sgn * v
        if x:
            v = v[self.a ^ x]
        return ph * v if ph != 1 else v

    def exp(self, op, v):
        return np.vdot(v, self.apply(op, v))

    def matrix(self, op):
        x, z, ph = op
        vals = np.ones(self.D, dtype=complex) * ph
        if z:
            vals *= 1 - 2 * (np.bitwise_count((self.a & z).astype(np.uint64)) & 1).astype(np.int8)
        return sp.csr_matrix((vals, (self.a ^ x, self.a)), shape=(self.D, self.D))


def tfim(L, g):
    """H = -J sum_i Z_i Z_{i+1} - g sum_i X_i, periodic, sigma^z basis."""
    c = Chain(L)
    a = c.a
    diag = np.zeros(c.D)
    rows, cols, data = [], [], []
    for i in range(L):
        j = (i + 1) % L
        diag -= J * (1 - 2 * (((a >> i) ^ (a >> j)) & 1))
        rows.append(a ^ (1 << i))
        cols.append(a)
        data.append(np.full(c.D, -g, dtype=float))
    rows.append(a); cols.append(a); data.append(diag)
    H = sp.csr_matrix(
        (np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
        shape=(c.D, c.D),
    )
    return H


def xx(L):
    """H_XX = -J_XX sum_i (X_i X_{i+1} + Y_i Y_{i+1}), periodic."""
    c = Chain(L)
    a = c.a
    rows, cols, data = [], [], []
    for i in range(L):
        j = (i + 1) % L
        bi = (a >> i) & 1
        bj = (a >> j) & 1
        m = bi != bj
        rows.append(a[m] ^ ((1 << i) | (1 << j)))
        cols.append(a[m])
        data.append(np.full(np.count_nonzero(m), -2.0 * XX_J))
    H = sp.csr_matrix(
        (np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
        shape=(c.D, c.D),
    )
    return H


def parity_basis(L, p):
    D = 1 << L
    s = np.array([u for u in range(D) if u < (u ^ (D - 1))], dtype=np.int64)
    t = s ^ (D - 1)
    k = np.arange(len(s))
    return sp.csr_matrix(
        (np.concatenate([np.full(len(s), 1 / np.sqrt(2)), np.full(len(s), p / np.sqrt(2))]),
         (np.concatenate([s, t]), np.concatenate([k, k]))),
        shape=(D, len(s)),
    )


def lowest(H, k=4):
    rng = np.random.default_rng(SEED)
    v0 = rng.normal(size=H.shape[0])
    if H.shape[0] <= 64:
        e, v = np.linalg.eigh(H.toarray())
        return e[:k], v[:, :k]
    e, v = sla.eigsh(H, k=k + 8, which="SA", tol=1e-13, v0=v0, ncv=min(H.shape[0], 80))
    o = np.argsort(e)[:k]
    return e[o], v[:, o]


def solve_tfim(L, g):
    H = tfim(L, g)
    sectors = {}
    for p in (+1, -1):
        P = parity_basis(L, p)
        Hp = (P.T @ H @ P).tocsr()
        e, v = lowest(Hp, k=4)
        sectors[p] = dict(e=e, v=P @ v)
    combined = []
    for p in (+1, -1):
        for n, e in enumerate(sectors[p]["e"]):
            combined.append((float(e), p, n))
    combined.sort()
    e0, p0, _ = combined[0]
    psi = np.asarray(sectors[p0]["v"][:, 0], dtype=float)
    psi /= np.linalg.norm(psi)
    return H, sectors, combined, psi


# ---------------------------------------------------------------------------
# Density matrices and general finite Pauli algebras
# ---------------------------------------------------------------------------
def entropy(rho):
    rho = (rho + rho.conj().T) / 2
    w = np.linalg.eigvalsh(rho)
    if w.min() < -1e-10:
        raise RuntimeError(f"Density matrix not positive: {w.min()}")
    w = w[w > 0]
    return float(-np.sum(w * np.log(w)))


def rdm(psi, L, sites):
    sites = list(sites)
    rest = [i for i in range(L) if i not in sites]
    axes = [L - 1 - i for i in sites + rest]
    t = np.transpose(np.asarray(psi).reshape([2] * L), axes)
    t = t.reshape(1 << len(sites), -1)
    return t @ t.conj().T


def mutual(psi, L, A, B):
    A, B = list(A), list(B)
    ra, rb, rab = rdm(psi, L, A), rdm(psi, L, B), rdm(psi, L, A + B)
    return entropy(ra) + entropy(rb) - entropy(rab), ra, rb, rab


def relative_entropy(rab, ra, rb):
    """S(rho_AB || rho_A x rho_B), evaluated on the support."""
    prod_r = np.kron(ra, rb)
    w, u = np.linalg.eigh((rab + rab.conj().T) / 2)
    wp, up = np.linalg.eigh((prod_r + prod_r.conj().T) / 2)
    s = 0.0
    for n in range(len(w)):
        if w[n] > 1e-300 and w[n] > 0:
            s += w[n] * np.log(w[n])
    # -Tr rho_AB log(rho_A x rho_B)
    diag = np.real(np.einsum("ij,ik,kj->j", up.conj(), rab, up))
    for n in range(len(wp)):
        if wp[n] > 1e-15:
            s -= diag[n] * np.log(wp[n])
    return float(s)


class Algebra:
    """Decompose a Pauli algebra into central sectors and logical qubits."""

    def __init__(self, generators, L):
        self.L = L
        self.generators = list(generators)
        group = {0: ID}
        frontier = [ID]
        while frontier:
            new = []
            for a in frontier:
                for g in self.generators:
                    b = mul(a, g)
                    k = key(b, L)
                    if k not in group:
                        group[k] = b
                        new.append(b)
                    elif abs(group[k][2] - b[2]) > 1e-10:
                        # Same binary operator with a different phase would imply
                        # a nontrivial scalar; record for diagnostics.
                        pass
            frontier = new
        self.group = group
        elems = list(group.values())

        def independent_basis(candidates, initial=()):
            basis = list(initial)
            piv = {}

            def reduce(v):
                while v:
                    p = v.bit_length() - 1
                    if p in piv:
                        v ^= piv[p]
                    else:
                        return v, p
                return 0, -1

            for b in basis:
                v = key(b, L)
                r, p = reduce(v)
                if r:
                    piv[p] = r
            out = []
            for cnd in candidates:
                r, p = reduce(key(cnd, L))
                if r:
                    piv[p] = r
                    out.append(cnd)
            return out

        self.rank = len(self.group).bit_length() - 1
        center_elems = [a for a in elems if all(anti(a, g) == 0 for g in self.generators)]
        self.center = independent_basis(center_elems)

        # Symplectic pairs. Work through the subspace that commutes with all
        # previously chosen logical operators.
        subspace = list(elems)
        self.pairs = []
        while True:
            chosen = None
            for a in subspace:
                if key(a, L) == 0:
                    continue
                for b in subspace:
                    if anti(a, b):
                        chosen = (a, b)
                        break
                if chosen:
                    break
            if chosen is None:
                break
            x, z = chosen
            # Make x and z Hermitian.
            x = hermitian(x)
            z = hermitian(z)
            self.pairs.append((x, z))
            subspace = [a for a in subspace if anti(a, x) == 0 and anti(a, z) == 0]

        self.center = [hermitian(c) for c in self.center]
        m, k = len(self.center), len(self.pairs)
        if m + 2 * k != self.rank:
            raise RuntimeError(f"Algebra decomposition failed: {m}, {k}, {self.rank}")

    def blocks(self, expect):
        """Return unnormalized blocks; expect(op) gives the state expectation."""
        m, k = len(self.center), len(self.pairs)
        logical = []
        for labels in itertools.product(range(4), repeat=k):
            op = ID
            mat = np.ones((1, 1), dtype=complex)
            for q, lab in enumerate(labels):
                x, z = self.pairs[q]
                y = scale(mul(x, z), 1j)
                op = mul(op, (ID, x, y, z)[lab])
                mat = np.kron(mat, PAULI[lab])
            logical.append((op, mat))

        central = []
        for bits in range(1 << m):
            op = ID
            for j in range(m):
                if (bits >> j) & 1:
                    op = mul(op, self.center[j])
            central.append(op)

        cache = {}
        table = np.zeros((1 << m, len(logical)), dtype=complex)
        for ci, c in enumerate(central):
            for li, (op, _) in enumerate(logical):
                table[ci, li] = expect(mul(c, op))

        out = []
        for signs in itertools.product((+1, -1), repeat=m):
            weights = np.ones(1 << m)
            for ci in range(1 << m):
                for j in range(m):
                    if (ci >> j) & 1:
                        weights[ci] *= signs[j]
            vals = weights @ table / (1 << m)
            rho = np.zeros((1 << k, 1 << k), dtype=complex)
            for li, (_, mat) in enumerate(logical):
                rho += vals[li] * mat
            rho /= (1 << k)
            out.append((signs, rho))
        return out

    def entropy(self, expect):
        return float(sum(entropy(r) for _, r in self.blocks(expect)))

    def describe(self):
        return dict(
            independent_generators=self.rank,
            center_generators=len(self.center),
            logical_qubits=len(self.pairs),
            algebra_dimension=1 << self.rank,
        )


def hermitian(a):
    # X^x Z^z has (X^x Z^z)^dagger = (-1)^{x.z} X^x Z^z.
    # Normalize phase so that the operator is Hermitian.
    odd = (a[0] & a[1]).bit_count() & 1
    sq = mul(a, a)
    # a^2 = +/-1 for a unitary Pauli with phase +/-1, +/-i.
    if abs(sq[2] - 1) < 1e-9:
        return a
    if abs(sq[2] + 1) < 1e-9:
        return scale(a, 1j)
    raise RuntimeError("Unexpected Pauli square")


def algebra_mi(c, psi, gensA, gensB):
    A = Algebra(gensA, c.L)
    B = Algebra(gensB, c.L)
    AB = Algebra(list(gensA) + list(gensB), c.L)
    commuting = all(anti(a, b) == 0 for a in gensA for b in gensB)
    tensor = bool(commuting and AB.rank == A.rank + B.rank)
    if not tensor:
        return dict(valid_tensor_product=False, commuting=bool(commuting),
                    rank_A=A.rank, rank_B=B.rank, rank_AB=AB.rank)
    cache = {}

    def expect(op):
        k = (op[0], op[1])
        if k not in cache:
            cache[k] = c.exp((op[0], op[1], 1.0 + 0j), psi)
        return op[2] * cache[k]

    sa, sb, sab = A.entropy(expect), B.entropy(expect), AB.entropy(expect)
    return dict(valid_tensor_product=True, I=sa + sb - sab,
                S_A=sa, S_B=sb, S_AB=sab)


# ---------------------------------------------------------------------------
# Explicit link-lattice cross-check
# ---------------------------------------------------------------------------
def lattice(L, periodic=True):
    links = ([("b", i) for i in range(L)] + [("t", i) for i in range(L)]
             + [("r", i) for i in range(L if periodic else L + 1)])
    idx = {l: k for k, l in enumerate(links)}
    verts = [(s, i) for s in (0, 1) for i in range(L if periodic else L + 1)]
    ends = {}
    for l in links:
        s, i = l
        j = (i + 1) % L if periodic else i + 1
        ends[l] = ((0, i), (0, j)) if s == "b" else ((1, i), (1, j)) if s == "t" else ((0, i), (1, i))
    gauss = {v: sum(1 << idx[l] for l in links if v in ends[l]) for v in verts}
    plaq = []
    for i in range(L):
        j = (i + 1) % L if periodic else i + 1
        plaq.append([("b", i), ("t", i), ("r", i), ("r", j)])
    return dict(L=L, periodic=periodic, links=links, idx=idx, verts=verts, gauss=gauss, plaq=plaq)


def lmask(lat, ls):
    out = 0
    for l in ls:
        out |= 1 << lat["idx"][l]
    return out


def link_op(lat, xs=(), zs=()):
    n = len(lat["links"])
    N = 1 << n
    a = np.arange(N, dtype=np.int64)
    mx, mz = lmask(lat, xs), lmask(lat, zs)
    signs = 1.0 - 2.0 * (np.bitwise_count((a & mz).astype(np.uint64)) & 1).astype(np.int8)
    return sp.csr_matrix((signs, (a ^ mx, a)), shape=(N, N))


def magnetic_physical(lat, charges=None):
    """Orbit basis obtained by applying the Gauss-law projector in the Z basis."""
    n = len(lat["links"])
    N = 1 << n
    charges = charges or {}
    group = {0: 1}
    for v in lat["verts"]:
        G = lat["gauss"][v]
        eta = charges.get(v, 1)
        new = dict(group)
        for h, sgn in group.items():
            kk, val = h ^ G, sgn * eta
            if kk in new and new[kk] != val:
                raise RuntimeError("Inconsistent charges")
            new[kk] = val
        group = new
    gh = np.array(list(group), dtype=np.int64)
    gs = np.array(list(group.values()), dtype=float)
    seen = np.zeros(N, dtype=bool)
    rows, cols, vals = [], [], []
    k = 0
    for c0 in range(N):
        if seen[c0]:
            continue
        vec = {}
        bad = False
        for o, sgn in zip(gh ^ c0, gs):
            o = int(o)
            if o in vec and vec[o] != sgn:
                bad = True
            vec[o] = sgn
        for o in vec:
            seen[o] = True
        if bad:
            continue
        norm = np.sqrt(len(vec))
        for o, sgn in vec.items():
            rows.append(o); cols.append(k); vals.append(sgn / norm)
        k += 1
    V = sp.csr_matrix((vals, (rows, cols)), shape=(N, k))
    return V, group


def apply_gauss_projector(lat, M, charges=None):
    """Apply prod_v (1 + eta_v G_v)/2 directly to columns in the full link space."""
    charges = charges or {}
    M = M.copy().tocsr()
    n = len(lat["links"])
    N = 1 << n
    a = np.arange(N)
    for v in lat["verts"]:
        G = lat["gauss"][v]
        eta = charges.get(v, 1)
        M = 0.5 * (M + eta * M[a ^ G, :])
    M.eliminate_zeros()
    return M


def periodic_map(L, p):
    """Map parity-p dual spins to the periodic ladder with W_bottom=W_top=+1.

    p=+1: charge-free Gauss law.
    p=-1: static Z2 charges at the two ends of rung 0.
    """
    lat = lattice(L, True)
    charges = {} if p == 1 else {(0, 0): -1, (1, 0): -1}
    V, group = magnetic_physical(lat, charges)
    D = 1 << L
    signed = {0: (0, 1.0)}
    queue = [0]
    consistency = 0.0
    while queue:
        u = queue.pop()
        c0, sgn = signed[u]
        for i in range(L):
            w = u ^ (1 << i)
            cw = c0 ^ (1 << lat["idx"][("r", i)])
            if w not in signed:
                signed[w] = (cw, sgn)
                queue.append(w)

    M = np.zeros((V.shape[1], D))
    for u, (c0, sgn) in signed.items():
        M[:, u] = sgn * V.getrow(c0).toarray().ravel() * np.sqrt(len(group))
    P = parity_basis(L, p)
    W = M @ P.toarray() / np.sqrt(2)

    # Verify consistency of every electric flip, including the charged sector.
    for i in range(L):
        Efull = V.T @ link_op(lat, xs=[("r", i)]) @ V
        flip = np.arange(D) ^ (1 << i)
        consistency = max(consistency, maxabs(Efull @ M - M[:, flip]))
    return lat, V, P, W, charges, consistency


def restrict(V, op):
    return (V.T @ op @ V).tocsr()


def crosscheck():
    L = 4
    c = Chain(L)
    result = {"L": L, "sectors": {}, "full_kogut_susskind": {}, "open_ladder": {}}
    maps = {}
    max_eig = 0.0

    for p in (+1, -1):
        lat, V, P, W, charges, consistency = periodic_map(L, p)
        N = V.shape[0]
        # Check the projector itself on a deterministic set of full-space vectors.
        rng = np.random.default_rng(SEED + (p == -1))
        test = sp.csr_matrix(rng.normal(size=(N, 3)))
        projected = apply_gauss_projector(lat, test, charges)
        proj_res = maxabs(projected - V @ (V.T @ test))
        proj_idem = maxabs(apply_gauss_projector(lat, projected, charges) - projected)

        Bl = [restrict(V, link_op(lat, zs=lat["plaq"][i])) for i in range(L)]
        El = [restrict(V, link_op(lat, xs=[("r", i)])) for i in range(L)]
        Bd = [mul(PZ(i), PZ((i + 1) % L)) for i in range(L)]
        Ed = [PX(i) for i in range(L)]

        inter = 0.0
        for i in range(L):
            bd = P.T @ c.matrix(Bd[i]) @ P
            ed = P.T @ c.matrix(Ed[i]) @ P
            inter = max(inter, maxabs(Bl[i] @ W - W @ bd.toarray()),
                        maxabs(El[i] @ W - W @ ed.toarray()))

        gauss_res = 0.0
        for v in lat["verts"]:
            G = link_op(lat, xs=[l for l in lat["links"]
                                if (lat["gauss"][v] >> lat["idx"][l]) & 1])
            eta = charges.get(v, 1)
            gauss_res = max(gauss_res, maxabs(G @ V - eta * V))

        Wb = restrict(V, link_op(lat, zs=[("b", i) for i in range(L)]))
        Wt = restrict(V, link_op(lat, zs=[("t", i) for i in range(L)]))
        hol_res = max(maxabs(Wb @ W - W), maxabs(Wt @ W - W))

        # Dimension of the full subspace with these holonomies.
        Id = np.eye(V.shape[1])
        hol_dim = int(round(np.trace((Id + Wb.toarray()) @ (Id + Wt.toarray()) / 4)))

        sec = dict(
            description=("charge-free Gauss law" if p == 1 else
                         "static Z2 charges at bottom and top vertices of rung 0"),
            full_link_dimension=N,
            gauss_projected_dimension=V.shape[1],
            fixed_holonomy_dimension=hol_dim,
            dual_parity_dimension=P.shape[1],
            isometry_residual=maxabs(W.T @ W - np.eye(W.shape[1])),
            gauss_law_residual=gauss_res,
            projector_residual=proj_res,
            projector_idempotence_residual=proj_idem,
            holonomy_residual=hol_res,
            electric_propagation_residual=consistency,
            operator_intertwining_residual=inter,
            couplings={},
        )
        for g in COUPLINGS:
            Hl = (-J * sum(Bl) - g * sum(El)).toarray()
            Hd = tfim(L, g)
            Hdp = (P.T @ Hd @ P).toarray()
            # Diagonalize the link Hamiltonian within the holonomy sector,
            # defined independently through the holonomy projectors.
            proj = ((Id + Wb.toarray()) / 2) @ ((Id + Wt.toarray()) / 2)
            pw, pv = np.linalg.eigh(proj)
            basis = pv[:, pw > 0.5]
            el = np.linalg.eigvalsh(basis.T @ Hl @ basis)
            ed = np.linalg.eigvalsh(Hdp)
            diff = float(np.max(np.abs(el - ed)))
            max_eig = max(max_eig, diff)
            sec["couplings"][str(g)] = dict(
                max_eigenvalue_difference=diff,
                hamiltonian_intertwining_residual=maxabs(Hl @ W - W @ Hdp),
                link_energies=el,
                dual_energies=ed,
            )
        result["sectors"][str(p)] = sec
        maps[p] = (lat, V, P, W, Bl, El)

    # Compare ground-state reduced density matrices and mutual information.
    # The even-parity ground state lies entirely in the charge-free sector.
    state_checks = {}
    lat, V, P, W, Bl, El = maps[+1]
    for g in COUPLINGS:
        H, sectors, combined, psi = solve_tfim(L, g)
        pd = P.T @ psi
        phil = W @ pd
        Hl = (-J * sum(Bl) - g * sum(El)).toarray()
        # Independent link-space ground state in the selected holonomy sector.
        Wb = restrict(V, link_op(lat, zs=[("b", i) for i in range(L)])).toarray()
        Wt = restrict(V, link_op(lat, zs=[("t", i) for i in range(L)])).toarray()
        Id = np.eye(V.shape[1])
        penalty = 100 * (2 * Id - Wb - Wt)
        ee, vv = np.linalg.eigh(Hl + penalty)
        ground_link = vv[:, 0]
        overlap = float(abs(np.vdot(ground_link, phil)))

        rows = []
        for d in range(1, L // 2 + 1):
            # Reconstruct dual reduced density matrices from link observables.
            # Z_0 Z_d maps to the Wilson string; single Z_i has zero expectation
            # in a parity eigenstate. Map parity-even products only.
            def mapped(op):
                return map_even_pauli(lat, V, op, L)

            def link_expect(op):
                if parity_odd(op):
                    return 0.0j
                Mop = mapped(op)
                return np.vdot(ground_link, Mop @ ground_link)

            def reconstruct(sites):
                rho = np.zeros((1 << len(sites),) * 2, dtype=complex)
                for labels in itertools.product(range(4), repeat=len(sites)):
                    op = ID
                    mat = np.ones((1, 1), dtype=complex)
                    for s, lab in zip(sites, labels):
                        op = mul(op, (ID, PX(s), PY(s), PZ(s))[lab])
                        mat = np.kron(mat, PAULI[lab])
                    rho += link_expect(op) * mat
                return rho / (1 << len(sites))

            I, ra, rb, rab = mutual(psi, L, [0], [d])
            la, lb, lab = reconstruct([0]), reconstruct([d]), reconstruct([0, d])
            Il = entropy(la) + entropy(lb) - entropy(lab)

            # Strictly local algebra with a nontrivial center.
            def local_link_expect(op, d=d):
                return link_expect(op)

            ga = local_generators(0, L)
            gb = local_generators(d, L)
            loc = algebra_mi(c, psi, ga, gb)
            loc_link = None
            if loc["valid_tensor_product"]:
                AA, BB, AB = Algebra(ga, L), Algebra(gb, L), Algebra(ga + gb, L)
                loc_link = (AA.entropy(local_link_expect) + BB.entropy(local_link_expect)
                            - AB.entropy(local_link_expect))

            rows.append(dict(
                d=d,
                dual_I=I,
                link_I=Il,
                density_matrix_residual=max(maxabs(ra - la), maxabs(rb - lb), maxabs(rab - lab)),
                local_I=loc.get("I"),
                local_link_I=loc_link,
                local_I_residual=(abs(loc["I"] - loc_link) if loc_link is not None else None),
            ))
        state_checks[str(g)] = dict(ground_state_overlap=overlap, rows=rows)
    result["state_comparison"] = state_checks

    # Full isotropic Kogut-Susskind Hamiltonian, including every link.
    # Electric basis makes K and Gauss's law diagonal.
    for periodic in (True, False):
        lat2 = lattice(L, periodic)
        n = len(lat2["links"])
        N = 1 << n
        a = np.arange(N, dtype=np.int64)

        def bits_parity(arr):
            return (np.bitwise_count(np.asarray(arr, dtype=np.uint64)) & 1).astype(np.int8)

        good = np.ones(N, dtype=bool)
        for v in lat2["verts"]:
            good &= bits_parity(a & lat2["gauss"][v]) == 0
        states = a[good]
        lookup = -np.ones(N, dtype=np.int64)
        lookup[states] = np.arange(len(states))
        dim = len(states)

        def ex(ls):
            m = lmask(lat2, ls)
            return sp.diags(1.0 - 2.0 * bits_parity(states & m)).tocsr()

        def ez(ls):
            m = lmask(lat2, ls)
            return sp.csr_matrix((np.ones(dim), (lookup[states ^ m], np.arange(dim))),
                                 shape=(dim, dim))

        B = [ez(lat2["plaq"][i]) for i in range(L)]
        # tau^x_i = B_i ; tau^z_i = X_{b_i}.
        # Build an isometry in the eigenbasis of tau^z (electric bottom fields).
        Ks = (+1, -1) if periodic else (None,)
        for K in Ks:
            if periodic:
                kval = (ex([("t", 0), ("b", 0)])).diagonal()
                sel = np.flatnonzero(np.isclose(kval, K))
            else:
                sel = np.arange(dim)

            # Columns indexed by dual basis: bit i = 1 <=> tau^z_i = -1.
            cols = np.zeros(1 << L, dtype=np.int64)
            found = np.zeros(1 << L, dtype=bool)
            for sidx in sel:
                u = 0
                for i in range(L):
                    if (int(states[sidx]) >> lat2["idx"][("b", i)]) & 1:
                        u |= 1 << i
                cols[u] = sidx
                found[u] = True
            if not found.all() or len(sel) != (1 << L):
                raise RuntimeError("Electric-basis mapping is not bijective")
            W2 = sp.csr_matrix((np.ones(1 << L), (cols, np.arange(1 << L))),
                               shape=(dim, 1 << L))

            mapping_res = 0.0
            for i in range(L):
                mapping_res = max(
                    mapping_res,
                    maxabs(B[i] @ W2 - W2 @ c.matrix(PX(i))),
                    maxabs(ex([("b", i)]) @ W2 - W2 @ c.matrix(PZ(i))),
                )

            out = dict(physical_dimension=dim, mapped_dimension=1 << L,
                       operator_mapping_residual=mapping_res, couplings={})
            for g in COUPLINGS:
                Hks = -J * sum(B) - g * sum(ex([l]) for l in lat2["links"])
                Hr = -J * sum(B) - g * sum(
                    ex([("r", i)]) for i in range(L if periodic else L + 1)
                    if periodic or i != 0 and i != L
                )
                if periodic:
                    Hdual = -J * sum(c.matrix(PX(i)) for i in range(L))
                    Hdual = Hdual - g * sum(c.matrix(mul(PZ(i), PZ((i + 1) % L))) for i in range(L))
                    Hdual = Hdual - g * (1 + K) * sum(c.matrix(PZ(i)) for i in range(L))
                    Hrdual = -J * sum(c.matrix(PX(i)) for i in range(L))
                    Hrdual = Hrdual - g * sum(c.matrix(mul(PZ(i), PZ((i + 1) % L))) for i in range(L))
                else:
                    Hdual = -J * sum(c.matrix(PX(i)) for i in range(L))
                    Hdual = Hdual - g * sum(c.matrix(mul(PZ(i), PZ(i + 1))) for i in range(L - 1))
                    Hdual = Hdual - 2 * g * sum(c.matrix(PZ(i)) for i in range(L))
                    Hdual = Hdual - g * (c.matrix(PZ(0)) + c.matrix(PZ(L - 1)))
                    Hrdual = -J * sum(c.matrix(PX(i)) for i in range(L))
                    Hrdual = Hrdual - g * sum(c.matrix(mul(PZ(i), PZ(i + 1))) for i in range(L - 1))

                e_ks = np.linalg.eigvalsh(Hks.toarray()[np.ix_(sel, sel)])
                e_du = np.linalg.eigvalsh(Hdual.toarray())
                e_r = np.linalg.eigvalsh(Hr.toarray()[np.ix_(sel, sel)])
                e_rd = np.linalg.eigvalsh(Hrdual.toarray())
                e_all = np.linalg.eigvalsh(Hks.toarray())
                diff = float(max(np.max(np.abs(e_ks - e_du)), np.max(np.abs(e_r - e_rd))))
                max_eig = max(max_eig, diff)
                out["couplings"][str(g)] = dict(
                    max_eigenvalue_difference=diff,
                    ks_intertwining_residual=maxabs(Hks @ W2 - W2 @ Hdual),
                    rung_intertwining_residual=maxabs(Hr @ W2 - W2 @ Hrdual),
                    ks_ground_energy=float(e_ks[0]),
                    ks_global_ground_energy=float(e_all[0]),
                    ks_gap=float(e_ks[1] - e_ks[0]),
                )

            if periodic:
                # Maximal gauge-invariant algebra supported on each plaquette's
                # four links, evaluated in this K sector.
                g = 2.0
                Hks = (-J * sum(B) - g * sum(ex([("r", i)]) for i in range(L))).toarray()
                hs = Hks[np.ix_(sel, sel)]
                ev, evec = np.linalg.eigh(hs)
                vec = evec[:, 0]
                full_vec = np.zeros(dim); full_vec[sel] = vec; psi_d = np.asarray(W2.T @ full_vec).ravel()

                def maxgens(i, K=K):
                    # In tau representation (tau^z diagonal here):
                    # B_i = tau^x_i, X_bi = tau^z_i, X_ti = K tau^z_i,
                    # X_ri = tau^z_{i-1} tau^z_i.
                    return [
                        PX(i),
                        PZ(i),
                        scale(PZ(i), float(K)),
                        mul(PZ((i - 1) % L), PZ(i)),
                        mul(PZ(i), PZ((i + 1) % L)),
                    ]

                algA = Algebra(maxgens(0), L)
                algB = Algebra(maxgens(2), L)
                algAB = Algebra(maxgens(0) + maxgens(2), L)
                mi = algebra_mi(c, psi_d, maxgens(0), maxgens(2))

                # Verify the represented generators against explicit link operators.
                actual = [
                    B[0],
                    ex([("b", 0)]),
                    ex([("t", 0)]),
                    ex([("r", 0)]),
                    ex([("r", 1)]),
                ]
                gen_res = max(maxabs(op @ W2 - W2 @ c.matrix(gen))
                              for op, gen in zip(actual, maxgens(0)))

                # Check whether the joint algebra has relations invisible at the
                # level of binary Pauli vectors, by testing linear independence
                # of all group elements on the mapped space.
                elems = list(algAB.group.values())
                mats = np.array([c.matrix(o).toarray().ravel() for o in elems])
                linear_rank = int(np.linalg.matrix_rank(mats, tol=1e-9))

                out["maximal_local_algebra"] = dict(
                    g=g, d=2,
                    A=algA.describe(), B=algB.describe(), AB=algAB.describe(),
                    joint_linear_rank=linear_rank,
                    joint_group_elements=len(elems),
                    generator_mapping_residual=gen_res,
                    mutual_information=mi,
                    note=("At d=2 the two maximal plaquette algebras share a central "
                          "operator after Gauss's law is imposed; tensor-product mutual "
                          "information is therefore not assigned." if not mi["valid_tensor_product"]
                          else ""),
                )
                result["full_kogut_susskind"][f"K={K:+d}"] = out
            else:
                result["open_ladder"] = out

    result["max_eigenvalue_difference"] = max_eig
    return result


def parity_odd(op):
    # Z and Y flip the global X parity; count the number of Z components.
    return bool(op[1].bit_count() & 1)


def map_even_pauli(lat, V, op, L):
    """Express a parity-even dual Pauli through periodic-ladder operators."""
    x, z, ph = op
    if parity_odd(op):
        raise ValueError("Parity-odd operator")
    # Write op = ph * X^x Z^z.
    # Z^z = product of Wilson strings. Since z has even weight, pair successive
    # flipped positions.
    zs = [i for i in range(L) if (z >> i) & 1]
    zlinks = 0
    for a, b in zip(zs[0::2], zs[1::2]):
        for j in range(a, b):
            zlinks ^= lmask(lat, lat["plaq"][j])
    xs = [("r", i) for i in range(L) if (x >> i) & 1]
    zls = [l for l in lat["links"] if (zlinks >> lat["idx"][l]) & 1]
    return ph * restrict(V, link_op(lat, xs=xs, zs=zls))


def local_generators(i, L):
    """Local gauge-invariant algebra generated by B_i and its two rung fields."""
    i %= L
    return [
        mul(PZ(i), PZ((i + 1) % L)),  # B_i
        PX(i),                        # X_{r_i}
        PX((i + 1) % L),              # X_{r_{i+1}}
    ]


# ---------------------------------------------------------------------------
# Euclidean-time evolution
# ---------------------------------------------------------------------------
def euclidean(c, H, E0, psi, op, taus):
    """Krylov evaluation of <op(tau) op(0)>_c and its logarithmic derivative."""
    v = np.asarray(c.apply(op, psi))
    mean = c.exp(op, psi)
    v = v - mean * psi
    v = np.real_if_close(v)
    norm0 = np.linalg.norm(v)
    if norm0 < 1e-15:
        return [dict(tau=float(t), C=0.0, effective_gap=None) for t in taus]

    # Full reorthogonalized Lanczos. 160 steps are sufficient for the time
    # ranges used here; convergence is checked against dense spectra below.
    nsteps = min(160, H.shape[0])
    Q = np.zeros((nsteps, H.shape[0]), dtype=float)
    alpha = np.zeros(nsteps)
    beta = np.zeros(nsteps)
    Q[0] = np.asarray(v, dtype=float) / norm0
    used = nsteps
    for j in range(nsteps):
        w = H @ Q[j] - E0 * Q[j]
        alpha[j] = np.dot(Q[j], w)
        w -= alpha[j] * Q[j]
        if j > 0:
            w -= beta[j - 1] * Q[j - 1]
        # Twice is enough reorthogonalization.
        w -= Q[:j + 1].T @ (Q[:j + 1] @ w)
        w -= Q[:j + 1].T @ (Q[:j + 1] @ w)
        b = np.linalg.norm(w)
        if b < 1e-12 or j == nsteps - 1:
            used = j + 1
            break
        beta[j] = b
        Q[j + 1] = w / b

    T = np.diag(alpha[:used]) + np.diag(beta[:used - 1], 1) + np.diag(beta[:used - 1], -1)
    ev, U = np.linalg.eigh(T)
    weights = norm0 ** 2 * U[0, :] ** 2
    out = []
    for t in taus:
        # Shift by the minimum Ritz value for stability is unnecessary here:
        # all relevant Ritz values are nonnegative up to roundoff.
        vals = weights * np.exp(-t * ev)
        C = float(np.sum(vals))
        deriv = float(np.sum(ev * vals))
        out.append(dict(tau=float(t), C=C,
                        effective_gap=(deriv / C if C > 0 else None)))
    return out


def euclidean_dense_check():
    L = 8
    c = Chain(L)
    max_c = 0.0
    max_m = 0.0
    for name, g in [("tfim", 0.5), ("tfim", 1.0), ("tfim", 2.0), ("xx", None)]:
        if name == "tfim":
            H, _, _, psi = solve_tfim(L, g)
        else:
            H = xx(L)
            e, v = lowest(H, 3)
            psi = v[:, 0]
        E, V = np.linalg.eigh(H.toarray())
        for op in (PZ(0), PX(0), mul(PZ(0), PZ(1))):
            vec = c.apply(op, psi)
            amp = np.abs(V.T @ vec) ** 2
            amp[0] = 0.0
            taus = [0.0, 0.5, 1.0, 2.0, 4.0]
            got = euclidean(c, H, E[0], psi, op, taus)
            for row in got:
                t = row["tau"]
                vals = amp * np.exp(-t * (E - E[0]))
                C = vals.sum()
                m = np.sum((E - E[0]) * vals) / C
                max_c = max(max_c, abs(C - row["C"]))
                max_m = max(max_m, abs(m - row["effective_gap"]))
    return dict(L=L, max_correlator_difference=float(max_c),
                max_effective_gap_difference=float(max_m))


# ---------------------------------------------------------------------------
# Fits
# ---------------------------------------------------------------------------
def linear_fit(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if len(x) < 2 or np.any(~np.isfinite(y)):
        return None
    coef = np.polyfit(x, y, 1)
    pred = np.polyval(coef, x)
    ss = np.sum((y - y.mean()) ** 2)
    r2 = 1 - np.sum((y - pred) ** 2) / ss if ss > 0 else 1.0
    return dict(slope=float(coef[0]), intercept=float(coef[1]),
                r_squared=float(r2),
                rmse=float(np.sqrt(np.mean((y - pred) ** 2))))


def fit_series(rows, getter, window, L):
    ds, ys = [], []
    for row in rows:
        y = getter(row)
        if row["d"] in window and y is not None and abs(y) > 0:
            ds.append(row["d"])
            ys.append(abs(y))
    if len(ds) < 2:
        return None
    ds = np.array(ds, dtype=float)
    ys = np.array(ys, dtype=float)
    ex = linear_fit(ds, np.log(ys))
    chord = L / np.pi * np.sin(np.pi * ds / L)
    pw = linear_fit(np.log(ds), np.log(ys))
    pc = linear_fit(np.log(chord), np.log(ys))

    # Symmetric periodic exponential: A [exp(-m d) + exp(-m (L-d))].
    periodic = None
    try:
        def f(d, logA, m):
            return logA + np.logaddexp(-m * d, -m * (L - d))
        p0 = [ex["intercept"], max(1e-3, -ex["slope"])]
        popt, _ = curve_fit(f, ds, np.log(ys), p0=p0,
                            bounds=([-np.inf, 1e-8], [np.inf, 100]), maxfev=20000)
        residual = np.log(ys) - f(ds, *popt)
        periodic = dict(rate=float(popt[1]), amplitude=float(np.exp(popt[0])),
                        log_rmse=float(np.sqrt(np.mean(residual ** 2))))
    except Exception:
        periodic = None

    return dict(
        distances=ds.astype(int).tolist(),
        exponential_rate=float(-ex["slope"]),
        exponential_r_squared=ex["r_squared"],
        exponential_log_rmse=ex["rmse"],
        power_exponent=float(-pw["slope"]),
        power_log_rmse=pw["rmse"],
        chord_power_exponent=float(-pc["slope"]),
        chord_power_log_rmse=pc["rmse"],
        periodic_exponential=periodic,
    )


def connected(c, psi, a, b):
    va = c.exp(a, psi)
    vb = c.exp(b, psi)
    vab = c.exp(mul(a, b), psi)
    return float(np.real(vab - va * vb))


def wvhc(I, corr):
    rhs = float(abs(corr) ** 2 / 2.0)  # all tested operators are Pauli strings, norm 1
    if abs(corr) < 1e-12:
        # Still enforce the inequality for correlators that vanish by symmetry.
        if not I >= rhs:
            raise RuntimeError(f"WVHC violation for near-zero correlator: I={I}, C={corr}")
        return dict(C=float(corr), rhs=rhs, ratio=None,
                    status="correlator below 1e-12 roundoff threshold; ratio omitted")
    return dict(C=float(corr), rhs=rhs, ratio=float(I / rhs), status="checked")


def analyze(L, model, g=None, detailed=True):
    c = Chain(L)
    if model == "z2":
        H, sectors, combined, psi = solve_tfim(L, g)
        E0 = combined[0][0]
        spectrum = [dict(energy=e, excitation=e - E0, parity=p) for e, p, n in combined[:8]]
        ee = sectors[+1]["e"]
        eo = sectors[-1]["e"]
        info = dict(
            model="Z2 ladder / dual TFIM",
            L=L, J=J, g=g, gamma=GAMMA,
            E0=E0,
            Delta0=combined[1][0] - E0,
            ground_parity=combined[0][1],
            first_excited_parity=combined[1][1],
            gap_sector=("full 2^L dual space: union of even and odd global parity sectors; "
                        "even = charge-free periodic ladder with Q=+1; "
                        "odd = periodic ladder with a static-charge pair and Q=+1"),
            even_sector_gap=float(ee[1] - ee[0]),
            odd_sector_gap=float(eo[1] - eo[0]),
            odd_minus_even_ground=float(eo[0] - ee[0]),
            E2_minus_E0=combined[2][0] - E0,
            low_spectrum=spectrum,
            Delta_infinite=float(2 * abs(g - J)),
            xi_inverse_exact=float(abs(np.log(g / J))),
            velocity=float(2 * np.sqrt(g * J)),
        )
        delta = info["Delta_infinite"]
        vel = info["velocity"]
        info["Delta_over_velocity"] = float(delta / vel)
        info["dispersion_converted_infinite"] = float(np.arccosh(1 + delta ** 2 / (2 * vel ** 2)))
        info["dispersion_converted_finite_gap"] = float(
            np.arccosh(1 + info["Delta0"] ** 2 / (2 * vel ** 2)))
        info["xi_inverse_local_energy"] = float(2 * abs(np.log(g / J)))
    else:
        H = xx(L)
        e, v = lowest(H, k=5)
        psi = v[:, 0]
        E0 = float(e[0])
        # Magnetization sum_i Z_i.
        mz = np.zeros(c.D)
        for i in range(L):
            mz += 1 - 2 * ((c.a >> i) & 1)
        spectrum = []
        for n in range(len(e)):
            prob = np.abs(v[:, n]) ** 2
            weights = {str(int(m)): float(prob[mz == m].sum())
                       for m in np.unique(mz) if prob[mz == m].sum() > 1e-8}
            spectrum.append(dict(energy=float(e[n]), excitation=float(e[n] - e[0]),
                                 magnetization=float(prob @ mz),
                                 magnetization_weights=weights))
        info = dict(
            model="XX chain",
            L=L, J_XX=XX_J, gamma=GAMMA,
            E0=E0,
            Delta0=float(e[1] - e[0]),
            gap_sector="full 2^L XX Hilbert space; ground state has zero total magnetization",
            low_spectrum=spectrum,
            Delta_infinite=0.0,
            xi_inverse_exact=0.0,
            velocity=float(4 * XX_J),
        )

    info["ground_residual"] = float(np.linalg.norm(H @ psi - E0 * psi))

    rows = []
    for d in range(1, L // 2 + 1):
        I, ra, rb, rab = mutual(psi, L, [0], [d])
        opsA = {"X": PX(0), "Y": PY(0), "Z": PZ(0)}
        opsB = {"X": PX(d), "Y": PY(d), "Z": PZ(d)}
        bounds = {}
        for na, a in opsA.items():
            for nb, b in opsB.items():
                bounds[na + nb] = wvhc(I, connected(c, psi, a, b))

        BA = mul(PZ(0), PZ(1))
        BB = mul(PZ(d), PZ((d + 1) % L))
        EA, EB = PX(0), PX(d)
        loc = algebra_mi(c, psi, local_generators(0, L), local_generators(d, L))
        local_bounds = {}
        if loc["valid_tensor_product"]:
            la = {"B": BA, "E": EA,
                  "E_next": PX(1),
                  "BE": scale(mul(BA, EA), 1j)}
            lb = {"B": BB, "E": EB,
                  "E_next": PX((d + 1) % L),
                  "BE": scale(mul(BB, EB), 1j)}
            for na, a in la.items():
                for nb, b in lb.items():
                    local_bounds[na + "_" + nb] = wvhc(loc["I"], connected(c, psi, a, b))

        # Classical mutual information of the two plaquette-flux measurements.
        cb = connected(c, psi, BA, BB)
        ma, mb = float(np.real(c.exp(BA, psi))), float(np.real(c.exp(BB, psi)))
        joint = cb + ma * mb
        probs = {}
        for sa, sb in itertools.product((+1, -1), repeat=2):
            probs[(sa, sb)] = (1 + sa * ma + sb * mb + sa * sb * joint) / 4
        Iclass = 0.0
        for (sa, sb), pab in probs.items():
            pa = (1 + sa * ma) / 2
            pb = (1 + sb * mb) / 2
            q = pa * pb
            delta = sa * sb * cb / 4
            if q + delta > 0:
                u = delta / q
                # (1+u) log(1+u) - u; the linear terms cancel exactly in the sum.
                if abs(u) < 0.05:
                    f = sum(((-1) ** n) * u ** n / (n * (n - 1)) for n in range(2, 14))
                else:
                    f = (1 + u) * np.log1p(u) - u
                Iclass += q * f

        row = dict(
            d=d,
            I=float(I),
            I_relative_entropy=relative_entropy(rab, ra, rb),
            S_A=entropy(ra), S_B=entropy(rb), S_AB=entropy(rab),
            correlators={k: v["C"] for k, v in bounds.items()},
            wvhc=bounds,
            C_BB=cb,
            C_EE=connected(c, psi, EA, EB),
            local_algebra=loc,
            local_wvhc=local_bounds,
            classical_plaquette=dict(
                I=float(Iclass),
                wvhc=wvhc(float(Iclass), cb),
            ),
        )
        if detailed:
            row["rho_A"] = complex_matrix(ra)
            row["rho_B"] = complex_matrix(rb)
            row["rho_AB"] = complex_matrix(rab)

        if d >= 2:
            I2, a2, b2, ab2 = mutual(psi, L, [0, 1], [d, d + 1])
            row["two_site"] = dict(A=[0, 1], B=[d, d + 1], I=float(I2))
        rows.append(row)

    for n in range(len(rows) - 1):
        r0, r1 = rows[n], rows[n + 1]
        r0["m_MI_local_slope"] = float(-0.5 * np.log(r1["I"] / r0["I"]))
        for label in ("Z", "X", "Y"):
            a, b = r0["correlators"][label * 2], r1["correlators"][label * 2]
            r0[f"m_C_{label}_local_slope"] = (
                float(-np.log(abs(b / a))) if a != 0 and b != 0 else None)
        for label in ("BB", "EE"):
            a, b = r0["C_" + label], r1["C_" + label]
            r0[f"m_C_{label}_local_slope"] = (
                float(-np.log(abs(b / a))) if a != 0 and b != 0 else None)
        if r0["local_algebra"]["valid_tensor_product"] and r1["local_algebra"]["valid_tensor_product"]:
            r0["m_MI_strict_local_slope"] = float(
                -0.5 * np.log(r1["local_algebra"]["I"] / r0["local_algebra"]["I"]))

    info["spatial"] = rows

    primary_op = "ZZ" if model == "z2" else "XX"
    fits = dict(
        I=fit_series(rows, lambda r: r["I"], FIT_D, L),
        C_primary=fit_series(rows, lambda r: r["correlators"][primary_op], FIT_D, L),
        C_ZZ=fit_series(rows, lambda r: r["correlators"]["ZZ"], FIT_D, L),
        C_XX=fit_series(rows, lambda r: r["correlators"]["XX"], FIT_D, L),
        C_YY=fit_series(rows, lambda r: r["correlators"]["YY"], FIT_D, L),
        C_BB=fit_series(rows, lambda r: r["C_BB"], LOCAL_FIT_D, L),
        C_EE=fit_series(rows, lambda r: r["C_EE"], LOCAL_FIT_D, L),
        I_strict_local=fit_series(rows, lambda r: r["local_algebra"].get("I"), LOCAL_FIT_D, L),
        I_classical=fit_series(rows, lambda r: r["classical_plaquette"]["I"], FIT_D, L),
        I_two_site=fit_series(rows, lambda r: r.get("two_site", {}).get("I"), (2, 3, 4), L),
    )
    fits["primary_correlator"] = primary_op
    fits["m_MI"] = fits["I"]["exponential_rate"] / 2
    fits["m_C"] = fits["C_primary"]["exponential_rate"]
    fits["m_MI_strict_local"] = fits["I_strict_local"]["exponential_rate"] / 2
    fits["m_MI_periodic"] = fits["I"]["periodic_exponential"]["rate"] / 2
    info["fits"] = fits

    ratios = []
    for r in rows:
        for group in ("wvhc", "local_wvhc"):
            for name, b in r[group].items():
                if b["ratio"] is not None:
                    ratios.append((b["ratio"], r["d"], group, name))
        b = r["classical_plaquette"]["wvhc"]
        if b["ratio"] is not None:
            ratios.append((b["ratio"], r["d"], "classical_plaquette", "BB"))
    ratios.sort()
    dual_ratios = [x for x in ratios if x[2] == "wvhc"]
    info["wvhc_summary"] = dict(
        number_checked=len(ratios),
        minimum_ratio=ratios[0][0],
        minimum_at=dict(d=ratios[0][1], group=ratios[0][2], operators=ratios[0][3]),
        minimum_dual_ratio=dual_ratios[0][0],
        minimum_primary_ratio=min(
            r["wvhc"][primary_op]["ratio"] for r in rows
            if r["wvhc"][primary_op]["ratio"] is not None),
        violations=int(sum(x[0] < 1 - 1e-8 for x in ratios)),
    )

    if model == "z2" and g < J:
        a = sectors[+1]["v"][:, 0]
        b = sectors[-1]["v"][:, 0]
        broken = (a + b) / np.sqrt(2)
        if np.real(c.exp(PZ(0), broken)) < 0:
            broken = (a - b) / np.sqrt(2)
        broken_rows = []
        for d in range(1, L // 2 + 1):
            Ib = mutual(broken, L, [0], [d])[0]
            cb = connected(c, broken, PZ(0), PZ(d))
            broken_rows.append(dict(d=d, I=Ib, C_ZZ=cb, wvhc=wvhc(Ib, cb)))
        info["symmetry_broken_superposition"] = dict(
            note=("Equal superposition of the two lowest opposite-parity eigenstates. "
                  "It is not an exact energy eigenstate at finite L."),
            magnetization=float(np.real(c.exp(PZ(0), broken))),
            spatial=broken_rows,
            fit_I=fit_series(broken_rows, lambda r: r["I"], FIT_D, L),
            fit_C=fit_series(broken_rows, lambda r: r["C_ZZ"], FIT_D, L),
        )

    if detailed:
        scale_e = info["Delta0"] if info["Delta0"] > 0.2 else 1.0
        if model == "z2" and g < J:
            scale_e = info["E2_minus_E0"]
        taus = [t / scale_e for t in TAU_SCALED]
        channels = {
            "Z_0": PZ(0),
            "X_0": PX(0),
            "B_0": mul(PZ(0), PZ(1)),
        }
        eu = {name: euclidean(c, H, E0, psi, op, taus) for name, op in channels.items()}

        # Zero-momentum plaquette sum, evaluated by a small generalization below.
        if model == "z2":
            eu["sum_B"] = euclidean_sum(
                c, H, E0, psi, [mul(PZ(i), PZ((i + 1) % L)) for i in range(L)], taus)
            eu["sum_Z"] = euclidean_sum(c, H, E0, psi, [PZ(i) for i in range(L)], taus)
        info["euclidean"] = eu
    return info


def euclidean_sum(c, H, E0, psi, ops, taus):
    # Use a temporary wrapper: create a synthetic initial vector by modifying
    # the action through an identity-independent adapter.
    v = np.zeros_like(psi, dtype=complex)
    for op in ops:
        v += c.apply(op, psi)
    v /= np.sqrt(len(ops))

    class Adapter:
        def apply(self, op, state):
            return v.copy()

        def exp(self, op, state):
            return np.vdot(state, v)

    return euclidean(Adapter(), H, E0, psi, None, taus)


def complex_matrix(m):
    return dict(real=np.real(m).tolist(), imag=np.imag(m).tolist())



def analytic_spectrum_check():
    """Independent Jordan-Wigner check of the low-lying finite-ring spectrum."""
    out = []
    maxdiff = 0.0
    for L in (8, 10, 12, 14, 16):
        for g in COUPLINGS:
            H, sectors, _, _ = solve_tfim(L, g)
            for p in (+1, -1):
                n = np.arange(L)
                k = (2 * n + 1) * np.pi / L if p == 1 else 2 * n * np.pi / L
                eps = np.sort(2 * np.sqrt(J ** 2 + g ** 2 - 2 * J * g * np.cos(k)))
                if p == 1 or g <= J:
                    candidates = [0.0]
                    candidates += [eps[i] + eps[j] for i in range(L) for j in range(i + 1, L)]
                    candidates += [sum(eps[i] for i in inds)
                                   for inds in itertools.combinations(range(min(L, 7)), 4)]
                else:
                    candidates = list(eps)
                    candidates += [sum(eps[i] for i in inds)
                                   for inds in itertools.combinations(range(L), 3)]
                exact = np.sort(np.asarray(candidates) - 0.5 * eps.sum())[:4]
                diff = float(np.max(np.abs(exact - sectors[p]["e"])))
                maxdiff = max(maxdiff, diff)
                out.append(dict(L=L, g=g, parity=p, max_difference=diff))
    return dict(max_difference=maxdiff, checks=out)


def maximal_algebra_separated_check():
    """L=6 periodic ladder: maximal plaquette algebras at d=2 and d=3.

    Uses the alternative local dual representation tau^x_i=B_i,
    tau^z_i=X_{b_i}, in the fixed K=+1 sector of the rung-electric ladder.
    """
    L = 6
    c = Chain(L)
    lat = lattice(L, True)
    n = len(lat["links"])
    a = np.arange(1 << n, dtype=np.int64)
    good = np.ones(len(a), dtype=bool)

    def bp(x):
        return (np.bitwise_count(np.asarray(x, dtype=np.uint64)) & 1).astype(np.int8)

    for v in lat["verts"]:
        good &= bp(a & lat["gauss"][v]) == 0
    states = a[good]
    lookup = -np.ones(1 << n, dtype=np.int64)
    lookup[states] = np.arange(len(states))
    dim = len(states)

    def ex(ls):
        m = lmask(lat, ls)
        return sp.diags(1.0 - 2.0 * bp(states & m)).tocsr()

    def ez(ls):
        m = lmask(lat, ls)
        return sp.csr_matrix((np.ones(dim), (lookup[states ^ m], np.arange(dim))),
                             shape=(dim, dim))

    K = ex([("t", 0), ("b", 0)]).diagonal()
    sel = np.flatnonzero(K > 0)
    cols = np.zeros(1 << L, dtype=int)
    for idx in sel:
        u = sum(int((int(states[idx]) >> lat["idx"][("b", i)]) & 1) << i for i in range(L))
        cols[u] = idx
    W = sp.csr_matrix((np.ones(1 << L), (cols, np.arange(1 << L))), shape=(dim, 1 << L))

    def gens(i):
        return [
            PX(i), PZ(i), PZ(i),
            mul(PZ((i - 1) % L), PZ(i)),
            mul(PZ(i), PZ((i + 1) % L)),
        ]

    def actual(i):
        return [
            ez(lat["plaq"][i]),
            ex([("b", i)]),
            ex([("t", i)]),
            ex([("r", i)]),
            ex([("r", (i + 1) % L)]),
        ]

    mapping = max(maxabs(o @ W - W @ c.matrix(gen))
                  for i in range(L) for o, gen in zip(actual(i), gens(i)))
    g = 2.0
    H = -J * sum(ez(lat["plaq"][i]) for i in range(L))
    H = H - g * sum(ex([("r", i)]) for i in range(L))
    e, v = np.linalg.eigh(H.toarray()[np.ix_(sel, sel)])
    full = np.zeros(dim)
    full[sel] = v[:, 0]
    psi = np.asarray(W.T @ full).ravel()

    rows = []
    for d in (2, 3):
        ga, gb = gens(0), gens(d)
        A, B, AB = Algebra(ga, L), Algebra(gb, L), Algebra(ga + gb, L)
        dual_mi = algebra_mi(c, psi, ga, gb)

        # Evaluate the same algebra directly with explicit link operators.
        # Build a dictionary from dual Pauli operators to link operators by
        # multiplying generators; use a breadth-first expansion.
        dictionary = {0: (1.0 + 0j, sp.identity(dim, format="csr", dtype=complex))}
        queue = [0]
        linkgens = actual(0) + actual(d)
        dualgens = ga + gb
        while queue:
            kk = queue.pop()
            phase, op = dictionary[kk]
            dualop = (kk & ((1 << L) - 1), kk >> L, phase)
            for dg, lg in zip(dualgens, linkgens):
                nd = mul(dualop, dg)
                nk = key(nd, L)
                if nk not in dictionary:
                    dictionary[nk] = (nd[2], (op @ lg).tocsr())
                    queue.append(nk)

        def link_expect(op):
            kk = key(op, L)
            phase, lop = dictionary[kk]
            return op[2] / phase * np.vdot(full, lop @ full)

        link_value = None
        if dual_mi["valid_tensor_product"]:
            link_value = (A.entropy(link_expect) + B.entropy(link_expect)
                          - AB.entropy(link_expect))

        # Center expectation values and entropy decomposition.
        def dual_expect(op):
            return c.exp(op, psi)

        center_probs = [float(np.real(np.trace(rho))) for _, rho in A.blocks(dual_expect)]
        rows.append(dict(
            d=d, A=A.describe(), B=B.describe(), AB=AB.describe(),
            dual=dual_mi, link_I=link_value,
            residual=(abs(dual_mi["I"] - link_value) if link_value is not None else None),
            center_sector_probabilities=center_probs,
        ))
    return dict(L=L, g=g, K=+1, operator_mapping_residual=mapping,
                physical_dimension=dim, rows=rows)


# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------
def make_plot(results):
    plt.rcParams.update({
        "font.size": 11,
        "axes.titlesize": 12.5,
        "axes.labelsize": 11,
        "legend.fontsize": 9.2,
        "xtick.labelsize": 10,
        "ytick.labelsize": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })
    fig, axes = plt.subplots(3, 1, figsize=(7.2, 13.2), constrained_layout=True)
    main = results["main"]
    styles = {
        "0.5": dict(color="#8c6bb1", marker="v", ls=":", label=r"$\mathbb{Z}_2$, $g/J=0.5$ (ordered)"),
        "1.0": dict(color="#222222", marker="s", ls="--", label=r"$\mathbb{Z}_2$, $g/J=1$ (critical)"),
        "1.5": dict(color="#0072b2", marker="o", ls="-", label=r"$\mathbb{Z}_2$, $g/J=1.5$"),
        "2.0": dict(color="#d55e00", marker="D", ls="-", label=r"$\mathbb{Z}_2$, $g/J=2$"),
        "3.0": dict(color="#009e73", marker="^", ls="-", label=r"$\mathbb{Z}_2$, $g/J=3$"),
        "XX": dict(color="#cc79a7", marker="P", ls="-.", label="XX chain (gapless)"),
    }

    ax = axes[0]
    for k, st in styles.items():
        rows = main[k]["spatial"]
        ax.plot([r["d"] for r in rows], [r["I"] for r in rows],
                lw=1.8, ms=5.5, **st)
    ax.set_yscale("log")
    ax.set_ylim(5e-8, 2e4)
    ax.set_xlabel("Separation d (lattice sites)")
    ax.set_ylabel(r"Dual-spin mutual information $I(A:B)$ (nats)")
    ax.set_title(f"A   Vacuum mutual information, L = {L_MAIN}, no measurement")
    ax.set_xticks(range(1, L_MAIN // 2 + 1))
    ax.grid(alpha=0.22, which="both")
    ax.legend(ncol=2, loc="lower left", frameon=True, framealpha=0.95)

    # Log-log inset against the periodic chord distance to display power laws.
    inset = ax.inset_axes([0.43, 0.70, 0.55, 0.27])
    for k in ("1.0", "XX", "2.0"):
        rows = main[k]["spatial"]
        ds = np.array([r["d"] for r in rows], dtype=float)
        chord = L_MAIN / np.pi * np.sin(np.pi * ds / L_MAIN)
        st = styles[k]
        inset.loglog(chord, [r["I"] for r in rows], color=st["color"],
                     marker=st["marker"], ls=st["ls"], lw=1.1, ms=3)
    inset.set_title("Log–log, chord distance", fontsize=7.5, pad=2)
    inset.tick_params(labelsize=7, which="both")
    inset.set_xticks([1, 2, 4], ["1", "2", "4"])
    inset.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    inset.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    inset.grid(alpha=0.18)

    ax = axes[1]
    gs = [1.5, 2.0, 3.0]
    xpos = np.arange(len(gs))
    exact = [main[str(g)]["xi_inverse_exact"] for g in gs]
    mi = [main[str(g)]["fits"]["m_MI"] for g in gs]
    mc = [main[str(g)]["fits"]["m_C"] for g in gs]
    loc = [main[str(g)]["fits"]["m_MI_strict_local"] for g in gs]
    ax.plot(xpos, exact, "k_", ms=26, mew=2.5, label=r"Exact $\xi^{-1}=\log(g/J)$", zorder=5)
    ax.plot(xpos, mi, "o-", color="#0072b2", ms=7, label=r"Dual-spin $m_{\rm MI}$")
    ax.plot(xpos, mc, "x--", color="#d55e00", ms=8, mew=2, label=r"Dual-spin $m_C$ from $\langle Z_0Z_d\rangle_c$")
    ax.plot(xpos, loc, "s-", color="#009e73", ms=6, label=r"Strictly local gauge-invariant $m_{\rm MI}$")
    ax.plot(xpos, [2 * x for x in exact], ":", color="#555555", lw=1.6,
            label=r"$2\xi^{-1}$ (two-particle decay)")
    ax.set_xticks(xpos, [f"{g:g}" for g in gs])
    ax.set_xlabel(r"Coupling ratio $g/J$")
    ax.set_ylabel("Spatial decay rate (inverse lattice sites)")
    ax.set_title("B   Spatial decay rates (not the energy gap)")
    ax.set_ylim(0, 4.3)
    ax.grid(alpha=0.22)
    ax.legend(loc="upper left", ncol=2, frameon=True, framealpha=0.95, fontsize=8.8)

    ax = axes[2]
    for k, st in styles.items():
        rows = main[k]["spatial"]
        vals = []
        for r in rows:
            rr = [b["ratio"] for b in r["wvhc"].values() if b["ratio"] is not None]
            vals.append(min(rr))
        ax.plot([r["d"] for r in rows], vals, lw=1.7, ms=5, **st)
    ax.axhline(1, color="red", lw=1.5, ls="--", label="WVHC lower limit = 1")
    ax.set_yscale("log")
    ax.set_xlabel("Separation d (lattice sites)")
    ax.set_ylabel(r"Smallest dual-spin ratio $I\,/\,(C^2/2)$")
    ax.set_title("C   Wolf–Verstraete–Hastings–Cirac bound")
    ax.set_ylim(0.8, 45)
    ax.set_xticks(range(1, L_MAIN // 2 + 1))
    ax.grid(alpha=0.22, which="both")
    ax.legend(ncol=2, loc="upper left", frameon=True, framealpha=0.95)

    fig.savefig(OUT / "mi_vs_gap.png", dpi=180)
    plt.close(fig)


def main():
    start = time.time()
    print("Running explicit link-lattice cross-check...", flush=True)
    cross = crosscheck()
    print("  max eigenvalue difference:", cross["max_eigenvalue_difference"], flush=True)
    dense = euclidean_dense_check()
    print("Euclidean dense check:", dense, flush=True)
    analytic = analytic_spectrum_check()
    cross["maximal_algebra_L6"] = maximal_algebra_separated_check()
    print("Analytic spectrum check:", analytic["max_difference"], flush=True)

    results = dict(
        parameters=dict(
            L_main=L_MAIN, L_check=L_CHECK, J=J, couplings=COUPLINGS,
            XX_J=XX_J, gamma=GAMMA, seed=SEED,
            fit_distances=FIT_D, strict_local_fit_distances=LOCAL_FIT_D,
            entropy_logarithm="natural",
            boundary_conditions="periodic",
        ),
        conventions=dict(
            dual_hamiltonian="H = -J sum_i Z_i Z_(i+1) - g sum_i X_i",
            ladder_hamiltonian="H = -J sum_i B_i - g sum_i X_(r_i)",
            mapping="B_i = Z_i Z_(i+1); X_(r_i) = X_i",
            xx_hamiltonian="H_XX = -J_XX sum_i (X_i X_(i+1) + Y_i Y_(i+1))",
            wvhc="I(A:B) >= |<M_A M_B>-<M_A><M_B>|^2 / (2 ||M_A||^2 ||M_B||^2)",
            spatial_rate="m_MI(d) = -1/2 log[I(d+1)/I(d)]",
        ),
        crosscheck=cross,
        euclidean_verification=dense,
        analytic_spectrum_verification=analytic,
        main={},
        finite_size={},
    )

    for g in COUPLINGS:
        print(f"Main Z2 L={L_MAIN}, g/J={g}", flush=True)
        results["main"][str(g)] = analyze(L_MAIN, "z2", g, detailed=True)
    print(f"Main XX L={L_MAIN}", flush=True)
    results["main"]["XX"] = analyze(L_MAIN, "xx", detailed=True)

    for L in L_CHECK:
        results["finite_size"][str(L)] = {}
        for g in list(COUPLINGS) + [None]:
            k = "XX" if g is None else str(g)
            if L == L_MAIN:
                r = results["main"][k]
            else:
                print(f"Finite-size L={L}, model={k}", flush=True)
                r = analyze(L, "xx" if g is None else "z2", g, detailed=False)
            results["finite_size"][str(L)][k] = dict(
                Delta0=r["Delta0"],
                E2_minus_E0=r.get("E2_minus_E0"),
                even_sector_gap=r.get("even_sector_gap"),
                m_MI=r["fits"]["m_MI"],
                m_C=r["fits"]["m_C"],
                m_MI_periodic=r["fits"]["m_MI_periodic"],
                m_MI_strict_local=r["fits"]["m_MI_strict_local"],
                I_chord_power_exponent=r["fits"]["I"]["chord_power_exponent"],
                wvhc_summary=r["wvhc_summary"],
                symmetry_broken_m_MI=(r["symmetry_broken_superposition"]["fit_I"]["exponential_rate"] / 2
                                      if "symmetry_broken_superposition" in r else None),
                I=[row["I"] for row in r["spatial"]],
                I_strict_local=[row["local_algebra"].get("I") for row in r["spatial"]],
            )

    # Verify positivity and bounds across all sizes.
    all_summaries = [r["wvhc_summary"] for group in results["finite_size"].values()
                     for r in group.values()]
    results["verification"] = dict(
        total_wvhc_checks=int(sum(s["number_checked"] for s in all_summaries)),
        total_wvhc_violations=int(sum(s["violations"] for s in all_summaries)),
        minimum_wvhc_ratio=float(min(s["minimum_ratio"] for s in all_summaries)),
        max_relative_entropy_difference=float(max(
            abs(row["I"] - row["I_relative_entropy"])
            for r in results["main"].values() for row in r["spatial"])),
    )
    results["runtime_seconds"] = time.time() - start
    results["versions"] = dict(numpy=np.__version__, scipy=scipy.__version__,
                               matplotlib=matplotlib.__version__)
    with open(OUT / "results.json", "w") as f:
        json.dump(clean(results), f, indent=2, allow_nan=False)
    make_plot(results)

    if results["verification"]["total_wvhc_violations"]:
        raise RuntimeError("WVHC violation detected")
    if analytic["max_difference"] > 1e-8:
        raise RuntimeError("Analytic spectrum mismatch")
    if cross["max_eigenvalue_difference"] > 1e-9:
        raise RuntimeError("Link/dual spectrum mismatch")
    print(f"Done in {time.time() - start:.1f} s", flush=True)


if __name__ == "__main__":
    main()
