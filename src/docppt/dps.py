"""Full complex Bose-PPT extensions in symmetry-reduced monomial coordinates.

Each moment is indexed by (i,j,a,b), where |a|=|b|=t. The PSD blocks for
every cut use the same moments. All coordinate maps are sparse integer maps.
Floating point enters only in CVXPY and the subsequent residual diagnostics.
"""

from collections import defaultdict
from itertools import combinations_with_replacement
from math import factorial, prod

import cvxpy as cp
import numpy as np
from scipy.sparse import coo_matrix


def counts(d, degree):
    for indices in combinations_with_replacement(range(d), degree):
        yield tuple(indices.count(i) for i in range(d))


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def character(i, a, b, mode):
    # Monomial x_i y^a conjugate(y)^b, with x,y transforming by U,bar(U)
    # for CLDUI, and both by real signs for LDOI.
    key = tuple(int(k == i) - v + w for k, (v, w) in enumerate(zip(a, b)))
    return key if mode == "cldui" else tuple(v % 2 for v in key)


class MomentTable:
    def __init__(self):
        self.real = {}
        self.imag = {}

    def lookup(self, i, j, a, b):
        key = (i, a, j, b)
        adj = (j, b, i, a)
        k = min(key, adj)
        real = self.real.setdefault(k, len(self.real))
        if key == adj:
            return real, -1, 0
        imag = self.imag.setdefault(k, len(self.imag))
        return real, imag, 1 if key == k else -1


def sparse_maps(rows, nr, ni):
    rr, rc, rv, ir, ic, iv = [], [], [], [], [], []
    for pos, entries in enumerate(rows):
        for weight, (r, i, sign) in entries:
            rr.append(pos)
            rc.append(r)
            rv.append(weight)
            if sign:
                ir.append(pos)
                ic.append(i)
                iv.append(weight * sign)

    def make(val, row, col, width):
        return coo_matrix((val, (row, col)), shape=(len(rows), width)).tocsr()

    return make(rv, rr, rc, nr), make(iv, ir, ic, ni)


class Extension:
    def __init__(self, d, t, mode="ldoi"):
        if d < 2 or t < 1 or mode not in ("ldoi", "cldui"):
            raise ValueError("invalid size, level or group")
        self.d, self.t, self.mode = d, t, mode
        table = MomentTable()
        entries = []
        for s in range(t + 1):
            blocks = defaultdict(list)
            for i in range(d):
                for a in counts(d, t - s):
                    for b in counts(d, s):
                        blocks[character(i, a, b, mode)].append((i, a, b))
            for block in blocks.values():
                rows = [
                    [(1, table.lookup(i, j, plus(a, e), plus(b, c)))]
                    for i, a, b in block
                    for j, c, e in block
                ]
                entries.append((len(block), rows))
        unit = [tuple(int(k == i) for k in range(d)) for i in range(d)]
        marginal = []
        self.targets = []
        # One orientation per Hermitian Choi orbit. All omitted entries
        # disappear by symmetry, or are conjugates of an included entry.
        for i in range(d):
            for j in range(d):
                self.targets.append((0, i, j))
                marginal.append((i, i, j, j))
        for component in [1, 2] if mode == "ldoi" else [1]:
            for i in range(d):
                for j in range(i + 1, d):
                    self.targets.append((component, i, j))
                    marginal.append((i, j, i, j) if component == 1 else (i, j, j, i))
        trace_rows = []
        tails = [
            (a, factorial(t - 1) // prod(factorial(n) for n in a))
            for a in counts(d, t - 1)
        ]
        for i, j, k, last in marginal:
            trace_rows.append(
                [
                    (weight, table.lookup(i, j, plus(unit[k], a), plus(unit[last], a)))
                    for a, weight in tails
                ]
            )
        self.real_keys = tuple(table.real)
        self.imag_keys = tuple(table.imag)
        nr, ni = len(table.real), len(table.imag)
        self.r, self.im = cp.Variable(nr), cp.Variable(ni)
        self.block_maps = []
        constraints = []
        for n, rows in entries:
            ar, ai = sparse_maps(rows, nr, ni)
            self.block_maps.append((n, ar, ai))
            real = cp.reshape(ar @ self.r, (n, n), order="C")
            if n == 1:
                constraints.append(real[0, 0] >= 0)
            else:
                imag = cp.reshape(ai @ self.im, (n, n), order="C")
                constraints.append(cp.hermitian_wrap(real + 1j * imag) >> 0)
        self.trace_r, self.trace_i = sparse_maps(trace_rows, nr, ni)
        self.target_r = cp.Parameter(len(marginal))
        self.target_i = cp.Parameter(len(marginal))
        constraints += [
            self.trace_r @ self.r == self.target_r,
            self.trace_i @ self.im == self.target_i,
        ]
        self.problem = cp.Problem(cp.Minimize(0), constraints)

    def solve(self, triple, solver="SCS", **opts):
        g, h, k = triple
        scale = np.sum(g).real
        vals = np.array([(g, h, k)[c][i, j] / scale for c, i, j in self.targets])
        self.target_r.value, self.target_i.value = vals.real, vals.imag
        self.problem.solve(solver=solver, warm_start=False, **opts)
        row = dict(
            status=self.problem.status,
            iterations=self.problem.solver_stats.num_iters,
            max_block=max(n for n, _, _ in self.block_maps),
        )
        if self.r.value is not None and self.im.value is not None:
            r, v = self.r.value, self.im.value
            marginal = self.trace_r @ r + 1j * (self.trace_i @ v)
            row["max_marginal_error"] = float(np.max(abs(marginal - vals)))
            row["min_block_eigenvalue"] = float(
                min(
                    np.linalg.eigvalsh((ar @ r + 1j * (ai @ v)).reshape(n, n))[0]
                    for n, ar, ai in self.block_maps
                )
            )
        return row
