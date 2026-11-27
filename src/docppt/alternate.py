"""Alternating SDP search with triangle-free copositive product witnesses.

At a fixed phase/edge choice the witness is block-positive analytically.
Each factor step optimizes over all bounded unit-diagonal PPT DOC triples.
Objective values and optimized factors obtained here are floating point.
"""

import json
from pathlib import Path

import cvxpy as cp
import numpy as np

from .search import compose, factors


def witness(t):
    g, h, k = t
    d = len(g)
    edges = [(i, (i + 1) % d) for i in range(d)]
    x = np.ones((d, d))
    y, z = np.zeros_like(h), np.zeros_like(k)
    for i, j in edges:
        x[i, j] = x[j, i] = 0
        m, c = (h, y) if abs(h[i, j]) >= abs(k[i, j]) else (k, z)
        phase = m[i, j] / abs(m[i, j]) if m[i, j] != 0 else 1
        c[i, j], c[j, i] = -phase, -phase.conjugate()
    return x, y, z


def value(t, w):
    return float(sum(np.vdot(x, m).real for x, m in zip(w, t)))


def factor_weights(fixed, w, outer):
    # Both witness coherences have zero diagonal. The transpose in the
    # second term of each sector requires conjugating the corresponding
    # coefficient when the inner factor is optimized.
    a, b, c = fixed
    x, y, z = w
    if outer:
        weights = x @ a.T, y * b.conj() + z * c.conj(), y * c + z * b
    else:
        weights = a.T @ x, y * b.conj() + z.conj() * c, z * b.conj() + y.conj() * c
    return weights


class Step:
    def __init__(self, d):
        a = cp.Variable((d, d), nonneg=True)
        b = cp.Variable((d, d), hermitian=True)
        c = cp.Variable((d, d), hermitian=True)
        self.variables = (a, b, c)
        self.weights = (
            cp.Parameter((d, d)),
            cp.Parameter((d, d), complex=True),
            cp.Parameter((d, d), complex=True),
        )
        constraints = [
            a <= 6,
            cp.diag(a) == 1,
            cp.diag(b) == 1,
            cp.diag(c) == 1,
            b >> 0,
            c >> 0,
        ]
        for i, j in zip(*np.triu_indices(d, 1)):
            for m in (b, c):
                constraints.append(
                    cp.SOC(
                        a[i, j] + a[j, i],
                        cp.hstack(
                            [
                                2 * cp.real(m[i, j]),
                                2 * cp.imag(m[i, j]),
                                a[i, j] - a[j, i],
                            ]
                        ),
                    )
                )
        cost = sum(
            cp.real(cp.sum(cp.multiply(cp.conj(w), v)))
            for w, v in zip(self.weights, self.variables)
        )
        self.problem = cp.Problem(cp.Minimize(cost), constraints)

    def solve(self, fixed, w, outer):
        return self.minimize(factor_weights(fixed, w, outer))

    def minimize(self, weights):
        for param, v in zip(self.weights, weights):
            param.value = v
        self.problem.solve(
            solver="CLARABEL",
            warm_start=False,
            max_iter=180,
            tol_gap_abs=1e-8,
            tol_feas=1e-8,
        )
        return tuple(v.value for v in self.variables), self.problem.status


def run(out):
    records = []
    for d in (4, 5):
        step = Step(d)
        for fi, family in enumerate(
            ("full", "rank1", "rank2", "mixed", "equal-modulus", "horn-cycle")
        ):
            seed = 20261127 + d * 1000 + fi
            p, q = factors(d, family, "independent", seed)
            history = []
            for it in range(5):
                w = witness(compose(p, q))
                p, sp = step.solve(q, w, True)
                q, sq = step.solve(p, w, False)
                history.append(
                    dict(
                        iteration=it + 1,
                        outer=sp,
                        inner=sq,
                        fixed_witness=value(compose(p, q), w),
                        updated_witness=value(compose(p, q), witness(compose(p, q))),
                    )
                )

            def encode(t):
                return [np.stack((m.real, m.imag), axis=-1).tolist() for m in t]

            records.append(
                dict(
                    d=d,
                    family=family,
                    seed=seed,
                    history=history,
                    outer=encode(p),
                    inner=encode(q),
                )
            )
    out.write_text("".join(json.dumps(row) + "\n" for row in records))


if __name__ == "__main__":
    run(Path("docs/search/alternating.jsonl"))
