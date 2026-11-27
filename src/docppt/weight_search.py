"""Search the full four-dimensional coordinate-weight SDP and its external gauge."""

from itertools import combinations
import json
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

from .adversarial import decode
from .search import compose


class WeightSearch:
    """Add a uniform population slack to maximize a signed feasibility margin.

    At fixed input and log gauge this is Theorem 6 with all ten independent
    entries of L. A negative relaxed margin at zero excludes every gauge.
    """

    def __init__(self, d=4):
        self.d = d
        self.ij = tuple(combinations(range(d), 2))
        self.pop = cp.Parameter((d, d))
        self.magnitude = cp.Parameter(len(self.ij), nonneg=True)
        self.ratios = cp.Parameter((d, d), nonneg=True)
        self.geometric = cp.Parameter(len(self.ij), nonneg=True)
        weights = self.weights = cp.Variable((d, d), symmetric=True)
        margin = self.margin = cp.Variable()
        u = cp.Variable(len(self.ij), nonneg=True)
        comparison = cp.diag(cp.diag(self.pop) - 2 * cp.diag(weights) - margin)
        shared = [weights >> 0, weights >= 0]
        directed = []
        relaxed = []
        for h, (i, j) in enumerate(self.ij):
            mask = np.zeros((d, d))
            mask[i, j] = mask[j, i] = 1
            comparison = comparison - u[h] * mask
            shared.extend(
                (
                    u[h] >= self.magnitude[h] * (1 - weights[i, j]),
                    u[h] >= self.magnitude[h] * (weights[i, j] - 1),
                )
            )
            f = self.pop[i, j] - 2 * weights[i, j] * self.ratios[i, j] - margin
            r = self.pop[j, i] - 2 * weights[i, j] * self.ratios[j, i] - margin
            directed.append(cp.SOC(f + r, cp.hstack([2 * u[h], f - r])))
            relaxed.append(self.geometric[h] - 2 * weights[i, j] - u[h] >= margin)
        shared.append(comparison >> 0)
        self.fixed = cp.Problem(cp.Maximize(margin), shared + directed)
        self.relaxed = cp.Problem(cp.Maximize(margin), shared + relaxed)

    def set(self, t):
        g, h, k = t
        self.pop.value = g.real
        self.magnitude.value = np.array(
            [max(abs(h[i, j]), abs(k[i, j])) for i, j in self.ij]
        )
        self.geometric.value = np.sqrt(
            np.array([max(0, g[i, j].real * g[j, i].real) for i, j in self.ij])
        )

    def solve(self, program):
        try:
            program.solve(
                solver="CLARABEL", tol_gap_abs=8e-9, tol_feas=8e-9, max_iter=180
            )
        except cp.error.SolverError:
            program.solve(solver="SCS", eps=1e-6, max_iters=16000)
        if program.status not in ("optimal", "optimal_inaccurate"):
            raise RuntimeError(program.status)
        return float(self.margin.value), self.weights.value.copy()

    def optimum(self, t, refine=False):
        self.set(t)
        relaxed, _ = self.solve(self.relaxed)
        count = 0
        best = (-np.inf, None, None)

        def fixed(x):
            nonlocal count, best
            logs = np.r_[0, x]
            self.ratios.value = np.exp(logs[:, None] - logs[None, :])
            val, weights = self.solve(self.fixed)
            count += 1
            if val > best[0]:
                best = (val, np.exp(logs).tolist(), weights.tolist())
            return -val

        zero = np.zeros(self.d - 1)
        fixed(zero)
        g = np.maximum(t[0].real, 1e-10)
        # Least-squares fit of log(w_i/w_j) to the edgewise ideal ratios.
        balance = np.mean((np.log(g) - np.log(g.T)) / 2, axis=1)
        start = np.clip(balance[1:] - balance[0], -8, 8)
        fixed(start)
        if refine or best[0] < -1e-6:
            for guess in (start, zero):
                minimize(
                    fixed,
                    guess,
                    method="Powell",
                    bounds=[(-8, 8)] * len(guess),
                    options=dict(maxiter=2, xtol=0.015, ftol=0.001),
                )
                if best[0] > 1e-6 and not refine:
                    break
        return dict(
            relaxed_zero_test=relaxed,
            fixed_margin=best[0],
            gauge=best[1],
            selector=best[2],
            fixed_solves=count,
        )


def run(folder):
    from .adversarial import array
    from .extremes import ray

    model = WeightSearch()
    families = ("single", "double", "sparse", "cluster", "gap")
    seeds = {f: array(ray(4, f)) for f in families}
    with (folder / "weights.jsonl").open("w") as log:

        def record(label, t, refine=False):
            row = dict(case=label, **model.optimum(t, refine))
            log.write(json.dumps(row) + "\n")
            log.flush()

        for f, p in seeds.items():
            for h, q in seeds.items():
                record(f"seed/{f}/{h}", compose(p, q), refine=(f == h == "gap"))
        # Two orthogonal rows and a nearly duplicated row produce a weak
        # two-step population path. Sweep its amplitude and directed ratio.
        for n in (3, 6, 12, 20, 40):
            u, v = 2 * n / (1 + n * n), (n * n - 1) / (1 + n * n)
            b = np.array([[1, 1, 0, u], [1, 1, 0, u], [0, 0, 1, v], [u, u, v, 1]])
            for skew in (1.0, 2.0, 6.0):
                a = b.copy()
                a[1, 3] *= skew
                a[3, 1] /= skew
                record(f"two-pairs/{n}/{skew}", compose((a, b, b), (a, b, b)))
        for file in ("dual", "anchored"):
            for line in (folder / (file + ".jsonl")).read_text().splitlines():
                row = json.loads(line)
                if row["d"] == 4:
                    p, q = (decode(row[k]) for k in ("outer", "inner"))
                    p = (p[0].real, *p[1:])
                    q = (q[0].real, *q[1:])
                    record(
                        "/".join((file, row["mode"], row["family"], row["relation"])),
                        compose(p, q),
                    )


if __name__ == "__main__":
    run(Path("docs/search/pass2"))
