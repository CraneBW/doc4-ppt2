"""Optimize general Bose-PPT duals and both PPT channel factors in alternation."""

import argparse
import json
from itertools import combinations
from pathlib import Path

import cvxpy as cp
import numpy as np

from .alternate import Step, factor_weights, value
from .dps import Extension
from .extremes import face_counts, ray
from .search import compose, twist


class DualSearch:
    """Signed distance along I/d^2 to the level-t cone, normalized by trace."""

    def __init__(self, d, mode, level=2, anchor=None, anchor_gap=0.01):
        self.model = ext = Extension(d, level, mode)
        white = np.array([float(c == 0) / d**2 for c, _, _ in ext.targets])
        self.shift = cp.Variable()
        self.anchor = anchor
        self.mult = None
        primal_r, primal_i = (
            ext.trace_r @ ext.r + self.shift * white,
            ext.trace_i @ ext.im,
        )
        objective = self.shift
        if anchor is not None:
            self.mult = cp.Variable(nonneg=True)
            trace = np.sum(anchor[0]).real
            self.anchor_vec = np.array(
                [anchor[c][i, j] / trace for c, i, j in ext.targets]
            )
            primal_r = primal_r - self.mult * self.anchor_vec.real
            primal_i = primal_i - self.mult * self.anchor_vec.imag
            objective = objective + anchor_gap * self.mult
        self.real = primal_r == ext.target_r
        self.imag = primal_i == ext.target_i
        self.program = cp.Problem(
            cp.Maximize(objective),
            [*ext.problem.constraints[:-2], self.real, self.imag],
        )

    def solve(self, target, eps=1e-6):
        ext = self.model
        trace = target[0].sum().real
        v = np.array([target[c][i, j] / trace for c, i, j in ext.targets])
        ext.target_r.value, ext.target_i.value = v.real, v.imag
        self.program.solve(solver="SCS", eps=eps, max_iters=16000, warm_start=False)
        if self.program.status not in ("optimal", "optimal_inaccurate"):
            raise RuntimeError(self.program.status)
        x = np.zeros((ext.d, ext.d))
        w = (x, np.zeros_like(x, dtype=complex), np.zeros_like(x, dtype=complex))
        for (c, i, j), yr, yi in zip(
            ext.targets, self.real.dual_value, self.imag.dual_value
        ):
            if c == 0:
                x[i, j] = yr
            else:
                w[c][i, j] = (yr + 1j * yi) / 2
                w[c][j, i] = w[c][i, j].conjugate()
        margin = value(target, w) / trace
        white = np.array([float(c == 0) / ext.d**2 for c, _, _ in ext.targets])
        err = (
            ext.trace_r @ ext.r.value
            + 1j * (ext.trace_i @ ext.im.value)
            + self.shift.value * white
            - v
        )
        if self.mult is not None:
            err = err - self.mult.value * self.anchor_vec
        return w, dict(
            status=self.program.status,
            primal=float(self.program.value),
            anchor_pairing=(
                value(self.anchor, w) / np.sum(self.anchor[0]).real
                if self.anchor is not None
                else None
            ),
            dual=margin,
            gap=abs(margin - self.program.value),
            normalization=float(x.sum() / ext.d**2),
            marginal_error=float(np.max(abs(err))),
            block_min=float(
                min(
                    np.linalg.eigvalsh(
                        (ar @ ext.r.value + 1j * (ai @ ext.im.value)).reshape(n, n)
                    )[0]
                    for n, ar, ai in ext.block_maps
                )
            ),
        )


def choi_witness(d, flipped=False):
    x = np.zeros((d, d))
    y = np.zeros((d, d), complex)
    z = np.zeros_like(y)
    for i in range(3):
        x[i, i] = x[i, (i + 1) % 3] = 1
    sector = z if flipped else y
    phases = np.array([1, 1j, (3 + 4j) / 5])
    for i, j in combinations(range(3), 2):
        sector[i, j] = -phases[i] * phases[j].conjugate()
        sector[j, i] = sector[i, j].conjugate()
    return x, y, z


def encode(triple):
    return [np.stack((m.real, m.imag), axis=-1).tolist() for m in triple]


def decode(data):
    matrices = (np.asarray(entries) for entries in data)
    return tuple(m[..., 0] + 1j * m[..., 1] for m in matrices)


def array(triple):
    return tuple(
        np.array(m, dtype=float if k == 0 else complex)
        for k, m in enumerate((triple.a, triple.b, triple.c))
    )


def take_square_step(step, p, w):
    outer, inner = factor_weights(p, w, True), factor_weights(p, w, False)
    v, status = step.minimize(tuple(a + b for a, b in zip(outer, inner)))
    delta = tuple(a - b for a, b in zip(v, p))
    # Follow the segment only as far as it decreases the true quadratic.
    linear = value(compose(delta, p), w) + value(compose(p, delta), w)
    quad = value(compose(delta, delta), w)
    choices = [0.0, 1.0]
    if quad > 0:
        choices.append(float(np.clip(-linear / (2 * quad), 0, 1)))
    alpha = min(choices, key=lambda a: linear * a + quad * a * a)
    new = tuple(a + alpha * b for a, b in zip(p, delta))
    return new, status, alpha


def seed_pair(d, family, relation):
    p = array(ray(d, family))
    if relation == "square":
        return p, p
    if relation == "independent":
        other = "cluster" if family == "sparse" else "sparse"
        return p, array(ray(d, other, 1))
    if relation == "adjoint":
        a, b, c = p
        return p, (a.T, b.conj(), c)
    if relation == "permuted":
        pi = np.roll(np.arange(d), 1)
        return p, tuple(m[np.ix_(pi, pi)] for m in p)
    a, b, c = p
    u = np.array([1, 1j, -1, (3 + 4j) / 5, -1j][:d])
    v = np.roll(u, 1)
    return p, (a, twist(b, u * v), twist(c, u * v.conj()))


def anchor_state(d):
    a = np.eye(d)
    phase = np.array([1, 1j, (3 + 4j) / 5])
    b = np.eye(d, dtype=complex)
    b[:3, :3] = np.outer(phase, phase.conj())
    for i in range(3):
        a[i, (i + 1) % 3] = 0.5
        a[(i + 1) % 3, i] = 2
    return a, b, b.copy()


def run(folder, sweeps=3, anchored=False):
    folder.mkdir(parents=True, exist_ok=True)
    catalogue = {}
    for d in (4, 5):
        for family in ("single", "double", "sparse", "cluster", "gap"):
            p = ray(d, family)
            row = face_counts(p)
            if row["nullity"] != 1:
                raise ValueError((d, family, row))
            catalogue[f"{d}-{family}"] = row
    (folder / "faces.json").write_text(json.dumps(catalogue, indent=2) + "\n")
    with (folder / ("anchored.jsonl" if anchored else "dual.jsonl")).open("w") as log:
        for d in (4, 5):
            step = Step(d)
            for mode in ("ldoi", "cldui", "ldui"):
                oracle = DualSearch(
                    d,
                    "cldui" if mode == "ldui" else mode,
                    anchor=anchor_state(d) if anchored else None,
                )

                def separate(t):
                    if mode == "ldui":
                        (x, z, y), row = oracle.solve((t[0], t[2], t[1]))
                        return (x, y, z), row
                    return oracle.solve(t)

                for f, rel in (
                    (
                        ("gap", "square"),
                        ("gap", "twisted"),
                        ("single", "independent"),
                        ("sparse", "square"),
                    )
                    if anchored
                    else (
                        ("single", "square"),
                        ("single", "independent"),
                        ("sparse", "square"),
                        ("sparse", "permuted"),
                        ("cluster", "adjoint"),
                        ("double", "twisted"),
                    )
                ):
                    p, q = seed_pair(d, f, rel)
                    history = []
                    for it in range(sweeps + 1):
                        t = compose(p, q)
                        w, stats = separate(t)
                        entry = dict(sweep=it, oracle=stats, witness=encode(w))
                        if it < sweeps:
                            # A second branch starts with an indecomposable complex Choi witness.
                            if (
                                rel in ("permuted", "twisted")
                                and it == 0
                                and not anchored
                            ):
                                w = choi_witness(d, flipped=mode == "ldui")
                                entry["step_witness"] = "Choi"
                            entry["before"] = value(t, w)
                            if rel == "square":
                                p, status, alpha = take_square_step(step, p, w)
                                q = p
                                entry.update(factor_status=[status], line_step=alpha)
                            else:
                                p, st1 = step.solve(q, w, True)
                                q, st2 = step.solve(p, w, False)
                                entry["factor_status"] = [st1, st2]
                            entry["after"] = value(compose(p, q), w)
                        history.append(entry)
                    row = dict(
                        d=d,
                        mode=mode,
                        family=f,
                        relation=rel,
                        history=history,
                        outer=encode(p),
                        inner=encode(q),
                    )
                    log.write(json.dumps(row) + "\n")
                    log.flush()
                print(d, mode, "complete", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--folder", type=Path, default=Path("docs/search/pass2"))
    parser.add_argument("--sweeps", type=int, default=3)
    parser.add_argument("--anchored", action="store_true")
    args = parser.parse_args()
    run(args.folder, args.sweeps, args.anchored)
