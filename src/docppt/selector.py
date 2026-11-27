"""Exact verification of a population budget for a coupled Gram core."""

from itertools import combinations
import sympy as s
from .criteria import core_coefficient
from .exact import matrix, nonnegative, norm2, psd


def valid(p, q, selector, gauge, residual_bound, factors=None):
    """Unit-diagonal inputs. A CP selector is DNN in dimensions <=4.

    residual_bound bounds the *remaining* coherence after the selector.
    Beyond dimension four, supply a nonnegative Gram factor for the selector.
    """
    t = p.compose(q)
    d = t.a.rows
    weights, bounds, g = map(matrix, (selector, residual_bound, gauge))
    c = core_coefficient(d)
    if (
        weights.shape != (d, d)
        or bounds.shape != (d, d)
        or g.shape != (d, 1)
        or any(m.a[i, i] != 1 for m in (p, q) for i in range(d))
    ):
        return False
    if not p.ppt() or not q.ppt() or not all(x.is_positive is True for x in g):
        return False
    if (
        weights != weights.T
        or not all(map(nonnegative, weights))
        or bounds != bounds.T
        or not all(map(nonnegative, bounds))
    ):
        return False
    if factors is None:
        if d > 4 or not psd(weights):
            return False
    else:
        v = matrix(factors)
        if not all(map(nonnegative, v)) or v * v.T != weights:
            return False
    residual = s.diag(*(t.a[i, i] - c * weights[i, i] for i in range(d)))
    for i, j in combinations(range(d), 2):
        w = bounds[i, j]
        if any(
            not nonnegative(w * w - (1 - weights[i, j]) ** 2 * norm2(m[i, j]))
            for m in (t.b, t.c)
        ):
            return False
        z = t.a[i, j] - c * weights[i, j] * g[i] / g[j]
        v = t.a[j, i] - c * weights[j, i] * g[j] / g[i]
        if not all(map(nonnegative, (z, v, z * v - w * w))):
            return False
        residual[i, j] = residual[j, i] = -w
    return psd(residual)
