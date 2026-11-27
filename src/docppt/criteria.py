"""Exact sufficient conditions for arbitrary dimensions and diagonal gauges."""

from itertools import combinations
from math import isqrt

import sympy as s
from .exact import matrix, nonnegative


def rank_two_coefficient(active_size):
    """Finite-row improvement from the SU(2) coupled sampler."""
    if active_size < 1:
        raise ValueError("expected a positive support size")
    deficit = s.Rational(1, 30000 * active_size**8)
    rotation_bound = 2 + (s.Rational(2, 3) - deficit) ** 2 / 2
    if active_size <= 6:
        return s.Integer(2)
    partition_bound = 2 + s.Rational(active_size - 4, 2 * active_size)
    return min(rotation_bound, partition_bound)


def core_coefficient(active_size):
    if active_size < 0:
        raise ValueError("invalid support size")
    if active_size <= 6:
        return s.Integer(2)
    if active_size <= 8:
        return rank_two_coefficient(active_size)
    r = isqrt(active_size)
    mean = s.Rational(2 * (r - 1), 2 * r - 1)
    deficit = s.Rational(
        1, 5 * active_size**2 * (1 + 10 * r * active_size**2) ** (2 * r * r)
    )
    return 2 + (mean - deficit) ** 2 / 2


def mixing(p, q, gauge=None):
    """Test the undamped mixing inequality on the full product of two PPT inputs."""
    if not p.ppt() or not q.ppt():
        return False
    a, d = p.a, q.a
    g = a * d
    scale = [s.sqrt(a[i, i] * d[i, i]) for i in range(a.rows)]
    active = [i for i, v in enumerate(scale) if v != 0]
    w = matrix([1] * a.rows if gauge is None else gauge)
    if w.shape != (a.rows, 1) or not all(v.is_positive is True for v in w):
        raise ValueError("expected one positive gauge weight per index")
    c = core_coefficient(len(active))
    return all(
        nonnegative(g[i, j] * w[j] - c * scale[i] * scale[j] * w[i])
        for i in active
        for j in active
    )


def reciprocal_populations(p, q):
    """All-dimensional PCP projection class, full TCP through six active indices."""
    if not p.ppt() or not q.ppt():
        return False
    active = [i for i in range(p.a.rows) if p.a[i, i] * q.a[i, i] != 0]
    return all(
        nonnegative(a[i, j] * a[j, i] - a[i, i] * a[j, j])
        for a in (p.a, q.a)
        for i, j in combinations(active, 2)
    )


def real_ratio_output(target, relative, phases):
    """Four-site symmetric population and a real correlation ratio K/H."""
    from .exact import norm2, psd

    r, p = matrix(relative), matrix(phases)
    g, h, k = target.a, target.b, target.c
    if (
        g.shape != (4, 4)
        or r.shape != g.shape
        or p.shape != (4, 1)
        or not target.ppt()
        or g != g.T
        or not all(map(nonnegative, h))
    ):
        return False
    if (
        r != r.conjugate()
        or r.diagonal() != s.ones(1, 4)
        or not psd(r)
        or any(norm2(z) != 1 for z in p)
    ):
        return False
    return all(
        s.expand(k[i, j] - h[i, j] * p[i] * p[j].conjugate() * r[i, j]) == 0
        for i, j in combinations(range(4), 2)
    )
