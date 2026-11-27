"""A Gaussian-rational separation of diagonal-two coupled Gram kernels."""

from itertools import product

import sympy as s


def inputs():
    q = s.Rational
    lines = s.Matrix([[1, 0], [0, 1], [q(3, 5), q(4, 5)], [q(3, 5), 4 * s.I / 5]])
    samples = [
        (i, j, p)
        for i, j in product(range(4), repeat=2)
        for p in ((1, -1, s.I) if i < 2 and j < 2 else (1,))
    ]
    return lines, samples


def frames(lines, samples):
    hrows, krows = [], []
    for i, j, p in samples:
        x, y = lines.row(i), lines.row(j)
        hrows.append([1] + [p * u * v.conjugate() for u in x for v in y])
        krows.append([p * u for u in x] + list(y))
    return s.Matrix(hrows), s.Matrix(krows)


def build():
    from .certificates import pack, scalar

    lines, samples = inputs()
    return dict(
        kind="coupled-core-obstruction-v1",
        dimension=len(samples),
        lines=pack(lines),
        samples=[[i, j, scalar(p)] for i, j, p in samples],
        tomography_det="-576/625",
        phase_det="8",
        kernel_ranks=[5, 4],
        diagonal_excess_lower_bound=scalar(s.Rational(1, 298120642560000)),
    )


def verify(obj):
    from .certificates import read, require, unpack

    lines = unpack(obj["lines"])
    samples = [(i, j, read(p)) for i, j, p in obj["samples"]]
    n = len(samples)
    require(obj["dimension"] == n == 24, "24 interpolation rows")
    require(
        lines.shape == (4, 2) and all(lines.row(i).norm() ** 2 == 1 for i in range(4)),
        "four unit lines",
    )
    require(samples == inputs()[1], "Cartesian sampling and phase probes")
    tomography = s.Matrix(
        [
            [
                abs(u) ** 2,
                abs(v) ** 2,
                2 * s.re(u * v.conjugate()),
                2 * s.im(u * v.conjugate()),
            ]
            for u, v in lines.tolist()
        ]
    )
    require(
        tomography.det() == s.Rational(obj["tomography_det"]) != 0,
        "Hermitian tomography",
    )
    require(lines[:2, :] == s.eye(2), "basis probes")
    phase = s.Matrix([[1, 2 * s.re(p), -2 * s.im(p)] for p in (1, -1, s.I)])
    require(phase.det() == s.Rational(obj["phase_det"]) != 0, "phase interpolation")
    h, k = frames(lines, samples)
    require([h.rank(), k.rank()] == obj["kernel_ranks"] == [5, 4], "coherent ranges")
    x = s.Matrix.vstack(*(p * lines.row(i) for i, j, p in samples))
    y = s.Matrix.vstack(*(lines.row(j) for i, j, p in samples))
    c, f = x * x.H, y * y.H
    require(
        (h * h.H - s.ones(n) - c.multiply_elementwise(f.conjugate()))
        .applyfunc(s.expand)
        .is_zero_matrix
        and (k * k.H - c - f).applyfunc(s.expand).is_zero_matrix,
        "two Schur sums",
    )
    extract = s.zeros(1, n)
    extract[0, 0] = extract[0, 1] = s.Rational(1, 2)
    require(
        extract * h == s.Matrix([[1, 0, 0, 0, 0]])
        and (extract * h * h.H * extract.T)[0] == 1,
        "unit variance of the scalar coefficient",
    )
    a, b, d, m = s.symbols("a b d m")
    require(
        s.expand((a - b) * (a - d) - (a * (a + m - b - d) - (a * m - b * d))) == 0,
        "squared-modulus elimination",
    )

    def inverse_row_norms(m):
        return [sum(abs(x) for x in row) for row in m.inv().tolist()]

    require(
        inverse_row_norms(tomography) == [1, 1, s.Rational(25, 12), s.Rational(25, 12)]
        and inverse_row_norms(phase) == [1, s.Rational(1, 2), 1],
        "quantitative measurement inverse bounds",
    )
    codimension = 2 * n - sum(obj["kernel_ranks"])
    max_trace = 6 * n
    require(
        codimension == 39
        and 2 * 25**2 < 9 * 12**2
        and 40 == 4 * 5 * 2
        and read(obj["diagonal_excess_lower_bound"])
        == s.Rational(1, 40**4 * codimension * max_trace**3),
        "explicit uniform gap on the diagonal",
    )
