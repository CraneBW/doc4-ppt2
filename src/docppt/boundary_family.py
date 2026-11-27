"""A rational TP pair, a connected five-site square, and a parametric gap."""

from math import isqrt

import sympy as s

from .exact import DOC, norm2
from .weight_gap import build as square_ledger, example


def reciprocal_floor(x, den):
    """Exact lower grid neighbor of 1/sqrt(x)."""
    return s.Rational(isqrt(int(den**2 * x.q // x.p)), den)


def complete_columns(p):
    a = s.Matrix(p.a)
    for j in range(4):
        deficit = 1 - sum(a[:, j])
        if deficit < 0:
            raise ValueError("overfull column")
        a[0 if j == 2 else 2, j] += deficit
    return DOC(a, p.b, p.c)


def connected_square(p, eta):
    out = [s.diag(m, 1) for m in (p.a, p.b, p.c)]
    return DOC(*((1 - eta) * m + eta * s.ones(5) for m in out))


def family_polynomial():
    y = s.Symbol("y")
    n = y + 6
    t = 2 * n / (1 + n * n)
    s0 = (n * n - 1) / (1 + n * n)
    bound = 2 - 4 * (1 - t * s0**3 / 2) ** 2 + 4 * t * t * (2 + t * t)
    return [int(x) for x in s.Poly(s.cancel(-bound * (1 + n * n) ** 8), y).all_coeffs()]


def build():
    from .certificates import pack, rect, scalar, read

    p, *_ = example()
    ones = s.ones(4, 1)
    den = 10**12
    r = s.Matrix([reciprocal_floor(sum(p.a[:, j]), den) for j in range(4)])
    outer = complete_columns(p.filtered(ones, r))
    interim = p.filtered(r.applyfunc(lambda n: 1 / n), ones)
    z = s.Matrix([reciprocal_floor(sum(interim.a[:, j]), den) for j in range(4)])
    inner = complete_columns(interim.filtered(ones, z))
    base = square_ledger()
    # A rational approximation to the square root of a left Perron vector.
    # Only the verified componentwise column sums enter the proof.
    gauge = s.Matrix([den, 983456893869, 1118586751727, 1179181163633]) / den
    inverse = gauge.applyfunc(lambda x: 1 / x)
    conjugated = p.filtered(gauge, inverse)
    alpha = 1 / max(sum(conjugated.a[:, j]) for j in range(4))
    single = complete_columns(
        DOC(*(alpha * m for m in (conjugated.a, conjugated.b, conjugated.c)))
    )

    def transformed_products(left, right, weight):
        return [
            dict(
                weight=scalar(read(term["weight"]) * weight),
                left=[scalar(read(z) * left[i]) for i, z in enumerate(term["left"])],
                right=[scalar(read(z) * right[i]) for i, z in enumerate(term["right"])],
            )
            for term in base["products"]
        ]

    eta = s.Rational(1, 10**9)
    five = connected_square(p, eta)
    return dict(
        kind="extended-boundary-v1",
        outer=rect(outer),
        inner=rect(inner),
        middle=pack(r),
        external=pack(z),
        products=transformed_products(ones, z, 1),
        single=rect(single),
        similarity=pack(gauge),
        scale=scalar(alpha),
        square_products=transformed_products(gauge, inverse, alpha**2),
        five=rect(five),
        mix=scalar(eta),
        polynomial_descending=family_polynomial(),
    )


def verify(obj):
    from .certificates import read, unpack, parse, require

    p, *_ = example()
    sq = p.compose(p)
    eps = s.Rational(1, 1000000)
    outer, inner = map(parse, (obj["outer"], obj["inner"]))
    r, z = map(unpack, (obj["middle"], obj["external"]))
    one = s.ones(4, 1)
    require(
        r.shape == z.shape == (4, 1) and all(v > 0 for v in [*r, *z]),
        "positive rational filters",
    )
    require(all(q.ppt() and q.tp() for q in (outer, inner)), "two TP PPT channels")
    first = outer.filtered(one, r.applyfunc(lambda u: 1 / u))
    second = inner.filtered(r, z.applyfunc(lambda u: 1 / u))
    for q in (first, second):
        require(
            q.a.diagonal() == one.T and q.b == p.b and q.c == p.c,
            "unit-diagonal coherence frames",
        )
        require(
            q.a.extract([0, 1, 3], [0, 1, 3]) == p.a.extract([0, 1, 3], [0, 1, 3]),
            "non-EB triangle is preserved",
        )
        require(all(v >= 0 for v in q.a - p.a), "classical population completion")
    product = outer.compose(inner)
    normal = first.compose(second)
    require(normal.filtered(one, z) == product, "exact external equivalence")
    require(all(0 <= v < eps for v in normal.a - sq.a), "all-gauge gap neighborhood")
    check_products(product, obj["products"])
    single = parse(obj["single"])
    similarity = unpack(obj["similarity"])
    alpha = read(obj["scale"])
    require(
        single.tp()
        and single.ppt()
        and alpha > 0
        and similarity.shape == (4, 1)
        and all(x > 0 for x in similarity),
        "single rational TP channel",
    )
    unit = single.filtered(similarity.applyfunc(lambda v: 1 / v), similarity)
    unit = DOC(*(m / alpha for m in (unit.a, unit.b, unit.c)))
    triangle = [0, 1, 3]
    require(
        unit.b == p.b
        and unit.c == p.c
        and unit.a.diagonal() == one.T
        and unit.a.extract(triangle, triangle) == p.a.extract(triangle, triangle),
        "unit square and non-EB triangle",
    )
    require(all(0 <= x < eps for x in unit.a**2 - sq.a), "rational TP square gap")
    check_products(single.compose(single), obj["square_products"])
    eta = read(obj["mix"])
    five = parse(obj["five"])
    require(
        0 < eta < 1 and five == connected_square(p, eta) and five.ppt(),
        "connected PPT extension",
    )
    out = five.compose(five)
    require(
        all(norm2(out.b[i, 4]) > 0 for i in range(4)), "five connected active indices"
    )
    for mat, orig in zip((out.a, out.b, out.c), (sq.a, sq.b, sq.c)):
        require(
            all(norm2(v) < eps * eps for v in mat[:4, :4] - orig),
            "principal gap persists",
        )
    coeff = obj["polynomial_descending"]
    require(
        coeff == family_polynomial() and len(coeff) == 17 and all(v > 0 for v in coeff),
        "half-line sign certificate",
    )


def check_products(product, terms):
    from .certificates import read, require

    require(len(terms) == 16, "sixteen product atoms")
    g, h, k = s.zeros(4), s.zeros(4), s.zeros(4)
    for term in terms:
        w = read(term["weight"])
        left, v = (s.Matrix(list(map(read, term[key]))) for key in ("left", "right"))
        require(w > 0 and left.shape == v.shape == (4, 1), "positive product")
        direct = left.multiply_elementwise(v)
        flip = left.multiply_elementwise(v.conjugate())
        g += w * left.applyfunc(norm2) * v.applyfunc(norm2).T
        h += w * direct * direct.H
        k += w * flip * flip.H
    leftover = product.a - g
    require(all(x > 0 for x in leftover), "positive TP classical decomposition")
    for actual, gram in ((product.b, h), (product.c, k)):
        require(
            (actual - gram - s.diag(*leftover.diagonal())).applyfunc(s.expand)
            == s.zeros(4),
            "TP product Gram reconstruction",
        )


def structured_positives():
    """The 24 positive extreme pairs and three positive weak-path squares."""
    from itertools import combinations
    from . import bulk
    from .extremes import ray

    def encode(p):
        unit = s.ilcm(
            1,
            *[s.denom(z) for m in (p.a, p.b, p.c) for v in m for z in v.as_real_imag()],
        )

        def upper(m):
            return [
                [int(unit * z) for z in m[i, j].as_real_imag()]
                for i, j in combinations(range(4), 2)
            ]

        return dict(
            a=[[int(unit * z) for z in row] for row in p.a.tolist()],
            b=upper(p.b),
            c=upper(p.c),
        )

    seeds = {
        f: encode(ray(4, f)) for f in ("single", "double", "sparse", "cluster", "gap")
    }
    cases = {
        f"seed/{k}/{j}": (p, q)
        for k, p in seeds.items()
        for j, q in seeds.items()
        if (k, j) != ("gap", "gap")
    }
    t, sine = s.Rational(3, 5), s.Rational(4, 5)
    b = s.Matrix([[1, 1, 0, t], [1, 1, 0, t], [0, 0, 1, sine], [t, t, sine, 1]])
    for skew in (1, 2, 6):
        a = b.copy()
        a[1, 3] *= skew
        a[3, 1] /= skew
        q = encode(DOC(a, b, b))
        cases[f"two-pairs/3/{skew}"] = (q, q)
    rows = []
    for case, (outer, inner) in cases.items():
        row = dict(case=case, d=4, outer=outer, inner=inner)
        row["certificate"] = bulk.find_certificate(bulk.product_data(row))
        rows.append(row)
    return dict(kind="structured-weight-positives-v1", records=rows)


def check_structured(obj):
    from . import bulk
    from .certificates import require

    expected = structured_positives()
    require(len(obj["records"]) == 27, "positive structured coverage")
    for row, source in zip(obj["records"], expected["records"], strict=True):
        require(
            all(row[k] == source[k] for k in ("case", "d", "outer", "inner")),
            "exact structured pair",
        )
        require(
            bulk.verify_record(row) in ("width-two", "selector"),
            "explicit feasible weight",
        )
