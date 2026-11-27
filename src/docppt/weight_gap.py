"""Rational four-site extreme square outside every Theorem 6 gauge."""

from itertools import combinations

import sympy as s

from .exact import DOC, norm2
from .faces import face_dimension

Q = s.Rational


def example(perturb=True):
    t, sine = Q(40, 401), Q(399, 401)
    n = 10000
    u, v = (
        (Q(n * n - 1, n * n + 1), Q(2 * n, n * n + 1))
        if perturb
        else (s.Integer(1), s.Integer(0))
    )
    rows = s.Matrix([[1, 0], [u, s.I * v], [0, 1], [t, sine]])
    b = rows * rows.H
    phases = s.Matrix([1, (3 + 4 * s.I) / 5, 1, (4 - 3 * s.I) / 5])
    p = s.diag(*(z * z for z in phases))
    c = p * b.conjugate() * p.H
    a = s.eye(4)
    for i, j, val in ((0, 1, u), (0, 3, t), (1, 2, v), (1, 3, 2 * u * t), (2, 3, sine)):
        if val:
            a[i, j], a[j, i] = val, norm2(b[i, j]) / val
    return DOC(a, b, c), phases, t, sine, u, v


def independent_atoms(h, k, i, j):
    """Realize an arbitrary small Gaussian-rational correction on one edge."""
    for flipped, target in enumerate((h, k)):
        for coefficient, axis in zip(target.as_real_imag(), (1, s.I)):
            if coefficient == 0:
                continue
            z = s.sign(coefficient) * axis
            for uj, vj in ((s.conjugate(z), 1), (-s.I * s.conjugate(z), s.I)):
                u, v = s.zeros(4, 1), s.zeros(4, 1)
                u[i] = v[i] = 1
                u[j] = uj
                v[j] = s.conjugate(vj) if flipped else vj
                yield abs(coefficient) / 2, u, v


def build():
    from .certificates import scalar, pack, rect

    p, phases, t, sine, u, v = example()
    target = p.compose(p)
    atoms = []
    for weight, amps in ((2, [1, 1, 0, t]), (2 * sine**2, [0, 0, 1, 1])):
        left = phases.multiply_elementwise(s.Matrix(amps))
        atoms.append((weight, left, left.conjugate()))

    def totals():
        g, h, k = s.zeros(4), s.zeros(4), s.zeros(4)
        for w, left, r in atoms:
            direct = left.multiply_elementwise(r)
            flipped = left.multiply_elementwise(r.conjugate())
            g += w * left.applyfunc(norm2) * r.applyfunc(norm2).T
            h += w * direct * direct.H
            k += w * flipped * flipped.H
        return tuple(m.applyfunc(s.expand) for m in (g, h, k))

    _, h, k = totals()
    for i, j in combinations(range(4), 2):
        atoms.extend(
            independent_atoms(
                s.expand(target.b[i, j] - h[i, j]),
                s.expand(target.c[i, j] - k[i, j]),
                i,
                j,
            )
        )
    g, _, _ = totals()
    m = s.zeros(4)
    for i, j, bound in (
        (0, 1, 2 * u * u),
        (2, 3, 2 * sine * sine),
        (0, 3, 2 * t * t),
        (1, 3, 2 * u * u * t * t),
    ):
        m[i, j] = m[j, i] = bound
    return dict(
        kind="all-gauge-weight-gap-v1",
        input=rect(p),
        output=rect(target),
        lower_moduli=pack(m),
        edge_cap=scalar(Q(1, 16)),
        distance_cap=scalar(Q(3, 20)),
        radius=scalar(Q(1, 1000000)),
        minimum_core_diagonal=scalar(Q(199999, 100000)),
        products=[
            dict(
                weight=scalar(w),
                left=list(map(scalar, left)),
                right=list(map(scalar, r)),
            )
            for w, left, r in atoms
        ],
        classical=pack(target.a - g),
        face_dimension=1,
    )


def verify(obj):
    from .certificates import parse, read, unpack, require

    p, target = map(parse, (obj["input"], obj["output"]))
    g = target.a
    require(
        p.ppt() and p.a.diagonal() == s.ones(1, 4) and p.compose(p) == target,
        "PPT square",
    )
    require(face_dimension(p) == obj["face_dimension"] == 1, "extreme ray")
    for i, j in combinations(range(4), 2):
        require(
            p.a[i, j] * p.a[j, i] == norm2(p.b[i, j]) == norm2(p.c[i, j]),
            "tight input edges",
        )
    require(
        s.im(p.b[0, 1] * p.b[1, 3] * p.b[3, 0]) != 0, "nontrivial triangle holonomy"
    )
    t = p.b[0, 3]
    require(t > 0 and 2 * (1 - p.b[0, 1]) - t * t < 0, "negative triangle comparison")
    m = unpack(obj["lower_moduli"])
    require(
        m.shape == (4, 4)
        and m == m.T
        and m.diagonal() == s.zeros(1, 4)
        and m[0, 2] == m[1, 2] == 0,
        "support of scalar obstruction",
    )
    for i, j in combinations(range(4), 2):
        require(
            0 <= m[i, j] <= 2
            and m[i, j] ** 2 <= max(norm2(target.b[i, j]), norm2(target.c[i, j])),
            "rational lower modulus",
        )
    z, r = read(obj["edge_cap"]), read(obj["distance_cap"])
    delta = (g[2, 2] + g[3, 3] - 2 * m[2, 3]) / 2
    require(min(z, r, delta) >= 0, "nonnegative bounds")
    for i in (0, 1):
        require(g[i, 2] * g[2, i] <= 4 * z * z, "every-gauge weak edge cap")
        require(g[i, i] * delta <= 2 * r * r, "Gram distance cap")
    eps = read(obj["radius"])
    require(eps > 0, "interior radius")
    minimum = read(obj["minimum_core_diagonal"])
    lower = m.applyfunc(lambda entry: max(0, entry - eps))
    require(0 < minimum <= min(2, lower[0, 1]), "necessary core diagonal")
    upper = 2 * (g + eps * s.ones(4)) / minimum
    robust_delta = (upper[2, 2] + upper[3, 3] - 2 * lower[2, 3]) / 2
    for i in (0, 1):
        require(
            upper[i, 2] * upper[2, i] < 4 * z * z
            and upper[i, i] * robust_delta < 2 * r * r,
            "strict neighborhood caps",
        )
    require(
        sum(upper.diagonal()) - sum(lower) + 2 * (lower[0, 3] + lower[1, 3]) * (z + r)
        < 0,
        "uniform contradiction on neighborhood",
    )
    contradiction = sum(g.diagonal()) - sum(m) + 2 * (m[0, 3] + m[1, 3]) * (z + r)
    require(contradiction < 0, "strict all-gauge contradiction")
    sums = [s.zeros(4) for _ in range(3)]
    for item in obj["products"]:
        w = read(item["weight"])
        left, r = (s.Matrix(list(map(read, item[key]))) for key in ("left", "right"))
        require(
            w > 0 and left.shape == r.shape == (4, 1), "Gaussian-rational product ray"
        )
        h = left.multiply_elementwise(r)
        k = left.multiply_elementwise(r.conjugate())
        for idx, mat in enumerate(
            (left.applyfunc(norm2) * r.applyfunc(norm2).T, h * h.H, k * k.H)
        ):
            sums[idx] += w * mat
    classical = unpack(obj["classical"])
    require(
        all(v > 13 * eps for v in classical),
        "strict classical buffer for all edge perturbations",
    )
    sums[0] += classical
    for idx in (1, 2):
        sums[idx] += s.diag(*classical.diagonal())
    require(
        all(
            (left - right).applyfunc(s.expand) == s.zeros(4)
            for left, right in zip(sums, (target.a, target.b, target.c))
        ),
        "exact product reconstruction",
    )
    return contradiction
