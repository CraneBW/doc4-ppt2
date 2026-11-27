"""Small Gaussian-rational two-column Gram frames on exposed PPT faces."""

from itertools import combinations

import sympy as s

from .exact import DOC, norm2
from .faces import face_dimension


def ray(d, family, variant=0):
    if family == "gap" and d in (4, 5):
        from .weight_gap import example

        p, *_ = example()
        if d == 4:
            return p
        # Duplicate a Gram row, with a nonreal phase in each sector. Its range
        # directions are already fixed on the original four principal rows.
        ix = [0, 1, 2, 3, 1]
        b = p.b.extract(ix, ix)
        c = p.c.extract(ix, ix)
        z = s.diag(1, 1, 1, 1, s.I)
        b = z * b * z.H
        c = z.H * c * z
        a = s.eye(5)
        a[:4, :4] = p.a
        for i in range(4):
            bound = norm2(b[i, 4])
            a[i, 4] = s.Rational(i + 1, 3)
            a[4, i] = bound / a[i, 4]
        return DOC(a, b, c)
    if d not in (4, 5) or family not in ("single", "double", "sparse", "cluster"):
        raise ValueError("unsupported extreme-ray family")
    q = s.Rational
    i = s.I
    rows = [
        (1, 0),
        (q(3, 5), q(4, 5)),
        (q(5, 13), 12 * i / 13),
        (q(4, 5), q(3, 5) * (3 + 4 * i) / 5),
        (q(12, 13), -5 * i / 13),
    ]
    other = [
        (1, 0),
        (q(12, 13), 5 * i / 13),
        (q(4, 5), q(3, 5)),
        (q(5, 13), q(12, 13) * (4 - 3 * i) / 5),
        (q(3, 5), -4 * i / 5),
    ]
    if family == "sparse":
        rows[1] = other[1] = (0, 1)
    if family == "cluster":
        rows = [
            (1, 0),
            (q(99, 101), q(20, 101)),
            (q(99, 101), 20 * i / 101),
            (q(40, 401), q(399, 401)),
            (q(12, 13), -5 * i / 13),
        ]
    v = s.Matrix(rows[:d])
    u = s.Matrix(other[:d])
    b = v * v.H
    phases = s.diag(*[1, i, -1, (3 + 4 * i) / 5, -i][:d])
    c0 = u * u.H if family in ("single", "sparse") else b.conjugate()
    c = phases * c0 * phases.H
    a = s.eye(d)
    directions = [q(1, 2), q(3, 2), q(3, 4), q(2), q(5, 4), q(7, 4)]
    for k, (left, right) in enumerate(combinations(range(d), 2)):
        square = max(norm2(b[left, right]), norm2(c[left, right]))
        if square:
            forward = directions[(k + variant) % len(directions)]
            a[left, right], a[right, left] = forward, square / forward
    return DOC(a, b, c)


def face_counts(p):
    singles = doubles = zeros = reciprocal_failures = 0
    for i, j in combinations(range(p.a.rows), 2):
        bound = p.a[i, j] * p.a[j, i]
        if bound < p.a[i, i] * p.a[j, j]:
            reciprocal_failures += 1
        count = sum(bound == norm2(m[i, j]) for m in (p.b, p.c))
        if bound == 0:
            zeros += 1
        elif count == 1:
            singles += 1
        elif count == 2:
            doubles += 1
    return dict(
        nullity=face_dimension(p),
        single=singles,
        double=doubles,
        zero=zeros,
        reciprocal_failures=reciprocal_failures,
    )
