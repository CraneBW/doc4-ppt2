"""Exact DOC algebra. Matrix proofs use SymPy integers and algebraic numbers."""

from dataclasses import dataclass
from itertools import combinations

import sympy as s


def matrix(m):
    a = s.ImmutableMatrix(m)
    if a.has(s.Float):
        raise ValueError("floating-point entries are inadmissible")
    return a.applyfunc(s.expand)


def nonnegative(x):
    x = s.simplify(x)
    if x.is_nonnegative is None:
        raise ValueError(f"undecided exact sign: {x}")
    return bool(x.is_nonnegative)


def norm2(x):
    return s.expand_complex(x * s.conjugate(x)).simplify()


def psd(a):
    a = matrix(a)
    if a != a.H:
        return False
    return all(
        nonnegative(a.extract(idx, idx).det())
        for m in range(1, a.rows + 1)
        for idx in combinations(range(a.rows), m)
    )


def diagonal(a):
    return s.diag(*a.diagonal())


def hadamard(a, b):
    return a.multiply_elementwise(b)


@dataclass(frozen=True)
class DOC:
    a: s.ImmutableMatrix
    b: s.ImmutableMatrix
    c: s.ImmutableMatrix

    def __post_init__(self):
        for name in ("a", "b", "c"):
            object.__setattr__(self, name, matrix(getattr(self, name)))
        d = self.a.rows
        if d < 1 or any(m.shape != (d, d) for m in (self.a, self.b, self.c)):
            raise ValueError("expected matching square matrices")
        if (
            self.a.diagonal() != self.b.diagonal()
            or self.b.diagonal() != self.c.diagonal()
        ):
            raise ValueError("the three diagonals must agree")

    def ppt(self):
        return (
            all(map(nonnegative, self.a))
            and psd(self.b)
            and psd(self.c)
            and all(
                nonnegative(self.a[i, j] * self.a[j, i] - norm2(m[i, j]))
                for i, j in combinations(range(self.a.rows), 2)
                for m in (self.b, self.c)
            )
        )

    def tp(self):
        return all(sum(self.a[:, j]) == 1 for j in range(self.a.cols))

    def compose(self, inner):
        g = self.a * inner.a
        h = hadamard(self.b, inner.b) + hadamard(self.c, inner.c.T)
        k = hadamard(self.b, inner.c) + hadamard(self.c, inner.b.T)
        return DOC(g, h + diagonal(g - h), k + diagonal(g - k))

    def act(self, x):
        x = matrix(x)
        diag = self.a * x.diagonal().T
        return (
            s.diag(*diag)
            + hadamard(self.b - diagonal(self.b), x)
            + hadamard(self.c - diagonal(self.c), x.T)
        )

    def choi(self):
        d = self.a.rows
        out = s.zeros(d * d)
        for i in range(d):
            for j in range(d):
                out[d * i + j, d * i + j] = self.a[i, j]
                if i != j:
                    out[d * i + i, d * j + j] = self.b[i, j]
                    out[d * i + j, d * j + i] = self.c[i, j]
        return out

    def filtered(self, left, right):
        left_scale, right_scale = matrix(left), matrix(right)

        def scaled(v, m):
            return (s.diag(*v) * m * s.diag(*v).H).applyfunc(s.simplify)

        return DOC(
            s.diag(*map(norm2, left_scale)) * self.a * s.diag(*map(norm2, right_scale)),
            scaled(hadamard(left_scale, right_scale), self.b),
            scaled(hadamard(left_scale, right_scale.conjugate()), self.c),
        )

    def adjoint(self):
        return DOC(self.a.T, self.b.conjugate(), self.c)


def tp_pair(outer, inner):
    """Invertible paired filters on the positive-column stratum."""
    c = [sum(outer.a[:, j]) for j in range(outer.a.cols)]
    total = outer.a * inner.a
    e = [sum(total[:, j]) for j in range(total.cols)]
    if any(x.is_positive is not True for x in c + e):
        raise ValueError("zero column: use the classical perturbation/closure argument")
    one = [1] * len(c)
    return (
        outer.filtered(one, [1 / s.sqrt(x) for x in c]),
        inner.filtered([s.sqrt(x) for x in c], [1 / s.sqrt(x) for x in e]),
    )


def comparison(triple):
    d = triple.a.rows
    return s.Matrix(
        d,
        d,
        lambda i, j: (
            triple.a[i, i]
            if i == j
            else -s.sqrt(max(norm2(triple.b[i, j]), norm2(triple.c[i, j])))
        ),
    )


def atom(pop_left, pop_right, h, k):
    p, q, h, k = map(matrix, (pop_left, pop_right, h, k))
    if not all(map(nonnegative, list(p) + list(q))):
        raise ValueError("negative atom population")
    if not all(
        norm2(h[i]) == norm2(k[i]) == s.simplify(p[i] * q[i]) for i in range(len(p))
    ):
        raise ValueError("incompatible magnitudes")
    return DOC(p * q.T, (h * h.H).applyfunc(s.expand), (k * k.H).applyfunc(s.expand))


def edge_valid(x, y, z, w, h, k):
    """Two-site TCP lemma: diagonals x,y and directed populations z,w."""
    return all(map(nonnegative, [x, y, z, w])) and all(
        nonnegative(prod - norm2(v)) for prod in (x * y, z * w) for v in (h, k)
    )
