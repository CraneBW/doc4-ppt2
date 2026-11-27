"""Linear equations for the minimal PPT face through a DOC triple."""

import sympy as s
from .exact import norm2


def hermitian_variables(rank, prefix):
    x = s.zeros(rank)
    params = []

    def new():
        v = s.Symbol(f"{prefix}{len(params)}", real=True)
        params.append(v)
        return v

    for i in range(rank):
        x[i, i] = new()
        for j in range(i + 1, rank):
            x[i, j] = new() + s.I * new()
            x[j, i] = x[i, j].conjugate()
    return params, x


def face_dimension(t):
    """Compute the exact real dimension, allowing singular factors and one-way edges.

    Column spaces supply bases for all central-block face perturbations.
    For each 2-by-2 block a two-sided tangent annihilates its kernel.
    """
    if not t.ppt():
        raise ValueError("outside the PPT cone")
    d = t.a.rows
    variables, equations, changes = [], [], []
    for label, mat in (("b", t.b), ("c", t.c)):
        cols = mat.columnspace()
        v, x = hermitian_variables(len(cols), label)
        variables.extend(v)
        basis = s.Matrix.hstack(*cols) if cols else s.zeros(d, 0)
        changes.append(basis * x * basis.H)
    db, dc = changes
    da = s.zeros(d)
    for i in range(d):
        da[i, i] = db[i, i]
        equations.append(db[i, i] - dc[i, i])
        for j in range(d):
            if i == j:
                continue
            if t.a[i, j] != 0:
                da[i, j] = s.Symbol(f"a{i}_{j}", real=True)
                variables.append(da[i, j])
    for i in range(d):
        for j in range(i + 1, d):
            for m, dm in ((t.b, db), (t.c, dc)):
                block = s.Matrix([[t.a[i, j], m[i, j]], [m[j, i], t.a[j, i]]])
                deriv = s.Matrix([[da[i, j], dm[i, j]], [dm[j, i], da[j, i]]])
                for v in block.nullspace():
                    equations.extend(deriv * v)
    rows = [
        r
        for expr in equations
        for r in expr.expand(complex=True).as_real_imag()
        if r != 0
    ]
    if not variables:
        return 0
    coeffs, _ = s.linear_eq_to_matrix(rows, variables)
    return len(variables) - coeffs.rank()


def clustered_square():
    from .exact import DOC

    q = s.Rational
    u, v = q(99, 101), q(20, 101)
    w, z = q(40, 401), q(399, 401)
    rows = s.Matrix([[1, 0], [u, v], [u, s.I * v], [w, z]])
    b = rows * rows.H
    phases = s.diag(1, 1, 1, s.I)
    c = phases * b.conjugate() * phases.H
    a = s.eye(4)
    upper = {
        (0, 1): u,
        (0, 2): u,
        (0, 3): w,
        (1, 2): 1,
        (1, 3): u * w + v * z,
        (2, 3): q(1, 5),
    }
    for (i, j), x in upper.items():
        a[i, j], a[j, i] = x, norm2(b[i, j]) / x
    return DOC(a, b, c)
