from itertools import product

import pytest
import sympy as s

from docppt.certificates import (
    exceptional_example,
    clustered_example,
    horn_example,
    mixing_example,
    five_cycle_channels,
    read,
    bundle,
    verify,
)
from docppt.criteria import core_coefficient, mixing, reciprocal_populations
from docppt.exact import DOC, atom, comparison, edge_valid, norm2, psd, tp_pair
from docppt.faces import clustered_square, face_dimension
from docppt.selector import valid

Q = s.Rational


def test_complex_action_and_choi_on_all_matrix_units():
    p = clustered_square()
    q = p.adjoint()
    t = p.compose(q)
    choi = t.choi()
    for i, j in product(range(4), repeat=2):
        x = s.zeros(4)
        x[i, j] = 1
        y = p.act(q.act(x)).applyfunc(s.expand)
        assert y == t.act(x).applyfunc(s.expand)
        assert y == choi.extract(
            [4 * h + i for h in range(4)], [4 * k + j for k in range(4)]
        )
    assert norm2(t.c[1, 2]) != 0


def test_filter_phase_gauge_and_tp():
    p = clustered_square()
    q = p.adjoint()
    left = [1 + s.I, 2, 3, -s.I]
    middle = [s.I, 1 - s.I, 2, 1]
    right = [2, 1 + s.I, -1, 1]
    t = p.filtered(left, middle).compose(
        q.filtered([1 / s.sympify(x) for x in middle], right)
    )
    assert t == p.compose(q).filtered(left, right)
    a, b = tp_pair(p, q)
    g = p.a * q.a
    scale = [1 / s.sqrt(sum(g[:, j])) for j in range(4)]
    assert a.tp() and b.tp() and a.ppt() and b.ppt()
    lhs, rhs = a.compose(b), p.compose(q).filtered([1] * 4, scale)
    for middle, n in zip((lhs.a, lhs.b, lhs.c), (rhs.a, rhs.b, rhs.c)):
        assert (middle - n).applyfunc(s.simplify).is_zero_matrix


def test_zero_support_ppt_and_bad_hermitian():
    z = s.diag(1, 0)
    t = DOC(z, z, z)
    assert t.ppt()
    with pytest.raises(ValueError, match="zero column"):
        tp_pair(t, t)
    assert not psd([[1, s.I], [s.I, 1]])
    assert not psd([[1, 2], [2, 1]])
    assert not DOC(s.eye(2), s.ones(2), s.eye(2)).ppt()
    assert not DOC(s.Matrix([[1, -1], [-1, 1]]), s.eye(2), s.eye(2)).ppt()
    with pytest.raises(ValueError, match="floating"):
        DOC(s.eye(2) * 1.0, s.eye(2), s.eye(2))
    with pytest.raises(ValueError, match="diagonals"):
        DOC(s.eye(2), 2 * s.eye(2), s.eye(2))


def test_atoms_and_edge_determinants():
    a = atom([2, 3], [1, 0], [1 + s.I, 0], [1 - s.I, 0])
    assert a.ppt()
    with pytest.raises(ValueError, match="incompatible"):
        atom([1, 1], [1, 1], [1, 1], [0, 1])
    assert edge_valid(1, 4, 2, 2, 2 * s.I, 1 + s.I)
    assert not edge_valid(1, 3, 2, 2, 2 * s.I, 1 + s.I)
    assert not edge_valid(1, 4, 2, 1, 2 * s.I, 1 + s.I)


@pytest.mark.parametrize("d", [2, 3, 4, 5, 7])
def test_exact_width_two_sharpness(d):
    p = DOC(s.ones(d), s.ones(d), s.ones(d))
    t = p.compose(p)
    eta = Q(d, 2 * (d - 1))
    for e, sign in [(eta, 0), (eta + Q(1, 100), -1)]:
        h = s.diag(*t.a.diagonal()) + e * (t.b - s.diag(*t.a.diagonal()))
        m = comparison(DOC(t.a, h, h))
        assert s.sign(sum(m)) == sign
        if sign == 0:
            assert m == Q(d, d - 1) * (d * s.eye(d) - s.ones(d))


def test_symbolic_budget_and_modulus_identities():
    x = s.symbols("x:8", real=True)
    b, c, e, f = (x[i] + s.I * x[i + 1] for i in range(0, 8, 2))
    h, k = b * e + c * s.conjugate(f), b * f + c * s.conjugate(e)
    assert (
        s.expand(
            h * h.conjugate()
            - k * k.conjugate()
            - (b * b.conjugate() - c * c.conjugate())
            * (e * e.conjugate() - f * f.conjugate())
        )
        == 0
    )
    t, r = s.symbols("t r", positive=True)
    lam = 2 * t / (1 + t)
    assert s.factor(1 + t - 2 * lam**2 - 4 * (1 - lam) ** 2 * t / (1 - t)) == (
        t - 1
    ) ** 2 / (t + 1)
    # Exact antiderivative for the survival function of the minimum.
    y = s.symbols("y", positive=True)
    assert (
        s.simplify(s.diff(r * y ** (2 * r - 1) / (2 * r - 1), y) - r * y ** (2 * r - 2))
        == 0
    )


@pytest.mark.parametrize(
    "builder",
    [
        exceptional_example,
        mixing_example,
        horn_example,
        clustered_example,
        five_cycle_channels,
    ],
)
def test_certificate_generation_and_tamper(builder):
    c = builder()
    verify(c)
    if builder == exceptional_example:
        c["atoms"][0]["h"][0] = ["999", "0"]
    elif builder == mixing_example:
        c["output"][0][0][1] = ["0", "0"]
    elif builder == horn_example:
        c["pairing"] = ["0", "0"]
    elif builder == five_cycle_channels:
        c["edges"][0]["budget"][0] = ["0", "0"]
        c["edges"][0]["h"] = ["1", "0"]
    else:
        c["residual_bound"][0][3] = ["0", "0"]
    with pytest.raises(ValueError):
        verify(c)


def test_manifest(tmp_path):
    bundle(tmp_path, True)
    path = tmp_path / "horn-control-5.json"
    path.write_bytes(path.read_bytes() + b" ")
    with pytest.raises(ValueError, match="SHA-256"):
        bundle(tmp_path)
    with pytest.raises(ValueError):
        read(["1/0", "0"])


def test_extreme_rank_and_five_cycle_guard():
    p = clustered_square()
    assert face_dimension(p) == 1
    d = 4
    t = DOC(s.ones(d), s.eye(d), s.eye(d))
    assert face_dimension(t) > 1
    x = s.eye(5)
    x[0, 1] = 1
    assert face_dimension(DOC(x, s.eye(5), s.eye(5))) == 6
    p = DOC(s.ones(5), s.ones(5), s.ones(5))
    zero = s.zeros(5)
    assert not valid(p, p, s.ones(5), s.ones(5, 1), zero)
    assert valid(p, p, s.ones(5), s.ones(5, 1), zero, s.ones(5, 1))


def test_mixing_support_and_general_bound():
    assert [core_coefficient(n) for n in (0, 4, 5, 6, 7, 9)] == [
        2,
        2,
        2,
        2,
        Q(31, 14),
        2 + (Q(4, 5) - Q(1, 5 * 9**2 * (1 + 30 * 9**2) ** 18)) ** 2 / 2,
    ]
    d = 7
    a = (s.eye(d) + s.ones(d)) / 2
    classical = DOC(a, s.eye(d), s.eye(d))
    assert mixing(classical, classical)
    assert min(a * a) == Q(9, 4)
    assert not reciprocal_populations(classical, classical)
    c = exceptional_example()
    from docppt.certificates import parse

    p, q = parse(c["outer"]), parse(c["inner"])
    assert reciprocal_populations(p, q) and not mixing(p, q)
    t = DOC(s.zeros(2), s.zeros(2), s.zeros(2))
    assert mixing(t, t)
    with pytest.raises(ValueError, match="positive gauge"):
        mixing(t, t, [0, 1])


def test_bulk_archive_and_rejection():
    from collections import Counter
    from copy import deepcopy
    import json
    from pathlib import Path

    from docppt.bulk import verify_record

    root = Path(__file__).resolve().parents[1]
    rows = json.loads((root / "certificates/integer-neighbors.json").read_text())[
        "records"
    ]
    counts = Counter((row["d"], verify_record(row)) for row in rows)
    assert counts == {
        (4, "width-two"): 413,
        (4, "selector"): 25,
        (5, "width-two"): 445,
        (5, "selector"): 41,
    }
    bad = deepcopy(next(r for r in rows if r["certificate"]["method"] == "selector"))
    bad["certificate"]["lam"] = [100] * bad["d"]
    with pytest.raises(ValueError, match="residual comparison"):
        verify_record(bad)
    bad = deepcopy(rows[0])
    bad["outer"]["b"][0] = [10**20, 1]
    with pytest.raises(ValueError, match="cross-bound"):
        verify_record(bad)
