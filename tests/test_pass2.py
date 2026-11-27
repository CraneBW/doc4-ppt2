"""Regressions for the second-pass duals, exact countercriteria and artifacts."""

import json
import re
from hashlib import sha256
from itertools import combinations
from pathlib import Path

import numpy as np
import pytest
import sympy as s

from docppt import boundary_family, core_gap, weight_gap
from docppt.adversarial import DualSearch, anchor_state, array, choi_witness, value
from docppt.alternate import factor_weights
from docppt.certificates import parse, unpack, verify
from docppt.criteria import core_coefficient, rank_two_coefficient, real_ratio_output
from docppt.exact import DOC
from docppt.extremes import face_counts, ray
from docppt.lean_data import render, render_tp
from docppt.search import compose, factors
from docppt.weight_search import WeightSearch

ROOT = Path(__file__).resolve().parents[1]


def data(name):
    return json.loads((ROOT / "certificates" / name).read_text())


def test_all_gauge_strict_gap_and_product_vectors():
    obj = data("all-gauge-gap-4.json")
    assert obj == weight_gap.build()
    assert weight_gap.verify(obj) == -s.Rational(
        4799614717600000480, 1608010032160200160801
    )
    assert len(obj["products"]) == 16
    assert min(unpack(obj["classical"])) > s.Rational(1, 250)
    obj["products"][0]["right"][1] = ["1", "1"]
    with pytest.raises(ValueError, match="reconstruction"):
        weight_gap.verify(obj)


@pytest.mark.parametrize(
    "key,bad",
    [("radius", ["1", "0"]), ("edge_cap", ["0", "0"]), ("distance_cap", ["0", "0"])],
)
def test_bounds_reject_bad_neighborhood_or_gauge_caps(key, bad):
    obj = data("all-gauge-gap-4.json")
    obj[key] = bad
    with pytest.raises(ValueError):
        verify(obj)


def test_structured_weight_sweep_has_exact_classification():
    from collections import Counter

    obj = data("weights-positive-4.json")
    boundary_family.check_structured(obj)
    assert Counter(row["certificate"]["method"] for row in obj["records"]) == {
        "width-two": 22,
        "selector": 5,
    }
    obj["records"].pop()
    with pytest.raises(ValueError, match="coverage"):
        boundary_family.check_structured(obj)


def test_rank_and_phase_obstruction():
    obj = data("coupled-core-gap-24.json")
    assert obj == core_gap.build()
    core_gap.verify(obj)
    obj["lines"][3] = obj["lines"][2]
    with pytest.raises(ValueError, match="tomography"):
        core_gap.verify(obj)


def test_core_excess_is_a_certified_rational():
    obj = data("coupled-core-gap-24.json")
    assert obj["diagonal_excess_lower_bound"] == ["1/298120642560000", "0"]
    obj["diagonal_excess_lower_bound"] = ["1/100", "0"]
    with pytest.raises(ValueError, match="uniform gap"):
        core_gap.verify(obj)


@pytest.mark.parametrize("n", [7, 8])
def test_rank_two_improves_previous_bound(n):
    assert 2 < core_coefficient(n) == rank_two_coefficient(n) < s.Rational(20, 9)
    if n == 7:
        assert core_coefficient(n) == s.Rational(31, 14)
    delta = s.Rational(2, 5 * n**2)
    assert delta**4 / 768 == s.Rational(1, 30000 * n**8)


def test_real_ratio_square_with_varying_sector_ratios():
    v = s.Matrix(
        [
            [1, 0],
            [s.Rational(3, 5), s.Rational(4, 5)],
            [0, 1],
            [-s.Rational(4, 5), s.Rational(3, 5)],
        ]
    )
    b = v * v.T
    a = b.applyfunc(abs)
    levels = list(map(s.Integer, [1, 2, 3, 4]))
    phase = s.Matrix([1, s.I, -1, (3 + 4 * s.I) / 5])
    c = s.Matrix(
        4,
        4,
        lambda i, j: (
            phase[i]
            * phase[j].conjugate()
            * b[i, j]
            * min(levels[i], levels[j])
            / max(levels[i], levels[j])
        ),
    )
    p = DOC(a, b, c)
    r = s.Matrix(
        4, 4, lambda i, j: 2 * levels[i] * levels[j] / (levels[i] ** 2 + levels[j] ** 2)
    )
    target = p.compose(p)
    assert p.ppt() and c.rank() > b.rank()
    assert real_ratio_output(target, r, phase)
    assert not real_ratio_output(target, s.ones(4), phase)
    assert r.det() == s.prod(
        ((i * i - j * j) / (i * i + j * j)) ** 2 for i, j in combinations(levels, 2)
    )


def test_weak_path_family_and_rational_tp():
    z = data("boundary-family.json")
    boundary_family.verify(z)
    assert parse(z["outer"]).tp() and parse(z["inner"]).tp()
    assert z["outer"] != z["inner"]
    assert parse(z["single"]).tp()
    assert len(z["square_products"]) == len(z["products"]) == 16
    assert min(z["polynomial_descending"]) > 0
    z["middle"][0] = ["1", "0"]
    with pytest.raises(ValueError):
        boundary_family.verify(z)


@pytest.mark.parametrize("d", [4, 5])
def test_singly_doubly_tight_and_sparse_extremes(d):
    sparse = face_counts(ray(d, "sparse"))
    assert sparse["nullity"] == 1 and sparse["zero"] == 1
    assert sparse["double"] == 1 and sparse["single"] == {4: 4, 5: 8}[d]
    assert sparse["reciprocal_failures"] == d * (d - 1) // 2
    assert face_counts(ray(d, "gap"))["nullity"] == 1


def test_factor_objective_and_square_derivative_with_two_complex_sectors():
    p, q = factors(4, "full", "independent", 574)
    g, h, k = factors(4, "rank2", "independent", 209)[0]
    w = (g, h - np.diag(h.diagonal()), k - np.diag(k.diagonal()))
    assert value(compose(p, q), w) == pytest.approx(
        value(p, factor_weights(q, w, True))
    )
    assert value(compose(p, q), w) == pytest.approx(
        value(q, factor_weights(p, w, False))
    )
    d = tuple(a - b for a, b in zip(q, p))
    grad = sum(value(d, factor_weights(p, w, outer)) for outer in (True, False))
    assert value(compose(q, q), w) == pytest.approx(
        value(compose(p, p), w) + grad + value(compose(d, d), w)
    )


@pytest.mark.parametrize("mode", ["ldoi", "cldui"])
def test_whole_dual_and_independently_detected_anchor(mode):
    d = 4
    q = anchor_state(d)
    w, diag = DualSearch(d, mode).solve(q, eps=2e-7)
    assert diag["dual"] < -0.3 and diag["gap"] < 1e-5
    assert value(q, choi_witness(d)) == pytest.approx(-1.5)
    assert value(q, w) / q[0].sum() == pytest.approx(diag["dual"])
    identity = (np.ones((d, d)), np.eye(d), np.eye(d))
    w, diag = DualSearch(d, mode, anchor=q).solve(identity)
    assert abs(diag["dual"] - 1) < 1e-5 and diag["anchor_pairing"] < -0.00999


def test_full_lmi_and_gauge_free_relaxation_detect_square():
    p = array(ray(4, "gap"))
    m = WeightSearch()
    m.set(compose(p, p))
    val, _ = m.solve(m.relaxed)
    assert val < -0.004
    m.ratios.value = np.ones((4, 4))
    fixed, _ = m.solve(m.fixed)
    assert fixed < -0.004
    pop = np.array(
        [[6, 3, 3.3, 4], [4.1, 5, 4, 3.4], [3.9, 4.4, 4.5, 3.7], [4.4, 3, 4.8, 5.2]]
    )
    h, k = np.full((4, 4), 0.9), np.full((4, 4), 0.8)
    np.fill_diagonal(h, pop.diagonal())
    np.fill_diagonal(k, pop.diagonal())
    t = (pop, h, k)
    m.set(t)
    positive, _ = m.solve(m.fixed)
    assert positive > 1


def test_ledger_hashes_and_all_preserved_squares():
    folder = ROOT / "docs/search/pass2"
    report = json.loads((folder / "summary.json").read_text())
    for name, digest in report["sha256"].items():
        assert sha256((folder / name).read_bytes()).hexdigest() == digest
    for name, count in (("dual", 36), ("anchored", 24)):
        traces = [
            json.loads(z) for z in (folder / (name + ".jsonl")).read_text().splitlines()
        ]
        assert len(traces) == count
        for row in traces:
            assert len(row["history"]) == 4
            if row["relation"] == "square":
                assert row["outer"] == row["inner"]
            for e in row["history"]:
                if row["mode"] == "cldui":
                    assert not np.any(e["witness"][2])
                elif row["mode"] == "ldui":
                    assert not np.any(e["witness"][1])
                if name == "anchored":
                    assert e["oracle"]["anchor_pairing"] < -0.00999
    assert (ROOT / "lean/DocPpt/PassTwoData.lean").read_text() == render(
        data("all-gauge-gap-4.json")
    )


def test_tp_lean_data_matches_rational_channels():
    assert (ROOT / "lean/DocPpt/TPData.lean").read_text() == render_tp(
        data("boundary-family.json")
    )


def test_proof_math_delimiters_and_control_characters():
    doc = (ROOT / "docs/PROOF_NOTES.md").read_text()
    assert not any(ord(x) < 32 and x != "\n" for x in doc)
    math = None
    plain = re.sub(r"~~~.*?~~~|\x60[^\x60]*\x60|\]\([^)\n]*\)", "", doc, flags=re.S)
    delimiters = re.compile(r"\\[\[\]()]", re.M)
    pos = 0
    for item in delimiters.finditer(plain):
        if math is None:
            assert item[0] in (r"\(", r"\[")
            assert not re.search(r"\\[A-Za-z]+|\w_\{", plain[pos : item.start()])
            math = item[0]
        else:
            assert item[0] == {r"\(": r"\)", r"\[": r"\]"}[math]
            segment = plain[pos : item.start()]
            assert segment.count("{") == segment.count("}")
            math = None
        pos = item.end()
    assert math is None and not re.search(r"\\[A-Za-z]+|\w_\{", plain[pos:])
    assert r"\min(1,1/\rho(T))" in doc and r"\(m_{ij}\)" in doc
