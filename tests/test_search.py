from collections import Counter
from pathlib import Path

import numpy as np
import pytest

from docppt.dps import Extension
from docppt.search import FAMILIES, RELATIONS, compose, factors, scores


@pytest.mark.parametrize(
    "d,t,largest",
    [(4, 2, 10), (4, 3, 28), (4, 4, 58), (5, 2, 13), (5, 3, 45), (5, 4, 99)],
)
def test_ldoi_published_block_dimensions(d, t, largest):
    model = Extension(d, t)
    assert max(n for n, _, _ in model.block_maps) == largest
    if d == 4 and t == 2:
        assert Counter(n for n, _, _ in model.block_maps) == {10: 4, 7: 8, 6: 4, 3: 8}


@pytest.mark.parametrize("mode", ["ldoi", "cldui"])
def test_all_cuts_and_trace_on_independent_complex_product(mode):
    d, t = 3, 3
    model = Extension(d, t, mode)
    u = np.array([1, 1j, 1 + 1j]) / 2
    v = np.array([1j, 1 - 1j, 2]) / np.sqrt(7)

    def moment(key):
        i, a, j, b = key
        return u[i] * u[j].conjugate() * np.prod(v**a) * np.prod(v.conjugate() ** b)

    r = np.real([moment(k) for k in model.real_keys])
    im = np.imag([moment(k) for k in model.imag_keys])
    g = np.outer(abs(u) ** 2, abs(v) ** 2)
    h = np.outer(u * v, (u * v).conj())
    k = np.outer(u * v.conj(), (u * v.conj()).conj())
    marginal = np.array([(g, h, k)[c][i, j] for c, i, j in model.targets])
    assert np.max(abs(model.trace_r @ r + 1j * (model.trace_i @ im) - marginal)) < 1e-14
    for n, ar, ai in model.block_maps:
        a = (ar @ r + 1j * (ai @ im)).reshape(n, n)
        assert np.max(abs(a - a.conj().T)) < 1e-14
        assert np.linalg.eigvalsh(a)[0] > -1e-13


@pytest.mark.parametrize("d", [4, 5])
def test_all_families_relations_and_independent_realignment(d):
    for i, family in enumerate(FAMILIES):
        for j, rel in enumerate(RELATIONS):
            p, q = factors(d, family, rel, 149 + i * 8 + j)
            for a, b, c in (p, q):
                assert np.min(a) >= 0
                assert np.min(a * a.T - np.maximum(abs(b), abs(c)) ** 2) > -1e-12
                for m in (b, c):
                    assert np.allclose(m, m.conj().T)
                    assert np.linalg.eigvalsh(m)[0] > -1e-12
                    assert np.allclose(m.diagonal(), a.diagonal())
            g, h, k = compose(p, q)
            rho = np.zeros((d, d, d, d), complex)
            for m in range(d):
                for n in range(d):
                    rho[m, n, m, n] = g[m, n]
                    if m != n:
                        rho[m, m, n, n] = h[m, n]
                        rho[m, n, n, m] = k[m, n]
            norm = np.linalg.svd(
                rho.transpose(0, 2, 1, 3).reshape(d * d, d * d), compute_uv=False
            ).sum()
            assert abs(norm / g.sum() - scores((g, h, k))[0]) < 1e-12


def test_two_way_solver_control():
    a = np.array([[1, 2, 0.5], [0.5, 1, 2], [2, 0.5, 1]])
    model = Extension(3, 2, "cldui")
    status = model.solve((a, np.ones((3, 3)), np.eye(3)), eps=1e-7, max_iters=5000)[
        "status"
    ]
    assert status == "infeasible"
    assert (
        model.solve((np.ones((3, 3)), np.ones((3, 3)), np.eye(3)), eps=1e-7)["status"]
        == "optimal"
    )


def test_audit_names_every_exported_theorem():
    import re

    root = Path(__file__).resolve().parents[1] / "lean"
    source = (root / "DocPpt.lean").read_text()
    before, kernel = source.split("namespace Kernel\n")
    expected = [
        "DocPpt." + name for name in re.findall(r"^theorem (\w+)", before, re.M)
    ]
    expected += [
        "DocPpt.Kernel." + name for name in re.findall(r"^theorem (\w+)", kernel, re.M)
    ]
    actual = re.findall(
        r"^#print axioms (\S+)", (root / "Audit.lean").read_text(), re.M
    )
    assert actual == expected
    assert not re.search(
        r"\b(?:sorry|admit|native_decide|axiom)\b|ofReduceBool|Classical\.choice",
        source,
    )
