"""Build and verify a finite Gaussian-rational certificate bundle."""

import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import re

import sympy as s
from . import bulk, core_gap, weight_gap, extremes, boundary_family
from .faces import clustered_square, face_dimension
from .selector import valid as valid_selector
from .exact import DOC, atom, edge_valid, nonnegative, norm2, psd, tp_pair

Q = s.Rational
NUMBER = re.compile(r"-?(?:0|[1-9][0-9]*)(?:/[1-9][0-9]*)?\Z")


def scalar(z):
    a, b = s.sympify(z).as_real_imag()
    return [str(a), str(b)]


def read(z):
    if (
        not isinstance(z, list)
        or len(z) != 2
        or not all(isinstance(v, str) and NUMBER.fullmatch(v) for v in z)
    ):
        raise ValueError("expected a pair of rational strings")
    return Q(z[0]) + s.I * Q(z[1])


def pack(m):
    return [[scalar(x) for x in row] for row in m.tolist()]


def unpack(m):
    return s.Matrix([[read(x) for x in row] for row in m])


def rect(t):
    return [pack(m) for m in (t.a, t.b, t.c)]


def parse(t):
    return DOC(*(unpack(m) for m in t))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def exceptional_example():
    a = s.Matrix(
        [[1, 1, 1, 1], [1, 1, 2, Q(1, 2)], [1, Q(1, 2), 1, 2], [1, 2, Q(1, 2), 1]]
    )
    d = a.copy()
    for j in range(1, 4):
        d[0, j], d[j, 0] = 4, Q(1, 4)
    v = s.Matrix([[1, 0], [0, 1], [Q(3, 5), Q(4, 5)], [Q(3, 5), 4 * s.I / 5]])
    corr = v * v.H
    outer, inner = DOC(a, s.ones(4), corr), DOC(d, s.ones(4), corr)
    output = outer.compose(inner)
    weight = Q(1, 16)
    lam, g = [Q(6, 7), 1, 1, 1], [s.Integer(2), 1, 1, 1]
    core = [s.zeros(4) for _ in range(3)]
    atoms = []
    for u, w, sc, sf in product([-1, 1], repeat=4):
        c, f = sc * v * s.Matrix([1, s.I * u]), sf * v * s.Matrix([1, w])
        h = [(1 + c[i] * f[i].conjugate()) * lam[i] for i in range(4)]
        k = [(f[i] + c[i]) * lam[i] for i in range(4)]
        left = [s.simplify(norm2(h[i]) * g[i] / lam[i]) for i in range(4)]
        right = [s.sympify(lam[i]) / g[i] for i in range(4)]
        term = atom(left, right, h, k)
        atoms.append(
            dict(
                weight=scalar(weight),
                left=list(map(scalar, left)),
                right=list(map(scalar, right)),
                h=list(map(scalar, h)),
                k=list(map(scalar, k)),
            )
        )
        for n, m in enumerate((term.a, term.b, term.c)):
            core[n] += s.MutableDenseMatrix(weight * m)
    edges = []
    for j in range(1, 4):
        x, y, z, w = Q(1, 28), Q(16, 7), Q(4, 7), Q(1, 7)
        h, k = output.b[0, j] - core[1][0, j], output.c[0, j] - core[2][0, j]
        edges.append(
            dict(
                i=0,
                j=j,
                budget=list(map(scalar, [x, y, z, w])),
                h=scalar(h),
                k=scalar(k),
            )
        )
        core[0][0, 0] += x
        core[0][j, j] += y
        core[0][0, j] += z
        core[0][j, 0] += w
    return dict(
        kind="rational-tcp-ledger-v1",
        outer=rect(outer),
        inner=rect(inner),
        output=rect(output),
        atoms=atoms,
        edges=edges,
        classical=pack(output.a - core[0]),
    )


def horn_example():
    a = s.eye(5)
    horn = s.ones(5)
    for i in range(5):
        j = (i + 1) % 5
        a[i, j] = a[j, i] = Q(3, 5)
        horn[i, j] = horn[j, i] = -1
    return dict(kind="horn-control-v1", x=pack(a), horn=pack(horn), pairing=scalar(-1))


def five_cycle_channels():
    x = unpack(horn_example()["x"])
    d = s.eye(5)
    for i in range(5):
        j = (i + 1) % 5
        d[i, j], d[j, i] = Q(3, 2), Q(6, 25)
    unit = (3 + 4 * s.I) / 5
    gauges = (
        [1, s.I, -1, -s.I, unit],
        [s.I, unit, 1, -1, -s.I],
        [1, -s.I, unit, s.I, -1],
        [unit, 1, s.I, -1, -s.I],
    )
    b, c, e, f = (s.diag(*g) * x * s.diag(*g).H for g in gauges)
    v, w = Q(5, 11), Q(50, 137)
    outer, inner = DOC(v * x, v * b, v * c), DOC(w * d, w * e, w * f)
    t = outer.compose(inner)
    budget = Q(18, 25) * v * w
    residual = s.Matrix(t.a)
    edges = []
    for start in range(5):
        i, j = sorted((start, (start + 1) % 5))
        edges.append(
            dict(
                i=i,
                j=j,
                budget=[scalar(budget) for _ in range(4)],
                h=scalar(t.b[i, j]),
                k=scalar(t.c[i, j]),
            )
        )
        for a in (i, j):
            for b in (i, j):
                residual[a, b] -= budget
    return dict(
        kind="five-cycle-channel-ledger-v1",
        outer=rect(outer),
        inner=rect(inner),
        output=rect(t),
        atoms=[],
        edges=edges,
        classical=pack(residual),
    )


def mixing_example():
    a = (s.eye(4) + 3 * s.ones(4)) / 4
    phase = s.Matrix([1, -1, s.I, -s.I])
    b = (s.eye(4) + 3 * s.ones(4)) / 4
    c = (s.eye(4) + 3 * phase * phase.H) / 4
    outer = DOC(a, b, c)
    return dict(
        kind="two-mixing-v1",
        outer=rect(outer),
        inner=rect(outer),
        output=rect(outer.compose(outer)),
    )


def clustered_example():
    p = clustered_square()
    u = s.Matrix([1, 1, 1, 0])
    selector = u * u.T
    bounds = s.Matrix(
        4, 4, lambda i, j: 0 if i == j else 2 * (1 - selector[i, j]) * norm2(p.b[i, j])
    )
    return dict(
        kind="extreme-selector-4-v1",
        outer=rect(p),
        selector=pack(selector),
        gauge=pack(s.ones(4, 1)),
        residual_bound=pack(bounds),
        face_dimension=1,
    )


def verify_tcp(obj):
    p, q, t = (parse(obj[k]) for k in ("outer", "inner", "output"))
    require(p.ppt() and q.ppt() and p.compose(q) == t, "input PPT/composition")
    d = t.a.rows
    totals = [s.zeros(d) for _ in range(3)]
    for item in obj["atoms"]:
        weight = read(item["weight"])
        require(nonnegative(weight), "negative weight")
        term = atom(*(list(map(read, item[k])) for k in ("left", "right", "h", "k")))
        for n, m in enumerate((term.a, term.b, term.c)):
            totals[n] += s.MutableDenseMatrix(weight * m)
    for edge in obj["edges"]:
        i, j = edge["i"], edge["j"]
        require(0 <= i < j < d, "invalid edge")
        x, y, z, w = map(read, edge["budget"])
        h, k = read(edge["h"]), read(edge["k"])
        require(edge_valid(x, y, z, w, h, k), "two-site determinant")
        for total in totals:
            total[i, i] += x
            total[j, j] += y
        totals[0][i, j] += z
        totals[0][j, i] += w
        for total, val in zip(totals[1:], (h, k)):
            total[i, j] += val
            total[j, i] += val.conjugate()
    classical = unpack(obj["classical"])
    require(all(map(nonnegative, classical)), "classical residual")
    totals[0] += classical
    for n in (1, 2):
        totals[n] += s.diag(*classical.diagonal())
    require(
        all(
            (m - n).applyfunc(s.simplify).is_zero_matrix is True
            for m, n in zip(totals, (t.a, t.b, t.c))
        ),
        "output reconstruction",
    )
    tp, tq = tp_pair(p, q)
    require(tp.tp() and tq.tp() and tp.ppt() and tq.ppt(), "TP PPT normalization")
    if obj["kind"] == "rational-tcp-ledger-v1":
        require(t.a[0, 0] < 2 * p.a[0, 0] * q.a[0, 0], "deficient diagonal")
        for f in (p, q):
            require(
                f.b[1:, 1:] == s.ones(3) and f.a[2, 1] + f.a[3, 2] + f.a[1, 3] < 3,
                "cyclic input obstruction",
            )
    else:
        require(d == 5 and p.tp() and q.tp(), "two five-dimensional channels")
        for f in (p, q):
            for i in range(5):
                for j in range(i + 1, 5):
                    expected = Q(9, 25) * f.a[0, 0] ** 2 if (i - j) % 5 in (1, 4) else 0
                    require(
                        f.a[i, j] * f.a[j, i] == norm2(f.b[i, j]) == expected,
                        "cycle saturation",
                    )
                    if expected == 0:
                        require(f.a[i, j] == f.a[j, i] == 0, "cycle support")


def extreme_archive():
    rows = []
    for d, family, variant in [
        (d, f, v)
        for d in (4, 5)
        for f in ("single", "double", "sparse", "cluster", "gap")
        for v in ((0, 1) if f in ("cluster", "sparse") else (0,))
    ]:
        p = extremes.ray(d, family, variant)
        rows.append(
            dict(
                d=d,
                family=family,
                variant=variant,
                triple=rect(p),
                **extremes.face_counts(p),
            )
        )
    return dict(kind="extreme-search-seeds-v1", rays=rows)


def verify(obj):
    if obj["kind"] == "structured-weight-positives-v1":
        boundary_family.check_structured(obj)
        return
    if obj["kind"] == "extended-boundary-v1":
        boundary_family.verify(obj)
        return
    if obj["kind"] == "adversarial-integer-neighbors-v1":
        bulk.verify_adversarial(obj)
        return
    if obj["kind"] == "coupled-core-obstruction-v1":
        core_gap.verify(obj)
        return
    if obj["kind"] == "all-gauge-weight-gap-v1":
        weight_gap.verify(obj)
        return
    if obj["kind"] == "extreme-search-seeds-v1":
        rows = obj["rays"]
        expected = {
            (d, f, v)
            for d in (4, 5)
            for f in ("single", "double", "sparse", "cluster", "gap")
            for v in ((0, 1) if f in ("cluster", "sparse") else (0,))
        }
        require(
            len(rows) == len(expected)
            and {(r["d"], r["family"], r["variant"]) for r in rows} == expected,
            "complete set of extreme seeds",
        )
        for row in rows:
            p = parse(row["triple"])
            require(
                p == extremes.ray(row["d"], row["family"], row["variant"]),
                "replayable seed",
            )
            counts = extremes.face_counts(p)
            require(
                counts["nullity"] == 1 and all(row[k] == v for k, v in counts.items()),
                "extreme face",
            )
        return
    if obj["kind"] == "integer-neighbors-v1":
        bulk.verify(obj)
        return
    if obj["kind"] in ("rational-tcp-ledger-v1", "five-cycle-channel-ledger-v1"):
        verify_tcp(obj)
    elif obj["kind"] == "two-mixing-v1":
        p, q, t = (parse(obj[k]) for k in ("outer", "inner", "output"))
        require(p.ppt() and q.ppt() and p.compose(q) == t, "PPT or product")
        require(all(p.a[i, i] * q.a[i, i] == 1 for i in range(4)), "unit diagonals")
        require(min(t.a) >= 2 and max(t.a) < 4, "mixing constants")
        sh = p.b.multiply_elementwise(q.b) + p.c.multiply_elementwise(q.c.T)
        require(sh.rank() >= 2, "old rank refinement")
    elif obj["kind"] == "extreme-selector-4-v1":
        p = parse(obj["outer"])
        require(face_dimension(p) == obj["face_dimension"] == 1, "extreme ray")
        require(
            valid_selector(
                p,
                p,
                unpack(obj["selector"]),
                unpack(obj["gauge"]),
                unpack(obj["residual_bound"]),
            ),
            "CP selector and edge residual",
        )
        t = p.compose(p)
        require(t.a[0, 3] * t.a[3, 0] < 1, "population gap")
        require(p.b.rank() == p.c.rank() == 2, "Gram ranks")
        triangle = p.b[0, 1] * p.b[1, 2] * p.b[2, 0]
        require(triangle.as_real_imag()[1] != 0, "triangle phase")
        require(
            all(
                p.a[i, j] * p.a[j, i] == norm2(p.b[i, j])
                for i in range(3)
                for j in range(3)
            ),
            "saturated triangle",
        )
        require(
            (2 * (abs(p.b[0, 1]) + abs(p.b[0, 2])) - 3).is_positive is True,
            "comparison obstruction",
        )
    elif obj["kind"] == "horn-control-v1":
        x, h = unpack(obj["x"]), unpack(obj["horn"])
        expected = s.Matrix(5, 5, lambda i, j: -1 if (i - j) % 5 in (1, 4) else 1)
        require(h == expected and all(map(nonnegative, x)) and psd(x), "Horn control")
        require(
            sum(x.multiply_elementwise(h)) == read(obj["pairing"]) == -1, "Horn pairing"
        )
    else:
        raise ValueError("unknown certificate kind")


BUILDERS = {
    "all-gauge-gap-4.json": weight_gap.build,
    "boundary-family.json": boundary_family.build,
    "weights-positive-4.json": boundary_family.structured_positives,
    "adversarial-neighbors.json": bulk.adversarial_archive,
    "coupled-core-gap-24.json": core_gap.build,
    "extreme-search-seeds.json": extreme_archive,
    "integer-neighbors.json": bulk.build,
    "asymmetric-complex-4.json": exceptional_example,
    "mixing-4.json": mixing_example,
    "extreme-selector-4.json": clustered_example,
    "horn-control-5.json": horn_example,
    "five-cycle-channels.json": five_cycle_channels,
}


def bundle(folder, build=False):
    manifest = folder / "SHA256SUMS"
    if build:
        folder.mkdir(exist_ok=True, parents=True)
        for name, make in BUILDERS.items():
            (folder / name).write_text(
                json.dumps(
                    make(),
                    ensure_ascii=False,
                    indent=None if name == "integer-neighbors.json" else 1,
                    separators=(",", ":") if name == "integer-neighbors.json" else None,
                )
                + "\n"
            )
        manifest.write_text(
            "".join(
                f"{sha256((folder / n).read_bytes()).hexdigest()}  {n}\n"
                for n in sorted(BUILDERS)
            )
        )
    rows = [line.split("  ") for line in manifest.read_text().splitlines()]
    require([n for _, n in rows] == sorted(BUILDERS), "manifest entries")
    require(
        {p.name for p in folder.iterdir()} == set(BUILDERS) | {manifest.name},
        "unexpected files",
    )
    for digest, name in rows:
        data = (folder / name).read_bytes()
        require(sha256(data).hexdigest() == digest, "SHA-256")
        verify(json.loads(data))
    print(f"{len(rows)} exact certificates verified")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--folder", type=Path, default=Path("certificates"))
    args = ap.parse_args()
    bundle(args.folder, args.build)
