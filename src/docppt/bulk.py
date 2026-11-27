"""Exact integer neighbors of the discovery inputs, with standalone TCP checks."""

from fractions import Fraction
from itertools import combinations, product
import json
from math import ceil, isqrt
from pathlib import Path

from flint import fmpz_mat


def require(condition, message):
    if not condition:
        raise ValueError(message)


def psd(a):
    # A is real symmetric. A negative eigenvalue would be a positive zero
    # of det(t I + A), impossible when its monic coefficients are nonnegative.
    return all(x >= 0 for x in (-fmpz_mat(a)).charpoly())


def norm(v):
    return v[0] * v[0] + v[1] * v[1]


def conjugate(v):
    return v[0], -v[1]


def multiply(x, y):
    return x[0] * y[0] - x[1] * y[1], x[1] * y[0] + x[0] * y[1]


def plus(x, y):
    return x[0] + y[0], x[1] + y[1]


def round_factor(factor, scale):
    a, b, c = factor
    d = len(a)
    q = scale + d
    pop = [
        [q if i == j else int(ceil(scale * a[i, j])) for j in range(d)]
        for i in range(d)
    ]

    def upper(m):
        return [
            [round(float(scale * m[i, j].real)), round(float(scale * m[i, j].imag))]
            for i, j in combinations(range(d), 2)
        ]

    b, c = upper(b), upper(c)
    for ij, (i, j) in enumerate(combinations(range(d), 2)):
        need = max(norm(b[ij]), norm(c[ij]))
        if pop[i][j] * pop[j][i] < need:
            require(pop[i][j] > 0, "lost populated edge")
            pop[j][i] = (need + pop[i][j] - 1) // pop[i][j]
    return {"a": pop, "b": b, "c": c}


def decode(f, d):
    a = f["a"]
    require(len(a) == d and all(len(row) == d for row in a), "population shape")
    require(all(type(v) is int and v >= 0 for row in a for v in row), "population")
    q = a[0][0]
    require(q > 0 and all(a[i][i] == q for i in range(d)), "constant diagonal")
    matrices = []
    for values in (f["b"], f["c"]):
        m = [[(q, 0) if i == j else (0, 0) for j in range(d)] for i in range(d)]
        for v, (i, j) in zip(values, combinations(range(d), 2), strict=True):
            require(len(v) == 2 and all(type(x) is int for x in v), "Gaussian integer")
            require(norm(v) <= a[i][j] * a[j][i], "input PPT cross-bound")
            m[i][j], m[j][i] = v, conjugate(v)
        real = [
            [m[i][j][0] for j in range(d)] + [-m[i][j][1] for j in range(d)]
            for i in range(d)
        ]
        real += [
            [m[i][j][1] for j in range(d)] + [m[i][j][0] for j in range(d)]
            for i in range(d)
        ]
        require(psd(real), "central PSD")
        matrices.append(m)
    return a, *matrices


def product_data(record):
    d = record["d"]
    require(d in (4, 5), "certified active dimension")
    a, b, c = decode(record["outer"], d)
    f, e, k = decode(record["inner"], d)
    g = [[sum(a[i][z] * f[z][j] for z in range(d)) for j in range(d)] for i in range(d)]
    m2 = [[0] * d for _ in range(d)]
    upper = [[0] * d for _ in range(d)]
    for i, j in combinations(range(d), 2):
        h = plus(multiply(b[i][j], e[i][j]), multiply(c[i][j], k[j][i]))
        t = plus(multiply(b[i][j], k[i][j]), multiply(c[i][j], e[j][i]))
        size = max(norm(h), norm(t))
        m2[i][j] = m2[j][i] = size
        upper[i][j] = upper[j][i] = isqrt(size) + (isqrt(size) ** 2 != size)
        require(size <= g[i][j] * g[j][i], "product PPT")
    return g, m2, upper, a[0][0] * f[0][0]


def comparison(g, upper, q, lam, n):
    d = len(g)
    return [
        [
            n * n * g[i][i] - 2 * q * lam[i] ** 2
            if i == j
            else -abs(n * n - lam[i] * lam[j]) * upper[i][j]
            for j in range(d)
        ]
        for i in range(d)
    ]


def directed_gauge(g, upper, q, lam, n):
    d = len(g)
    edges = []
    for i in range(d):
        for j in range(d):
            if i == j:
                continue
            z = lam[i] * lam[j]
            cost = 2 * q * z + abs(n * n - z) * upper[i][j]
            if cost:
                if not g[i][j]:
                    return None
                edges.append((i, j, Fraction(n * n * g[i][j], cost)))
    weights = [Fraction(1)] * d
    for _ in range(d):
        last = weights.copy()
        for i, j, c in edges:
            weights[i] = min(weights[i], c * weights[j])
        if weights == last:
            return weights
    if all(weights[i] <= c * weights[j] for i, j, c in edges):
        return weights
    return None


def find_certificate(data):
    g, _, upper, q = data
    d = len(g)
    if psd(comparison(g, upper, q, [0] * d, 1)):
        return {"method": "width-two"}
    # Integer rows divided by n give an explicit nonnegative rank-one selector.
    for n, levels in ((1, (1, 0)), (4, (4, 3, 2, 1, 0))):
        for lam in product(levels, repeat=d):
            if not any(lam):
                continue
            comp = comparison(g, upper, q, lam, n)
            if min(comp[i][i] for i in range(d)) < 0 or not psd(comp):
                continue
            w = directed_gauge(g, upper, q, lam, n)
            if w is not None:
                return dict(
                    method="selector",
                    den=n,
                    lam=list(lam),
                    gauge=[[x.numerator, x.denominator] for x in w],
                )
    return {"method": "unresolved"}


def verify_record(row):
    g, m2, upper, q = product_data(row)
    d = len(g)
    cert = row["certificate"]
    method = cert["method"]
    if method == "unresolved":
        return method
    if method == "width-two":
        require(psd(comparison(g, upper, q, [0] * d, 1)), "width-two comparison")
    elif method == "selector":
        # Even the comparison matrix with all moduli rounded down fails PSD.
        # Its nonpositive off-diagonals permit an absolute-value test vector.
        lower = [[isqrt(size) for size in row] for row in m2]
        require(not psd(comparison(g, lower, q, [0] * d, 1)), "width-two exclusion")
        n, lam = cert["den"], cert["lam"]
        require(
            type(n) is int
            and n > 0
            and len(lam) == d
            and all(type(x) is int and x >= 0 for x in lam),
            "nonnegative weights",
        )
        w = [Fraction(*v) for v in cert["gauge"]]
        require(len(w) == d and all(x > 0 for x in w), "positive gauge")
        require(psd(comparison(g, upper, q, lam, n)), "residual comparison")
        for i, j in combinations(range(d), 2):
            z = lam[i] * lam[j]
            a = n * n * g[i][j] - 2 * q * z * w[i] / w[j]
            b = n * n * g[j][i] - 2 * q * z * w[j] / w[i]
            require(
                a >= 0 and b >= 0 and a * b >= (n * n - z) ** 2 * m2[i][j],
                "directed budget",
            )
    else:
        raise ValueError("unknown integer certificate")
    return method


def build(scan_path=None):
    # Only construction uses floating point. The output is self-contained.
    from .search import replay_factors

    if scan_path is None:
        scan_path = Path(__file__).resolve().parents[2] / "docs/search/scan.jsonl"
    rows = []
    for line in scan_path.read_text().splitlines():
        scan = json.loads(line)
        p, q = replay_factors(scan)
        row = dict(
            d=scan["d"],
            seed=scan["seed"],
            optimized="gradient_parameters" in scan,
            outer=round_factor(p, 10000),
            inner=round_factor(q, 10000),
        )
        row["certificate"] = find_certificate(product_data(row))
        rows.append(row)
    return {"kind": "integer-neighbors-v1", "scale": 10000, "records": rows}


def verify(bundle):
    rows = bundle["records"]
    ids = {(r["d"], r["seed"], r["optimized"]) for r in rows}
    require(
        len(ids) == len(rows)
        and {d: sum(r["d"] == d for r in rows) for d in (4, 5)} == {4: 438, 5: 486},
        "integer search coverage",
    )
    for row in rows:
        require(
            verify_record(row) in ("width-two", "selector"), "missing TCP certificate"
        )


def adversarial_archive():
    from .adversarial import decode
    from pathlib import Path

    root = Path(__file__).resolve().parents[2] / "docs/search/pass2"
    rows = []
    for filename in ("dual", "anchored"):
        for line in (root / (filename + ".jsonl")).read_text().splitlines():
            record = json.loads(line)
            row = {k: record[k] for k in ("d", "mode", "family", "relation")}
            row["run"] = filename
            for k in ("outer", "inner"):
                a, b, c = decode(record[k])
                row[k] = round_factor((a.real, b, c), 10000)
            row["certificate"] = find_certificate(product_data(row))
            rows.append(row)
    return dict(kind="adversarial-integer-neighbors-v1", scale=10000, records=rows)


def verify_adversarial(obj):
    rows = obj["records"]
    names = {
        f: set(v)
        for f, v in (
            (
                "dual",
                (
                    ("single", "square"),
                    ("single", "independent"),
                    ("sparse", "square"),
                    ("sparse", "permuted"),
                    ("cluster", "adjoint"),
                    ("double", "twisted"),
                ),
            ),
            (
                "anchored",
                (
                    ("gap", "square"),
                    ("gap", "twisted"),
                    ("single", "independent"),
                    ("sparse", "square"),
                ),
            ),
        )
    }
    expected = {
        (f, d, mode, family, rel)
        for f, v in names.items()
        for family, rel in v
        for mode in ("ldoi", "cldui", "ldui")
        for d in (4, 5)
    }
    require(
        len(rows) == len(expected)
        and {
            tuple(r[k] for k in ("run", "d", "mode", "family", "relation"))
            for r in rows
        }
        == expected,
        "adversarial endpoint coverage",
    )
    for row in rows:
        require(
            verify_record(row) in ("width-two", "selector"),
            "missing adversarial endpoint certificate",
        )
