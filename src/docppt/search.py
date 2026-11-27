"""Reproducible discovery runs. Scores and SDP statuses here are numerical."""

import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from .dps import Extension


FAMILIES = (
    "full",
    "rank2",
    "rank1",
    "mixed",
    "equal-modulus",
    "cycle",
    "stars",
    "sparse-block",
    "near-rank1",
    "horn-cycle",
)
RELATIONS = (
    "independent",
    "square",
    "adjoint",
    "transpose",
    "permuted",
    "phase-twisted",
)


def gram(rng, d, rank, near=False):
    v = rng.normal(size=(d, rank)) + 1j * rng.normal(size=(d, rank))
    if near:
        v[:, 1:] *= 0.12
    v /= np.linalg.norm(v, axis=1)[:, None]
    return v @ v.conj().T


def twist(m, phase):
    return phase[:, None] * m * phase.conj()[None, :]


def factor(d, family, rng):
    def phases():
        return np.exp(2j * np.pi * rng.random(d))

    if family in ("full", "rank2", "rank1", "mixed", "near-rank1", "equal-modulus"):
        r, s = {
            "full": (d, d),
            "rank2": (2, 2),
            "rank1": (1, 1),
            "mixed": (1, 2),
            "near-rank1": (d, d),
            "equal-modulus": (2, 2),
        }[family]
        b = gram(rng, d, r, family == "near-rank1")
        c = (
            twist(b.conj(), phases())
            if family == "equal-modulus"
            else gram(rng, d, s, family == "near-rank1")
        )
    elif family == "sparse-block":
        cut = int(rng.integers(2, d))
        b = np.eye(d, dtype=complex)
        for sel in (slice(0, cut), slice(cut, d)):
            n = len(range(d)[sel])
            b[sel, sel] = gram(rng, n, min(2, n))
        c = twist(b, phases())
    else:
        base = np.eye(d)
        if family == "stars":
            base[0, 1:] = base[1:, 0] = 1 / np.sqrt(d - 1)
        else:
            edge = 0.6 if family == "horn-cycle" and d == 5 else 0.5
            for i in range(d):
                base[i, (i + 1) % d] = base[(i + 1) % d, i] = edge
        b, c = twist(base, phases()), twist(base, phases())
    modulus = np.maximum(abs(b), abs(c))
    a = np.eye(d)
    for i, j in zip(*np.triu_indices(d, 1)):
        skew = np.exp(rng.uniform(-2.2, 2.2))
        prod_root = modulus[i, j]
        if family == "full":
            prod_root *= rng.uniform(1, 1.4)
        a[i, j], a[j, i] = prod_root * skew, prod_root / skew
        if prod_root == 0 and rng.integers(3) == 1:
            a[i, j] = skew
    return a, b, c


def factors(d, family, relation, seed):
    rng = np.random.default_rng(seed)
    p = factor(d, family, rng)
    a, b, c = p
    if relation == "independent":
        q = factor(d, family, rng)
    elif relation == "square":
        q = p
    elif relation == "adjoint":
        q = (a.T, b.conj(), c)
    elif relation == "transpose":
        # Matrix transpose on input swaps the two sectors.
        q = (a, c, b)
    elif relation == "permuted":
        perm = rng.permutation(d)
        q = tuple(m[np.ix_(perm, perm)] for m in p)
    else:
        s, t = np.exp(2j * np.pi * rng.random((2, d)))
        q = (a, twist(b, s * t), twist(c, s * t.conj()))
    return p, q


def compose(p, q):
    a, b, c = p
    d, e, f = q
    g = a @ d
    h, k = b * e + c * f.T, b * f + c * e.T
    for mat in (h, k):
        np.fill_diagonal(mat, np.diag(g))
    return g, h, k


def scores(triple):
    g, h, k = triple
    idx = np.triu_indices_from(g, 1)
    # Realignment consists of G and disjoint two-by-two off-diagonal blocks.
    # Their singular values are ||h| +/- |k||.
    m = np.maximum(abs(h), abs(k))
    trace = np.sum(g)
    ccnr = (np.linalg.svd(g, compute_uv=False).sum() + 2 * m[idx].sum()) / trace
    compare = -m
    np.fill_diagonal(compare, np.diag(g))
    return float(ccnr), float(np.linalg.eigvalsh(compare)[0] / trace)


def perturb(p, q, x):
    d = p[0].shape[0]
    i, j = np.triu_indices(d, 1)
    n = len(i)

    def scaled(a, log_ratio):
        skew = np.zeros_like(a)
        skew[i, j], skew[j, i] = log_ratio, -log_ratio
        return a * np.exp(skew)

    phase = np.exp(1j * np.r_[0, x[2 * n :]])
    return (scaled(p[0], x[:n]), *p[1:]), (
        scaled(q[0], x[n : 2 * n]),
        q[1],
        twist(q[2], phase),
    )


def optimize(p, q, maxiter=24):
    # Optimize realignment over orientations and relative phases. These moves
    # preserve the pairwise PPT determinants and the four central ranks.
    d = p[0].shape[0]
    n = d * (d - 1) // 2

    def loss(x):
        return -scores(compose(*perturb(p, q, x)))[0]

    result = minimize(
        loss,
        np.zeros(2 * n + d - 1),
        method="L-BFGS-B",
        bounds=[(-2, 2)] * (2 * n) + [(-np.pi, np.pi)] * (d - 1),
        options={"maxiter": maxiter, "ftol": 1e-10},
    )
    return perturb(p, q, result.x), result.x.tolist(), int(result.nit)


def scan(out, repetitions):
    rows = []
    for d in (4, 5):
        for fi, family in enumerate(FAMILIES):
            if d == 4 and family == "horn-cycle":
                continue
            for ri, relation in enumerate(RELATIONS):
                for rep in range(repetitions):
                    seed = 20261127 + d * 100000 + fi * 1000 + ri * 100 + rep
                    p, q = factors(d, family, relation, seed)
                    c, m = scores(compose(p, q))
                    rows.append(
                        dict(
                            d=d,
                            family=family,
                            relation=relation,
                            seed=seed,
                            ccnr=c,
                            comparison_min=m,
                        )
                    )
    for d in (4, 5):
        for family in (
            "rank1",
            "rank2",
            "mixed",
            "equal-modulus",
            "near-rank1",
            "cycle",
        ):
            selected = max(
                (r for r in rows if r["d"] == d and r["family"] == family),
                key=lambda r: r["ccnr"],
            )
            p, q = factors(d, family, selected["relation"], selected["seed"])
            (p, q), x, nit = optimize(p, q)
            c, m = scores(compose(p, q))
            rows.append(
                {
                    **selected,
                    "gradient_parameters": x,
                    "iterations": nit,
                    "ccnr": c,
                    "comparison_min": m,
                }
            )
    out.write_text("".join(json.dumps(r) + "\n" for r in rows))


def replay_factors(r):
    p, q = factors(r["d"], r["family"], r["relation"], r["seed"])
    if "gradient_parameters" in r:
        return perturb(p, q, np.array(r["gradient_parameters"]))
    return p, q


def replay(r):
    return compose(*replay_factors(r))


def hierarchy(scan_path, out, d, t, limit, mode, solver, target_tail=False):
    rows = [
        r for r in map(json.loads, scan_path.read_text().splitlines()) if r["d"] == d
    ]
    # Stratify across families, then emphasize the least favorable FW2 margins.
    groups = [[r for r in rows if r["family"] == f] for f in FAMILIES]
    for group in groups:
        group.sort(key=lambda r: r["comparison_min"])
    groups = [g for g in groups if g]
    ranked = [g[k] for k in range(max(map(len, groups))) for g in groups if k < len(g)]
    ranked = ranked[:limit]
    if target_tail:
        ranked.extend(
            r
            for r in rows
            if r not in ranked
            and (r["comparison_min"] < -1e-8 or "gradient_parameters" in r)
        )
    model = Extension(d, t, "ldoi" if mode == "ldoi" else "cldui")
    existing = (
        [json.loads(line) for line in out.read_text().splitlines()]
        if out.exists()
        else []
    )
    for old, item in zip(existing, ranked, strict=False):
        if (
            old["seed"],
            old["level"],
            old["mode"],
            old["solver"],
            old.get("gradient_parameters"),
        ) != (item["seed"], t, mode, solver, item.get("gradient_parameters")):
            raise ValueError("existing output belongs to a different run")
    with out.open("a") as stream:
        for r in ranked[len(existing) :]:
            g, h, k = replay(r)
            if mode == "ldui":
                h, k = k, h  # partial transpose takes the LDUI projection to CLDUI
            opts = (
                {"eps": 1e-6, "max_iters": 4000}
                if solver == "SCS"
                else {"max_iter": 150}
            )
            result = model.solve((g, h, k), solver, **opts)
            stream.write(
                json.dumps({**r, "level": t, "mode": mode, "solver": solver, **result})
                + "\n"
            )
            stream.flush()
    print(
        d,
        t,
        mode,
        Counter(json.loads(s)["status"] for s in out.read_text().splitlines()),
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("action", choices=["scan", "dps"])
    ap.add_argument("--output", type=Path, required=True)
    ap.add_argument("--scan", type=Path, default=Path("docs/search/scan.jsonl"))
    ap.add_argument("--repetitions", type=int, default=8)
    ap.add_argument("--dimension", type=int, choices=(4, 5))
    ap.add_argument("--level", type=int, choices=(2, 3, 4))
    ap.add_argument("--limit", type=int, default=1)
    ap.add_argument("--mode", choices=("ldoi", "cldui", "ldui"), default="ldoi")
    ap.add_argument("--target-tail", action="store_true")
    ap.add_argument("--solver", choices=("SCS", "CLARABEL"), default="SCS")
    args = ap.parse_args()
    if args.action == "scan":
        scan(args.output, args.repetitions)
    else:
        hierarchy(
            args.scan,
            args.output,
            args.dimension,
            args.level,
            args.limit,
            args.mode,
            args.solver,
            args.target_tail,
        )


if __name__ == "__main__":
    main()
