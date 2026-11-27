"""Replay numerical controls and summarize the adversarial and gauge ledgers."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .adversarial import DualSearch, anchor_state, choi_witness, decode, value
from .extremes import ray, face_counts


def run(folder):
    meta = {
        f"{d}-{f}": face_counts(ray(d, f))
        for d in (4, 5)
        for f in ("single", "double", "sparse", "cluster", "gap")
    }
    (folder / "faces.json").write_text(json.dumps(meta, indent=2) + "\n")
    controls = []
    for d in (4, 5):
        q = anchor_state(d)
        ident = (np.ones((d, d)), np.eye(d), np.eye(d))
        for mode in ("ldoi", "cldui"):
            oracle = DualSearch(d, mode)
            for case, t in (("white", ident), ("PPT-Choi-anchor", q)):
                _, stats = oracle.solve(t, eps=2e-7)
                controls.append(dict(d=d, mode=mode, case=case, **stats))
            controls[-1]["explicit_choi_raw"] = value(q, choi_witness(d))
    (folder / "controls.json").write_text(json.dumps(controls, indent=2) + "\n")
    summary = {}
    for name in ("dual", "anchored"):
        rows = [
            json.loads(r) for r in (folder / (name + ".jsonl")).read_text().splitlines()
        ]
        if len(rows) != (36 if name == "dual" else 24):
            raise ValueError("incomplete trajectories")
        for d in (4, 5):
            runs = [r for r in rows if r["d"] == d]
            steps = [e for r in runs for e in r["history"]]
            q = [e["oracle"] for e in steps]
            summary[f"{name}-{d}"] = dict(
                trajectories=len(runs),
                duals=len(q),
                dual_status=Counter(i["status"] for i in q),
                factor_status=Counter(
                    t for e in steps for t in e.get("factor_status", [])
                ),
                min_dual=min(i["dual"] for i in q),
                max_gap=max(i["gap"] for i in q),
                min_block=min(i["block_min"] for i in q),
                max_marginal_error=max(i["marginal_error"] for i in q),
                max_norm_error=max(abs(i["normalization"] - 1) for i in q),
                max_anchor_pairing=max(i["anchor_pairing"] for i in q)
                if name == "anchored"
                else None,
                max_step_increase=max(
                    e["after"] - e["before"] for e in steps if "after" in e
                ),
                squares=sum(r["relation"] == "square" for r in runs),
                max_coherence_coefficient=max(
                    float(np.max(abs(sector)))
                    for e in steps
                    for sector in decode(e["witness"])[1:]
                ),
            )
    weights = [
        json.loads(r) for r in (folder / "weights.jsonl").read_text().splitlines()
    ]
    if len(weights) != 70:
        raise ValueError("incomplete gauge search")
    summary["weights"] = dict(
        cases=len(weights),
        fixed_solves=sum(r["fixed_solves"] for r in weights),
        relaxed_negative=sum(r["relaxed_zero_test"] < -1e-5 for r in weights),
        positive_gauge=sum(r["fixed_margin"] >= -1e-5 for r in weights),
    )
    higher = json.loads((folder / "higher-levels.json").read_text())
    groups = Counter((r["d"], r["mode"], r["level"]) for r in higher)
    if len(groups) != 12 or any(n != 3 for n in groups.values()):
        raise ValueError("incomplete level-three/four screens")
    marginal = [r["max_marginal_error"] for r in higher if "max_marginal_error" in r]
    block = [r["min_block_eigenvalue"] for r in higher if "min_block_eigenvalue" in r]
    summary["higher_levels"] = dict(
        cases=len(higher),
        status=Counter(r["status"] for r in higher),
        evaluated_residuals=len(marginal),
        max_marginal_error=max(marginal, default=None),
        min_block=min(block, default=None),
    )
    names = (
        "dual.jsonl",
        "anchored.jsonl",
        "weights.jsonl",
        "controls.json",
        "faces.json",
        "higher-levels.json",
    )
    summary["sha256"] = {
        n: sha256((folder / n).read_bytes()).hexdigest() for n in names
    }
    (folder / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    run(Path("docs/search/pass2"))
