"""Summarize the completed discovery ledgers and verify their selection coverage."""

import json
from collections import Counter
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path


def lines(path):
    return list(map(json.loads, path.read_text().splitlines()))


def key(row):
    return row["seed"], "gradient_parameters" in row


def summarize(folder):
    scan = lines(folder / "scan.jsonl")
    alt = lines(folder / "alternating.jsonl")
    controls = json.loads((folder / "controls.json").read_text())
    output = {
        "session": "11-27-12_四五维DOC复合",
        "classification": "numerical discovery",
        "versions": {
            x: version(x) for x in ("numpy", "scipy", "cvxpy", "clarabel", "scs")
        },
        "dimensions": {},
        "alternating": {},
        "control_statuses": dict(Counter(r["status"] for r in controls)),
    }
    for d in (4, 5):
        selected = [r for r in scan if r["d"] == d]
        ids = {key(r) for r in selected}
        targeted = {
            key(r)
            for r in selected
            if r["comparison_min"] < -1e-8 or "gradient_parameters" in r
        }
        if len(selected) != len(ids):
            raise ValueError("duplicate scan ID")
        dim = {
            "points": len(selected),
            "optimized": sum("gradient_parameters" in r for r in selected),
            "negative_comparison": sum(r["comparison_min"] < -1e-8 for r in selected),
            "max_realignment": max(r["ccnr"] for r in selected),
            "dps": {},
        }
        for mode in ("ldoi", "cldui", "ldui"):
            dim["dps"][mode] = {}
            for t in (2, 3, 4):
                rows = lines(folder / f"d{d}-t{t}-{mode}.jsonl")
                tested = {key(r) for r in rows}
                if (
                    len(tested) != len(rows)
                    or not tested <= ids
                    or (t == 2 and tested != ids)
                    or (t > 2 and not targeted <= tested)
                ):
                    raise ValueError(f"incomplete or inconsistent d={d}, {mode}, t={t}")
                values = [r for r in rows if "max_marginal_error" in r]
                dim["dps"][mode][t] = {
                    "cases": len(rows),
                    "status": dict(Counter(r["status"] for r in rows)),
                    "max_marginal_error": max(
                        (r["max_marginal_error"] for r in values), default=None
                    ),
                    "min_block_eigenvalue": min(
                        (r["min_block_eigenvalue"] for r in values), default=None
                    ),
                }
        output["dimensions"][d] = dim
        histories = [h for r in alt if r["d"] == d for h in r["history"]]
        output["alternating"][d] = {
            "starts": sum(r["d"] == d for r in alt),
            "sweeps": len(histories),
            "factor_status": dict(
                Counter(h[k] for h in histories for k in ("outer", "inner"))
            ),
            "minimum_updated_witness": min(h["updated_witness"] for h in histories),
        }
    files = sorted(folder.glob("*.jsonl")) + [folder / "controls.json"]
    output["sha256"] = {f.name: sha256(f.read_bytes()).hexdigest() for f in files}
    (folder / "summary.json").write_text(
        json.dumps(output, indent=2, ensure_ascii=False) + "\n"
    )
    return output


if __name__ == "__main__":
    summarize(Path("docs/search"))
