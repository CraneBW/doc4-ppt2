"""Independent higher-cut screens of the selected exact second-pass targets."""

import json
from pathlib import Path

import numpy as np

from .adversarial import array
from .bulk import decode
from .certificates import parse
from .dps import Extension
from .search import compose


def run(root):
    folder = root / "docs/search/pass2"
    cert = root / "certificates"
    integer = json.loads((cert / "adversarial-neighbors.json").read_text())["records"]

    def key(row):
        return tuple(row[k] for k in ("d", "mode", "family", "relation"))

    integer = {(r["run"], key(r)): r for r in integer}
    trajectories = {
        name: [
            json.loads(z) for z in (folder / (name + ".jsonl")).read_text().splitlines()
        ]
        for name in ("dual", "anchored")
    }
    gap = {
        4: parse(json.loads((cert / "all-gauge-gap-4.json").read_text())["input"]),
        5: parse(json.loads((cert / "boundary-family.json").read_text())["five"]),
    }
    records = []
    for d in (4, 5):
        for mode in ("ldoi", "cldui", "ldui"):
            cases = [("exact-gap-square", array(gap[d].compose(gap[d])))]
            for name, rows in trajectories.items():
                row = min(
                    (r for r in rows if r["d"] == d and r["mode"] == mode),
                    key=lambda r: r["history"][-1]["oracle"]["dual"],
                )
                neighbor = integer[name, key(row)]

                def as_float(f):
                    a, b, c = decode(f, d)

                    def complex_matrix(m):
                        pairs = np.array(m, dtype=float)
                        return pairs[:, :, 0] + 1j * pairs[:, :, 1]

                    return (
                        np.array(a, dtype=float),
                        complex_matrix(b),
                        complex_matrix(c),
                    )

                cases.append(
                    (
                        f"{name}/{row['family']}/{row['relation']}",
                        compose(
                            as_float(neighbor["outer"]), as_float(neighbor["inner"])
                        ),
                    )
                )
            for level in (3, 4):
                model = Extension(d, level, "cldui" if mode == "ldui" else mode)
                for name, t in cases:
                    if mode == "ldui":
                        t = (t[0], t[2], t[1])
                    info = model.solve(t, eps=1e-6, max_iters=12000)
                    records.append(dict(d=d, mode=mode, level=level, case=name, **info))
            print(d, mode, flush=True)
    (folder / "higher-levels.json").write_text(json.dumps(records, indent=2) + "\n")


if __name__ == "__main__":
    run(Path("."))
