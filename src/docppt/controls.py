"""Independent positive/negative controls for the reduced numerical hierarchy."""

import json
from pathlib import Path

import cvxpy as cp
import numpy as np

from .dps import Extension
from .faces import clustered_square
from .search import replay


def run(folder):
    a = np.zeros((4, 4))
    a[:3, :3] = [[1, 2, 0.5], [0.5, 1, 2], [2, 0.5, 1]]
    a[3, 3] = 1
    b = np.eye(4)
    b[:3, :3] = 1
    row = json.loads((folder / "d4-t2-ldoi.jsonl").read_text().splitlines()[0])
    p = clustered_square()
    t = p.compose(p)
    extreme = tuple(np.array(m, dtype=complex) for m in (t.a, t.b, t.c))
    cases = [
        ("BL-three-cycle", (a, b, np.eye(4))),
        ("complex-composition", replay(row)),
        ("clustered-extreme-square", extreme),
    ]
    out = []
    for mode in ("cldui", "ldoi"):
        model = Extension(4, 2, mode)
        for name, triple in cases:
            for solver, opts in (
                ("SCS", dict(eps=1e-7, max_iters=8000)),
                ("CLARABEL", dict(max_iter=180)),
            ):
                base = dict(case=name, d=4, level=2, mode=mode, solver=solver)
                try:
                    out.append({**base, **model.solve(triple, solver, **opts)})
                except cp.error.SolverError as exc:
                    out.append({**base, "status": "solver_error", "error": str(exc)})
                    if solver == "CLARABEL":
                        opts = dict(
                            max_iter=250,
                            chordal_decomposition_enable=False,
                            tol_feas=1e-7,
                            tol_gap_abs=1e-7,
                        )
                        try:
                            out.append(
                                {
                                    **base,
                                    "retry": opts,
                                    **model.solve(triple, solver, **opts),
                                }
                            )
                        except cp.error.SolverError as exc2:
                            out.append(
                                {
                                    **base,
                                    "retry": opts,
                                    "status": "solver_error",
                                    "error": str(exc2),
                                }
                            )
    (folder / "controls.json").write_text(json.dumps(out, indent=2) + "\n")
    for r in out:
        print(r["case"], r["mode"], r["solver"], r["status"])


if __name__ == "__main__":
    run(Path("docs/search"))
