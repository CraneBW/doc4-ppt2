"""Translate the exact square ledger to a common denominator for the Lean kernel."""

import json
from pathlib import Path

import sympy as s

from .certificates import parse, read, unpack
from .weight_gap import example


def render(ledger):
    p = parse(ledger["input"])
    _, ph, t, sine, u, v = example()
    frame = s.Matrix([[1, 0], [u, s.I * v], [0, 1], [t, sine]])
    companion = s.diag(*(z * z for z in ph)) * frame.conjugate()
    arrays = {
        "gapA": p.a,
        "gapB": p.b,
        "gapC": p.c,
        "gapFrameB": frame,
        "gapFrameC": companion,
        "gapLower": unpack(ledger["lower_moduli"]),
        "gapClassical": unpack(ledger["classical"]),
    }
    products = [
        (read(r["weight"]), [read(z) for z in r["left"]], [read(z) for z in r["right"]])
        for r in ledger["products"]
    ]
    entries = [z for mat in arrays.values() for z in mat] + [
        z for w, left, r in products for z in [w, *left, *r]
    ]
    unit = s.ilcm(
        1000000, *[s.denom(v) for z in entries for v in s.sympify(z).as_real_imag()]
    )

    def integer(x):
        n = s.expand(x * unit)
        if not n.is_Integer:
            raise ValueError("invalid common denominator")
        return str(n)

    def gauss(z):
        re, im = s.sympify(z).as_real_imag()
        return "(" + integer(re) + ", " + integer(im) + ")"

    def seq(items):
        return "[" + ", ".join(items) + "]"

    out = [
        "import Std",
        "",
        "/- Integer data transcribed from all-gauge-gap-4.json.",
        "   Each entry, weight and local amplitude uses the same positive denominator. -/",
        "namespace DocPpt.PassTwoData",
        "",
        f"def gapUnit : Int := {unit}",
        "",
    ]
    for name, mat in arrays.items():
        real = name in ("gapA", "gapLower", "gapClassical")
        entry = integer if real else gauss
        ty = "Int" if real else "(Int × Int)"
        body = ",\n  ".join(seq(entry(x) for x in row) for row in mat.tolist())
        out.append(f"def {name} : List (List {ty}) :=\n  [{body}]\n")
    body = ",\n   ".join(
        "("
        + integer(w)
        + ", "
        + seq(gauss(z) for z in left)
        + ", "
        + seq(gauss(z) for z in r)
        + ")"
        for w, left, r in products
    )
    out.extend(
        [
            "def gapProducts : List (Int × List (Int × Int) × List (Int × Int)) :=",
            "  [" + body + "]",
            "",
            "end DocPpt.PassTwoData",
            "",
        ]
    )
    return "\n".join(out)


def render_tp(ledger):
    """Integer frames, populations and filters for the two TP realizations."""
    maps = {
        name: parse(ledger[key])
        for name, key in (("Outer", "outer"), ("Inner", "inner"), ("Square", "single"))
    }
    vectors = {
        name: unpack(ledger[key])
        for name, key in (("R", "middle"), ("Z", "external"), ("L", "similarity"))
    }
    alpha = read(ledger["scale"])
    entries = [alpha, *[v for arr in vectors.values() for v in arr]]
    entries.extend(z for p in maps.values() for m in (p.a, p.b, p.c) for z in m)
    unit = s.ilcm(1, *[s.denom(v) for z in entries for v in z.as_real_imag()])

    def real(z):
        n = z * unit
        if not n.is_Integer:
            raise ValueError("missing TP denominator")
        return str(n)

    def gauss(z):
        x, y = z.as_real_imag()
        return "(" + real(x) + ", " + real(y) + ")"

    def sequence(values):
        return "[" + ", ".join(values) + "]"

    out = [
        "import Std",
        "",
        "/- Exact output of docppt.lean_data from boundary-family.json. -/",
        "namespace DocPpt.TPData",
        "",
        f"def tpUnit : Int := {unit}",
        f"def tpAlpha : Int := {real(alpha)}",
    ]
    for name, v in vectors.items():
        out.append(f"def tp{name} : List Int := " + sequence(real(z) for z in v))
    for name, p in maps.items():
        for sector, m in (("A", p.a), ("B", p.b), ("C", p.c)):
            ty, fmt = ("Int", real) if sector == "A" else ("(Int × Int)", gauss)
            body = ",\n   ".join(sequence(fmt(z) for z in row) for row in m.tolist())
            out.append(f"\ndef tp{name}{sector} : List (List {ty}) :=\n  [{body}]")
    return "\n".join([*out, "", "end DocPpt.TPData", ""])


if __name__ == "__main__":
    path = Path("lean/DocPpt/PassTwoData.lean")
    path.parent.mkdir(exist_ok=True)
    path.write_text(
        render(json.loads(Path("certificates/all-gauge-gap-4.json").read_text()))
    )
    tp_path = path.with_name("TPData.lean")
    tp_path.write_text(
        render_tp(json.loads(Path("certificates/boundary-family.json").read_text()))
    )
