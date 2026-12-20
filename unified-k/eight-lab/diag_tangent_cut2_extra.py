#!/usr/bin/env python3
"""Auxiliary exact boundary and component-degree checks for tangent cut2."""
import os
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
              "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_name] = "1"

import itertools
import json
import random
import resource
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError("enable assertions")

import diag_tangent_cut2 as d

OUTDIR = Path(__file__).resolve().parent


def load_model():
    selection = json.loads((OUTDIR / "diag_tangent_cut2_selection.json").read_text())
    e0 = {tuple(map(int, k.split(","))): Q(v)
          for k, v in selection["e0"].items()}
    model = d.build_model(d.KSTAR.numerator, d.KSTAR.denominator, e0)
    return e0, model


def component_degrees(model):
    base = tuple(Q(1, 3 + 2 * i) for i in range(8))
    parts = {"H_K*G": model["H_K"] * model["G"],
             "correction": model["correction"], "N": model["N"]}
    rows = {}
    for name, poly in parts.items():
        upper = d.dag_degree(poly)
        finite = tuple(d.finite_degree(poly, k, upper[k], base)
                       for k in range(8))
        assert finite == upper
        rows[name] = {"degrees": upper, "nodes": d.dag_nodes(poly)}
        print(f"COMPONENT {name}: degrees={upper} nodes={rows[name]['nodes']}", flush=True)
    return rows


def corner_checks(model):
    counts = {"+": 0, "-": 0, "0": 0}
    negatives = []
    zeros = []
    min_positive = None
    for s in (Q(0), Q(1, 2), Q(1)):
        for bits in itertools.product((Q(0), Q(1)), repeat=7):
            vals = bits + (s,)
            n = model["N"].eval(vals)
            q = model["Q"].eval(vals)
            sign = "+" if n > 0 else "-" if n < 0 else "0"
            counts[sign] += 1
            if n < 0:
                negatives.append((bits, s, n, q))
            if n == 0:
                zeros.append((bits, s, q))
            if n > 0 and (min_positive is None or n < min_positive[0]):
                min_positive = (n, bits, s, q)
    print(f"CORNERS counts={counts} negative={len(negatives)} zero={len(zeros)}", flush=True)
    return {"counts": counts, "negative": negatives, "zero_count": len(zeros),
            "min_positive": min_positive}


def random_face_checks(model, count=500):
    rng = random.Random(20261220)
    counts = {}
    negatives = []
    min_positive = None
    for face in ("s0", "s1", "a0", "a1"):
        counts[face] = {"+": 0, "-": 0, "0": 0}
        for _ in range(count):
            a = [Q(rng.randint(0, 1000), 1000) for _ in range(7)]
            if face == "a0":
                a[rng.randrange(7)] = Q(0)
                s = Q(rng.randint(0, 1000), 1000)
            elif face == "a1":
                a[rng.randrange(7)] = Q(1)
                s = Q(rng.randint(0, 1000), 1000)
            else:
                s = Q(0) if face == "s0" else Q(1)
            n = model["N"].eval(tuple(a) + (s,))
            sign = "+" if n > 0 else "-" if n < 0 else "0"
            counts[face][sign] += 1
            if n < 0:
                negatives.append((face, a, s, n))
            if n > 0 and (min_positive is None or n < min_positive[0]):
                min_positive = (n, face, a, s)
    print(f"RANDOM-FACES counts={counts} negative={len(negatives)}", flush=True)
    return {"counts": counts, "negative": negatives, "min_positive": min_positive}


def near_face_checks(e0):
    base = [Q(v, 20) for v in (1, 2, 3, 4, 5, 6, 7)]
    points = []
    for k in (2, 4, 6, 8):
        eps = Q(1, 10 ** k)
        points.append((f"s=1e-{k}", base, 1 - eps))
        points.append((f"x=1e-{k}", base, eps))
        points.append((f"all-a-small-1e-{k}", [eps] * 7, Q(1, 2)))
        points.append((f"all-a-large-1e-{k}", [1 - eps] * 7, Q(1, 2)))
    for i in range(7):
        for k in (2, 4, 6):
            eps = Q(1, 10 ** k)
            for sign in ("zero", "one"):
                a = list(base)
                a[i] = eps if sign == "zero" else 1 - eps
                points.append((f"a{i+1}-to-{sign}-1e-{k}", a, Q(1, 2)))
    nonpositive = []
    min_residual = None
    min_E = None
    min_q = None
    for name, a, x in points:
        p = d.Profile(a, x)
        result = d.tangent_eval(p, d.KSTAR, e0)
        if result["residual"] <= 0:
            nonpositive.append((name, result["residual"]))
        if min_residual is None or result["residual"] < min_residual[0]:
            min_residual = (result["residual"], name)
        for i, j in d.PAIRS:
            E = d.rational_pair(p, i, j)[1]
            if min_E is None or E < min_E[0]:
                min_E = (E, name, i, j)
        if min_q is None or p.q < min_q[0]:
            min_q = (p.q, name)
    print(f"NEAR-FACES profiles={len(points)} nonpositive={len(nonpositive)} "
          f"min_residual={float(min_residual[0]):+.12e} "
          f"min_E={float(min_E[0]):.12e} min_q={float(min_q[0]):.3e}", flush=True)
    return {"count": len(points), "nonpositive": nonpositive,
            "min_residual": min_residual, "min_E": min_E, "min_q": min_q}


def main():
    start = time.monotonic()
    e0, model = load_model()
    result = {"components": component_degrees(model),
              "corners": corner_checks(model),
              "random_faces": random_face_checks(model),
              "near_faces": near_face_checks(e0)}
    assert result["corners"]["counts"] == {"+": 320, "-": 0, "0": 64}
    assert not result["corners"]["negative"]
    assert not result["random_faces"]["negative"]
    assert not result["near_faces"]["nonpositive"]
    path = OUTDIR / "diag_tangent_cut2_extra.json"
    path.write_text(json.dumps(d.jsonable(result), indent=2, sort_keys=True) + "\n")
    usage = resource.getrusage(resource.RUSAGE_SELF)
    rss = (f"{usage.ru_maxrss} bytes" if sys.platform == "darwin"
           else f"{usage.ru_maxrss} KiB")
    print(f"EXTRA PASS elapsed={time.monotonic()-start:.2f}s maxrss={rss}", flush=True)


if __name__ == "__main__":
    main()
