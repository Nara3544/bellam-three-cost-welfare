#!/usr/bin/env python3
"""Adversarial numerical search and exact replay for the eight-cost cut2 margin.

Float/complex arithmetic only proposes candidates.  Every reported exact sign
uses Fraction arithmetic in slack_check.Evaluation and an independent
65-node tree replay.  No whole-cube or stationarity certificate is claimed.

Run from eight-lab with assertions enabled:
    python3 -B diag_margin_search.py
"""
import os
for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
              "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_name] = "1"

import argparse
import bisect
import json
import math
import random
import resource
import sys
import time
import warnings
from fractions import Fraction as Q
from math import prod
from pathlib import Path

sys.dont_write_bytecode = True

import numpy as np
from scipy.optimize import differential_evolution, minimize, minimize_scalar

from a2_hessian import AD, CENTER, I, SCALE
from diag_bridge_consolidated import margin_ad
from slack_check import Evaluation, Profile, tree_stats

if not __debug__:
    raise RuntimeError("enable assertions; never run this search with -O")

N = 8
K_STAR = Q(204903, 45097)
K_FLOAT = float(K_STAR)
TARGET_WELFARE = Q(819612, 1000000)
SEED = 20261219
EPS = 1e-12
OBJECTIVE_SCALE = 1e8
INVALID = 1e50
BOOK_LIMIT = 64
DECIMAL_SCALE = 10**30
BOUNDS = [(EPS, 1 - EPS)] * N
CENTER_FLOAT = np.array([float(v) for v in CENTER])
JOINT_PROBE = tuple(Q(v, 10**8) for v in (
    4628405, 5774758, 6655780, 7304271,
    7801693, 8212345, 11112145, 91693281,
))


def margin_num(p, collect=None):
    """Closed-form 1-F+cut2; also accepts complex vectors for step gradients."""
    a = list(p[:7])
    x = p[7]
    q = prod(1 - u for u in a)
    L = [(1 - q * (1 + x * sum(a))) / q]
    D = [1 - x + x * sum(a[:i]) for i in range(8)]
    A = 0 * x
    out = 1 + 0 * x
    E_values = []
    for i in range(7):
        h = K_FLOAT + A - L[i] / D[i]
        correction = 0 * x
        for j in range(i - 1):
            z = a[j] * (1 - prod(1 - u for u in a[j + 1:i]))
            B = x * z
            E = D[j + 1] - B
            E_values.append(E)
            child = 0 * x
            for ell in range(j):
                C = a[ell] * x * (1 - prod(1 - u for u in a[ell + 1:j])
                                  * (1 - a[j] + z))
                child += L[ell] * C * C / (D[ell + 1] * D[ell + 1])
            correction += B * (L[j] * B / D[j + 1] + child) / E
        out -= q * x * a[i] * (h - correction / D[i])
        A += a[i] * (K_FLOAT - L[i] / D[i + 1])
        L.append((1 - a[i]) * L[i] + a[i] * K_FLOAT * D[i + 1])
    if collect is not None:
        collect["q"] = q
        collect["d"] = L[0]
        collect["D"] = min(D)
        collect["E"] = min(E_values) if E_values else float("inf")
    return out


def true_num(p):
    """Floating B-K*L from the direct tree, used only to triage candidates."""
    a = list(map(float, p[:7]))
    x = float(p[7])
    q = prod(1 - u for u in a)
    M = 1 - q * (1 + x * sum(a))
    SM = 0.0
    SG = 0.0

    def tree(j, z, w):
        nonlocal SM, SG
        for i in range(j):
            s = prod(1 - a[u] for u in range(i + 1, j)) * (1 - z)
            g = a[i] * x * (1 - s)
            zz = a[i] * s
            E = 1 + x * (sum(a[:i]) - 1 + zz)
            wg = w * g
            W = wg / E
            SM += W
            SG += q * wg
            tree(i, zz, W)

    tree(7, 1.0, 1.0)
    B = 1 + M * SM
    return B - K_FLOAT * SG


def as_fractions(p):
    """The exact decimal rational that round-trips to each binary64 coordinate."""
    return tuple(Q(repr(float(v))) for v in p)


def scaled_enclosure(v, scale=DECIMAL_SCALE):
    lo = v.numerator * scale // v.denominator
    hi = -((-v.numerator * scale) // v.denominator)
    return [str(lo), str(hi)]


def exact_values(p):
    """Full exact residual, true tree residual, and all cross-identities."""
    p = tuple(Q(v) for v in p)
    profile = Profile(p[:7], p[7])
    ev = Evaluation(profile, K_STAR, max_depth=2, exact_depth=1)
    retained, lost, nodes = tree_stats(profile)
    assert len(nodes) == 65
    margin = ev.improved_residual()
    true = retained - K_STAR * lost
    forced = 1 - ev.forced
    gap = true - margin
    assert margin == ev.margin == forced + ev.slack
    assert true == 1 - ev.raw
    assert margin <= true
    assert gap == ev.actual_slack - ev.slack >= 0
    welfare = retained / (retained + lost)
    assert (welfare > TARGET_WELFARE) == (true > 0)
    if true < 0:
        classification = "diagonal_welfare_counterexample"
    elif margin < 0:
        classification = "majorant_limitation"
    else:
        classification = "positive_both"
    return {
        "point": p,
        "margin": margin,
        "true": true,
        "forced": forced,
        "cut2": ev.slack,
        "actual_slack": ev.actual_slack,
        "gap": gap,
        "welfare": welfare,
        "classification": classification,
    }


def exact_summary(result, labels):
    margin = result["margin"]
    true = result["true"]
    return {
        "labels": labels,
        "point_exact": [str(v) for v in result["point"]],
        "margin_float": float(margin),
        "true_float": float(true),
        "forced_float": float(result["forced"]),
        "cut2_float": float(result["cut2"]),
        "gap_float": float(result["gap"]),
        "welfare_float": float(result["welfare"]),
        "margin_sign": "positive" if margin > 0 else "zero" if margin == 0 else "negative",
        "true_sign": "positive" if true > 0 else "zero" if true == 0 else "negative",
        "classification": result["classification"],
        "margin_scaled_1e30_enclosure": scaled_enclosure(margin),
        "true_scaled_1e30_enclosure": scaled_enclosure(true),
    }


class Search:
    def __init__(self, seed):
        self.seed = seed
        self.rng = np.random.default_rng(seed + 100)
        self.py_rng = random.Random(seed + 200)
        self.phase = "initialization"
        self.counts = {}
        self.gradient_evaluations = 0
        self.book = []
        self.keys = []
        self.serial = 0
        self.local_endpoints = []
        self.denominator_minima = {
            key: (float("inf"), "", None) for key in ("q", "d", "D", "E")
        }

    def set_phase(self, phase):
        self.phase = phase
        self.counts.setdefault(phase, {"real": 0, "negative": 0, "invalid": 0})

    def _update_denominators(self, values, p, label):
        for key, value in values.items():
            value = float(value)
            if value > 0 and value < self.denominator_minima[key][0]:
                self.denominator_minima[key] = (value, label, p.copy())

    def consider(self, p, value, label):
        if not math.isfinite(value) or value >= INVALID:
            return
        p = np.asarray(p, dtype=float)
        item = (value, self.serial, label, p.copy(), true_num(p))
        self.serial += 1
        index = bisect.bisect_left(self.keys, value)
        if len(self.book) >= BOOK_LIMIT and index >= BOOK_LIMIT:
            return
        self.keys.insert(index, value)
        self.book.insert(index, item)
        if len(self.book) > BOOK_LIMIT:
            self.keys.pop()
            self.book.pop()

    def evaluate(self, p, label="", keep=False):
        counts = self.counts[self.phase]
        counts["real"] += 1
        p = np.asarray(p, dtype=float)
        if p.shape != (N,) or np.any(p <= 0) or np.any(p >= 1) or not np.all(np.isfinite(p)):
            counts["invalid"] += 1
            return INVALID
        values = {}
        try:
            value = float(margin_num(p, collect=values))
        except (ArithmeticError, ZeroDivisionError, ValueError, OverflowError, FloatingPointError):
            counts["invalid"] += 1
            return INVALID
        if not math.isfinite(value):
            counts["invalid"] += 1
            return INVALID
        if value < 0:
            counts["negative"] += 1
        self._update_denominators(values, p, label or self.phase)
        if keep:
            self.consider(p, value, label or self.phase)
        return value

    def objective(self, p):
        value = self.evaluate(p, self.phase, keep=False)
        return OBJECTIVE_SCALE * value

    def gradient(self, p):
        """Complex-step derivative; these evaluations are counted separately."""
        p = np.asarray(p, dtype=float)
        gradient = np.empty(N)
        step = 1e-20
        for i in range(N):
            z = p.astype(complex)
            z[i] += 1j * step
            value = margin_num(z)
            gradient[i] = OBJECTIVE_SCALE * value.imag / step
            self.gradient_evaluations += 1
        return gradient

    def local(self, start, label, method="SLSQP"):
        if method == "SLSQP":
            options = {"maxiter": 400, "ftol": 1e-14}
        else:
            options = {"maxiter": 600, "ftol": 1e-15, "gtol": 1e-10,
                       "maxls": 100, "maxcor": 20}
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            result = minimize(self.objective, np.asarray(start, dtype=float),
                              jac=self.gradient, method=method, bounds=BOUNDS,
                              options=options)
        value = self.evaluate(result.x, label + "-" + method, keep=True)
        endpoint = (value, label + "-" + method, np.asarray(result.x).copy(),
                    bool(result.success), str(result.message), int(result.nit))
        self.local_endpoints.append(endpoint)
        return endpoint

    def best_item(self):
        return self.book[0]


def add_exact(candidates, p, label):
    p = tuple(Q(v) for v in p)
    candidates.setdefault(p, [])
    if label not in candidates[p]:
        candidates[p].append(label)


def validate_evaluators():
    """Cross-check float formulas against independent exact recursive replay."""
    rng = random.Random(SEED + 300)
    points = [("CENTER", tuple(CENTER)), ("joint-probe", JOINT_PROBE)]
    rounded = tuple(Q(round(v * 10000), 10000) for v in CENTER)
    points.append(("rounded-center", rounded))
    for i in range(8):
        p = tuple(Q(rng.randrange(1, 1000), 1000) for _ in range(N))
        points.append((f"validation-random-{i}", p))
    records = []
    max_margin_error = 0.0
    max_true_error = 0.0
    for label, p in points:
        exact = exact_values(p)
        pf = np.array([float(v) for v in p])
        margin_float = float(margin_num(pf))
        reference_float = float(margin_ad(list(pf[:7]), pf[7], K_FLOAT))
        true_float = true_num(pf)
        margin_error = abs(margin_float - float(exact["margin"]))
        true_error = abs(true_float - float(exact["true"]))
        max_margin_error = max(max_margin_error, margin_error)
        max_true_error = max(max_true_error, true_error)
        assert math.isclose(margin_float, reference_float, rel_tol=2e-14, abs_tol=2e-14)
        assert margin_error <= 2e-10 * max(1.0, abs(float(exact["margin"])))
        assert true_error <= 2e-10 * max(1.0, abs(float(exact["true"])))
        records.append({"label": label, "margin_float_error": margin_error,
                        "true_float_error": true_error,
                        "margin_sign": exact_summary(exact, [label])["margin_sign"],
                        "true_sign": exact_summary(exact, [label])["true_sign"]})
    return {"points": records, "max_abs_margin_error": max_margin_error,
            "max_abs_true_error": max_true_error, "count": len(records)}


def run_de(search, bounds, phase, seed, maxiter, popsize, logit=False):
    search.set_phase(phase)
    objective = search.objective
    if logit:
        def objective(y):
            return search.objective(1 / (1 + np.exp(-y)))
    result = differential_evolution(
        objective, bounds, seed=seed, popsize=popsize, maxiter=maxiter,
        tol=1e-11, atol=0, polish=False, workers=1, updating="immediate",
    )
    p = 1 / (1 + np.exp(-result.x)) if logit else result.x
    value = search.evaluate(p, phase + "-endpoint", keep=True)
    return {"phase": phase, "nit": int(result.nit), "nfev": int(result.nfev),
            "message": str(result.message), "endpoint_margin": value,
            "endpoint": [float(v) for v in p]}


def ray_search(search):
    search.set_phase("correlated-rays")
    directions = []
    for axis in range(N):
        for sign in (-1.0, 1.0):
            d = np.zeros(N)
            d[axis] = sign
            directions.append((f"axis-{axis}-{sign:+}", d))
    for mask in range(256):
        d = np.array([1.0 if (mask >> i) & 1 else -1.0 for i in range(N)])
        directions.append((f"sign-{mask}", d))
    for i in range(1024):
        d = search.rng.normal(size=N)
        directions.append((f"gaussian-{i}", d))
    alternating = np.array([(-1.0)**i for i in range(N)])
    for rho in (0.9, -0.9):
        for i in range(512):
            common = search.rng.normal()
            d = (math.sqrt(abs(rho)) * common * alternating
                 + math.sqrt(1 - abs(rho)) * search.rng.normal(size=N))
            directions.append((f"correlated-{rho}-{i}", d))
    for r in range(1, N):
        for sign in (-1.0, 1.0):
            d = np.zeros(N)
            d[:r] = sign
            d[-1] = -sign
            directions.append((f"prefix-{r}-{sign:+}", d))
            d = np.zeros(N)
            d[N - 1 - r:N - 1] = sign
            d[-1] = sign
            directions.append((f"suffix-{r}-{sign:+}", d))

    fractions = list(np.logspace(-8, math.log10(0.999), 20))
    fractions += [1 - 10.0**(-k) for k in (3, 6, 9, 12)]
    rays = []
    for label, direction in directions:
        norm = max(abs(direction))
        if norm == 0:
            continue
        d = direction / norm
        limits = []
        for i in range(N):
            if d[i] > 0:
                limits.append((1 - EPS - CENTER_FLOAT[i]) / d[i])
            elif d[i] < 0:
                limits.append((EPS - CENTER_FLOAT[i]) / d[i])
        t_max = min(limits)
        if not t_max > 0:
            continue
        best = (float("inf"), 0.0)
        for fraction in fractions:
            t = t_max * fraction
            p = CENTER_FLOAT + t * d
            value = search.evaluate(p, f"ray-{label}", keep=True)
            if value < best[0]:
                best = (value, t)
        rays.append((best[0], label, d, t_max, best[1]))

    rays.sort(key=lambda row: row[0])
    selected = [row for row in rays if row[1].startswith("axis-")]
    selected += [row for row in rays if not row[1].startswith("axis-")][:64]
    for _, label, d, t_max, _ in selected:
        result = minimize_scalar(
            lambda t: search.objective(CENTER_FLOAT + t * d),
            bounds=(0.0, t_max * (1 - 1e-12)), method="bounded",
            options={"xatol": 1e-15},
        )
        search.evaluate(CENTER_FLOAT + result.x * d,
                        f"ray-min-{label}", keep=True)
    return {"directions": len(rays), "scalar_minimized_rays": len(selected),
            "fractions_per_ray": len(fractions)}


def random_search(search):
    rng = search.rng
    summary = {}
    for label, total in (("uniform", 100000), ("near-center", 100000)):
        search.set_phase(label)
        done = 0
        while done < total:
            size = min(5000, total - done)
            if label == "uniform":
                points = rng.random((size, N))
            else:
                scales = 10**rng.uniform(-8, -0.3, size=(size, 1))
                points = np.clip(CENTER_FLOAT + rng.normal(size=(size, N)) * scales,
                                 EPS, 1 - EPS)
            for p in points:
                search.evaluate(p, label, keep=True)
            done += size
        summary[label] = done

    search.set_phase("one-two-face")
    done = 0
    for axis in range(N):
        for side in range(2):
            for j in range(3000):
                if j % 2:
                    p = rng.random(N)
                else:
                    p = np.clip(CENTER_FLOAT + rng.normal(size=N) * 0.05, EPS, 1 - EPS)
                distance = 10**rng.uniform(-12, -0.3)
                p[axis] = distance if side == 0 else 1 - distance
                if j % 3 == 0:
                    other = (axis + 1) % N
                    distance2 = 10**rng.uniform(-12, -0.3)
                    p[other] = distance2 if rng.random() < 0.5 else 1 - distance2
                p = np.clip(p, EPS, 1 - EPS)
                search.evaluate(p, f"face-axis-{axis}-side-{side}", keep=True)
                done += 1
    summary["one-two-face"] = done

    search.set_phase("prefix-suffix-faces")
    done = 0
    for r in range(1, 8):
        for prefix in (False, True):
            for hazard_side in (0, 1):
                for x_side in (0, 1):
                    for _ in range(500):
                        p = rng.random(N) if rng.random() < 0.5 else np.clip(
                            CENTER_FLOAT + rng.normal(size=N) * 0.05, EPS, 1 - EPS)
                        indices = range(r) if prefix else range(7 - r, 7)
                        for i in indices:
                            distance = 10**rng.uniform(-12, -0.3)
                            p[i] = distance if hazard_side == 0 else 1 - distance
                        distance = 10**rng.uniform(-12, -0.3)
                        p[7] = distance if x_side == 0 else 1 - distance
                        p = np.clip(p, EPS, 1 - EPS)
                        search.evaluate(p, "prefix-suffix-face", keep=True)
                        done += 1
    summary["prefix-suffix-faces"] = done
    return summary


def multistart_search(search):
    search.set_phase("multistart-local")
    starts = [(search.best_item()[3], "book-best")]
    starts += [(item[3], f"book-{i}") for i, item in enumerate(search.book[:12])]
    starts += [(CENTER_FLOAT, "CENTER"), (CENTER_FLOAT + np.array([0]*7 + [1e-6]), "CENTER-x+")]
    starts += [(np.array([float(v) for v in JOINT_PROBE]), "joint-probe")]
    for i in range(24):
        starts.append((search.rng.random(N), f"random-start-{i}"))
        p = np.clip(CENTER_FLOAT + search.rng.normal(size=N)
                    * 10**search.rng.uniform(-8, -0.3), EPS, 1 - EPS)
        starts.append((p, f"near-start-{i}"))
        p = search.rng.random(N)
        axis = i % N
        distance = 10**search.rng.uniform(-12, -0.3)
        p[axis] = distance if i % 2 else 1 - distance
        starts.append((np.clip(p, EPS, 1 - EPS), f"face-start-{i}"))
    seen = set()
    endpoints = []
    for p, label in starts:
        key = tuple(p)
        if key in seen:
            continue
        seen.add(key)
        endpoints.append(search.local(p, label, "SLSQP"))
    endpoints.sort(key=lambda row: row[0])
    for value, label, p, _, _, _ in endpoints[:8]:
        search.local(p, label + "-polish", "L-BFGS-B")
    return {"starts": len(seen), "endpoints": len(search.local_endpoints)}


def newton_candidates(search, extra_exact):
    """Use exact dyadic AD derivatives only to propose better rational points."""
    cache = {}
    prescreens = [0]

    def margin_exact(p):
        key = as_fractions(p)
        if key not in cache:
            cache[key] = Evaluation(Profile(key[:7], key[7]), K_STAR).margin
            prescreens[0] += 1
        return cache[key]

    starts = [(search.best_item()[3], "book-best")]
    center_endpoints = [row for row in search.local_endpoints if row[1] == "CENTER-SLSQP"]
    if center_endpoints:
        starts.append((center_endpoints[0][2], "CENTER-SLSQP"))
    records = []
    best_point = None
    best_margin = None
    for start, label in starts:
        p = np.asarray(start, dtype=float).copy()
        value = margin_exact(p)
        add_exact(extra_exact, as_fractions(p), label + "-newton-start")
        if best_margin is None or value < best_margin:
            best_margin, best_point = value, p.copy()
        for iteration in range(4):
            pq = as_fractions(p)
            variables = [AD.var(i, I.bounds(pq[i], pq[i])) for i in range(N)]
            ad = margin_ad(variables[:7], variables[7], AD(I.bounds(K_STAR, K_STAR)))
            g = np.array([float(Q(z.lo + z.hi, 2 * SCALE)) for z in ad.g])
            H = np.array([[float(Q(ad.H[i][j].lo + ad.H[i][j].hi, 2 * SCALE))
                           for j in range(N)] for i in range(N)])
            H = (H + H.T) / 2
            try:
                step = np.linalg.solve(H, g)
            except np.linalg.LinAlgError:
                break
            accepted = False
            for factor, suffix in ((1.0, "full"), (0.5, "half")):
                candidate = p - factor * step
                candidate_margin = margin_exact(candidate)
                candidate_label = f"{label}-newton-{iteration}-{suffix}"
                add_exact(extra_exact, as_fractions(candidate), candidate_label)
                records.append({"label": candidate_label,
                                "gradient_max_abs": float(max(abs(g))),
                                "step_max_abs": float(max(abs(step))),
                                "margin_float": float(candidate_margin),
                                "margin_scaled_1e30_enclosure": scaled_enclosure(candidate_margin)})
                if candidate_margin < value:
                    p, value = candidate, candidate_margin
                    accepted = True
                    if value < best_margin:
                        best_margin, best_point = value, p.copy()
                    break
            if not accepted:
                break
    if best_point is not None:
        search.set_phase("newton-endpoint")
        search.evaluate(best_point, "newton-best", keep=True)
    return records, prescreens[0], best_point


def grid_candidates(search, center_point, extra_exact):
    """Search correlated integer-grid neighbors; replay each scale's finalists."""
    if center_point is None:
        center_point = search.best_item()[3]
    records = {}
    for n in (6, 8, 10, 12):
        search.set_phase(f"rational-grid-1e{n}")
        denominator = 10**n
        base = [int(round(float(v) * denominator)) for v in center_point]
        local_book = []

        def propose(numbers, label):
            p = np.array([v / denominator for v in numbers])
            if np.any(p <= 0) or np.any(p >= 1):
                return
            value = search.evaluate(p, label, keep=True)
            item = (value, label, tuple(Q(v, denominator) for v in numbers))
            local_book.append(item)
            local_book.sort(key=lambda row: row[0])
            del local_book[16:]

        propose(base, f"grid-1e{n}-base")
        for axis in range(N):
            for step in (-2, -1, 1, 2):
                numbers = list(base)
                numbers[axis] += step
                propose(numbers, f"grid-1e{n}-axis-{axis}-{step}")
        for i in range(1024):
            numbers = [base[j] + int(search.rng.integers(-2, 3)) for j in range(N)]
            propose(numbers, f"grid-1e{n}-joint-{i}")
        finalists = local_book[:16]
        for value, label, p in finalists:
            add_exact(extra_exact, p, label)
        records[f"1e{n}"] = {"numerical_finalists": len(finalists),
                             "best_float": finalists[0][0] if finalists else None}
    return records


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", default="diag_margin_search_results.json")
    parser.add_argument("--seed", type=int, default=SEED)
    args = parser.parse_args()
    if args.seed != SEED:
        raise ValueError("the recorded validation and deterministic probes use the fixed default seed")
    output = Path(args.output).resolve()
    lab = Path(__file__).resolve().parent
    if output.parent != lab or not output.name.startswith("diag_margin_search"):
        raise ValueError("output must be diag_margin_search* inside eight-lab")

    started = time.perf_counter()
    search = Search(args.seed)
    validation = validate_evaluators()
    exact_candidates = {}
    add_exact(exact_candidates, CENTER, "CENTER")
    add_exact(exact_candidates, tuple(CENTER[:7]) + (CENTER[7] + Q(1, 10**6),),
              "CENTER-x+1e-6")
    add_exact(exact_candidates, JOINT_PROBE, "joint-probe")

    search.set_phase("deterministic")
    search.evaluate(CENTER_FLOAT, "CENTER", keep=True)
    search.evaluate(CENTER_FLOAT + np.array([0]*7 + [1e-6]), "CENTER-x+1e-6", keep=True)
    search.evaluate(np.array([float(v) for v in JOINT_PROBE]), "joint-probe", keep=True)

    de_records = []
    de_records.append(run_de(search, BOUNDS, "DE-original", args.seed, 300, 20))
    de_records.append(run_de(search, [(-30, 30)] * N, "DE-logit", args.seed + 1,
                             400, 20, logit=True))
    for k, radius in enumerate((1e-5, 1e-4, 1e-3, 1e-2, 5e-2, 2e-1)):
        lo = np.maximum(EPS, CENTER_FLOAT - radius)
        hi = np.minimum(1 - EPS, CENTER_FLOAT + radius)
        de_records.append(run_de(search, list(zip(lo, hi)), f"DE-local-{radius}",
                                 args.seed + 10 + k, 250, 18))
    ray_record = ray_search(search)
    random_record = random_search(search)
    local_record = multistart_search(search)

    for i, item in enumerate(search.book[:32]):
        add_exact(exact_candidates, as_fractions(item[3]), f"numerical-book-{i}-{item[2]}")
    for value, label, p, success, message, nit in search.local_endpoints:
        if value <= 1e-5 or value < 0:
            add_exact(exact_candidates, as_fractions(p), "local-" + label)

    newton_record, prescreen_count, newton_best = newton_candidates(search, exact_candidates)
    grid_record = grid_candidates(search, newton_best, exact_candidates)

    search.set_phase("exact-replay")
    exact_results = []
    for p, labels in exact_candidates.items():
        result = exact_values(p)
        summary = exact_summary(result, labels)
        summary["_result"] = result
        exact_results.append(summary)
    exact_results.sort(key=lambda row: row["_result"]["margin"])
    exact_negative_margin = sum(row["_result"]["margin"] < 0 for row in exact_results)
    exact_negative_true = sum(row["_result"]["true"] < 0 for row in exact_results)
    smallest = exact_results[0]
    smallest_result = smallest["_result"]
    center_result = exact_values(tuple(CENTER))
    assert smallest_result["margin"] <= center_result["margin"]

    for row in exact_results:
        result = row.pop("_result")
        if row["margin_sign"] != "positive" or row["true_sign"] != "positive":
            row["margin_exact"] = str(result["margin"])
            row["true_exact"] = str(result["true"])
    smallest_output = dict(smallest)
    smallest_output["margin_exact"] = str(smallest_result["margin"])
    smallest_output["true_exact"] = str(smallest_result["true"])
    smallest_output["forced_exact"] = str(smallest_result["forced"])
    smallest_output["cut2_exact"] = str(smallest_result["cut2"])
    smallest_output["gap_exact"] = str(smallest_result["gap"])

    real_count = sum(row["real"] for row in search.counts.values())
    numerical_negative = sum(row["negative"] for row in search.counts.values())
    invalid_count = sum(row["invalid"] for row in search.counts.values())
    if exact_negative_true:
        verdict = "diagonal_welfare_counterexample_found"
    elif exact_negative_margin:
        verdict = "majorant_limitation_found"
    else:
        verdict = "no_negative_exact_replay"
    ru_maxrss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    maxrss_bytes = ru_maxrss if sys.platform == "darwin" else ru_maxrss * 1024
    payload = {
        "configuration": {
            "seed": args.seed, "odds_exact": str(K_STAR), "odds_float": K_FLOAT,
            "target_welfare_exact": str(TARGET_WELFARE), "epsilon": EPS,
            "objective_scale": OBJECTIVE_SCALE, "book_limit": BOOK_LIMIT,
            "de": de_records, "rays": ray_record, "random": random_record,
            "local": local_record, "grids": grid_record,
            "thread_variables": {name: os.environ[name] for name in (
                "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")},
        },
        "counts": {
            "real_numerical_evaluations": real_count,
            "complex_gradient_evaluations": search.gradient_evaluations,
            "numerical_negative_evaluations": numerical_negative,
            "invalid_numerical_evaluations": invalid_count,
            "exact_margin_prescreens": prescreen_count,
            "exact_full_replays": len(exact_results),
            "exact_negative_margin": exact_negative_margin,
            "exact_negative_true": exact_negative_true,
            "per_phase": search.counts,
        },
        "validation": validation,
        "denominator_minima_numerical": {
            key: {"value": value, "label": label,
                  "point": None if p is None else [float(v) for v in p]}
            for key, (value, label, p) in search.denominator_minima.items()
        },
        "numerical_best": [
            {"label": item[2], "margin_float": item[0], "true_float": item[4],
             "point_float": [float(v) for v in item[3]]}
            for item in search.book[:20]
        ],
        "local_endpoints": [
            {"margin_float": row[0], "label": row[1],
             "point_float": [float(v) for v in row[2]], "success": row[3],
             "message": row[4], "nit": row[5]}
            for row in search.local_endpoints
        ],
        "newton": newton_record,
        "exact_replays": exact_results,
        "smallest_exact": smallest_output,
        "verdict": verdict,
        "scope": "Numerical candidate search plus pointwise exact replay only; no global positivity, stationarity, boundary, or off-diagonal certificate.",
        "resources": {"elapsed_seconds": time.perf_counter() - started,
                      "maxrss_bytes": maxrss_bytes,
                      "platform": sys.platform,
                      "python": sys.version},
    }
    with output.open("w") as handle:
        json.dump(payload, handle, indent=2)
        handle.write("\n")

    print("verdict:", verdict)
    print("real numerical evaluations:", real_count,
          "complex gradient evaluations:", search.gradient_evaluations,
          "numerical negatives:", numerical_negative, "invalid:", invalid_count)
    print("exact full replays:", len(exact_results),
          "exact negative margins:", exact_negative_margin,
          "exact negative true residuals:", exact_negative_true)
    print("smallest exact labels:", smallest["labels"])
    print("smallest exact point:", ", ".join(smallest["point_exact"]))
    print("smallest margin:", smallest["margin_float"],
          "true B-K*L:", smallest["true_float"], "gap:", smallest["gap_float"])
    print("margin scaled 1e30 enclosure:", smallest["margin_scaled_1e30_enclosure"])
    print("elapsed seconds:", payload["resources"]["elapsed_seconds"],
          "maxrss MiB:", maxrss_bytes / 2**20)
    print("output:", output)


if __name__ == "__main__":
    main()
