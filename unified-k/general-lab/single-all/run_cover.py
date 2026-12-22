#!/usr/bin/env python3
"""Directed covers excluding exactly one inactive positive rank, k>=9.

For each band, N=k-2 ranges up to n_max (None: all finite counts, V=0) and the
odds are below cap/den. Both checkers run with one-ulp outward rounding on
closed dyadic t pieces. Results are appended to results.json; finished pieces
with an unchanged source and parameters are reused unless --fresh is given.
"""
from concurrent.futures import ThreadPoolExecutor, as_completed
from fractions import Fraction as F
from hashlib import sha256
from math import comb
from pathlib import Path
import json
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results.json"
FLAGS = ["-std=c++17", "-O3", "-ffp-contract=off", "-fno-fast-math", "-DDIRECTED_REPLAY"]
# (first k, last k or None, cap numerator, cap denominator)
BANDS = [(9, 9, 448146, 100000), (10, 10, 4433, 1000), (11, 11, 4396, 1000),
         (12, 12, 4364, 1000), (13, 14, 4337, 1000), (15, 17, 4295, 1000),
         (18, 23, 4250, 1000), (24, 40, 4195, 1000), (41, None, 4129, 1000)]
CENTRAL = (F(45, 128), F(13, 32))
OUTER = [(F(7, 32), F(45, 128)), (F(13, 32), F(9, 16))]


def constants(n):
    """Upper bounds, in units of 1e-9, for c_N and D_N (limits 1/4, 1/6)."""
    if n is None:
        return 250000000, 166666667
    c = F(0)
    for i in range(3, n + 1):
        h = F(i - 2, 2 * (i - 1))
        c = h * h / (4 * (h - c))
    d = F(comb(n, 3), n**3)
    return tuple(-(-x.numerator * 10**9 // x.denominator) for x in (c, d))


def jobs():
    for first, last, cap, den in BANDS:
        n = None if last is None else last - 2
        for name, spans, count in (("verify_weighted.cpp", [CENTRAL], 16),
                                   ("verify_shared.cpp", OUTER, 4)):
            for lo, hi in spans:
                for i in range(count):
                    a, b = lo + (hi - lo) * i / count, lo + (hi - lo) * (i + 1) / count
                    yield dict(first=first, last=last, cap=cap, den=den, n_max=n, checker=name,
                               t_lo=str(a), t_hi=str(b))


def run(job):
    c, d = constants(job["n_max"])
    lo, hi = F(job["t_lo"]), F(job["t_hi"])
    assert F(float(lo)) == lo and F(float(hi)) == hi
    v = (0, 1) if job["n_max"] is None else (1, job["n_max"])
    defs = [f"-DCAP_NUM={job['cap']}", f"-DCAP_DEN={job['den']}", f"-DV_NUM={v[0]}", f"-DV_DEN={v[1]}",
            f"-DC_NUM={c}", f"-DD_NUM={d}", f"-DT_LO={float(lo).hex()}", f"-DT_HI={float(hi).hex()}"]
    start = time.time()
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "checker"
        subprocess.run(["clang++", *FLAGS, *defs, str(HERE / job["checker"]), "-o", str(exe)], check=True)
        out = subprocess.run([str(exe)], capture_output=True, text=True)
    text = out.stdout.strip()
    ok = out.returncode == 0 and text.startswith("PASS ") and "\n" not in text
    return dict(job, source=sha256((HERE / job["checker"]).read_bytes()).hexdigest(),
                defines=defs, status="PASS" if ok else "FAIL", output=text,
                nodes=int(text.split()[1]) if ok else None, seconds=round(time.time() - start, 1))


def key(r):
    return tuple(str(r[x]) for x in ("first", "last", "cap", "den", "n_max", "checker", "t_lo", "t_hi"))


def main():
    old = {} if "--fresh" in sys.argv or not RESULTS.exists() else {
        key(r): r for r in json.loads(RESULTS.read_text()) if r["status"] == "PASS"
        and r["source"] == sha256((HERE / r["checker"]).read_bytes()).hexdigest()}
    wanted = list(jobs())
    done = [old[key(j)] for j in wanted if key(j) in old]
    order = {key(j): i for i, j in enumerate(wanted)}
    with ThreadPoolExecutor(5) as pool:
        for future in as_completed([pool.submit(run, j) for j in wanted if key(j) not in old]):
            r = future.result()
            done.append(r)
            print(r["first"], r["last"], r["checker"], r["t_lo"], r["t_hi"], r["output"][:300], r["seconds"], flush=True)
            done.sort(key=lambda x: order[key(x)])
            RESULTS.write_text("[\n" + ",\n".join(json.dumps(x) for x in done) + "\n]\n")
    bad = [r for r in done if r["status"] != "PASS"]
    print("ALL PASS" if len(done) == len(wanted) and not bad else f"INCOMPLETE bad={len(bad)}",
          len(done), "pieces", sum(r["nodes"] or 0 for r in done), "nodes")
    return bool(bad)


if __name__ == "__main__":
    sys.exit(main())
