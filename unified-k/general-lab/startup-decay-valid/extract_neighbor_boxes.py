#!/usr/bin/env python3
"""Extract real per-box box_mass/box_x/box_w for boxes near the [30,32] seam.

Builds the inherited verify_98 C++ source IN MEMORY (read-only; nothing
inherited is edited) and applies these diagnostic patches:

1. restrict to the [30,32] band;
2. replace the single root call in main() with a grid of prove() calls over
   sub-boxes around the reported seam leaf (p ~= 20.969, k ~= 0.4306,
   r in [0,2200] fixed units, l ~= 0.3884).  Each grid cell is explored
   with the inherited short-circuit semantics and its own node counter, so
   every visited box is a legitimate sub-box of the inherited root and the
   L<=U block computes box_mass/box_x/box_w from the box coordinates by the
   same deterministic directed code -- each extracted (box -> params,
   deep-ok) pair is valid for that box;
3. print every box that reaches the depth-68 integral call, with its
   post-update coordinates, box_mass/box_x/box_w, beta, final price/error,
   and the deep integral's pass/fail result.

The build directory is temporary and lies inside this directory; parsed
boxes are deduplicated and written to neighbor_boxes.json here.
No git, no delegation.

Run: python3 -B extract_neighbor_boxes.py [--timeout 280]
"""
from pathlib import Path
import argparse
import json
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
LOWER_ACT = HERE.parent / "lower-activation"
sys.path.insert(0, str(LOWER_ACT))

from targeted_replay import generated_source, BAND_OLD  # noqa: E402

MAX_PRINT = 4000
PER_CALL_CAP = 150000

DEEP_OLD = ("        if(integral(b,beta,price,error,2048)||(u.Slo>=20&&u.Slo<30"
            "&&integral(b,beta,u.price,optional_error,2048)))return true;")
DECL_OLD = "static long long nbox,ncell; static int depth;"
CAP_OLD = "if(nbox>50000000LL)return false;"
CAP_NEW = f"if(nbox>{PER_CALL_CAP}LL)return false;"

# Grid over the seam region: (p_lo,p_hi, k_lo,k_hi, r_lo,r_hi, l_lo,l_hi)
# in fixed-point units (scale 1e9).
P_CELLS = [(20950000000, 20960000000), (20960000000, 20970000000),
           (20970000000, 20980000000), (20980000000, 20990000000)]
K_CELLS = [(430000000, 430500000), (430500000, 431000000),
           (431000000, 431500000), (431500000, 432000000)]
R_CELLS = [(0, 1100), (1100, 2200)]
L_CELLS = [(387000000, 388000000), (388000000, 389000000),
           (389000000, 390000000)]


def grid_source():
    rows = []
    for (p0, p1) in P_CELLS:
        for (k0, k1) in K_CELLS:
            for (r0, r1) in R_CELLS:
                for (l0, l1) in L_CELLS:
                    rows.append("            {%dLL,%dLL,%dLL,%dLL,%dLL,%dLL,%dLL,%dLL},"
                                % (p0, p1, k0, k1, r0, r1, l0, l1))
    body = "\n".join(rows)
    return f"""        bool ok=true;
        {{ long long grid[][8] = {{
{body}
        }};
          for (auto &g : grid) {{
            nbox=ncell=0; depth=0;
            if(!prove({{g[0],g[1],g[2],g[3],g[4],g[5],g[6],g[7]}},u)) ok=false;
          }}
        }}"""


ROOT_OLD = ("bool ok=prove({8*U/10,43*U,24*U/100,163*U/100,0,41*U/10,"
            "(u.Shi==20?460:u.Shi==24?320:u.Shi==29?229:u.Shi==30?215:"
            "u.Shi==32?195:u.Shi==36?162:u.Shi==42?86:u.Shi==48?74:66)"
            "*U/1000,20*U},u);")


def patched_source():
    sys.argv = [sys.argv[0]]  # the inherited generator accepts no flags
    source = generated_source()
    for old, new in ((BAND_OLD, "const vector<Band> bands={{30,32,80*U/100,0}};"),
                     (DECL_OLD, DECL_OLD + " static int ndeep=0;"),
                     (CAP_OLD, CAP_NEW),
                     (ROOT_OLD, grid_source())):
        assert source.count(old) == 1, old[:60]
        source = source.replace(old, new)
    assert source.count(DEEP_OLD) == 1
    deep_new = f"""        bool okdeep=integral(b,beta,price,error,2048)||(u.Slo>=20&&u.Slo<30&&integral(b,beta,u.price,optional_error,2048));
        if(ndeep<{MAX_PRINT}){{
            ndeep++;
            fprintf(stderr,"DEEP p=%lld P=%lld k=%lld K=%lld r=%lld R=%lld l=%lld L=%lld bm=%lld bx=%lld bw=%lld beta=%lld pr=%lld er=%lld ok=%d dep=%d\\n",(long long)p,(long long)P,(long long)k,(long long)K,(long long)r,(long long)R,(long long)l,(long long)L,(long long)box_mass,(long long)box_x,(long long)box_w,(long long)beta,(long long)price,(long long)error,(int)okdeep,dep);
        }}
        if(okdeep)return true;"""
    source = source.replace(DEEP_OLD, deep_new)
    assert source.count("PASS: all nine startup bands") == 1
    source = source.replace("PASS: all nine startup bands", "EXTRACT RUN DONE")
    return source


def parse_deep(stderr_text):
    if isinstance(stderr_text, bytes):
        stderr_text = stderr_text.decode("utf-8", "replace")
    boxes = []
    for line in stderr_text.splitlines():
        if not line.startswith("DEEP "):
            continue
        parts = dict(kv.split("=") for kv in line.split()[1:])
        boxes.append({k: int(v) for k, v in parts.items()})
    return boxes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--timeout", type=float, default=280.0)
    args = ap.parse_args()

    source = patched_source()
    n_grid = len(P_CELLS) * len(K_CELLS) * len(R_CELLS) * len(L_CELLS)
    print(f"generated {len(source)} bytes, grid of {n_grid} prove() calls",
          flush=True)
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        tmp = Path(tmp)
        cpp = tmp / "extract.cpp"
        exe = tmp / "extract"
        cpp.write_text(source)
        subprocess.run(
            ["clang++", "-std=c++17", "-O3", "-fno-fast-math",
             "-ffp-contract=off", str(cpp), "-o", str(exe)],
            check=True, timeout=120,
        )
        print("compiled; running seam grid ...", flush=True)
        start = time.monotonic()
        try:
            result = subprocess.run([str(exe)], text=True, capture_output=True,
                                    timeout=args.timeout)
            stderr_text = result.stderr or ""
            stdout_text = result.stdout or ""
            print(f"run finished in {time.monotonic()-start:.1f}s, "
                  f"returncode {result.returncode}")
        except subprocess.TimeoutExpired as e:
            stderr_text = e.stderr or b""
            stdout_text = e.stdout or b""
            if isinstance(stderr_text, bytes):
                stderr_text = stderr_text.decode("utf-8", "replace")
            if isinstance(stdout_text, bytes):
                stdout_text = stdout_text.decode("utf-8", "replace")
            print(f"TIMEOUT after {time.monotonic()-start:.1f}s; "
                  "parsing partial output")
        tail = stdout_text.strip().splitlines()
        print("STDOUT tail:", tail[-3:] if tail else [])

    raw = parse_deep(stderr_text)
    seen = {}
    for b in raw:
        key = (b["p"], b["P"], b["k"], b["K"], b["r"], b["R"], b["l"], b["L"])
        seen[key] = b
    boxes = list(seen.values())
    n_ok = sum(1 for b in boxes if b["ok"])
    print(f"parsed {len(raw)} DEEP lines, {len(boxes)} unique boxes "
          f"({n_ok} passed the deep integral, {len(boxes)-n_ok} failed)")
    out = HERE / "neighbor_boxes.json"
    json.dump(boxes, open(out, "w"), indent=1)
    print(f"wrote {out}")
    for b in boxes[:10]:
        print(f"  p={b['p']/1e9:.6f} k={b['k']/1e9:.6f} r={b['r']/1e9:.7f} "
              f"l={b['l']/1e9:.6f} bm={b['bm']/1e9:.4f} bx={b['bx']/1e9:.4f} "
              f"bw={b['bw']/1e9:.4f} ok={b['ok']} dep={b['dep']}")


if __name__ == "__main__":
    main()
