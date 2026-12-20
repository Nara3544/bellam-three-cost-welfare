#!/usr/bin/env python3
"""C1: Batch runner for all fixed-ratio subregion certificates at k=8.

Runs r=1..5 at various fixed ratio values, saves results to JSON.
"""
import sys, time, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "seven-cost"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from c1_verify_frac_ratio import check_frac_ratio

RATIOS = [(0, 1), (1, 4), (1, 2), (3, 4), (7, 8), (15, 16), (31, 32), (1, 1)]

results = []
for r in range(1, 6):
    j = 7 - r
    if j < 2:
        continue
    for rn, rd in RATIOS:
        # Skip ratio=0 for r=1 (no ratio variables)
        if r == 1 and rn == 0:
            continue
        try:
            print(f"\n=== r={r} j={j} ratio={rn}/{rd} ===", flush=True)
            count, md = check_frac_ratio(r, rn, rd)
            results.append({
                "r": r, "j": j, "ratio_num": rn, "ratio_den": rd,
                "leaves": count, "maxdepth": md, "status": "PASS"
            })
        except Exception as e:
            print(f"  FAIL: {e}", flush=True)
            results.append({
                "r": r, "j": j, "ratio_num": rn, "ratio_den": rd,
                "status": "FAIL", "error": str(e)
            })

print("\n=== SUMMARY ===", flush=True)
print(json.dumps(results, indent=2), flush=True)

with open("c1_fixed_ratio_results.json", "w") as f:
    json.dump(results, f, indent=2)
