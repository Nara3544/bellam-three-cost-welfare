#!/usr/bin/env python3
"""C1: Run all flat-subregion cases for k=7 and k=8 constants, build comparison table."""
import sys, time, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "seven-cost"))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from c1_verify_flat import check_flat

results = []

# k=7 constants (seven-cost): K_+ = 462573/100000, total_positive = 6
print("=== k=7 constants (K_+ = 462573/100000, 6 positive costs) ===", flush=True)
for r in range(1, 6):
    j = 6 - r
    if j < 2:
        print(f"  r={r} j={j}: skipped (j<2, covered by INACTIVE-ONE)", flush=True)
        continue
    try:
        count, md = check_flat(r, k=462573, t=100000, total_positive=6)
        results.append({"k_const": 462573, "total_pos": 6, "r": r, "j": j,
                        "leaves": count, "maxdepth": md, "status": "PASS"})
    except Exception as e:
        print(f"  r={r} j={j}: FAIL {e}", flush=True)
        results.append({"k_const": 462573, "total_pos": 6, "r": r, "j": j,
                        "status": "FAIL", "error": str(e)})

# k=8 constants: K_+ = 454362/100000, total_positive = 7
print("=== k=8 constants (K_+ = 454362/100000, 7 positive costs) ===", flush=True)
for r in range(1, 6):
    j = 7 - r
    if j < 2:
        print(f"  r={r} j={j}: skipped (j<2)", flush=True)
        continue
    try:
        count, md = check_flat(r, k=454362, t=100000, total_positive=7)
        results.append({"k_const": 454362, "total_pos": 7, "r": r, "j": j,
                        "leaves": count, "maxdepth": md, "status": "PASS"})
    except Exception as e:
        print(f"  r={r} j={j}: FAIL {e}", flush=True)
        results.append({"k_const": 454362, "total_pos": 7, "r": r, "j": j,
                        "status": "FAIL", "error": str(e)})

print("\n=== SUMMARY ===", flush=True)
print(json.dumps(results, indent=2), flush=True)

with open("c1_flat_results.json", "w") as f:
    json.dump(results, f, indent=2)
