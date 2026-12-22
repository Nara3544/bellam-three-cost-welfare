#!/usr/bin/env python3
"""Find box_mass/box_x/box_w at the exact unresolved leaf.

Runs the C++ [30,32] band with r_min=0, captures all stderr, and:
1. Finds the unresolved leaf line (with box_mass/box_x/box_w)
2. Finds DBG_DEEP lines (depth-68 boxes) closest to the leaf
"""
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
LOWER_SEAM = HERE.parent / "lower-activation-seam"
sys.path.insert(0, str(LOWER_SEAM))
sys.path.insert(0, str(LOWER_SEAM.parent / "lower-activation"))

from targeted_replay import generated_source, BAND_OLD

P_LEAF = 20961800435
K_LEAF = 431128679
L_LEAF = 388398758


def patched_source():
    source = generated_source()
    assert source.count(BAND_OLD) == 1
    source = source.replace(BAND_OLD, "const vector<Band> bands={{30,32,80*U/100,0}};")

    # Only print at the deep (N=2048) integral call, and only for boxes
    # very close to the leaf.
    old_deep = "        if(integral(b,beta,price,error,2048)||(u.Slo>=20&&u.Slo<30&&integral(b,beta,u.price,optional_error,2048)))return true;"
    assert source.count(old_deep) == 1
    debug_deep = f"""        if(std::abs((long long)p-{P_LEAF})<200000000LL && std::abs((long long)k-{K_LEAF})<200000000LL && std::abs((long long)l-{L_LEAF})<200000000LL){{
            fprintf(stderr,"DEEP p=%lld P=%lld k=%lld K=%lld r=%lld R=%lld l=%lld L=%lld bm=%lld bx=%lld bw=%lld beta=%lld pr=%lld er=%lld\\n",(long long)p,(long long)P,(long long)k,(long long)K,(long long)r,(long long)R,(long long)l,(long long)L,(long long)box_mass,(long long)box_x,(long long)box_w,(long long)beta,(long long)price,(long long)error);
        }}
{old_deep}"""
    source = source.replace(old_deep, debug_deep)

    old_unresolved = '        fprintf(stderr,"unresolved at p=%lld k=%lld r=%lld L=%lld (scaled by 1e9)\\n",(long long)p,(long long)k,(long long)r,(long long)l);'
    assert source.count(old_unresolved) == 1
    new_unresolved = '        fprintf(stderr,"UNRESOLVED p=%lld k=%lld r=%lld L=%lld bm=%lld bx=%lld bw=%lld\\n",(long long)p,(long long)k,(long long)r,(long long)l,(long long)box_mass,(long long)box_x,(long long)box_w);'
    source = source.replace(old_unresolved, new_unresolved)

    source = source.replace("PASS: all nine startup bands", "DEBUG RUN COMPLETE")
    return source


def main():
    source = patched_source()
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        tmp = Path(tmp)
        cpp = tmp / "debug.cpp"
        exe = tmp / "debug"
        cpp.write_text(source)
        subprocess.run(
            ["clang++", "-std=c++17", "-O3", "-fno-fast-math",
             "-ffp-contract=off", str(cpp), "-o", str(exe)],
            check=True, timeout=60,
        )
        result = subprocess.run(
            [str(exe)], text=True, capture_output=True, timeout=120,
        )
        print("STDOUT:", result.stdout.strip())
        lines = result.stderr.strip().split("\n")
        unresolved = [l for l in lines if "UNRESOLVED" in l]
        deep = [l for l in lines if l.startswith("DEEP")]
        print(f"\n{len(unresolved)} unresolved, {len(deep)} deep boxes near leaf")
        print("\n=== UNRESOLVED ===")
        for l in unresolved:
            print(l)
        print("\n=== DEEP boxes (sorted by distance to leaf) ===")

        def dist(line):
            parts = dict(kv.split("=") for kv in line.split()[1:])
            p, k, l = int(parts["p"]), int(parts["k"]), int(parts["l"])
            return abs(p - P_LEAF) + abs(k - K_LEAF) + abs(l - L_LEAF)

        deep.sort(key=dist)
        for l in deep[:20]:
            print(l)


if __name__ == "__main__":
    main()
