"""Build and replay the nine-cost diagonal value cover.

    python3 -B run.py                      # full cover + tests + controls
    python3 -B run.py --inherited          # also replay the nine-lab dependencies
    python3 -B run.py --state DIR          # keep finished pieces, restart later

Binaries are built in a temporary directory.  Finished pieces are reused only
if the source hash matches.  Writes results.json next to this file.
"""
import argparse
import concurrent.futures as cf
import hashlib
import json
import platform
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
NINE = HERE.parent
SOURCE = HERE / "verify_nine_diagonal_value.cpp"

# closed slabs of a_8 in units 1/10000; consecutive slabs share their endpoint
# value: (geometry, value, capture, contractions, splits, depth)
PIECES = {
    (450, 700): (0, 1427, 144, 22, 1570, 17),
    (700, 800): (0, 5614, 703, 0, 6316, 22),
    (800, 850): (0, 7334, 914, 0, 8247, 24),
    (850, 900): (0, 10807, 1512, 0, 12318, 25),
    (900, 950): (0, 13570, 1478, 0, 15047, 25),
    (950, 1000): (0, 17090, 2056, 0, 19145, 26),
    (1000, 1100): (0, 35720, 4455, 0, 40174, 28),
    (1100, 1250): (0, 85286, 0, 122, 85285, 33),
    (1250, 1500): (48, 50921, 0, 7253, 50968, 31),
    (1500, 2000): (227, 54510, 0, 12032, 54736, 37),
    (2000, 2480): (367, 31627, 0, 7496, 31993, 42),
    (2480, 3000): (524, 21658, 0, 4572, 22181, 43),
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sh(cmd, **kw):
    t = time.time()
    p = subprocess.run([str(c) for c in cmd], capture_output=True, text=True, **kw)
    return p, round(time.time() - t, 1)


def parse(line):
    w = line.split()
    assert w[0] == "PASS"
    return tuple(int(w[w.index(k) + 1]) for k in
                 ("geometry", "value", "capture", "contractions", "splits", "depth"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--state", type=Path)
    ap.add_argument("--inherited", action="store_true")
    ap.add_argument("--compiler", default=shutil.which("clang++") or "g++")
    args = ap.parse_args()

    # the slabs must tile [450, 3000] exactly
    keys = sorted(PIECES)
    assert keys[0][0] == 450 and keys[-1][1] == 3000
    assert all(a[1] == b[0] for a, b in zip(keys, keys[1:]))

    tmp = Path(tempfile.mkdtemp(prefix="k9mid-"))
    state = args.state or tmp / "state"
    state.mkdir(parents=True, exist_ok=True)
    digest = sha(SOURCE)
    binary = tmp / "cover"
    p, _ = sh([args.compiler, "-std=c++17", "-O3", "-Wall", SOURCE, "-o", binary])
    assert p.returncode == 0, p.stderr
    result = {
        "statement": "D_Kw > 0 or capture on every candidate box, a8 in [0.045, 0.300]",
        "source_sha256": digest,
        "compiler": sh([args.compiler, "--version"])[0].stdout.split("\n")[0],
        "machine": platform.machine(),
        "pieces": [], "tests": [], "controls": [], "inherited": [],
    }

    def piece(key):
        cache = state / f"{key[0]}_{key[1]}.json"
        if cache.exists():
            old = json.loads(cache.read_text())
            if old["source_sha256"] == digest and old["exit"] == 0:
                return old
        p, seconds = sh([binary, *key])
        line = p.stdout.strip().split("\n")[-1]
        rec = {"slab_1e-4": list(key), "exit": p.returncode, "output": line,
               "seconds": seconds, "source_sha256": digest}
        cache.write_text(json.dumps(rec))
        print(key, p.returncode, line, seconds, flush=True)
        return rec

    with cf.ThreadPoolExecutor(args.jobs) as ex:
        result["pieces"] = list(ex.map(piece, keys))
    for key, rec in zip(keys, result["pieces"]):
        assert rec["exit"] == 0, rec
        assert parse(rec["output"]) == PIECES[key], ("count guard", key, rec["output"])
    result["total_splits"] = sum(v[4] for v in PIECES.values())

    p, seconds = sh([sys.executable, "-B", HERE / "test_exact.py", binary, "--leaves"])
    print(p.stdout + p.stderr, flush=True)
    result["tests"].append({"command": "test_exact.py --leaves", "exit": p.returncode,
                            "output": p.stdout.strip().split("\n"), "seconds": seconds})
    assert p.returncode == 0

    # controls: these MUST fail (exit 1, UNRESOLVED)
    for extra, why in (
        (["900", "1000", "--cap", "46000"], "comparison odds far above the minimum"),
        (["700", "850", "--no-capture", "--max-split", "40000"], "root slab without the capture theorem"),
    ):
        p, seconds = sh([binary, *extra])
        line = p.stdout.strip().split("\n")[-1]
        result["controls"].append({"args": extra, "meaning": why, "exit": p.returncode,
                                   "head": " ".join(line.split()[:5]), "seconds": seconds})
        assert p.returncode == 1 and line.startswith("UNRESOLVED")
        print("control ok", extra, flush=True)

    if args.inherited:
        jobs = [
            ("local-capture-wide/verify_nine_capture.cpp", None),
            ("ordered-candidate/verify_k9_shape.cpp", None),
            ("ordered-candidate/verify_k9_first_floor.cpp", None),
            ("ordered-candidate/verify_nine_middle_curvature.cpp", None),
            ("local-sharp/verify_nine_local.py", "py"),
            ("local-sharp/verify_nine_witness_fraction.py", "py"),
            ("ordered-candidate/verify_k9_diagonal_scalar.py", "py"),
            ("ordered-candidate/verify_general_adjacent.py", "py"),
        ]
        for rel, kind in jobs:
            src = NINE / rel
            if kind == "py":
                p, seconds = sh([sys.executable, "-B", src], cwd=src.parent)
            else:
                exe = tmp / src.stem
                c, _ = sh([args.compiler, "-std=c++17", "-O3", src, "-o", exe])
                assert c.returncode == 0, c.stderr
                p, seconds = sh([exe], cwd=src.parent)
            tail = p.stdout.strip().split("\n")[-3:]
            result["inherited"].append({"file": rel, "sha256": sha(src), "exit": p.returncode,
                                        "tail": tail, "seconds": seconds})
            print(rel, p.returncode, tail[-1:], seconds, flush=True)
        assert all(r["exit"] == 0 for r in result["inherited"])

    result["status"] = "PASS"
    (HERE / "results.json").write_text(json.dumps(result, indent=1) + "\n")
    print("PASS", result["total_splits"], "splits")


if __name__ == "__main__":
    main()
