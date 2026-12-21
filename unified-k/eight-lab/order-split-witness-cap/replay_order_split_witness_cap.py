#!/usr/bin/env python3
"""Verify the archived byte identity, or replay the bit-directed eight-cost witness-cap cover."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "verify_order_split_witness_cap.cpp"
ARCHIVE = HERE / "TRANSCRIPT.md"
SOURCE_SHA256 = "fd0c8fd9a41499d6c8b7ddc57e70b6f70b07a0349cb1fe68e4c5db2dd24dbe4d"
ARCHIVE_SHA256 = "4b032f30961dacd833f92332787297ea870298962a6c02e5f197c5394326dd0c"
SLICES = tuple(range(30))
EXPECTED_BATCH_COUNTS = ((0, 4, 9736227), (5, 8, 365100), (9, 15, 65249), (16, 29, 2548))
EXPECTED_TOTAL = 10169124


def verified_bytes(file, expected_sha):
    data = file.read_bytes()
    actual = sha256(data).hexdigest()
    if actual != expected_sha:
        raise RuntimeError(f"{file.name}: SHA-256 mismatch ({actual})")
    return data


def check_logarithm_constants():
    # log(2) = 2*atanh(1/3). Bound by the degree-63 series and
    # its positive geometric tail. The degree-23 tail test
    # applies to all reduced mantissas of the directed checker.
    q = Fraction
    partial = sum(q(2, i * 3**i) for i in range(1, 64, 2))
    tail = lambda i: q(2, i * 3**i) / (1 - q(1, 9))
    lo, hi = q(0x162e42fefa39ee, 2**53), q(0x162e42fefa39f0, 2**53)
    if not (lo < partial < partial + tail(65) < hi and tail(25) < q(1, 2**42)):
        raise RuntimeError("invalid logarithm constant or tail bound")


def check_cap_ordering():
    q = Fraction
    K0, Kw, Kp = q(204903, 45097), q(45436146362329342, 10**16), q(454362, 10**5)
    U, seven = q(819612280863820576, 10**18), q(82224, 10**5)
    if not (0 < K0 < U/(1-U) < Kw < Kp < q(568, 125) < q(91, 20)):
        raise RuntimeError("inconsistent eight-cost cap ordering")
    if not seven > Kp/(1+Kp):
        raise RuntimeError("seven-cost conditioning bound too weak")


def archived_counts():
    transcript = verified_bytes(ARCHIVE, ARCHIVE_SHA256).decode("utf-8")
    pairs = [
        (int(j), int(nodes))
        for j, nodes in re.findall(r"^PASS (0|[1-9][0-9]*) ([1-9][0-9]*)$",
                                    transcript, flags=re.MULTILINE)
    ]
    if tuple(j for j, _ in pairs) != SLICES:
        raise RuntimeError("incomplete, repeated or unordered archive indices")
    counts = dict(pairs)
    if any(sum(counts[j] for j in range(lo, hi + 1)) != n
           for lo, hi, n in EXPECTED_BATCH_COUNTS):
        raise RuntimeError("incorrect archived batch subtotal")
    if sum(counts.values()) != EXPECTED_TOTAL:
        raise RuntimeError("incorrect archived total")
    return counts


def run_one(binary, index, expected):
    run = subprocess.run([str(binary), str(index)], text=True, capture_output=True)
    parsed = re.fullmatch(rf"PASS {index} ([1-9][0-9]*)\n", run.stdout)
    if run.returncode or parsed is None:
        raise RuntimeError(
            f"slice {index}: exit {run.returncode}\n{run.stdout}\n{run.stderr}"
        )
    nodes = int(parsed.group(1))
    if nodes != expected:
        raise RuntimeError(f"slice {index}: expected {expected} outer nodes, got {nodes}")
    print(run.stdout.rstrip(), flush=True)
    return nodes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive-only", action="store_true", help="no compilation or execution")
    parser.add_argument("--compiler", default="g++")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--slices", type=int, nargs="+")
    args = parser.parse_args()
    slices = SLICES if args.slices is None else tuple(args.slices)
    if args.jobs < 1 or len(set(slices)) != len(slices) or any(j not in SLICES for j in slices):
        parser.error("require positive jobs and distinct slice indices 0 through 29")
    if args.archive_only and args.slices is not None:
        parser.error("--archive-only checks the full transcript; omit --slices")
    verified_bytes(SOURCE, SOURCE_SHA256)
    check_logarithm_constants()
    check_cap_ordering()
    counts = archived_counts()
    if args.archive_only:
        print(f"ARCHIVE_ONLY {len(counts)} {sum(counts.values())}; no arithmetic replay executed")
        return
    with TemporaryDirectory() as tmp:
        binary = Path(tmp) / "order_split"
        subprocess.run(
            [args.compiler, "-std=c++17", "-O3", "-fno-fast-math",
             "-ffp-contract=off", "-fno-pie", "-no-pie", str(SOURCE), "-o", str(binary)],
            check=True,
        )
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            total = sum(pool.map(lambda j: run_one(binary, j, counts[j]), slices))
    print(f"{'FULL' if len(slices) == len(SLICES) else 'PARTIAL'} {len(slices)} {total}")


if __name__ == "__main__":
    main()
