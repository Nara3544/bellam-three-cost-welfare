"""Fail closed on missing, malformed, or unresolved slices."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import subprocess
import tempfile


def run(binary, index):
    result = subprocess.run([binary, str(index)], capture_output=True, text=True)
    fields = result.stdout.split()
    if (result.returncode or len(fields) != 3 or fields[:2] != ["PASS", str(index)]
            or not fields[2].isdigit() or int(fields[2]) <= 0):
        raise RuntimeError((index, result.returncode, result.stdout, result.stderr))
    print(result.stdout.strip(), flush=True)
    return int(fields[2])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--jobs", type=int, default=3)
    parser.add_argument("--slices", nargs="+", type=int, choices=range(30))
    args = parser.parse_args()
    indices = sorted(set(args.slices or range(30)))
    with tempfile.TemporaryDirectory() as tmp:
        binary = Path(tmp) / "split"
        src = Path(__file__).with_name("verify_order_split.cpp")
        subprocess.run(["clang++", "-std=c++17", "-O3", "-ffp-contract=off",
                        str(src), "-o", str(binary)], check=True)
        with ThreadPoolExecutor(args.jobs) as pool:
            nodes = sum(pool.map(lambda i: run(binary, i), indices))
        print("ALL" if len(indices) == 30 else "PARTIAL", len(indices), nodes)


if __name__ == "__main__":
    main()
