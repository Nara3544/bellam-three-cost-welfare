"""Compare all startup bands. Run from source, or check two saved transcripts."""
import argparse
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
CASES = {
    110: (112, "110"),
    113: (116, "113"),
    117: (120, "117"),
    121: (124, "121"),
    125: (128, "125"),
    129: (133, "129"),
    134: (143, "134"),
    144: (149, "144"),
    150: (156, "150"),
    157: (163, "157"),
    166: (172, "166"),
    173: (181, "above"),
    182: (190, "182"),
    191: (201, "191"),
    202: (213, "202"),
    214: (226, "mean_gap"),
    227: (241, "overlap"),
    242: (258, "second"),
    259: (300, "window"),
}
ENDPOINTS = (1, 20, 24, 29, 30, 32, 36, 42, 48, 54)


def parse(log, first, python):
    if "Traceback" in log or "FAIL" in log or "unresolved" in log:
        raise ValueError("Failed run")
    if not re.search(rf"^PASS chord {first} excess in trillionths [1-9]\d*$", log, re.M):
        raise ValueError("Missing lower endpoint witness")
    if python:
        pattern = r"^(\d+) (\d+) PASS (\d+) (\d+) (\d+)$"
        footer = r"Max sum \(scaled\) \d+"
    else:
        pattern = r"^\[(\d+),(\d+)\] PASS +boxes (\d+) +cells (\d+) +depth (\d+)$"
        footer = r"PASS: all nine startup bands"
    if not re.fullmatch(footer, log.strip().splitlines()[-1]):
        raise ValueError("Missing final verification result")
    rows = [tuple(map(int, m)) for m in re.findall(pattern, log, re.M)]
    if [r[:2] for r in rows] != list(zip(ENDPOINTS, ENDPOINTS[1:])):
        raise ValueError("Incomplete or overlapping S coverage")
    return rows


def run(first, logs):
    end, stem = CASES[first]
    outputs = []
    for python in (False, True):
        if logs:
            output = logs[int(python)].read_text()
        else:
            args = [sys.executable, "-B", f"verify_{stem}.py"]
            if python:
                args.append("--python")
            output = subprocess.check_output(args, cwd=HERE, text=True)
        outputs.append(parse(output, first, python))
    cpp, py = outputs
    if cpp != py:
        raise ValueError((first, cpp, py))
    print(first, end, "MATCH", sum(r[2] for r in cpp), sum(r[3] for r in cpp), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", nargs="?", type=int, choices=CASES)
    parser.add_argument("--logs", type=Path, nargs=2, metavar=("CPP", "PYTHON"))
    opts = parser.parse_args()
    if opts.logs and not opts.first:
        parser.error("--logs requires one lower endpoint")
    for first in ([opts.first] if opts.first else CASES):
        run(first, opts.logs)
