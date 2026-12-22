"""Replay the optional tie-square improvement with directed C++ intervals."""

import re
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / "uniform-single-replay"


def replace_once(source, old, new):
    if source.count(old) != 1:
        raise ValueError(f"unexpected source anchor: {old}")
    return source.replace(old, new, 1)


def main():
    mode = sys.argv[1:] or ["--leaf"]
    if mode not in (["--leaf"], ["--full"]):
        raise SystemExit("usage: replay_optimized.py [--leaf | --full]")
    source = (PARENT / "verify_weighted.cpp").read_text()
    source = replace_once(source, "I(a.l)/(N-1)", "9*I(a.l)/(10*(N-1))")
    if mode == ["--leaf"]:
        log = (PARENT / "logs/weighted_directed.log").read_text()
        bounds = re.findall(r"^x\d=.* hex=\[([^,]+),([^]]+)\]$", log, re.M)
        if len(bounds) != 5:
            raise ValueError("expected five logged leaf intervals")
        leaf = ",".join(f"{{{lo},{hi}}}" for lo, hi in bounds)
        source = replace_once(
            source, "I x[]={{.3515625,.40625},{.00390625,.125},{0,.265625},{1,128},{0,3}}",
            "I x[]={" + leaf + "}",
        )
    with TemporaryDirectory(prefix="bellam-tie-bonus-") as tmp:
        binary = Path(tmp) / "checker"
        subprocess.run(
            ["clang++", "-std=c++17", "-O3", "-ffp-contract=off",
             "-fno-fast-math", "-DDIRECTED_REPLAY", "-x", "c++",
             "-", "-o", str(binary)], input=source, text=True, check=True,
        )
        subprocess.run([binary], check=True)


if __name__ == "__main__":
    main()
