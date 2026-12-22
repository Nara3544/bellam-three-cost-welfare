#!/usr/bin/env python3
"""Deeper full-central directed replay with exact closed dyadic partitions."""

import argparse
import hashlib
import json
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Lock

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / "uniform-single-replay"
SOURCE_PATH = PARENT / "verify_weighted.cpp"
ARCHIVED_DRIVER = HERE / "replay_optimized.py"
ARCHIVED_REPORT = HERE / "full-replay.md"
COORDINATES = ("t", "c", "u", "H", "yy")
ORIGINAL_T_ANCHOR = "{.3515625,.40625}"
LAMBDA_OLD = "I(a.l)/(N-1)"
LAMBDA_NEW = "9*I(a.l)/(10*(N-1))"
GUARD_OLD = "if(w<1e-6){"
GUARD_NEW = "if(w<1e-10){"
COMPILE_FLAGS = [
    "clang++", "-std=c++17", "-O3", "-ffp-contract=off",
    "-fno-fast-math", "-DDIRECTED_REPLAY", "-x", "c++", "-",
]


def sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def sha256_file(path):
    return sha256_bytes(Path(path).read_bytes())


def replace_once(source, old, new):
    if source.count(old) != 1:
        raise ValueError(f"unexpected source anchor: {old}")
    return source.replace(old, new, 1)


def now_utc():
    return datetime.now(timezone.utc).isoformat()


def write_json(path, value):
    path = Path(path)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    temporary.replace(path)


def relative_path(path):
    try:
        return str(Path(path).relative_to(HERE))
    except ValueError:
        return str(Path(path))


def make_pieces(count):
    if count < 1 or count & (count - 1):
        raise ValueError("--pieces must be a positive power of two")
    first = Fraction(45, 128)
    last = Fraction(13, 32)
    width = last - first
    pieces = []
    for index in range(count):
        lo = first + width * index / count
        hi = first + width * (index + 1) / count
        lo_float = float(lo)
        hi_float = float(hi)
        if Fraction.from_float(lo_float) != lo or Fraction.from_float(hi_float) != hi:
            raise ValueError("partition endpoint is not exact binary64")
        pieces.append({
            "index": index,
            "lo_fraction": str(lo),
            "hi_fraction": str(hi),
            "lo_decimal": format(lo_float, ".17g"),
            "hi_decimal": format(hi_float, ".17g"),
            "lo_hex": lo_float.hex(),
            "hi_hex": hi_float.hex(),
        })
    return pieces


def coverage_source_for_piece(full_source, piece, piece_count):
    if piece_count == 1:
        return full_source
    replacement = "{" + piece["lo_hex"] + "," + piece["hi_hex"] + "}"
    return replace_once(full_source, ORIGINAL_T_ANCHOR, replacement)


def parse_checker_output(output, returncode):
    pass_match = re.search(r"^PASS (\d+)$", output, re.M)
    stop_match = re.search(
        r"^UNRESOLVED nodes=(\d+) split=(\d+) scaled_width=(\S+)$",
        output,
        re.M,
    )
    if pass_match and returncode == 0 and not stop_match:
        return {"status": "PASS", "nodes": int(pass_match.group(1))}
    if stop_match:
        box = []
        for match in re.finditer(
            r"^x([0-4])=\[([^,]+),([^\]]+)\] hex=\[([^,]+),([^\]]+)\]$",
            output,
            re.M,
        ):
            index = int(match.group(1))
            if index != len(box):
                raise ValueError("stop-box coordinates are not ordered")
            box.append({
                "coordinate": COORDINATES[index],
                "decimal": [match.group(2), match.group(3)],
                "hex": [match.group(4), match.group(5)],
            })
        if len(box) != 5:
            raise ValueError("expected five exact stop-box coordinates")
        return {
            "status": "UNRESOLVED",
            "nodes": int(stop_match.group(1)),
            "split": int(stop_match.group(2)),
            "scaled_width": stop_match.group(3),
            "box": box,
        }
    return {"status": "ERROR"}


def execute_source(source, log_dir, stem):
    """Compile and execute one source stream, retaining raw logs."""
    log_dir = Path(log_dir)
    compile_log = log_dir / (stem + ".compile.log")
    run_log = log_dir / (stem + ".log")
    with TemporaryDirectory(prefix="bellam-deeper-replay-") as temporary:
        binary = Path(temporary) / "checker"
        compiled = subprocess.run(
            COMPILE_FLAGS + ["-o", str(binary)],
            input=source,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
        )
        compile_log.write_text(compiled.stdout)
        if compiled.returncode != 0:
            run_log.write_text("")
            return {
                "status": "ERROR",
                "compile_returncode": compiled.returncode,
                "returncode": None,
                "output": "",
                "compile_log": relative_path(compile_log),
                "log": relative_path(run_log),
                "source_sha256": sha256_bytes(source.encode()),
            }
        completed = subprocess.run(
            [str(binary)],
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
        )
        run_log.write_text(completed.stdout)
        return {
            "compile_returncode": compiled.returncode,
            "returncode": completed.returncode,
            "output": completed.stdout,
            "compile_log": relative_path(compile_log),
            "log": relative_path(run_log),
            "source_sha256": sha256_bytes(source.encode()),
        }


def midpoint_source(full_source, box):
    """Instrument only a diagnostic main; the coverage source is untouched."""
    anchor = "int main(){"
    if full_source.count(anchor) != 1:
        raise ValueError("unexpected diagnostic main anchor")
    intervals = ",".join(
        "{" + coordinate["hex"][0] + "," + coordinate["hex"][1] + "}"
        for coordinate in box
    )
    lines = [
        "int main(){",
        " I x[]={" + intervals + "};",
        " I m[]={I((x[0].l+x[0].h)/2),I((x[1].l+x[1].h)/2),"
        "I((x[2].l+x[2].h)/2),I((x[3].l+x[3].h)/2),"
        "I((x[4].l+x[4].h)/2)};",
        " int rejected=test(m[0],m[1],m[2],m[3],m[4]);",
        " printf(\"MIDPOINT_ROOT_REJECTED=%d\\n\",rejected);",
        " for(int j=0;j<5;j++)"
        "printf(\"midpoint_x%d=[%.17g,%.17g] hex=[%a,%a]\\n\","
        "j,m[j].l,m[j].h,m[j].l,m[j].h);",
        " return 0;",
        "}",
        "",
    ]
    return full_source[:full_source.index(anchor)] + "\n".join(lines)


def parse_midpoint_output(output, returncode):
    match = re.search(r"^MIDPOINT_ROOT_REJECTED=([01])$", output, re.M)
    if not match or returncode != 0:
        return {"status": "ERROR", "returncode": returncode}
    midpoint = []
    for match in re.finditer(
        r"^midpoint_x([0-4])=\[([^,]+),([^\]]+)\] hex=\[([^,]+),([^\]]+)\]$",
        output,
        re.M,
    ):
        index = int(match.group(1))
        if index != len(midpoint):
            raise ValueError("midpoint coordinates are not ordered")
        midpoint.append({
            "coordinate": COORDINATES[index],
            "decimal": [match.group(2), match.group(3)],
            "hex": [match.group(4), match.group(5)],
        })
    if len(midpoint) != 5:
        raise ValueError("expected five midpoint coordinates")
    rejected = int(re.search(r"^MIDPOINT_ROOT_REJECTED=([01])$", output, re.M).group(1))
    return {
        "status": "COMPLETED",
        "returncode": returncode,
        "root_rejected": rejected,
        "midpoint": midpoint,
        "interpretation": (
            "Directed predicate diagnostic only; neither result is an actual "
            "feasible-point witness or a cover of the stop box."
        ),
    }


def refresh_coverage(status, piece_count):
    results = status["results"]
    by_index = {result["piece"]["index"]: result for result in results}
    passed = [index for index in range(piece_count)
              if index in by_index and by_index[index]["status"] == "PASS"]
    unresolved = [index for index in range(piece_count)
                  if index in by_index and by_index[index]["status"] == "UNRESOLVED"]
    errors = [index for index in range(piece_count)
              if index in by_index and by_index[index]["status"] == "ERROR"]
    not_run = [index for index in range(piece_count) if index not in by_index]
    status["coverage"] = {
        "domain_t": ["45/128", "13/32"],
        "partition": "exact dyadic closed pieces; adjacent endpoints are shared",
        "piece_count": piece_count,
        "passed_piece_indices": passed,
        "unresolved_piece_indices": unresolved,
        "error_piece_indices": errors,
        "not_run_piece_indices": not_run,
        "passed_closed_t_pieces": [
            {
                "index": index,
                "lo": status["pieces"][index]["lo_fraction"],
                "hi": status["pieces"][index]["hi_fraction"],
            }
            for index in passed
        ],
        "all_central_domain_covered": len(passed) == piece_count,
        "meaning": (
            "PASS excludes the directed checker predicates on that closed piece. "
            "An UNRESOLVED, ERROR, or not-run piece is not covered; no actual "
            "feasible-point claim is made."
        ),
    }
    if len(results) == piece_count:
        if errors:
            status["state"] = "ERROR"
        elif unresolved:
            status["state"] = "UNRESOLVED"
        else:
            status["state"] = "PASS"
    elif unresolved:
        status["state"] = "UNRESOLVED"
    elif errors:
        status["state"] = "ERROR"


def write_hash_manifest(log_dir, status, optimized_source, full_source):
    log_dir = Path(log_dir)
    manifest = {
        "algorithm": "SHA-256",
        "driver": relative_path(Path(__file__).resolve()),
        "driver_sha256": sha256_file(Path(__file__).resolve()),
        "archived_files": status["archived_files"],
        "parent_source": relative_path(SOURCE_PATH),
        "parent_source_sha256": sha256_file(SOURCE_PATH),
        "optimized_source_sha256": sha256_bytes(optimized_source.encode()),
        "full_coverage_source_sha256": sha256_bytes(full_source.encode()),
        "pieces": [],
        "logs": {},
    }
    for result in status["results"]:
        entry = {
            "piece_index": result["piece"]["index"],
            "coverage_source_sha256": result["source_sha256"],
            "checker_log": result["log"],
            "checker_log_sha256": sha256_file(HERE / result["log"]),
            "compile_log": result["compile_log"],
            "compile_log_sha256": sha256_file(HERE / result["compile_log"]),
        }
        if "midpoint_diagnostic" in result:
            diagnostic = result["midpoint_diagnostic"]
            entry["midpoint_diagnostic"] = {
                "source_sha256": diagnostic["source_sha256"],
                "log": diagnostic["log"],
                "log_sha256": sha256_file(HERE / diagnostic["log"]),
                "compile_log": diagnostic["compile_log"],
                "compile_log_sha256": sha256_file(HERE / diagnostic["compile_log"]),
            }
        manifest["pieces"].append(entry)
    for path in sorted(log_dir.iterdir()):
        if path.is_file() and path.name not in ("hashes.json", "hashes.json.tmp"):
            manifest["logs"][path.name] = sha256_file(path)
    write_json(log_dir / "hashes.json", manifest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--full", action="store_true", help="run one monolithic central box")
    mode.add_argument("--pieces", type=int, help="number of closed dyadic t pieces (power of two)")
    parser.add_argument("--jobs", type=int, default=1, help="local worker processes (default: 1)")
    parser.add_argument("--label", default="deeper-replay", help="log subdirectory name")
    parser.add_argument("--stop-on-unresolved", action="store_true")
    parser.add_argument("--resume", action="store_true", help="reuse valid per-piece checkpoints")
    args = parser.parse_args()
    piece_count = 1 if args.full or args.pieces is None else args.pieces
    if args.jobs < 1:
        raise SystemExit("--jobs must be positive")
    if not re.fullmatch(r"[A-Za-z0-9._-]+", args.label):
        raise SystemExit("--label must contain only letters, digits, dot, underscore, or dash")
    pieces = make_pieces(piece_count)
    log_dir = HERE / "logs" / args.label
    if log_dir.exists() and any(log_dir.iterdir()) and not args.resume:
        raise SystemExit(f"refusing to overwrite nonempty log directory: {log_dir}")
    log_dir.mkdir(parents=True, exist_ok=True)
    driver_log = log_dir / "driver.log"
    log_lock = Lock()

    def log(message):
        line = now_utc() + " " + message
        with log_lock:
            print(line, flush=True)
            with driver_log.open("a") as stream:
                stream.write(line + "\n")

    original_source = SOURCE_PATH.read_text()
    optimized_source = replace_once(original_source, LAMBDA_OLD, LAMBDA_NEW)
    full_source = replace_once(optimized_source, GUARD_OLD, GUARD_NEW)
    if replace_once(full_source, GUARD_NEW, GUARD_OLD) != optimized_source:
        raise AssertionError("guard replacement changed more than the guard")
    archived_before = {
        relative_path(ARCHIVED_DRIVER): sha256_file(ARCHIVED_DRIVER),
        relative_path(ARCHIVED_REPORT): sha256_file(ARCHIVED_REPORT),
    }
    status = {
        "schema": 2,
        "state": "RUNNING",
        "started_utc": now_utc(),
        "argv": [sys.executable, "-B", "-u", str(Path(__file__).resolve())] + sys.argv[1:],
        "jobs": args.jobs,
        "compile_flags": COMPILE_FLAGS,
        "source": relative_path(SOURCE_PATH),
        "source_sha256": sha256_bytes(original_source.encode()),
        "optimized_source_sha256": sha256_bytes(optimized_source.encode()),
        "full_coverage_source_sha256": sha256_bytes(full_source.encode()),
        "replacements": [
            {"old": LAMBDA_OLD, "new": LAMBDA_NEW},
            {"old": GUARD_OLD, "new": GUARD_NEW},
        ],
        "archived_files": {
            path: {"before": digest, "after": None}
            for path, digest in archived_before.items()
        },
        "pieces": pieces,
        "results": [],
        "coverage": {},
    }
    pending = []
    for piece in pieces:
        checkpoint = log_dir / ("piece-%02d.json" % piece["index"])
        if args.resume and checkpoint.exists():
            result = json.loads(checkpoint.read_text())
            source = coverage_source_for_piece(full_source, piece, piece_count)
            if result.get("piece") != piece:
                raise ValueError("checkpoint piece mismatch: " + str(checkpoint))
            if result.get("source_sha256") != sha256_bytes(source.encode()):
                raise ValueError("checkpoint source hash mismatch: " + str(checkpoint))
            if result.get("status") in ("PASS", "UNRESOLVED"):
                status["results"].append(result)
                continue
        pending.append(piece)
    status["results"].sort(key=lambda result: result["piece"]["index"])
    refresh_coverage(status, piece_count)
    stop_requested = args.stop_on_unresolved and any(
        result["status"] in ("UNRESOLVED", "ERROR") for result in status["results"]
    )
    if stop_requested:
        pending = []
    elif pending:
        status["state"] = "RUNNING"
    write_json(log_dir / "status.json", status)
    log("START pieces=%d pending=%d jobs=%d guard=1e-10 log_dir=%s" % (
        piece_count, len(pending), args.jobs, log_dir,
    ))
    log("SOURCE sha256=%s" % status["source_sha256"])
    log("OPTIMIZED_SOURCE sha256=%s" % status["optimized_source_sha256"])
    log("FULL_COVERAGE_SOURCE sha256=%s" % status["full_coverage_source_sha256"])

    def run_one(piece):
        index = piece["index"]
        stem = "piece-%02d" % index
        source = coverage_source_for_piece(full_source, piece, piece_count)
        run_log = log_dir / (stem + ".log")
        compile_log = log_dir / (stem + ".compile.log")
        log("PIECE_START index=%d t=[%s,%s] hex=[%s,%s]" % (
            index, piece["lo_fraction"], piece["hi_fraction"],
            piece["lo_hex"], piece["hi_hex"],
        ))
        try:
            executed = execute_source(source, log_dir, stem)
            result = {
                "piece": piece,
                "status": executed.get("status", "ERROR"),
                "compile_returncode": executed["compile_returncode"],
                "returncode": executed["returncode"],
                "log": executed["log"],
                "compile_log": executed["compile_log"],
                "source_sha256": executed["source_sha256"],
            }
            if executed["compile_returncode"] == 0:
                try:
                    parsed = parse_checker_output(executed["output"], executed["returncode"])
                    result.update(parsed)
                except Exception as error:
                    result["status"] = "ERROR"
                    result["parse_error"] = str(error)
            else:
                result["status"] = "ERROR"
            if result["status"] == "UNRESOLVED":
                log("STOP_BOX index=%d split=%s scaled_width=%s" % (
                    index, result.get("split"), result.get("scaled_width"),
                ))
                for coordinate in result["box"]:
                    log("STOP_COORDINATE index=%d %s decimal=[%s,%s] hex=[%s,%s]" % (
                        index, coordinate["coordinate"], *coordinate["decimal"],
                        *coordinate["hex"],
                    ))
                diagnostic_source = midpoint_source(full_source, result["box"])
                diagnostic_stem = stem + "-midpoint"
                diagnostic_executed = execute_source(diagnostic_source, log_dir, diagnostic_stem)
                diagnostic = {
                    "source_sha256": diagnostic_executed["source_sha256"],
                    "log": diagnostic_executed["log"],
                    "compile_log": diagnostic_executed["compile_log"],
                    "compile_returncode": diagnostic_executed["compile_returncode"],
                }
                if diagnostic_executed["compile_returncode"] == 0:
                    try:
                        diagnostic.update(parse_midpoint_output(
                            diagnostic_executed["output"], diagnostic_executed["returncode"],
                        ))
                    except Exception as error:
                        diagnostic["status"] = "ERROR"
                        diagnostic["parse_error"] = str(error)
                else:
                    diagnostic["status"] = "ERROR"
                result["midpoint_diagnostic"] = diagnostic
                log("MIDPOINT index=%d status=%s root_rejected=%s" % (
                    index, diagnostic.get("status"), diagnostic.get("root_rejected"),
                ))
                log("MIDPOINT_NOTE directed test only; not an actual feasible-point witness")
        except Exception as error:
            if not run_log.exists():
                run_log.write_text("")
            if not compile_log.exists():
                compile_log.write_text("")
            result = {
                "piece": piece,
                "status": "ERROR",
                "error": repr(error),
                "compile_returncode": None,
                "returncode": None,
                "log": relative_path(run_log),
                "compile_log": relative_path(compile_log),
                "source_sha256": sha256_bytes(source.encode()),
            }
        write_json(log_dir / (stem + ".json"), result)
        log("PIECE_END index=%d status=%s returncode=%s nodes=%s" % (
            index, result["status"], result.get("returncode"), result.get("nodes"),
        ))
        return result

    def record(result):
        status["results"].append(result)
        status["results"].sort(key=lambda item: item["piece"]["index"])
        refresh_coverage(status, piece_count)
        write_json(log_dir / "status.json", status)

    try:
        if pending and not stop_requested and args.jobs == 1:
            for piece in pending:
                result = run_one(piece)
                record(result)
                if args.stop_on_unresolved and result["status"] in ("UNRESOLVED", "ERROR"):
                    stop_requested = True
                    break
        elif pending and not stop_requested:
            with ThreadPoolExecutor(max_workers=args.jobs) as pool:
                futures = {pool.submit(run_one, piece): piece for piece in pending}
                for future in as_completed(futures):
                    if future.cancelled():
                        continue
                    result = future.result()
                    record(result)
                    if args.stop_on_unresolved and result["status"] in ("UNRESOLVED", "ERROR"):
                        stop_requested = True
                        for other in futures:
                            other.cancel()
        refresh_coverage(status, piece_count)
        status["ended_utc"] = now_utc()
        for path in status["archived_files"]:
            status["archived_files"][path]["after"] = sha256_file(HERE / path)
            if status["archived_files"][path]["before"] != status["archived_files"][path]["after"]:
                raise AssertionError("archived file changed: " + path)
        write_json(log_dir / "status.json", status)
        log("FINAL state=%s passed=%s unresolved=%s errors=%s not_run=%s" % (
            status["state"],
            status["coverage"]["passed_piece_indices"],
            status["coverage"]["unresolved_piece_indices"],
            status["coverage"]["error_piece_indices"],
            status["coverage"]["not_run_piece_indices"],
        ))
        write_hash_manifest(log_dir, status, optimized_source, full_source)
        print(json.dumps({
            "state": status["state"],
            "log_dir": str(log_dir),
            "coverage": status["coverage"],
        }, sort_keys=True), flush=True)
    except Exception as error:
        status["state"] = "ERROR"
        status["error"] = repr(error)
        status["ended_utc"] = now_utc()
        refresh_coverage(status, piece_count)
        status["state"] = "ERROR"
        write_json(log_dir / "status.json", status)
        log("ERROR " + repr(error))
        write_hash_manifest(log_dir, status, optimized_source, full_source)
        raise


if __name__ == "__main__":
    main()
