#!/usr/bin/env python3
"""Reproduce the self-bound-dp evidence without writing binaries to the repo."""
import argparse
import json
import os
from pathlib import Path
import shlex
import subprocess
import tempfile
import time

ROOT = Path(__file__).resolve().parent
CENTRE = {
    "s": 0.08639069675382538,
    "w": 0.002665042530769867,
    "t": 1.626195939224667,
    "q": 0.5943165401508038,
    "m": 0.23073060282004454,
}
ENV = os.environ.copy()
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    ENV[key] = "1"


def command_text(command, temporary):
    return shlex.join(["<tmp>" + part[len(str(temporary)):] if part.startswith(str(temporary)) else part
                       for part in command])


def execute(command, temporary):
    begin = time.monotonic()
    completed = subprocess.run(command, cwd=ROOT, env=ENV, text=True,
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    elapsed = time.monotonic() - begin
    objects = []
    try:
        whole = json.loads(completed.stdout)
        objects = whole if isinstance(whole, list) else [whole]
    except json.JSONDecodeError:
        for line in completed.stdout.splitlines():
            try:
                objects.append(json.loads(line))
            except json.JSONDecodeError:
                pass
    return {
        "command": command_text(command, temporary),
        "exit_code": completed.returncode,
        "elapsed_seconds": elapsed,
        "json": objects,
        "stdout": completed.stdout,
        "stderr": completed.stderr,
    }


def last_object(record):
    return record["json"][-1] if record["json"] else None


def grid_options(np, nx, cap=1, ysub=1):
    return ["--np", str(np), "--nx", str(nx), "--cap-refine", str(cap), "--y-sub", str(ysub)]


def point_command(binary, mode, centre, options, m=None, t=None, terminal=False):
    m = centre["m"] if m is None else m
    t = centre["t"] if t is None else t
    command = [str(binary), mode,
               "--s", repr(centre["s"]), repr(centre["s"]),
               "--w", repr(centre["w"]), repr(centre["w"]),
               "--t", repr(t), repr(t),
               "--q", repr(centre["q"]), repr(centre["q"]),
               "--m", repr(m), repr(m)]
    if terminal:
        command.append("--terminal")
    return command + options


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--full-table", action="store_true")
    parser.add_argument("--cover-nodes", type=int, default=50)
    parser.add_argument("--skip-cover", action="store_true")
    parser.add_argument("--output", default="results.json")
    args = parser.parse_args()
    records = {"case": {"k": 9, "j": 2, "N": 6, "T": "448146/100000"},
               "status": "partial", "build": [], "commands": {},
               "proof_status": {
                   "identity": "algebraic proof plus exact rational tests",
                   "direct_point": "rigorous only for the explicit guaranteed-admissible boxes",
                   "floating_search_and_dp": "numerical evidence only",
                   "dp_majorant_residual_and_boundary_modes": "experimental; not certified upper bounds",
                   "random_checks": "diagnostics against the experimental majorant, not proof",
                   "cover": "incomplete; its below_1 counter is experimental and is not a proof",
                   "full_case": "not proved",
               }}
    with tempfile.TemporaryDirectory(prefix="self-bound-dp-") as temporary_name:
        temporary = Path(temporary_name)
        binaries = {}
        for source in ("verify", "direct_point", "random_check", "cover", "loss_path"):
            output = temporary / source
            command = ["clang++", "-std=c++17", "-O3", "-ffp-contract=off",
                       "-fno-fast-math", "-DDIRECTED_REPLAY", source + ".cpp", "-o", str(output)]
            record = execute(command, temporary)
            records["build"].append(record)
            if record["exit_code"] != 0:
                records["status"] = "build failed"
                break
            binaries[source] = output
        if len(binaries) == 5:
            records["commands"]["identity"] = execute(
                ["uv", "run", "--python", "3.12", "python", "-B", "verify_identity.py"], temporary)
            floating_output = temporary / "floating.json"
            records["commands"]["floating_search"] = execute(
                ["uv", "run", "--python", "3.12", "--with", "numpy", "--with", "scipy",
                 "python", "-B", "float_search.py", "--seconds", "1", "--output", str(floating_output)],
                temporary)
            verify = binaries["verify"]
            records["commands"]["root_bounds"] = execute([str(verify), "root"], temporary)
            records["commands"]["floating_dp"] = execute(
                [str(verify), "float", repr(CENTRE["s"]), repr(CENTRE["w"]), repr(CENTRE["t"]),
                 repr(CENTRE["q"]), repr(CENTRE["m"])] + grid_options(16, 16), temporary)
            table = [(8, 8, 1, 1), (16, 16, 1, 1), (32, 32, 1, 1), (32, 32, 2, 2)]
            if args.full_table:
                table += [(64, 64, 1, 1), (64, 64, 2, 2)]
            records["commands"]["dp_grid_table"] = []
            for np, nx, cap, ysub in table:
                command = point_command(verify, "point-state-majorant-pl", CENTRE,
                                        grid_options(np, nx, cap, ysub))
                record = execute(command, temporary)
                record["grid"] = {"np": np, "nx": nx, "cap_refine": cap, "y_sub": ysub}
                record["proof_status"] = "experimental_endpoint_hessian_majorant"
                records["commands"]["dp_grid_table"].append(record)
            records["commands"]["residual_diagnostic"] = []
            residual_table = [(8, 8), (16, 16), (32, 32)]
            if args.full_table:
                residual_table.append((64, 64))
            for np, nx in residual_table:
                command = point_command(verify, "point", CENTRE, grid_options(np, nx))
                record = execute(command, temporary)
                record["grid"] = {"np": np, "nx": nx, "cap_refine": 1, "y_sub": 1}
                record["proof_status"] = "experimental_residual_diagnostic"
                records["commands"]["residual_diagnostic"].append(record)
            records["commands"]["boundary_dp"] = []
            for t, m in ((1.05, 0.32), (1.0, 0.30)):
                command = point_command(verify, "point-state-majorant-pl", CENTRE,
                                        grid_options(16, 16), m=m, t=t)
                record = execute(command, temporary)
                record["boundary"] = {"t": t, "m": m}
                record["proof_status"] = "experimental_endpoint_hessian_majorant"
                records["commands"]["boundary_dp"].append(record)
            records["commands"]["direct_point"] = execute(
                [str(binaries["direct_point"]), "0.0001", "0.00001", "0.000001"], temporary)
            records["commands"]["random_broad"] = execute(
                [str(binaries["random_check"]), "1000", "50", "20261222"], temporary)
            records["commands"]["random_near"] = execute(
                [str(binaries["random_check"]), "1000", "50", "20261223", "near"], temporary)
            for name in ("random_broad", "random_near"):
                records["commands"][name]["proof_status"] = "diagnostic_against_experimental_majorant"
            records["commands"]["loss_path"] = execute([str(binaries["loss_path"])], temporary)
            records["commands"]["loss_path"]["proof_status"] = "experimental_residual_backtrace"
            records["commands"]["cover_shards"] = []
            if not args.skip_cover and args.cover_nodes > 0:
                for shard in range(4):
                    record = execute(
                        [str(binaries["cover"]), "--max-nodes", str(args.cover_nodes),
                         "--np", "6", "--nx", "6", "--shards", "4", "--shard", str(shard)], temporary)
                    record["proof_status"] = "incomplete_experimental_cover"
                    records["commands"]["cover_shards"].append(record)
        output = Path(args.output)
        if not output.is_absolute():
            output = ROOT / output
        table_objects = [last_object(record) for record in records["commands"].get("dp_grid_table", [])]
        bounds = [obj.get("bound") for obj in table_objects if obj and obj.get("bound") is not None]
        best_bound = min(bounds) if bounds else None
        cover_records = records["commands"].get("cover_shards", [])
        cover_driver_finished = len(cover_records) == 4 and all(
            record["exit_code"] == 0 and last_object(record) and
            last_object(record).get("unresolved") == 0 and
            not last_object(record).get("budget_exhausted", False)
            for record in cover_records)
        random_ok = all(last_object(records["commands"].get(name, {})).get("status") == "PASS"
                        for name in ("random_broad", "random_near"))
        direct_objects = records["commands"].get("direct_point", {}).get("json", [])
        direct_ok = bool(direct_objects) and all(obj.get("certified") for obj in direct_objects)
        floating_obj = last_object(records["commands"].get("floating_dp", {}))
        floating_value = floating_obj.get("floating_root") if floating_obj else None
        search_obj = last_object(records["commands"].get("floating_search", {}))
        search_value = search_obj.get("F") if search_obj else None
        records["summary"] = {
            "floating_search_F": search_value,
            "floating_dp_F": floating_value,
            "floating_relative_error_from_0_97404": (abs(floating_value - 0.97404) / 0.97404
                                                       if floating_value is not None else None),
            "best_experimental_majorant_bound_at_maximiser": best_bound,
            "experimental_majorant_below_1": best_bound is not None and best_bound < 1,
            "rigorous_dp_stage_b_completed": False,
            "direct_supplemental_boxes_certified": direct_ok,
            "experimental_random_dominance_diagnostics_pass": random_ok,
            "cover_driver_finished": cover_driver_finished,
            "cover_complete": False,
            "cover_counters_are_experimental": True,
            "full_admissible_set_proved": False,
            "reason_not_proved": ("No rigorous DP certificate was obtained. The endpoint-specific "
                                  "Hessian majorant has an uncovered interior-transition proof gap; "
                                  "its reported maximiser bounds remain above 1, and the outer cover "
                                  "is incomplete. Only the identity and explicit direct interval "
                                  "boxes are proved; random and cover counters are diagnostics."),
        }
        records["status"] = "partial: no full-case certificate"
        output.write_text(json.dumps(records, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(json.dumps({"output": str(output), "summary": records["summary"]}, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
