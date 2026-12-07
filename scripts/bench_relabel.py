#!/usr/bin/env python3
"""Measure how variable numbering affects QSOP solver time and width."""

import argparse
import json
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile
import time

try:
    import bench_common
except ModuleNotFoundError as error:
    if error.name != "resource":
        raise
    raise SystemExit("address-space cap unavailable. Python has no resource module.") from error
from relabel_qsop import relabel


MODES = {
    "default": (),
    "rankwidth-single": bench_common.RANKWIDTH_SINGLE_ARGS,
    "rankwidth-count": ("--backend", "rankwidth", "--solve-mode", "count-table"),
}
WIDTHS = ("decomposition_width", "rankwidth_cutrank_width", "max_residual_min_fill_width",
          "max_residual_prefix_cut_rank")
ROOT = Path(__file__).resolve().parents[1]


def run_solver(command, timeout, limiter):
    try:
        result = bench_common.run(command, timeout=timeout, preexec_fn=limiter, text=False)
    except subprocess.TimeoutExpired:
        raise
    except OSError as error:
        raise SystemExit(f"cannot launch {shlex.join(command)}: {error}") from error
    except subprocess.SubprocessError as error:
        raise SystemExit(f"cannot apply the address-space cap for {shlex.join(command)}: "
                         f"{error}") from error
    if result.returncode in (125, 126, 127):
        diagnostic = result.stderr.decode(errors="replace").strip()
        raise SystemExit(f"{shlex.join(command)} failed to launch (exit {result.returncode}): "
                         f"{diagnostic}")
    if result.returncode == 2:
        diagnostic = (result.stderr.strip() or result.stdout.strip()).decode(errors="replace")
        raise SystemExit(f"{shlex.join(command)} rejected the solver invocation (exit 2): "
                         f"{diagnostic}")
    return result


def check_startup(executable, limiter):
    command = [str(executable), "--version"]
    try:
        result = run_solver(command, 5, limiter)
    except subprocess.TimeoutExpired as error:
        raise SystemExit(f"{shlex.join(command)} timed out after {error.timeout} seconds") from error
    if result.returncode != 0:
        cap = " under the address-space cap" if limiter is not None else ""
        message = f"{shlex.join(command)} failed{cap} (exit {result.returncode})"
        diagnostic = result.stderr.decode(errors="replace").strip()
        raise SystemExit(f"{message}: {diagnostic}" if diagnostic else message)


def solve(path, executable, flags, timeout, limiter):
    command = [str(executable), "--format", "stats", *flags, str(path)]
    start = time.monotonic()
    try:
        result = run_solver(command, timeout, limiter)
    except subprocess.TimeoutExpired as error:
        outcome = "timeout"
        code = 124
        stdout, stderr = error.stdout or b"", error.stderr or b""
    else:
        code = result.returncode
        stdout, stderr = result.stdout, result.stderr
        if code == 0:
            outcome = "solved"
        elif code < 0:
            outcome = f"signal:{-code}"
        else:
            message = stderr.removeprefix(b"error: " + os.fsencode(path) + b":")
            outcome = "error:" + bench_common.refusal_reason(message.decode(errors="replace"))
    elapsed = time.monotonic() - start
    stats = bench_common.parse_stats(stdout.decode(errors="replace"))
    if outcome == "solved" and not all(stats.get(key) for key in ("backend", "solve_mode_kernel")):
        raise SystemExit(f"{shlex.join(command)} exited successfully without solver stats")
    return {
        "wall_s": elapsed,
        "outcome": outcome,
        "kernel": stats.get("solve_mode_kernel"),
        "widths": {key: int(stats[key]) for key in WIDTHS if key in stats},
        "exit_code": code,
        "diagnostic": stderr.decode(errors="replace").strip(),
    }


def summarize(original, variants):
    ratios = [row["wall_s"] / original["wall_s"] for row in variants
              if original["outcome"] == row["outcome"] == "solved"]
    widths = original["widths"]
    changes = {row["seed"]: {key: value for key, value in row["widths"].items()
                             if key in widths and value != widths[key]}
               for row in variants}
    return {
        "slowdown_range": [min(ratios), max(ratios)] if ratios else None,
        "outcome_changes": {row["seed"]: row["outcome"] for row in variants
                            if row["outcome"] != original["outcome"]},
        "kernel_changes": {row["seed"]: row["kernel"] for row in variants
                           if row["kernel"] and original["kernel"]
                           and row["kernel"] != original["kernel"]},
        "width_changes": {seed: changed for seed, changed in changes.items() if changed},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths", nargs="*", type=Path, help="QSOP files or directories")
    parser.add_argument("--inputs-file", type=Path, action="append", default=[],
                        help="read one QSOP path per line, relative to the list")
    parser.add_argument("--build", type=Path, default=ROOT / "build-rel")
    parser.add_argument("--workdir", type=Path, default=Path.cwd(),
                        help="directory for temporary relabelled QSOPs")
    parser.add_argument("--timeout", type=float, default=60, help="time limit per solve in seconds")
    parser.add_argument("--mem-max-gib", default="6",
                        help="address-space cap per solve in GiB (0 disables)")
    parser.add_argument("--seeds", type=int, default=3, help="run seeds 1 through this number")
    parser.add_argument("--mode", action="append", choices=MODES,
                        help="solver mode to run (default runs all three)")
    parser.add_argument("--count-max-vars", type=int,
                        help="set sop-solve's variable limit for forced rank-width count-table")
    args = parser.parse_args()
    if not math.isfinite(args.timeout) or args.timeout <= 0 or args.seeds < 1:
        parser.error("timeout and seed count must be positive")
    if args.count_max_vars is not None and not 0 <= args.count_max_vars < 2**32:
        parser.error("--count-max-vars must be a nonnegative uint32")
    cap_bytes = 0
    if args.mem_max_gib != "0":
        try:
            requested_bytes = float(args.mem_max_gib) * 2**30
        except ValueError:
            parser.error(f"argument --mem-max-gib: invalid float value: {args.mem_max_gib!r}")
        if not math.isfinite(requested_bytes) or requested_bytes < 1:
            parser.error("--mem-max-gib must be zero or give a finite cap of at least one byte")
        cap_bytes = int(requested_bytes)
    executable = (args.build / "sop-solve").resolve()
    if not executable.is_file():
        parser.error(f"sop-solve not found at {executable}")
    if not os.access(executable, os.X_OK):
        parser.error(f"sop-solve is not executable at {executable}")
    paths = []
    for manifest in args.inputs_file:
        paths.extend(manifest.parent / line.strip() for line in manifest.read_text().splitlines()
                     if line.strip() and not line.lstrip().startswith("#"))
    for path in args.paths:
        paths.extend(sorted(path.rglob("*.qsop")) if path.is_dir() else [path])
    paths = list(dict.fromkeys(path.resolve() for path in paths))
    if not paths or any(not path.is_file() for path in paths):
        parser.error("pass existing QSOP files, a directory with QSOPs or a list of QSOP paths")
    if cap_bytes:
        try:
            cap_bytes = bench_common.address_space_cap(cap_bytes)
        except (AttributeError, OSError, ValueError) as error:
            parser.error(f"address-space cap unavailable ({error})")
        if cap_bytes < 1:
            parser.error("the inherited address-space cap is below one byte")
    cap = bench_common.address_space_limiter(cap_bytes)
    check_startup(executable, cap)
    with tempfile.TemporaryDirectory(prefix="relabel-", dir=args.workdir) as directory:
        for path in paths:
            data = path.read_bytes()
            copies = {}
            for seed in range(1, args.seeds + 1):
                copy = Path(directory) / f"seed-{seed}.qsop"
                copy.write_bytes(relabel(data, seed))
                copies[seed] = copy
            for mode in args.mode or MODES:
                flags = MODES[mode]
                if mode == "rankwidth-count" and args.count_max_vars is not None:
                    flags = (*flags, "--max-vars", str(args.count_max_vars))
                original = solve(path, executable, flags, args.timeout, cap)
                variants = [dict(seed=seed, **solve(copy, executable, flags, args.timeout, cap))
                            for seed, copy in copies.items()]
                print(json.dumps({"instance": str(path), "mode": mode, "original": original,
                                  "relabelled": variants, **summarize(original, variants)}),
                      flush=True)


if __name__ == "__main__":
    main()
