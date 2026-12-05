#!/usr/bin/env python3
"""Compare solver decisions and printed amplitudes across two builds."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from difflib import diff_bytes, unified_diff
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryFile

from bench_common import RANKWIDTH_SINGLE_ARGS

MODES = {
    "default": (),
    "count-table": ("--solve-mode", "count-table"),
    "rankwidth-count": ("--backend", "rankwidth", "--solve-mode", "count-table",
                        "--max-vars", "4096"),
    "rankwidth-single": RANKWIDTH_SINGLE_ARGS,
}
TIMING = re.compile(rb"^(?:exact_fallback_(?:floating|exact)|branch_(?:materialized_reduction|"
                    rb"shadow_build)|treewidth_(?:factor_discovery|numeric_join|sum_out)|"
                    rb"rankwidth_tripartite_(?:coordinate|compile|transform|product))_ns: ")
DECISION = re.compile(
    rb"delegate|probe|skip|fallback|uncertified|planner|rankwidth_tree|decomposition|generator|"
    rb"rankwidth_source|strassen|selected_kernel|(?:pairwise|linear|dense|twist|tripartite)_join|"
    rb"count_tree|count_table|forecast|predicted|"
    rb"^rankwidth\.(?:(?:crt_|streaming_|fourier_)?join(?:_map)?|linear_dp|single_mode_join\w*)$"
)


def snapshot(exe, path, mode, seconds, scratch):
    cmd = ["timeout", str(seconds), "prlimit", "--as=6442450944", "--",
           str(exe), *MODES[mode], str(path)]
    with TemporaryFile(dir=scratch) as trace:
        run = subprocess.run([*cmd, "--format", "stats", "--trace", "csv"],
                             stdout=subprocess.PIPE, stderr=trace)
        status = {0: "solved", 124: "timeout"}.get(run.returncode, f"exit {run.returncode}")
        lines = []
        trace.seek(0)
        for line in trace:
            if status == "timeout" and not line.endswith(b"\n"):
                continue
            phase, _, rest = line.rstrip(b"\n").partition(b",")
            if phase == b"phase":
                continue
            if not rest or not rest.rsplit(b",", 1)[-1].isdigit():
                lines.append(line.rstrip(b"\n"))
            elif DECISION.search(phase):
                lines.append(line.rstrip(b"\n").rsplit(b",", 1)[0])
    stats = [line for line in run.stdout.splitlines() if not TIMING.match(line)]
    lines.extend(stats)
    if status == "solved" and not any(line.startswith(b"amplitude_re: ") for line in stats):
        amp = subprocess.run([*cmd, "--format", "amplitude"], capture_output=True)
        if amp.returncode:
            return ("timeout" if amp.returncode == 124 else f"amplitude exit {amp.returncode}",
                    lines + amp.stderr.splitlines())
        lines.extend(amp.stdout.splitlines())
    return status, lines


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("before", "after", "family", "ablation", "scratch"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--timeout", type=int, default=60)
    parser.add_argument("--retry-timeout", type=int,
                        help="Seconds per run on retry. Defaults to twice --timeout.")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--case", action="append", metavar="MODE/INPUT.qsop")
    args = parser.parse_args()
    for exe in (args.before, args.after):
        if not exe.is_file() or not os.access(exe, os.X_OK):
            parser.error(f"Cannot execute {exe}.")
    family = sorted(args.family.glob("*.qsop"))
    ablation = [Path(line) for line in args.ablation.read_text().splitlines() if line]
    paths = list(dict.fromkeys(path.resolve(strict=True) for path in family + ablation))
    if not family or not ablation:
        parser.error("Both input suites must contain QSOP files.")
    print(f"{len(family)} family + {len(ablation)} ablation = {len(paths)} unique inputs")

    def compare(case, seconds=args.timeout):
        mode, path = case
        return [snapshot(exe.resolve(), path, mode, seconds, args.scratch)
                for exe in (args.before, args.after)]

    def outcome(before, after):
        if "timeout" in (before[0], after[0]):
            shared = min(len(before[1]), len(after[1]))
            return "unresolved" if before[1][:shared] == after[1][:shared] else "different"
        return before[0] if before == after else "different"

    cases = [(mode, path) for mode in MODES for path in paths
             if args.case is None or f"{mode}/{path.name}" in args.case]
    if not cases:
        parser.error("No cases matched.")
    totals = {mode: Counter() for mode, _ in cases}
    retries = []

    def record(case, before, after, result):
        mode, path = case
        totals[mode][result] += 1
        if result == "unresolved":
            print(f"{mode}/{path.name}: unresolved ({before[0]} -> {after[0]})")
        if result != "different":
            return
        print(f"{mode}/{path.name}: different ({before[0]} -> {after[0]})")
        for line in diff_bytes(unified_diff, before[1], after[1],
                               fromfile=b"before", tofile=b"after", lineterm=b""):
            print(line.decode(errors="backslashreplace"))

    with ThreadPoolExecutor(args.jobs) as pool:
        for case, (before, after) in zip(cases, pool.map(compare, cases)):
            result = outcome(before, after)
            if result == "unresolved":
                retries.append(case)
                print(f"{case[0]}/{case[1].name}: retrying ({before[0]} -> {after[0]})")
            else:
                record(case, before, after, result)
        retry_timeout = args.retry_timeout or 2 * args.timeout
        for case, (before, after) in zip(retries, pool.map(
                compare, retries, [retry_timeout] * len(retries))):
            record(case, before, after, outcome(before, after))

    for mode, counts in totals.items():
        print(f"{mode}: " + ", ".join(f"{key}={value}" for key, value in sorted(counts.items())))
    if any(counts["different"] for counts in totals.values()):
        return 1
    return 2 if any(counts["unresolved"] for counts in totals.values()) else 0


if __name__ == "__main__":
    raise SystemExit(main())
