#!/usr/bin/env python3
"""Benchmark frozen QSOP inputs without rerunning the circuit importer."""

from __future__ import annotations

import argparse
import csv
import json
import pathlib
import sys
import tempfile
from typing import TextIO

REPO_ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import bench_common  # noqa: E402


FIELDS = [
    "instance",
    "kernel",
    "outcome",
    "reason",
    "wall_s",
    "decomposition_search_ns",
    "peak_rss_kib",
    "exit_code",
    "diagnostic",
] + (bench_common.STAT_KEYS + bench_common.AMPLITUDE_FIELDS
     + bench_common.KERNEL_COUNTS + bench_common.TRACE_FIELDS)


def solve(path: pathlib.Path, executable: pathlib.Path, timeout: float, mem_bytes: int,
          solve_args: list[str], workdir: pathlib.Path,
          jsonl_out: TextIO | None = None, kernel: str = "") -> dict[str, object]:
    row: dict[str, object] = {key: "" for key in FIELDS}
    row["instance"] = path.stem
    row["kernel"] = kernel
    final: dict[str, object] = {}
    generation_ns = 0
    with tempfile.TemporaryDirectory(prefix="dlx4sop-frozen-", dir=workdir) as tmp:
        jsonl = pathlib.Path(tmp) / "run.jsonl"
        command = [
            str(executable),
            "--format", "stats",
            "--stats-jsonl", str(jsonl),
            *solve_args,
            str(path),
        ]
        code, stats, measurements, diagnostic = bench_common.run_traced_solver(
            command, timeout, tmp, mem_bytes
        )
        row.update(measurements)
        row["wall_s"] = f"{measurements['wall_s']:.6f}"
        row["exit_code"] = code
        if jsonl.exists():
            with jsonl.open() as handle:
                for line in handle:
                    try:
                        record = json.loads(line)
                    except json.JSONDecodeError:
                        continue
                    if jsonl_out is not None:
                        record["benchmark_instance"] = path.stem
                        if kernel:
                            record["benchmark_kernel"] = kernel
                        jsonl_out.write(json.dumps(record, separators=(",", ":")) + "\n")
                        jsonl_out.flush()
                    if record.get("schema") == "sop_solve_run_stats_v1":
                        final = record
                    elif record.get("schema") == "sop_solve_backend_stats_v1":
                        generation_ns += round(record.get("rankwidth_generation_ms", 0) * 1_000_000)

        for key in bench_common.STAT_KEYS:
            row[key] = final.get(key, stats.get(key, ""))
        for key in bench_common.KERNEL_COUNTS:
            row[key] = final.get(f"rankwidth_{key}", row[key])
        if generation_ns and row["decomposition_search_ns"] == "":
            row["decomposition_search_ns"] = generation_ns
        row["diagnostic"] = final.get("diagnostic") or diagnostic
        if code == 0:
            row["outcome"] = "solved"
            row["reason"] = "none"
        elif code == 124:
            row["outcome"] = row["reason"] = "timeout"
        elif code < 0 or code >= 129:
            signal = -code if code < 0 else code - 128
            row["outcome"] = f"killed:sig{signal}"
            row["reason"] = "killed"
        elif final:
            row["outcome"] = final.get("status", "error")
            row["reason"] = final.get("reason", "other_error")
        else:
            row["outcome"] = "error"
            row["reason"] = bench_common.refusal_reason(diagnostic)
    return row


def compare_kernels(path, executable, timeout, mem_bytes, solve_args, workdir, jsonl_out, kernels):
    with tempfile.TemporaryDirectory(prefix="dlx4sop-decomp-", dir=workdir) as tmp:
        decomposition = pathlib.Path(tmp) / "shared.rwdec"
        code, _, measurements, diagnostic = bench_common.plan_decomposition(
            executable, path, decomposition, timeout, tmp, mem_bytes, solve_args
        )
        search_ns = measurements.get("decomposition_search_ns", "")
        rows = []
        for kernel in kernels:
            if code == 0:
                options = [*solve_args, *bench_common.RANKWIDTH_SINGLE_ARGS,
                           "--rankwidth-decomposition", str(decomposition),
                           "--rankwidth-single-kernel", kernel]
                row = solve(path, executable, timeout, mem_bytes, options, workdir, jsonl_out, kernel)
            else:
                outcome = "timeout" if code == 124 else "error"
                row = dict(instance=path.stem, kernel=kernel, outcome=outcome,
                           reason=f"decomposition_{outcome}", exit_code=code,
                           diagnostic=diagnostic or f"decomposition search exited with status {code}")
            row["decomposition_search_ns"] = search_ns
            rows.append(row)
    return rows


def collect(paths: list[pathlib.Path]) -> list[pathlib.Path]:
    found: list[pathlib.Path] = []
    for path in paths:
        if path.is_dir():
            found.extend(sorted(path.rglob("*.qsop")))
        else:
            found.append(path)
    return found


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths", nargs="+", type=pathlib.Path)
    parser.add_argument("-o", "--out", type=pathlib.Path, required=True)
    parser.add_argument("--build", type=pathlib.Path, default=REPO_ROOT / "build-rel")
    parser.add_argument("--timeout", type=float, default=120.0)
    parser.add_argument("--mem-max-gib", type=float, default=6.0,
                        help="address-space cap per solve in GiB (default 6)")
    parser.add_argument("--solve-arg", action="append", default=[],
                        help="pass one argument to sop-solve, for example --solve-arg=--backend")
    parser.add_argument("--compare-kernels", action="store_true",
                        help="run pairwise, twist, tripartite and auto on one best decomposition")
    parser.add_argument("--jsonl-out", type=pathlib.Path,
                        help="optional aggregate copy of all per-run JSONL records")
    parser.add_argument("--resume", action="store_true",
                        help="skip instance and kernel pairs already in the CSV")
    args = parser.parse_args()

    if not args.timeout > 0 or not args.mem_max_gib >= 0:
        parser.error("use a positive timeout and a nonnegative memory cap")
    cases = collect(args.paths)
    if not cases:
        print("no .qsop found", file=sys.stderr)
        return 1
    args.out.parent.mkdir(parents=True, exist_ok=True)
    kernels = bench_common.COMPARISON_KERNELS if args.compare_kernels else ("",)
    completed: set[tuple[str, str]] = set()
    append = args.resume and args.out.exists()
    if append:
        with args.out.open(newline="") as existing:
            reader = csv.DictReader(existing)
            if reader.fieldnames != FIELDS:
                parser.error("--resume needs a CSV with the current columns")
            completed = {(row["instance"], row["kernel"]) for row in reader}
    executable = args.build / "sop-solve"
    mem_bytes = int(args.mem_max_gib * (1 << 30))
    jsonl_mode = "a" if append else "w"
    jsonl_handle = args.jsonl_out.open(jsonl_mode) if args.jsonl_out else None
    with args.out.open("a" if append else "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        if not append:
            writer.writeheader()
        try:
            for path in cases:
                pending = [kernel for kernel in kernels if (path.stem, kernel) not in completed]
                if not pending:
                    continue
                run_args = (path, executable, args.timeout, mem_bytes, args.solve_arg,
                            args.out.parent, jsonl_handle)
                rows = (compare_kernels(*run_args, pending) if args.compare_kernels
                        else [solve(*run_args)])
                writer.writerows(rows)
                handle.flush()
                for row in rows:
                    label = f"{path.stem} {row['kernel']}".rstrip()
                    elapsed = f" {row['wall_s']}s" if row.get("wall_s") else ""
                    print(f"{label}: {row['outcome']}:{row['reason']}{elapsed}", file=sys.stderr)
        finally:
            if jsonl_handle is not None:
                jsonl_handle.close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
