#!/usr/bin/env python3
"""Shared helpers for scripts/bench_branch.py and scripts/bench_gauntlet.py.

Both scripts drive the same qasm2sop exact-then-approx import contract (the
only thing `--approx` can rescue is a phase/angle outside qasm2sop's exact
grid -- an "angle" or "non-sign quadratic" refusal) and instrument sop-solve
identically; this module is the single place that contract lives so the two
scripts' output tables stay column-for-column comparable.

Not a standalone CLI.
"""

from __future__ import annotations

from collections import Counter
import os
import resource
import signal
import subprocess
import sys
import tempfile
import time

# Matches .gauntlet/adapter.py: the only thing --approx can rescue is an angle
# outside qasm2sop's exact grid.
APPROX_EPSILON = 1e-8

# Counters worth a column. `search_nodes` and the cache pair say whether the
# recursion was entered at all and whether the memo is working; the rest say
# which sub-solver actually did the work.
STAT_KEYS = [
    "solve_mode_kernel",
    "search_nodes",
    "cache_hits",
    "cache_misses",
    "cache_entries",
    "cache_estimated_bytes",
    "treewidth_delegations",
    "rankwidth_delegations",
    "branch_fallthroughs",
    "branch_treewidth_skips",
    "branch_rankwidth_skips",
    "branch_propagations",
    "branch_zero_prunes",
    "branch_width_probes",
    "branch_probe_skips",
    "branch_cutset_size",
    "branch_materialized_calls",
    "branch_materialized_eliminations",
    "branch_materialized_degree2_merges",
    "branch_materialized_reduction_ns",
    "branch_conditioning_nodes",
    "branch_conditioning_lookaheads",
    "branch_delegate_probes",
    "branch_delegate_probe_skips",
    "branch_max_cutset_depth",
    "treewidth_factor_scope_tests",
    "treewidth_factor_bucket_visits",
    "treewidth_factor_multiplications",
    "treewidth_factor_allocations",
    "treewidth_factor_discovery_ns",
    "treewidth_numeric_join_ns",
    "treewidth_sum_out_ns",
    "treewidth_peak_live_bytes",
    "treewidth_pool_retained_bytes",
    "treewidth_largest_allocation_bytes",
    "max_residual_vars",
    "max_residual_min_fill_width",
    "max_residual_prefix_cut_rank",
    "decomposition_width",
    "rankwidth_cutrank_width",
    "rankwidth_table_forecast",
    "rankwidth_join_pair_forecast",
    "table_entries",
    "max_table_entries",
    "join_pairs",
    "simd_vectorized_ops",
    "simd_scalar_fallback_ops",
]

SHAPE_KEYS = [
    "modulus",
    "variables",
    "quadratic_terms",
    "components",
    "min_fill_width",
    "min_fill_dp_work",
    "prefix_cut_rank",
    "magic_vertices_mode_1",
]

COMPARISON_KERNELS = ("pairwise", "twist", "tripartite", "auto")
RANKWIDTH_SINGLE_ARGS = ("--backend", "rankwidth", "--solve-mode", "single-fourier",
                         "--single-mode-precision", "double")
# The trace writes the numeric rw_single_join_kind_t for a single-mode join.
KERNEL_COUNTS = [
    f"{kernel}_join_events"
    for kernel in ("streaming", "materialized", "dense", "twist", "tripartite")
]
AMPLITUDE_FIELDS = [
    "amplitude_re", "amplitude_im", "numeric_error_bound", "norm_h",
    "fourier_target_mode", "single_mode_precision",
]
_PROFILE = ("r_A", "r_B", "r_C", "p_AB", "p_AC", "p_BC", "g")
_TIMINGS = {
    "coordinates": "coordinate_ns",
    "compile": "compile_ns",
    "transforms": "transform_ns",
    "products": "product_ns",
}
_TRACE_FIELDS = (*_PROFILE, *_TIMINGS.values(), "join_ns")
TRACE_FIELDS = ["traced_joins", "profiled_joins", "max_node"] + [
    f"{prefix}_{field}" for prefix in ("sum", "max") for field in _TRACE_FIELDS
]


def parse_stats(text: str) -> dict[str, str]:
    stats = {}
    for line in text.splitlines():
        key, sep, value = line.partition(": ")
        if sep:
            stats[key.strip()] = value.strip()
    return stats


def parse_join_trace(lines) -> tuple[dict[str, int], str]:
    totals = {"traced_joins": 0, "profiled_joins": 0}
    counts = Counter()
    join = {}
    max_join = {}
    max_rank = -1
    diagnostic = ""
    for line in lines:
        if line == "phase,depth,items,elapsed_ns\n":
            continue
        parts = line.rstrip().split(",")
        if len(parts) != 4 or not all(value.isdecimal() for value in parts[1:]):
            if not diagnostic:
                diagnostic = line.strip()[:200]
            continue
        phase, node, items, elapsed = parts
        if phase.startswith("rankwidth.single_join."):
            field = phase.removeprefix("rankwidth.single_join.")
            if field in _PROFILE:
                join[field] = int(items)
            elif field in _TIMINGS:
                join[_TIMINGS[field]] = int(elapsed)
            elif field == "selected_kernel":
                join[field] = int(items)
            elif field == "parent_entries_realized":
                kernel = join.get("selected_kernel", len(KERNEL_COUNTS))
                if kernel < len(KERNEL_COUNTS):
                    counts[KERNEL_COUNTS[kernel]] += 1
        elif phase == "rankwidth.streaming_join":
            counts["streaming_join_events"] += 1
        elif phase == "rankwidth.join_map":
            counts["materialized_join_events"] += 1
        elif phase == "rankwidth.decomposition_generation":
            totals["decomposition_search_ns"] = int(elapsed)
        elif phase in ("rankwidth.single_mode_join", "rankwidth.single_mode_join_f64"):
            # Node IDs can repeat across branch delegations. Finish each join in trace order.
            totals["traced_joins"] += 1
            join["join_ns"] = int(elapsed)
            profiled = all(field in join for field in _PROFILE)
            if profiled:
                totals["profiled_joins"] += 1
            for field in _TRACE_FIELDS:
                if field not in join:
                    continue
                if profiled or field not in _PROFILE:
                    key = f"sum_{field}"
                    totals[key] = totals.get(key, 0) + join[field]
            if profiled:
                rank = sum(join[field] for field in _PROFILE[:3])
                if rank > max_rank:
                    max_rank = rank
                    totals["max_node"] = int(node)
                    max_join = {f"max_{field}": join[field] for field in _TRACE_FIELDS
                                if field in join}
            join.clear()
    totals.update(max_join)
    if counts:
        totals.update({key: counts[key] for key in KERNEL_COUNTS})
    return totals, diagnostic


def run_traced_solver(cmd, timeout: float, workdir, mem_bytes: int = 0):
    darwin = sys.platform == "darwin"
    with (tempfile.NamedTemporaryFile(mode="w+t", encoding="utf-8", errors="replace", dir=workdir) as trace,
          tempfile.NamedTemporaryFile(mode="w+t", encoding="utf-8", errors="replace", dir=workdir) as rss):
        command = [*cmd, "--trace", "csv"]
        # time starts the solver from a small process, independent of Python's peak RSS.
        if darwin:
            command = ["/usr/bin/time", "-l", "/bin/sh", "-c",
                       'trace=$1; shift; exec "$@" 2>"$trace"', "sh", trace.name, *command]
        else:
            command = ["/usr/bin/time", "-q", "-f", "%M", "-o", rss.name, "--", *command]
        if mem_bytes > 0:
            cap = address_space_cap(mem_bytes)
            if darwin:
                command = ["/bin/sh", "-c", 'ulimit -v "$1" && shift && exec "$@"',
                           "sh", str(cap // 1024), *command]
            else:
                command = ["prlimit", f"--as={cap}", "--", *command]

        started = time.monotonic()
        with subprocess.Popen(command, stdout=subprocess.PIPE, stderr=rss if darwin else trace,
                              start_new_session=True) as child:
            try:
                output, _ = child.communicate(timeout=timeout)
                code = child.returncode
            except (subprocess.TimeoutExpired, KeyboardInterrupt) as exc:
                # The timer and solver share a process group.
                try:
                    os.killpg(child.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                output, _ = child.communicate()
                if isinstance(exc, KeyboardInterrupt):
                    raise
                code = 124
        wall = time.monotonic() - started
        stats = parse_stats(output.decode(errors="replace"))
        trace.seek(0)
        fields, diagnostic = parse_join_trace(trace)
        rss.seek(0)
        report = rss.read().strip()
        if darwin:
            sample = next((line.split()[0] for line in report.splitlines()
                           if line.rstrip().endswith(" maximum resident set size")), "")
            peak = int(sample) // 1024 if sample.isdecimal() else 0
        else:
            peak = int(report) if report.isdecimal() else 0
        if peak:
            fields["peak_rss_kib"] = peak
    if "--rankwidth-decomposition" in cmd:
        fields.pop("decomposition_search_ns", None)
    fields["wall_s"] = wall
    fields.update({key: stats[key] for key in AMPLITUDE_FIELDS if key in stats})
    fields.update({key: stats[f"rankwidth_{key}"] for key in KERNEL_COUNTS
                   if f"rankwidth_{key}" in stats})
    return code, stats, fields, diagnostic


def plan_decomposition(executable, path, decomposition, timeout, workdir,
                       mem_bytes=0, solve_args=()):
    return run_traced_solver(
        [str(executable), *solve_args, *RANKWIDTH_SINGLE_ARGS,
         "--rankwidth-generate", "best", "--rankwidth-single-kernel", "auto",
         "--rankwidth-dump-only", str(decomposition), str(path)],
        timeout, workdir, mem_bytes,
    )


def refusal_reason(stderr: str) -> str:
    """A stable slug per refusal, so rows stay comparable across stages."""
    table = [
        ("fallback refused component", "max_fallback_vars"),
        ("search-node cap exceeded", "max_search_nodes"),
        ("recursion-depth cap", "max_recursion_depth"),
        ("cutset budget", "cutset_budget"),
        ("no delegate available", "no_delegate"),
        ("exceeds", "root_sanity"),
        ("pass a larger --max-vars", "max_vars"),
        ("memory-skip", "memory_skip"),
        ("out of memory", "oom"),
    ]
    for needle, slug in table:
        if needle in stderr:
            return slug
    return "other"


def run(cmd: list[str], *, stdin: str | bytes | None = None, timeout: float | None = None,
        preexec_fn=None, text: bool = True):
    return subprocess.run(cmd, input=stdin, check=False, capture_output=True, text=text,
                          timeout=timeout, preexec_fn=preexec_fn)


def address_space_cap(limit_bytes: int) -> int:
    inherited = resource.getrlimit(resource.RLIMIT_AS)
    return min([limit_bytes] + [limit for limit in inherited if limit != resource.RLIM_INFINITY])


def address_space_limiter(limit_bytes: int):
    """A `preexec_fn` that caps the child's RLIMIT_AS, or None if `limit_bytes` disables it.

    A runaway wide DP then fails its own allocation -- recorded as a refusal/kill -- instead of
    inviting the kernel OOM killer on a shared machine.
    """
    if limit_bytes <= 0:
        return None

    def _apply():
        cap = address_space_cap(limit_bytes)
        resource.setrlimit(resource.RLIMIT_AS, (cap, cap))

    return _apply


def import_qsop(qasm2sop: str, qasm: str, zero: str, timeout: float, manifest_tool,
                exact_only: bool = False) -> tuple[str, str, str, str]:
    """Import `qasm` at the all-zero boundary `zero`: exact first, `--approx` only when the
    exact failure is a phase/angle-representability one (the only thing --approx can rescue).

    Returns (qsop_text, mode, error_class, diagnostic); error_class/diagnostic are only
    populated when the exact attempt failed (empty strings on a clean exact import).
    """
    exact = run([qasm2sop, "--input", zero, "--output", zero, "-"], stdin=qasm, timeout=timeout)
    if exact.returncode == 0:
        return exact.stdout, "exact", "", ""
    if "angle" not in exact.stderr and "non-sign quadratic" not in exact.stderr:
        raise RuntimeError(exact.stderr.strip())
    diagnostic = manifest_tool.diagnostic_from_exception(RuntimeError(exact.stderr))
    error_class = manifest_tool.classify_error(diagnostic)
    # Import-only audits need the exact/approx classification, not the approximate SOP itself.
    # Avoid materializing huge approximate QNN/QFT instances that will never be solved.
    if exact_only:
        return "", "approx", error_class, diagnostic
    approx = run(
        [qasm2sop, "--approx", repr(APPROX_EPSILON), "--input", zero, "--output", zero, "-"],
        stdin=qasm, timeout=timeout)
    if approx.returncode != 0:
        raise RuntimeError(approx.stderr.strip())
    return approx.stdout, "approx", error_class, diagnostic
