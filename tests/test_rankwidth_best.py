#!/usr/bin/env python3
"""Tests for --rankwidth-generate best (picks the lowest-forecast decomposition)."""

import ctypes
import pathlib
import subprocess
import sys
import tempfile


def make_path_qsop(nvars: int, r: int = 8) -> str:
    nedges = nvars - 1
    lines = [f"p qsop-sign {r} {nvars} {nedges}", "n 0", "cst 0"]
    for i in range(nedges):
        lines.append(f"e {i} {i + 1}")
    return "\n".join(lines) + "\n"


def make_cycle_qsop(nvars: int, r: int = 8) -> str:
    lines = [f"p qsop-sign {r} {nvars} {nvars}", "n 0", "cst 0"]
    for i in range(nvars):
        lines.append(f"e {i} {(i + 1) % nvars}")
    return "\n".join(lines) + "\n"


def run_solver(exe: pathlib.Path, qsop_text: str, generator: str,
               fmt: str = "residue-vector") -> subprocess.CompletedProcess:
    with tempfile.NamedTemporaryFile(suffix=".qsop", mode="w", delete=False) as f:
        f.write(qsop_text)
        qsop_path = f.name
    args = [str(exe), "--backend", "rankwidth", "--max-vars", "64",
            "--rankwidth-generate", generator, "--format", fmt, qsop_path]
    return subprocess.run(args, check=False, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, text=True)


def run_single_best(exe: pathlib.Path, qsop_text: str, kernel: str,
                    search: str, budget: int = 0) -> subprocess.CompletedProcess:
    args = [str(exe), "--backend", "rankwidth", "--solve-mode", "single-fourier",
            "--max-vars", "64", "--rankwidth-generate", "best",
            "--rankwidth-single-kernel", kernel, "--rankwidth-best-search", search,
            "--rankwidth-memory-budget-bytes", str(budget), "--format", "stats", "-"]
    return subprocess.run(args, input=qsop_text, capture_output=True, text=True)


def parse_stats(text: str) -> dict[str, str]:
    result = {}
    for line in text.splitlines():
        key, separator, value = line.partition(": ")
        if separator:
            result[key] = value
    return result


def test_best_agrees_with_an_individual_generator(exe: pathlib.Path) -> None:
    """best must produce a residue vector that equals one of the 4 individual generators."""
    base_generators = ["left-deep", "balanced", "min-fill", "min-fill-cut"]
    for nvars in range(3, 11):
        for r in [4, 8]:
            qsop_text = make_path_qsop(nvars, r)
            r_best = run_solver(exe, qsop_text, "best")
            assert r_best.returncode == 0, (
                f"best failed (nvars={nvars} r={r}): {r_best.stderr}"
            )
            individual_results = {
                gen: run_solver(exe, qsop_text, gen).stdout
                for gen in base_generators
            }
            assert r_best.stdout in individual_results.values(), (
                f"best output not equal to any individual generator "
                f"(nvars={nvars} r={r}):\n"
                f"  best: {r_best.stdout!r}\n"
                f"  individual: {individual_results}"
            )


def test_best_cycle_agrees_with_individual(exe: pathlib.Path) -> None:
    """best agrees with one of the individual generators on cycle graphs."""
    base_generators = ["left-deep", "balanced", "min-fill", "min-fill-cut"]
    for nvars in range(3, 8):
        qsop_text = make_cycle_qsop(nvars, 8)
        r_best = run_solver(exe, qsop_text, "best")
        assert r_best.returncode == 0, (
            f"best failed (cycle nvars={nvars}): {r_best.stderr}"
        )
        individual_results = {
            gen: run_solver(exe, qsop_text, gen).stdout
            for gen in base_generators
        }
        assert r_best.stdout in individual_results.values(), (
            f"best not equal to any individual generator (cycle nvars={nvars}):\n"
            f"  best: {r_best.stdout!r}"
        )


def test_best_forecast_not_worse_than_individuals(exe: pathlib.Path) -> None:
    """best's max_table_entries forecast must be ≤ each individual generator's forecast."""
    base_generators = ["left-deep", "balanced", "min-fill", "min-fill-cut"]

    def get_forecast(exe: pathlib.Path, qsop_text: str, gen: str) -> int:
        r = run_solver(exe, qsop_text, gen, fmt="stats")
        assert r.returncode == 0, f"{gen} stats failed: {r.stderr}"
        for line in r.stdout.splitlines():
            if line.startswith("rankwidth_table_forecast:"):
                return int(line.split(":")[1].strip())
        raise AssertionError(f"no rankwidth_table_forecast in stats output for {gen}")

    for nvars in range(3, 10):
        qsop_text = make_path_qsop(nvars, 8)
        best_forecast = get_forecast(exe, qsop_text, "best")
        for gen in base_generators:
            ind_forecast = get_forecast(exe, qsop_text, gen)
            assert best_forecast <= ind_forecast, (
                f"best forecast {best_forecast} > {gen} forecast {ind_forecast} "
                f"(nvars={nvars})"
            )


def test_single_best_policy_and_search(exe: pathlib.Path) -> None:
    """Single-mode BEST reports its cost profile and both search modes preserve the answer."""
    qsop_text = make_cycle_qsop(12, 8)
    progressive = run_single_best(exe, qsop_text, "auto", "progressive")
    exhaustive = run_single_best(exe, qsop_text, "auto", "exhaustive")
    pairwise = run_single_best(exe, qsop_text, "pairwise", "progressive")
    tripartite = run_single_best(exe, qsop_text, "tripartite", "progressive")
    for label, result in (("progressive", progressive), ("exhaustive", exhaustive),
                          ("pairwise", pairwise), ("tripartite", tripartite)):
        assert result.returncode == 0, f"{label} single-mode BEST failed: {result.stderr}"
        stats = parse_stats(result.stdout)
        assert int(stats["rankwidth_predicted_solve_ns"]) > 0
        assert int(stats["rankwidth_predicted_peak_bytes"]) > 0
        assert int(stats["rankwidth_planner_candidates"]) >= 2

    pstats = parse_stats(progressive.stdout)
    estats = parse_stats(exhaustive.stdout)
    pair_stats = parse_stats(pairwise.stdout)
    tri_stats = parse_stats(tripartite.stdout)
    assert int(tri_stats["rankwidth_tripartite_join_events"]) == 11
    assert int(tri_stats["rankwidth_predicted_tripartite_join_events"]) == 11
    for field in ("amplitude_re", "amplitude_im"):
        assert abs(float(pstats[field]) - float(tri_stats[field])) <= 1e-8
        assert abs(float(pstats[field]) - float(estats[field])) <= 1e-8
        assert abs(float(pstats[field]) - float(pair_stats[field])) <= 1e-8
    assert int(pair_stats["rankwidth_predicted_twist_join_events"]) == 0
    assert int(pair_stats["rankwidth_twist_join_events"]) == 0
    assert int(estats["rankwidth_planner_candidates"]) >= int(
        pstats["rankwidth_planner_candidates"]
    )


def test_single_best_budget(exe: pathlib.Path) -> None:
    edges = [f"e {i} {(i + d) % 20}" for i in range(20) for d in (1, 2, 5)]
    graph = "\n".join(["p qsop-sign 8 20 60", "n 0", "cst 0", *edges]) + "\n"
    for budget, expected_joins in ((50000, 0), (55000, 0), (90000, 1)):
        result = run_single_best(exe, graph, "auto", "progressive", budget)
        assert result.returncode == 0, result.stderr
        stats = parse_stats(result.stdout)
        assert int(stats["rankwidth_predicted_peak_bytes"]) <= budget
        assert int(stats["rankwidth_predicted_tripartite_join_events"]) == expected_joins
        assert int(stats["rankwidth_tripartite_join_events"]) == expected_joins
        assert abs(float(stats["amplitude_re"]) - 4096) < 1e-8


def test_single_live_table_budget(exe: pathlib.Path) -> None:
    for generator in ("balanced", "best"):
        args = [str(exe), "--backend", "rankwidth", "--solve-mode", "single-fourier",
                "--single-mode-precision", "double", "--rankwidth-generate", generator,
                "--format", "stats", "--rankwidth-memory-budget-bytes"]
        edge = "p qsop-sign 4 2 1\nn 0\ncst 0\ne 0 1\n"
        for budget, peak in ((359, None), (360, 360), (411, 360), (412, 412)):
            run = subprocess.run([*args, str(budget), "-"], input=edge, capture_output=True,
                                 text=True)
            if peak is None:
                assert run.returncode == 1 and "memory" in run.stderr, run
            else:
                assert run.returncode == 0, run.stderr
                assert int(parse_stats(run.stdout)["rankwidth_predicted_peak_bytes"]) == peak

        # Five live rows, two scalar planes per row. Only the double CSR uses gather buffers.
        live_ld = 280 + 10 * ctypes.sizeof(ctypes.c_longdouble)
        for precision, live, scratch in (("double", 360, 140), ("long-double", live_ld, 84)):
            peak = live + scratch
            for budget in (peak - 1, peak):
                run = subprocess.run([*args, str(budget), "--single-mode-precision", precision,
                                      "--rankwidth-single-kernel", "materialized", "-"],
                                     input=edge, capture_output=True, text=True)
                assert run.returncode == (0 if budget == peak else 1), run
                if budget == peak:
                    assert int(parse_stats(run.stdout)["rankwidth_predicted_peak_bytes"]) == peak

        for n in (0, 16):
            run = subprocess.run([*args, "1", "-"], input=f"p qsop-sign 4 {n} 0\nn 0\ncst 1\n",
                                 capture_output=True, text=True)
            assert run.returncode == 0, run.stderr
            assert parse_stats(run.stdout)["rankwidth_predicted_peak_bytes"] == "0"


def main(argv: list[str]) -> None:
    if len(argv) < 3:
        print(f"usage: {argv[0]} <sop-solve> <source-root>")
        sys.exit(2)
    exe = pathlib.Path(argv[1])

    test_best_agrees_with_an_individual_generator(exe)
    test_best_cycle_agrees_with_individual(exe)
    test_best_forecast_not_worse_than_individuals(exe)
    test_single_best_policy_and_search(exe)
    test_single_best_budget(exe)
    test_single_live_table_budget(exe)

    print("all rankwidth best tests passed")


if __name__ == "__main__":
    main(sys.argv)
