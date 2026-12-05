#!/usr/bin/env python3
"""Tests for --rankwidth-generate best (picks the lowest-forecast decomposition)."""

import csv
import ctypes
import pathlib
import subprocess
import sys
import tempfile
from decimal import Decimal
from itertools import combinations

# Collect the temporary inputs the helpers never delete; the directory is removed at exit.
_TEMP_INPUTS = tempfile.TemporaryDirectory(prefix="dlx4sop-test-")
tempfile.tempdir = _TEMP_INPUTS.name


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
                    search: str, budget: int = 0, *, max_vars: int = 64,
                    crossover: int | None = None) -> subprocess.CompletedProcess:
    args = [str(exe), "--backend", "rankwidth", "--solve-mode", "single-fourier",
            "--max-vars", str(max_vars), "--rankwidth-generate", "best",
            "--rankwidth-single-kernel", kernel, "--rankwidth-best-search", search,
            "--rankwidth-memory-budget-bytes", str(budget), "--format", "stats"]
    if crossover is not None:
        args += ["--rankwidth-strassen-crossover", str(crossover)]
    return subprocess.run(args + ["-"], input=qsop_text, capture_output=True, text=True)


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


def test_single_best_default(exe: pathlib.Path) -> None:
    # Each edge contributes a signed sum of 2. With norm_h=4, the amplitude is 2**4 / 4.
    graph = "p qsop-sign 8 8 4\nn 4\ncst 0\n" + "".join(f"e {i} {i + 4}\n" for i in range(4))
    args = [str(exe), "--backend", "rankwidth", "--solve-mode", "single-fourier",
            "--format", "stats"]
    for precision in ("double", "long-double"):
        for flags, generator, width in (([], "best", 1),
                                        (["--rankwidth-generate", "left-deep"], "left-deep", 4)):
            run = subprocess.run([*args, "--single-mode-precision", precision, *flags, "-"],
                                 input=graph, capture_output=True, text=True, check=True)
            stats = parse_stats(run.stdout)
            assert stats["rankwidth_decomposition"] == generator, stats
            assert int(stats["rankwidth_cutrank_width"]) == width, stats
            re, im, radius = (Decimal(stats[k]) for k in
                              ("amplitude_re", "amplitude_im", "numeric_error_bound"))
            assert (re - 4)**2 + im**2 <= (radius / 4)**2, stats

    # BEST cannot fit a floating table, but the variable cap lets the solver use QPF.
    run = subprocess.run([*args, "--rankwidth-memory-budget-bytes", "1", "--max-vars", "1", "-"],
                         input=graph, capture_output=True, text=True, check=True)
    stats = parse_stats(run.stdout)
    assert stats["rankwidth_decomposition"] == "left-deep", stats
    assert (stats["amplitude_re"], stats["amplitude_im"]) == ("4", "0"), stats


def test_single_default_benchmark_trees(exe: pathlib.Path) -> None:
    portfolio = (pathlib.Path(__file__).with_name("golden") /
                 "dispatch_portfoliovqe_16.qsop").read_text()

    # The complete-30-p2 graph has two cliques linked by a matching.
    # Unary phases do not affect decomposition scoring.
    edges = [*combinations(range(30), 2), *combinations(range(30, 60), 2),
             *((v, v + 30) for v in range(30))]
    complete = "p qsop-sign 8 60 900\nn 90\ncst 0\n" + "".join(f"e {u} {v}\n" for u, v in edges)

    with tempfile.TemporaryDirectory() as scratch:
        tree = pathlib.Path(scratch) / "tree.rwdec"
        args = [str(exe), "--backend", "rankwidth", "--solve-mode", "single-fourier",
                "--trace", "csv", "--rankwidth-dump-only", str(tree)]

        def dump(graph: str, precision: str, *flags: str) -> dict[str, int]:
            run = subprocess.run([*args, "--single-mode-precision", precision, *flags, "-"],
                                 input=graph, capture_output=True, text=True, check=True)
            return {row[0]: int(row[2]) for row in csv.reader(run.stderr.splitlines())
                    if len(row) == 4 and row[0].startswith("rankwidth.")}

        for precision in ("double", "long-double"):
            for graph, generator, default_width, explicit_width in (
                (portfolio, "left-deep", 10, 16),
                (complete, "best", 3, 7),
            ):
                default = dump(graph, precision)
                explicit = dump(graph, precision, "--rankwidth-generate", generator)
                assert default["rankwidth.cutrank_width_probe"] == default_width, default
                assert explicit["rankwidth.cutrank_width_probe"] == explicit_width, explicit
                forecast = "rankwidth.single_predicted_join_ns"
                assert default[forecast] < explicit[forecast], (default, explicit)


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


def test_tripartite_best_uses_elimination_tree(exe: pathlib.Path) -> None:
    # Interleaved paths keep the packed candidates outside the work budget.
    # The sparse tree fits and has width 1.
    n, paths = 384, 13
    edges = [f"e {i} {i + paths}" for i in range(n - paths)]
    graph = "\n".join([f"p qsop-sign 8 {n} {len(edges)}", "n 0", "cst 0", *edges]) + "\n"
    result = run_single_best(exe, graph, "tripartite", "progressive", max_vars=n)
    assert result.returncode == 0, result.stderr
    stats = parse_stats(result.stdout)
    assert int(stats["rankwidth_planner_candidates"]) == 4, stats
    assert int(stats["rankwidth_cutrank_width"]) == 1, stats
    assert int(stats["rankwidth_tripartite_join_events"]) == n - 1


def test_tripartite_best_keeps_min_fill_cut(exe: pathlib.Path) -> None:
    edges = [(0, 7), (0, 9), (0, 11), (1, 7), (1, 11), (2, 7),
             (5, 10), (7, 8), (7, 10), (8, 9), (9, 11)]
    graph = "p qsop-sign 8 12 11\nn 0\ncst 0\n" + "".join(f"e {u} {v}\n" for u, v in edges)
    for kernel in ("auto", "tripartite"):
        baseline = run_single_best(exe, graph, kernel, "progressive", crossover=0)
        result = run_single_best(exe, graph, kernel, "progressive", crossover=2)
        assert baseline.returncode == result.returncode == 0, (baseline.stderr, result.stderr)
        stats = parse_stats(result.stdout)
        assert int(stats["rankwidth_cutrank_width"]) <= (2 if kernel == "tripartite" else 3)
        assert int(stats["rankwidth_predicted_solve_ns"]) <= 43905
        assert stats["rankwidth_strassen_crossover"] == "2"
        for field in ("rankwidth_predicted_solve_ns", "rankwidth_predicted_peak_bytes"):
            assert stats[field] == parse_stats(baseline.stdout)[field]


def test_tripartite_best_bounds_dense_fill(exe: pathlib.Path) -> None:
    n = 800
    with tempfile.TemporaryDirectory() as scratch:
        for k in (20, 21):
            # Leave an induced C5 in the second clique so DH refuses it.
            edges = [f"e {u} {v}\n" for u in range(k, k + n) for v in range(u + 1, k + n)
                     if k == 20 or v >= k + 5 or v - u in (1, 4)]
            edges.extend(f"e {i} {k + n + i}\n" for i in range(k))
            graph = f"p qsop-sign 8 {n + 2*k} {len(edges)}\nn 0\ncst 0\n" + "".join(edges)
            tree = pathlib.Path(scratch) / f"dense-{k}.tree"
            args = [str(exe), "--backend", "rankwidth", "--solve-mode", "single-fourier",
                    "--single-mode-precision", "double", "--rankwidth-single-kernel", "tripartite",
                    "--trace", "csv"]
            result = subprocess.run([*args, "--rankwidth-generate", "best",
                                     "--rankwidth-dump-only", str(tree), "-"], input=graph,
                                    capture_output=True, text=True, timeout=20, check=True)
            assert tree.stat().st_size > 0
            trace = {row[0]: int(row[2]) for row in csv.reader(result.stderr.splitlines())
                     if len(row) == 4 and row[0].startswith("rankwidth.")}
            assert trace["rankwidth.best_base_candidates"] == 2, trace
            assert trace["rankwidth.planner_budget_exhaustions"] >= 5, trace
            if k == 21:
                balanced = pathlib.Path(scratch) / "balanced.tree"
                subprocess.run([*args, "--rankwidth-generate", "balanced", "--rankwidth-dump-only",
                                str(balanced), "-"], input=graph, capture_output=True, text=True,
                               timeout=20, check=True)
                assert tree.read_bytes() == balanced.read_bytes()


def test_tripartite_best_shares_sparse_budget(exe: pathlib.Path) -> None:
    # The sparse reservation leaves too little work for another generator.
    n, k = 752, 17
    graph = f"p qsop-sign 8 {n} {k}\nn 0\ncst 0\n"
    graph += "".join(f"e {i} {n - k + i}\n" for i in range(k))
    with tempfile.TemporaryDirectory() as scratch:
        args = [str(exe), "--backend", "rankwidth", "--solve-mode", "single-fourier",
                "--single-mode-precision", "double", "--rankwidth-single-kernel", "tripartite",
                "--trace", "csv"]
        tree = pathlib.Path(scratch) / "best.tree"
        sparse = pathlib.Path(scratch) / "sparse.tree"
        for generator, output in (("from-treewidth", sparse), ("best", tree)):
            result = subprocess.run([*args, "--rankwidth-dump-only", str(output),
                                     "--rankwidth-generate", generator, "-"], input=graph,
                                    capture_output=True, text=True, timeout=20)
            assert result.returncode == 0, result.stderr
        trace = {row[0]: int(row[2]) for row in csv.reader(result.stderr.splitlines())
                 if len(row) == 4 and row[0].startswith("rankwidth.")}
        budget_ns = trace["rankwidth.planner_budget_ns"]
        assert 16 * n * n * ((n + 63) // 64) <= budget_ns <= 5_000_000_000, trace
        assert trace["rankwidth.best_base_candidates"] == 3, trace
        assert trace["rankwidth.planner_candidates"] == 3, trace
        assert trace["rankwidth.planner_budget_exhaustions"] > 0, trace
        assert tree.read_bytes() == sparse.read_bytes()

        result = subprocess.run([*args, "--rankwidth-generate", "best", "--format", "stats",
                                 "--max-vars", str(n), "-"], input=graph,
                                capture_output=True, text=True, timeout=20, check=True)
        stats = parse_stats(result.stdout)
        compulsory = 2 * n * n * ((n + 63) // 64)
        assert int(stats["rankwidth_planner_estimated_ns"]) - compulsory <= budget_ns, stats


def test_tripartite_best_shares_packed_budget(exe: pathlib.Path) -> None:
    edges = [(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4), (2, 4), (3, 4)]
    graph = "p qsop-sign 8 5 8\nn 0\ncst 0\n" + "".join(f"e {u} {v}\n" for u, v in edges)
    args = [str(exe), "--backend", "rankwidth", "--solve-mode", "single-fourier",
            "--single-mode-precision", "double", "--rankwidth-single-kernel", "tripartite",
            "--rankwidth-generate", "best", "--format", "stats", "--trace", "csv", "-"]
    result = subprocess.run(args, input=graph, capture_output=True, text=True, timeout=20,
                            check=True)
    stats = parse_stats(result.stdout)
    assert int(stats["rankwidth_planner_estimated_ns"]) - 2 * 25 <= int(
        stats["rankwidth_planner_budget_ns"]
    ), stats
    assert int(stats["rankwidth_planner_candidates"]) > 2, stats
    assert int(stats["rankwidth_planner_budget_exhaustions"]) > 0, stats
    assert "rankwidth.best_base_candidates,0,6,0" in result.stderr, result.stderr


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
        print(f"usage {argv[0]} <sop-solve> <source-root>")
        sys.exit(2)
    exe = pathlib.Path(argv[1])

    test_best_agrees_with_an_individual_generator(exe)
    test_best_cycle_agrees_with_individual(exe)
    test_best_forecast_not_worse_than_individuals(exe)
    test_single_best_default(exe)
    test_single_default_benchmark_trees(exe)
    test_single_best_policy_and_search(exe)
    test_single_best_budget(exe)
    test_tripartite_best_uses_elimination_tree(exe)
    test_tripartite_best_keeps_min_fill_cut(exe)
    test_tripartite_best_bounds_dense_fill(exe)
    test_tripartite_best_shares_sparse_budget(exe)
    test_tripartite_best_shares_packed_budget(exe)
    test_single_live_table_budget(exe)

    print("all rankwidth best tests passed")


if __name__ == "__main__":
    main(sys.argv)
