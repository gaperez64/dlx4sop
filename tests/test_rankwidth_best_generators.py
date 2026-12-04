#!/usr/bin/env python3
"""Check BEST trial admission and reproducible tree and route selection."""

from contextlib import contextmanager, nullcontext
import csv
from itertools import combinations
import os
from pathlib import Path
from random import Random
import subprocess
import sys
import tempfile


def graph(n, edges):
    return f"p qsop-sign 8 {n} {len(edges)}\nn 0\ncst 0\n" + "".join(
        f"e {u} {v}\n" for u, v in edges
    )


def dump(exe, tree, qsop, generator="best", *options, env=None):
    result = subprocess.run(
        [exe, "--backend", "rankwidth", "--solve-mode", "single-fourier",
         "--single-mode-precision", "double", "--rankwidth-single-kernel", "tripartite",
         "--trace", "csv", "--rankwidth-generate", generator, "--rankwidth-dump-only",
         str(tree), *options, "-"],
        input=qsop, capture_output=True, text=True, timeout=20, env=env, check=True,
    )
    trace = {row[0].removeprefix("rankwidth."): int(row[2])
             for row in csv.reader(result.stderr.splitlines())
             if len(row) == 4 and row[0].startswith("rankwidth.")}
    return tree.read_bytes(), trace


@contextmanager
def cpu_contention():
    cpus = os.sched_getaffinity(0) if hasattr(os, "sched_getaffinity") else None
    if cpus:
        os.sched_setaffinity(0, {min(cpus)})
    try:
        # Keep the worker runnable until the parent closes the pipe.
        with subprocess.Popen(
            [sys.executable, "-c", "import select, sys\n"
             "while not select.select([sys.stdin], [], [], 0)[0]: pass"],
            stdin=subprocess.PIPE,
        ) as worker:
            try:
                yield
            finally:
                worker.stdin.close()
    finally:
        if cpus:
            os.sched_setaffinity(0, cpus)


def test_reproducibility(exe, tree):
    matching = graph(752, [(i, 735 + i) for i in range(17)])
    paths = graph(384, [(i, i + 13) for i in range(371)])
    small_matching = graph(21, [(i, i + 18) for i in range(3)])
    fixtures = [(qsop, dump(exe, tree, qsop, generator)[0])
                for qsop, generator in ((matching, "from-treewidth"), (paths, "from-treewidth"),
                                        (small_matching, "from-treewidth"))]
    fixture = Path(__file__).with_name("golden") / "dispatch_groundstate_12.qsop"
    args = [exe, "--backend", "branch", "--solve-mode", "single-fourier",
            "--format", "stats", "--trace", "csv", str(fixture)]
    expected_routes = {}
    for context in (nullcontext, cpu_contention):
        with context():
            for tick in (None, "", "1", "1000", "1000000", "18446744073709551615", "invalid"):
                env = dict(os.environ)
                env.pop("DLX_TEST_RW_CLOCK_NS", None)
                if tick is not None:
                    env["DLX_TEST_RW_CLOCK_NS"] = tick
                for qsop, expected in fixtures:
                    selected, trace = dump(exe, tree, qsop, env=env)
                    assert selected == expected and trace["cutrank_width_probe"] == 1, (tick, trace)

                for extra in ([], ["--branch-tw-fixed-overhead-ns", "3000000"]):
                    result = subprocess.run([*args, *extra], capture_output=True, text=True,
                                            env=env, timeout=20, check=True)
                    stats = dict(line.split(": ", 1) for line in result.stdout.splitlines()
                                 if ": " in line)
                    hashes = [row[2] for row in csv.reader(result.stderr.splitlines())
                              if len(row) == 4 and row[0] == "branch.rankwidth_tree"]
                    assert len(hashes) == 1, result.stderr
                    assert stats["rankwidth_delegations"] == "1"
                    assert stats["treewidth_delegations"] == "0"
                    assert stats["rankwidth_cutrank_width"] == ("7" if extra else "8")
                    decision = (hashes[0], stats["rankwidth_planner_estimated_ns"])
                    assert decision == expected_routes.setdefault(tuple(extra), decision)


def test_exact_peak_and_limits(exe, tree):
    for edges in (
        [(0, 1), (0, 2), (0, 4), (1, 2), (1, 3), (1, 4), (2, 4), (3, 4)],
        [(0, 2), (0, 4), (1, 2), (1, 4), (2, 3)],
    ):
        qsop = graph(5, edges)
        _, dh = dump(exe, tree, qsop, "dh")
        exact, _ = dump(exe, tree, qsop, "exact")
        best, trace = dump(exe, tree, qsop)
        assert best == exact and trace["cutrank_width_probe"] == 1, trace
        assert trace["single_predicted_join_ns"] == dh["single_predicted_join_ns"], trace
        assert trace["single_predicted_peak_bytes"] < dh["single_predicted_peak_bytes"], trace

    path = graph(16, [(u, u + 1) for u in range(15)])
    paths = graph(128, [(u, u + 1) for u in range(127) if u % 16 != 15])
    for qsop in (path, paths):
        best, trace = dump(exe, tree, qsop)
        assert trace["cutrank_width_probe"] == 1, trace
        assert trace["planner_candidates"] == trace["best_base_candidates"], trace
        assert best in [dump(exe, tree, qsop, generator)[0]
                        for generator in ("left-deep", "from-treewidth", "dh")]

    grid = graph(16, [(u, u + 1) for u in range(16) if u % 4 != 3] +
                 [(u, u + 4) for u in range(12)])
    exact, exact_trace = dump(exe, tree, grid, "exact")
    best, trace = dump(exe, tree, grid)
    assert exact_trace["cutrank_width_probe"] == 3, exact_trace
    assert best != exact and trace["planner_candidates"] == trace["best_base_candidates"] + 1, trace

    bounded, trace = dump(exe, tree, grid, "best", "--rankwidth-memory-budget-bytes", "65536")
    assert bounded != exact and trace["single_predicted_peak_bytes"] <= 65536, trace


def test_packed_search_keeps_head_winners(exe, tree):
    for qsop, budget_ns, forecast_ns in (
        (graph(7, [(0, 2), (0, 3), (0, 4), (0, 5), (1, 3), (1, 6),
                   (2, 3), (2, 4), (3, 6), (5, 6)]), 6247, 26302),
        (graph(6, [(0, 1), (0, 4), (1, 2), (1, 3), (1, 5), (2, 3), (2, 4)]), 4821, 20472),
    ):
        _, legacy = dump(exe, tree, qsop, "min-fill-search")
        _, best = dump(exe, tree, qsop)
        assert legacy["single_predicted_join_ns"] == forecast_ns, legacy
        assert best["planner_budget_ns"] == budget_ns, best
        fields = ("single_predicted_join_ns", "single_predicted_peak_bytes")
        assert tuple(best[field] for field in fields) <= tuple(legacy[field] for field in fields), best


def test_oum(exe, tree):
    rng = Random(0)
    qsop = graph(17, [e for e in combinations(range(17), 2) if rng.random() < 0.45])
    incumbent, _ = dump(exe, tree, qsop, "min-fill-cut")
    best, trace = dump(exe, tree, qsop)
    assert best == incumbent and trace["best_oum_max_k"] == 1, trace
    assert dump(exe, tree, qsop, "oum")[1]["oum_k"] == 2

    n = 22
    cliques = graph(2 * n, list(combinations(range(n), 2)) +
                    list(combinations(range(n, 2 * n), 2)) + [(u, u + n) for u in range(n)])
    oum, _ = dump(exe, tree, cliques, "oum")
    best, trace = dump(exe, tree, cliques)
    assert best == oum and trace["cutrank_width_probe"] == 7, trace


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as scratch:
        tree = Path(scratch) / "generated.tree"
        test_reproducibility(sys.argv[1], tree)
        test_exact_peak_and_limits(sys.argv[1], tree)
        test_packed_search_keeps_head_winners(sys.argv[1], tree)
        test_oum(sys.argv[1], tree)
