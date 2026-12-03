#!/usr/bin/env python3
"""Check exact rank-decomposition widths and solve from the generated trees."""

import csv
from itertools import combinations, product
import math
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile


def graph(n, edges, weighted=False):
    edges = list(edges)
    unary = [f"u {v} {(3 * v + 1) % 8}" for v in range(n)] if weighted else []
    return "\n".join([f"p qsop-sign 8 {n} {len(edges)}", "n 0", "cst 1", *unary,
                      *(f"e {u} {v}" for u, v in edges), ""])


def path(n):
    return [(v, v + 1) for v in range(n - 1)]


def cycle(n):
    return path(n) + [(0, n - 1)]


def add_leaf(tree, leaf):
    yield tree, leaf
    if isinstance(tree, tuple):
        left, right = tree
        yield from ((part, right) for part in add_leaf(left, leaf))
        yield from ((left, part) for part in add_leaf(right, leaf))


def exhaustive_width(n, edges):
    adj = [0] * n
    for u, v in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    ranks = {}
    for subset in range(1, 1 << n):
        basis = {}
        for v in range(n):
            if subset & (1 << v):
                row = adj[v] & ~subset
                while row:
                    pivot = row.bit_length()
                    if pivot not in basis:
                        basis[pivot] = row
                        break
                    row ^= basis[pivot]
        ranks[subset] = len(basis)

    def measure(tree):
        if isinstance(tree, int):
            return tree, ranks[tree]
        left, a = measure(tree[0])
        right, b = measure(tree[1])
        return left | right, max(a, b, ranks[left | right])

    # Root each unrooted tree at the edge incident to the last leaf. Build
    # the other side by inserting each new leaf at every possible edge.
    trees = [1]
    for v in range(1, n - 1):
        trees = [new for tree in trees for new in add_leaf(tree, 1 << v)]
    return min(measure(tree)[1] for tree in trees)


def main(exe, fault_lib=None):
    exact = ["--backend", "rankwidth", "--rankwidth-generate", "exact"]
    limit = "--rankwidth-exact-max-vars"

    def run(qsop, *args, env=None):
        return subprocess.run([exe, *args, "-"], input=qsop, text=True, capture_output=True,
                              env=env)

    with tempfile.TemporaryDirectory() as tmp:
        dump = str(Path(tmp) / "tree.rwdec")
        dump_args = ["--rankwidth-dump-only", dump, "--trace", "csv"]

        def check_width(qsop, expected, *args):
            result = run(qsop, *exact, *dump_args, *args)
            assert result.returncode == 0, result.stderr
            assert not result.stdout
            widths = [int(row[2]) for row in csv.reader(result.stderr.splitlines())
                      if row and row[0] == "rankwidth.cutrank_width_probe"]
            assert widths == [expected], (expected, result.stderr, qsop)

        for n in (0, 1, 17):
            check_width(graph(n, []), 0)
        for n in (2, 8, 16):
            check_width(graph(n, path(n)), 1)
        for n in (4, 5, 6, 8):
            check_width(graph(n, cycle(n)), 1 if n == 4 else 2)
        check_width(graph(8, combinations(range(8), 2)), 1)
        check_width(graph(10, product(range(4), range(4, 10))), 1)
        check_width(graph(7, path(5) + [(1, 5), (3, 5), (3, 6)]), 1)  # twin and pendant
        check_width(graph(5, path(4) + [(v, 4) for v in range(4)]), 2)  # gem
        check_width(graph(6, cycle(4) + [(2, 4), (4, 5), (3, 5)]), 2)  # domino
        mixed = [(2 * u, 2 * v) for u, v in cycle(5)] + [(1, 7), (7, 9), (9, 11)]
        check_width(graph(70, mixed + [(12, 69)]), 2, limit, "5")
        check_width(graph(17, path(17)), 1, limit, "17", "--solve-mode", "single-fourier")
        check_width(graph(20, path(20)), 1, limit, "20")

        rng = random.Random(538)
        for n, p in product(range(5, 9), (0.25, 0.5, 0.75)):
            edges = [(u, v) for u, v in combinations(range(n), 2) if rng.random() < p]
            check_width(graph(n, edges), exhaustive_width(n, edges))

        for n, options, diagnostic in (
            (17, [], "limit of 16 vertices"),
            (4, [limit, "3", "--solve-mode", "single-fourier"], "limit of 3 vertices"),
            (4, [limit, "0"], "between 1 and 20"),
            (4, [limit, "21"], "between 1 and 20"),
        ):
            result = run(graph(n, path(n)), *exact, *dump_args, *options)
            assert result.returncode != 0 and diagnostic in result.stderr, result.stderr
        result = subprocess.run([exe, *exact, limit], text=True, capture_output=True)
        assert result.returncode != 0 and "requires a value" in result.stderr
        result = run(graph(4, path(4)), "--backend", "rankwidth", limit, "4")
        assert result.returncode != 0 and "requires --rankwidth-generate exact" in result.stderr

        path16 = graph(16, path(16))
        refused_dump = Path(tmp) / "refused.rwdec"
        budget = "--rankwidth-memory-budget-bytes"
        policy = "--rankwidth-memory-policy"
        for mode in ("count-table", "single-fourier"):
            for too_small in ("65536", "327679"):
                result = run(path16, *exact, "--rankwidth-dump-only", str(refused_dump),
                             "--solve-mode", mode, budget, too_small, policy, "hard-error")
                assert result.returncode == 1 and not refused_dump.exists(), result
                assert "subset tables need 327680 bytes" in result.stderr, result
                assert f"memory budget of {too_small} bytes" in result.stderr, result
            check_width(path16, 1, "--solve-mode", mode, budget, "327680")
        two_paths = path(16) + [(u + 16, v + 16) for u, v in path(16)]
        check_width(graph(32, two_paths), 1, budget, "327680")

        result = run(path16, *exact, budget, "65536", policy, "skip", "--format", "stats")
        assert result.returncode == 0 and "status: memory-skip" in result.stdout, result
        assert "rankwidth_memory_forecast_bytes: 327680" in result.stdout, result
        fallback = run(path16, *exact, budget, "65536", policy, "fallback")
        treewidth = run(path16, "--backend", "treewidth")
        assert fallback.returncode == treewidth.returncode == 0, (fallback, treewidth)
        assert fallback.stdout == treewidth.stdout, (fallback, treewidth)
        result = run(path16, *exact, "--solve-mode", "count-table", budget, "65536",
                     policy, "fallback", "--rankwidth-dump", str(refused_dump))
        assert result.returncode == 1 and not refused_dump.exists(), result
        assert "memory budget of 65536 bytes" in result.stderr, result

        oversized = graph(33, path(16) + [(u + 16, v + 16) for u, v in path(17)])
        result = run(oversized, *exact, *dump_args, budget, "65536", policy, "hard-error")
        assert result.returncode == 1 and "limit of 16 vertices" in result.stderr, result
        if fault_lib is not None:
            env = dict(os.environ, LD_PRELOAD=fault_lib, DLX_TEST_FAIL_RW_EXACT_SPLITS="1")
            result = run(path16, *exact, *dump_args, env=env)
            assert result.returncode == 1, result
            assert "allocating rankwidth exact subset tables" in result.stderr, result
            result = run(path16, *exact, *dump_args, budget, "65536", policy, "hard-error", env=env)
            assert result.returncode == 1 and "memory budget of 65536 bytes" in result.stderr, result
            result = run(oversized, *exact, *dump_args, env=env)
            assert result.returncode == 1 and "limit of 16 vertices" in result.stderr, result

        qsop = graph(12, mixed, weighted=True)
        result = run(qsop, *exact, *dump_args)
        assert result.returncode == 0, result.stderr
        for mode in ("count-table", "single-fourier"):
            options = ["--solve-mode", mode, "--fourier-target-mode", "3"]
            branch = run(qsop, "--backend", "branch", *options)
            generated = run(qsop, *exact, *options, limit, "16", "--trace", "csv")
            reloaded = run(qsop, "--backend", "rankwidth", "--rankwidth-decomposition", dump,
                           *options)
            assert branch.returncode == generated.returncode == reloaded.returncode == 0, (
                branch.stderr, generated.stderr, reloaded.stderr
            )
            if mode == "count-table":
                assert "rankwidth.single_predicted_ns" not in generated.stderr, generated.stderr
            outputs = [dict(line.split(": ", 1) for line in result.stdout.splitlines())
                       for result in (branch, generated, reloaded)]
            for key in ("amplitude_re", "amplitude_im"):
                values = [float(output[key]) for output in outputs]
                assert math.isclose(values[0], values[1], rel_tol=1e-12, abs_tol=1e-12), values
                assert values[1] == values[2], values

        reloaded = run(qsop, "--backend", "rankwidth", "--rankwidth-decomposition", dump,
                       "--format", "stats")
        assert reloaded.returncode == 0 and "rankwidth_cutrank_width: 2\n" in reloaded.stdout, reloaded


if __name__ == "__main__":
    main(*sys.argv[1:])
