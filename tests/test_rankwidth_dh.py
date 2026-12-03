#!/usr/bin/env python3
"""Check DH generation, refusal, and solving from a saved tree."""

import cmath
from itertools import combinations, product
from math import pi
import os
from pathlib import Path
import random
import subprocess
import sys
import tempfile


def graph(n, edges, phases=()):
    return "\n".join([
        f"p qsop-sign 8 {n} {len(edges)}", "n 0", "cst 0",
        *(f"u {i} {phase}" for i, phase in enumerate(phases)),
        *(f"e {u} {v}" for u, v in edges),
    ]) + "\n"


def cycle(vertices):
    return list(zip(vertices, vertices[1:] + vertices[:1]))


def exact_width(n, edges):
    """Minimize the largest cut rank over rooted binary leaf partitions."""
    adj = [0] * n
    for u, v in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    full = (1 << n) - 1
    best = [0] * (full + 1)
    for side in range(1, full + 1):
        basis = {}
        for u in range(n):
            if side & (1 << u):
                row = adj[u] & (full ^ side)
                while row:
                    pivot = row.bit_length()
                    if pivot not in basis:
                        basis[pivot] = row
                        break
                    row ^= basis[pivot]
        width = len(basis)
        if side.bit_count() > 1:
            split_width = n
            part = (side - 1) & side
            while part:
                split_width = min(split_width, max(best[part], best[side ^ part]))
                part = (part - 1) & side
            width = max(width, split_width)
        best[side] = width
    return best[full]


def run(exe, qsop, *args, env=None):
    return subprocess.run([exe, "--backend", "rankwidth", *args, "-"], input=qsop,
                          capture_output=True, text=True, env=env)


def run_dump_twice(exe, dump, qsop):
    args = ("--solve-mode", "count-table", "--rankwidth-generate", "dh",
            "--rankwidth-dump-only", str(dump))
    runs = []
    for _ in range(2):
        dump.unlink(missing_ok=True)
        result = run(exe, qsop, *args)
        runs.append((result.returncode, result.stdout, result.stderr,
                     dump.read_bytes() if dump.exists() else None))
    assert runs[0] == runs[1], "repeated DH generation changed its output"
    return result


def check_graph(exe, dump, n, edges, width, remainder=None, mode="single-fourier", env=None):
    dump.unlink(missing_ok=True)
    result = run(exe, graph(n, edges), "--rankwidth-generate", "dh", "--solve-mode", mode,
                 "--trace", "csv", "--rankwidth-dump-only", str(dump), env=env)
    if width > 1:
        assert result.returncode == 1, result
        assert "requires a distance-hereditary graph" in result.stderr, result.stderr
        if remainder is not None:
            assert f"{remainder} vertices remain after pruning" in result.stderr, result.stderr
        assert not dump.exists()
    else:
        assert result.returncode == 0, result.stderr
        assert f"rankwidth.cutrank_width_probe,0,{width},0" in result.stderr, result.stderr
        assert not result.stdout
        assert dump.read_text().startswith(f"p rwdec {n} ")


def test_graphs(exe, dump):
    path = [(i, i + 1) for i in range(7)]
    square = cycle([0, 1, 2, 3])
    pentagon = cycle([0, 1, 2, 3, 4])
    for n, edges, width in (
        (0, [], 0), (1, [], 0), (5, [], 0), (8, path, 1),
        (3, cycle([0, 1, 2]), 1), (4, square, 1),
        (5, list(combinations(range(5), 2)), 1),
        (7, list(product(range(3), range(3, 7))), 1),
        (5, square + [(0, 2), (3, 4)], 1),
        (8, cycle([0, 3, 6]) + [(1, 4), (4, 7)], 1),
        (66, list(combinations(range(66), 2)), 1),
        (66, list(product(range(3), range(3, 66))), 1),
    ):
        check_graph(exe, dump, n, edges, width)

    check_graph(exe, dump, 8, path, 1, mode="count-table")
    check_graph(exe, dump, 9, pentagon + [(0, 5), (5, 6), (7, 8)], 2, remainder=5)
    check_graph(exe, dump, 6, cycle(list(range(6))), 2, remainder=6)
    check_graph(exe, dump, 5, square + [(1, 4), (2, 4)], 2, remainder=5)  # House
    check_graph(exe, dump, 5, path[:3] + [(i, 4) for i in range(4)], 2, remainder=5)  # Gem
    check_graph(exe, dump, 6, square + [(2, 4), (4, 5), (5, 3)], 2, remainder=6)  # Domino
    check_graph(exe, dump, 68, [(0, 1)] + cycle([2, 4, 64, 65, 66]), 2,
                remainder=5, mode="count-table")

    rng = random.Random(20261203)
    for n in range(2, 8):
        for density in (0.2, 0.5, 0.8) * 4:
            edges = [(u, v) for u, v in combinations(range(n), 2) if rng.random() < density]
            check_graph(exe, dump, n, edges, exact_width(n, edges))


def test_sparse_pruning(exe, dump):
    triangles = 2000
    mid = triangles // 2
    order = [mid, *range(mid), *range(mid + 1, 2 * triangles + 1)]
    label = {vertex: i for i, vertex in enumerate(order)}
    chain = [(label[u], label[v]) for i in range(triangles)
             for u, v in ((i, i + 1), (i, triangles + 1 + i), (i + 1, triangles + 1 + i))]

    n = 20_000
    path = [(i, i + 1) for i in range(n - 1)]
    for twin, anchor in enumerate((0, 1, n - 2, n - 1), n):
        path += [(twin, v if u == anchor else u) for u, v in path if anchor in (u, v)]
    label = [(i - n // 2) % n for i in range(n)] + list(range(n, n + 4))
    path = [(label[u], label[v]) for u, v in path]

    for size, edges in ((2 * triangles + 1, chain), (n + 4, path)):
        result = run_dump_twice(exe, dump, graph(size, edges))
        assert result.returncode == 0, result.stderr
        assert dump.read_text().startswith(f"p rwdec {size} ")

    result = run_dump_twice(exe, dump, graph(16_000, cycle(list(range(16_000)))))
    assert result.returncode == 1, result
    assert "16000 vertices remain after pruning" in result.stderr, result.stderr
    assert not dump.exists()


def hash_collision_rows(columns, count):
    # Find dependencies among the old fixed SplitMix64 vertex keys.
    word_mask = (1 << 64) - 1
    pivots = {}
    kernel = []
    for column in range(columns):
        key = column + 1
        key = ((key ^ (key >> 30)) * 0xBF58476D1CE4E5B9) & word_mask
        key = ((key ^ (key >> 27)) * 0x94D049BB133111EB) & word_mask
        key ^= key >> 31
        row = 1 << column
        while key and key.bit_length() in pivots:
            pivot_key, pivot_row = pivots[key.bit_length()]
            key ^= pivot_key
            row ^= pivot_row
        if key:
            pivots[key.bit_length()] = key, row
        else:
            kernel.append(row)

    rows = []
    limit = 1 << len(kernel)
    for index in range(1, limit):
        mask = index * 0x9E377 % limit
        row = 0
        while mask:
            bit = mask & -mask
            row ^= kernel[bit.bit_length() - 1]
            mask ^= bit
        if row.bit_count() == columns // 2:
            rows.append(row)
            if len(rows) == count:
                return rows
    raise AssertionError(f"found only {len(rows)} collision rows")


def test_hash_collisions(exe, dump):
    columns = 84
    rows = hash_collision_rows(columns, 20_000)
    edges = [(columns + i, j) for i, row in enumerate(rows)
             for j in range(columns) if row & (1 << j)]
    n = columns + len(rows)
    result = run_dump_twice(exe, dump, graph(n, edges))
    assert result.returncode == 1, result
    assert f"{n} vertices remain after pruning" in result.stderr, result.stderr
    assert not dump.exists()


def test_width_without_forecast(exe, dump, fault_lib):
    # More than one bitset word keeps the forecast's per-node allocation distinct.
    n = 66
    env = dict(os.environ, LD_PRELOAD=fault_lib, DLX_TEST_FAIL_RW_FORECAST_NODES=str(2 * n - 1))
    check_graph(exe, dump, n, [(i, i + 1) for i in range(n - 1)], 1, mode="count-table", env=env)


def test_amplitude(exe, dump):
    edges = cycle([0, 2, 4, 6]) + [(1, 3), (3, 5)]
    phases = (1, 2, 3, 1, 0, 2, 3, 1)
    qsop = graph(len(phases), edges, phases)
    expected = 0j
    for bits in product((0, 1), repeat=len(phases)):
        exponent = sum(bits[i] * phase for i, phase in enumerate(phases))
        exponent += 4 * sum(bits[u] * bits[v] for u, v in edges)
        expected += cmath.exp(exponent * pi * 1j / 4)
    for mode, tree in (
        ("single-fourier", ["--rankwidth-generate", "dh", "--rankwidth-dump", str(dump)]),
        ("single-fourier", ["--rankwidth-decomposition", str(dump)]),
        ("count-table", ["--rankwidth-generate", "dh"]),
    ):
        result = run(exe, qsop, "--solve-mode", mode, "--format", "amplitude", *tree)
        assert result.returncode == 0, result.stderr
        fields = dict(line.split(": ", 1) for line in result.stdout.splitlines())
        got = complex(float(fields["amplitude_re"]), float(fields["amplitude_im"]))
        assert abs(got - expected) < 1e-10, (got, expected)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        tree = Path(tmp) / "tree.rwdec"
        test_graphs(sys.argv[1], tree)
        test_sparse_pruning(sys.argv[1], tree)
        test_hash_collisions(sys.argv[1], tree)
        if len(sys.argv) > 2:
            test_width_without_forecast(sys.argv[1], tree, sys.argv[2])
        test_amplitude(sys.argv[1], tree)
