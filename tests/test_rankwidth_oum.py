#!/usr/bin/env python3
"""Check Oum's trees and lower bounds against independent cut-rank calculations."""

import csv
import itertools
import os
from pathlib import Path
import random
import shutil
import subprocess
import sys
import tempfile


def adjacency(n, edges):
    rows = [0] * n
    for u, v in edges:
        rows[u] |= 1 << v
        rows[v] |= 1 << u
    return rows


def cut_rank(rows, shore, limit=None):
    basis = {}
    for i, neighbors in enumerate(rows):
        if not (shore >> i & 1):
            continue
        row = neighbors & ~shore
        while row:
            pivot = row.bit_length()
            if pivot not in basis:
                basis[pivot] = row
                if len(basis) == limit:
                    return limit
                break
            row ^= basis[pivot]
    return len(basis)


def exact_width(rows):
    full = (1 << len(rows)) - 1
    best = [0] * (full + 1)
    for shore in range(1, full + 1):
        rank = cut_rank(rows, shore)
        first = shore & -shore
        rest = shore ^ first
        if not rest:
            best[shore] = rank
            continue
        split = rest
        width = len(rows)
        while split and width > rank:
            width = min(width, max(best[split], best[shore ^ split]))
            split = (split - 1) & rest
        best[shore] = max(rank, width)
    return best[full]


def dump_width(tree, rows):
    header, *lines = tree.read_text().splitlines()
    _, _, n, count, root = header.split()
    assert int(n) == len(rows) and int(count) == len(lines)
    if not rows:
        return 0
    nodes = {}
    for line in lines:
        kind, node, *args = line.split()
        nodes[int(node)] = kind, list(map(int, args))
    seen = set()
    width = 0

    def visit(node):
        nonlocal width
        assert node not in seen
        seen.add(node)
        kind, args = nodes[node]
        if kind == "l":
            shore = 1 << args[0]
        else:
            assert kind == "j"
            left, right = map(visit, args)
            assert not left & right
            shore = left | right
        width = max(width, cut_rank(rows, shore))
        return shore

    assert visit(int(root)) == (1 << len(rows)) - 1
    assert len(seen) == len(nodes)
    return width


def qsop(n, edges):
    return "\n".join([f"p qsop-sign 8 {n} {len(edges)}", f"n {n}", "cst 1"]
                     + [f"u {i} {i % 7 + 1}" for i in range(n)]
                     + [f"e {u} {v}" for u, v in edges]) + "\n"


def invoke(solver, text, *opts):
    return subprocess.run([solver, *opts, "-"], input=text, capture_output=True, text=True)


def trace_values(result, phase):
    return [int(line.split(",")[2]) for line in result.stderr.splitlines()
            if line.startswith(f"rankwidth.{phase},")]


def check_certificate(result, rows, k):
    vertices = certificate_vertices(result, k)
    assert all(0 <= v < len(rows) for v in vertices)
    witness = sum(1 << v for v in vertices)
    # Each cut and its complement have the same rank.
    for shore in range(1 << (len(rows) - 1)):
        inside = (shore & witness).bit_count()
        if k < inside < len(vertices) - k:
            assert cut_rank(rows, shore, k + 1) > k, (k, vertices, shore)
    return vertices


def certificate_vertices(result, k):
    events = [line.split(",") for line in result.stderr.splitlines()]
    witness_size = 3 * k + 1
    assert ["rankwidth.oum_certificate", str(k), str(witness_size), "0"] in events
    vertices = [int(items) for phase, depth, items, _ in
                (event for event in events if len(event) == 4)
                if phase == "rankwidth.oum_certificate_vertex" and int(depth) == k]
    assert len(vertices) == len(set(vertices)) == witness_size
    return set(vertices)


def check_graph(solver, tree, n, edges, known=None, *, fixed_k=1):
    rows = adjacency(n, edges)
    optimum = exact_width(rows) if n <= 10 else known
    assert known is None or known == optimum
    common = ("--backend", "rankwidth", "--rankwidth-generate", "oum", "--trace", "csv",
              "--max-vars", str(max(n, 1)), "--rankwidth-dump-only", tree)
    text = qsop(n, edges)
    tree.unlink(missing_ok=True)
    fixed = invoke(solver, text, *common, "--rankwidth-oum-k", str(fixed_k))
    if fixed.returncode == 0:
        width = dump_width(tree, rows)
        assert trace_values(fixed, "oum_k") == [fixed_k]
        assert trace_values(fixed, "cutrank_width_probe") == [width]
        assert (optimum is None or optimum <= width) and width <= 3 * fixed_k + 1
    else:
        assert fixed.returncode == 1 and f"rank-width > {fixed_k}" in fixed.stderr, fixed.stderr
        assert not tree.exists()
        assert optimum is None or optimum > fixed_k
        check_certificate(fixed, rows, fixed_k)
    return fixed


def random_edges(n, seed, probability=0.5):
    rng = random.Random(seed)
    return [(u, v) for u, v in itertools.combinations(range(n), 2) if rng.random() < probability]


def test_graphs(solver, tree):
    path = [(i, i + 1) for i in range(7)]
    tree_edges = [((i - 1) // 2, i) for i in range(1, 10)]
    bipartite = list(itertools.product(range(4), range(4, 9)))
    house = [(0, 1), (1, 2), (2, 3), (0, 3), (1, 4), (2, 4)]
    gem = [(0, 1), (1, 2), (2, 3)] + [(i, 4) for i in range(4)]
    domino = [(0, 1), (1, 2), (2, 3), (0, 3), (2, 4), (4, 5), (3, 5)]
    for n, edges, width in [
        (0, [], 0), (1, [], 0), (9, [], 0), (8, path, 1), (8, path + [(0, 7)], 2),
        (9, list(itertools.combinations(range(9), 2)), 1), (9, bipartite, 1),
        (10, tree_edges, 1), (5, house, 2), (5, gem, 2), (6, domino, 2),
        (10, path[:3] + [(4, 5), (4, 6), (5, 6), (7, 8)], 1),
        (70, [(i, i + 1) for i in range(67)], 1),
    ]:
        result = check_graph(solver, tree, n, edges, width)
        assert result.returncode == 0, result.stderr
    for seed in range(18):
        n = 6 + seed % 5
        check_graph(solver, tree, n, random_edges(n, seed, 0.2 + 0.1 * (seed % 7)))
    # Two nine-vertex graphs joined by a bridge. This labeling forces the
    # separator to pivot before it can refine a part of width four.
    bridged = [
        (0, 2), (0, 5), (0, 7), (0, 11), (1, 2), (1, 5), (1, 11), (1, 14),
        (2, 11), (2, 14), (2, 16), (3, 4), (3, 6), (3, 15), (3, 17), (4, 7),
        (4, 9), (4, 10), (4, 15), (4, 17), (5, 11), (5, 16), (6, 7), (6, 10),
        (6, 17), (7, 12), (7, 15), (7, 17), (8, 11), (8, 13), (8, 14), (8, 16),
        (9, 15), (10, 17), (11, 13), (11, 14), (12, 17), (13, 16), (15, 17),
    ]
    assert check_graph(solver, tree, 18, bridged).returncode == 0


def test_certificate_and_amplitude(solver, tree):
    n = 14
    edges = random_edges(n, 0)
    # Include two isolated vertices and reverse labels so the witness must be
    # translated from component-local indices back to the original graph.
    edges = [(n + 1 - v, n + 1 - u) for u, v in edges]
    n += 2
    rows = adjacency(n, edges)
    fixed = check_graph(solver, tree, n, edges)
    assert fixed.returncode == 1, fixed.stderr
    text = qsop(n, edges)
    generated = ("--backend", "rankwidth", "--rankwidth-generate", "oum")
    single = ("--max-vars", "32", "--solve-mode", "single-fourier")
    saved = invoke(solver, text, *generated, *single, "--trace", "csv",
                   "--rankwidth-dump-only", tree)
    assert saved.returncode == 0, saved.stderr
    check_certificate(saved, rows, 1)
    [k] = trace_values(saved, "oum_k")
    assert k > 1
    width = dump_width(tree, rows)
    assert trace_values(saved, "cutrank_width_probe") == [width] and width <= 3 * k + 1

    branch = invoke(solver, text, "--backend", "branch")
    for computed in (
        invoke(solver, text, *generated),
        invoke(solver, text, *generated, *single),
        invoke(solver, text, "--backend", "rankwidth", "--rankwidth-decomposition", tree, *single),
    ):
        assert branch.returncode == computed.returncode == 0, (branch.stderr, computed.stderr)
        reference, actual = [dict(line.split(": ", 1) for line in result.stdout.splitlines())
                             for result in (branch, computed)]
        assert reference["norm_h"] == actual["norm_h"]
        err = sum(float(x["numeric_error_bound"]) for x in (reference, actual))
        for field in ("amplitude_re", "amplitude_im"):
            assert abs(float(reference[field]) - float(actual[field])) <= err


def test_pinned_certificate(solver):
    n, npinned = 18, 4
    edges = [(u + npinned, v + npinned) for u, v in random_edges(n - npinned, 0)]
    pinned = "\n".join([f"p qsop-sign 8 {n} {len(edges)}"]
                       + [f"f {i} 0" for i in range(npinned)]
                       + [f"e {u} {v}" for u, v in edges]) + "\n"
    opts = ("--backend", "rankwidth", "--rankwidth-generate", "oum", "--rankwidth-oum-k", "1",
            "--trace", "csv")
    fixed = invoke(solver, pinned, *opts)
    assert fixed.returncode == 1 and "rank-width > 1" in fixed.stderr, fixed.stderr
    vertices = check_certificate(fixed, adjacency(n, edges), 1)
    assert vertices.issubset(range(npinned, n)), vertices


def test_search_limit(solver, tree):
    n = 22
    edges = random_edges(n, 0)
    fixed = check_graph(solver, tree, n, edges, fixed_k=2)
    assert fixed.returncode == 1, fixed.stderr

    text = qsop(n, edges)
    opts = ("--backend", "rankwidth", "--rankwidth-generate", "oum", "--trace", "csv",
            "--rankwidth-dump-only", tree)
    capped = invoke(solver, text, *opts, "--solve-mode", "single-fourier",
                    "--rankwidth-oum-max-k", "2")
    assert capped.returncode == 1 and "Oum search limit reached. rank-width > 2" in capped.stderr
    assert trace_values(capped, "oum_certificate") == [4, 7]
    assert certificate_vertices(capped, 2) == certificate_vertices(fixed, 2)
    assert not tree.exists()

    saved = invoke(solver, text, *opts, "--rankwidth-oum-max-k", "3")
    assert saved.returncode == 0, saved.stderr
    assert trace_values(saved, "oum_k") == [3]
    width = dump_width(tree, adjacency(n, edges))
    assert trace_values(saved, "cutrank_width_probe") == [width] and width <= 10

    for invalid in [("--rankwidth-oum-max-k", "0"),
                    ("--rankwidth-oum-max-k", "2", "--rankwidth-oum-k", "1"),
                    ("--rankwidth-oum-max-k", "2", "--rankwidth-generate", "balanced")]:
        rejected = invoke(solver, text, *opts, *invalid)
        assert rejected.returncode == 2 and "--rankwidth-oum-max-k" in rejected.stderr


def test_left_deep_candidate(solver, tree):
    n = 16
    edges = random_edges(n, 0)
    text = qsop(n, edges)
    opts = ("--backend", "rankwidth", "--trace", "csv", "--rankwidth-dump-only", tree)
    cheap = invoke(solver, text, *opts, "--rankwidth-generate", "left-deep",
                   "--solve-mode", "single-fourier")
    assert cheap.returncode == 0, cheap.stderr
    [width] = trace_values(cheap, "cutrank_width_probe")
    assert 4 < width <= 7
    cheap_tree = tree.read_bytes()

    saved = invoke(solver, text, *opts, "--rankwidth-generate", "oum")
    assert saved.returncode == 0, saved.stderr
    assert trace_values(saved, "oum_k") == [2]
    check_certificate(saved, adjacency(n, edges), 1)
    assert trace_values(saved, "cutrank_width_probe") == [width]
    assert tree.read_bytes() == cheap_tree


def test_survey(solver, scratch):
    edge = "p qsop-sign 8 2 1\nn 2\ncst 1\nu 0 1\nu 1 1\ne 0 1\n"
    inputs = [("edge", edge, 1), ("empty", qsop(0, []), 0)]
    for _, text, width in inputs:
        result = invoke(solver, text, "--backend", "rankwidth", "--solve-mode", "single-fourier",
                        "--rankwidth-generate", "oum", "--rankwidth-single-kernel", "tripartite",
                        "--trace", "csv", "--rankwidth-dump-only", scratch / "single.rwdec")
        assert result.returncode == 0, result.stderr
        assert trace_values(result, "cutrank_width_probe") == [width]
        for field in ("single_predicted_join_ns", "single_predicted_peak_bytes",
                      "planner_candidates"):
            assert len(trace_values(result, field)) == 1, result.stderr
    legacy = invoke(solver, edge, "--backend", "rankwidth", "--solve-mode", "count-table",
                    "--rankwidth-generate", "oum", "--trace", "csv")
    assert legacy.returncode == 0, legacy.stderr
    assert set(trace_values(legacy, "cutrank_width_probe")) == {1}
    assert trace_values(legacy, "table_forecast") == [16]
    assert trace_values(legacy, "join_pair_forecast") == [4]

    uncapped = ("--no-mem-limit",) if os.environ.get("DLX4SOP_TEST_ASAN") == "1" else ()
    if not shutil.which("timeout") or (not uncapped and not shutil.which("prlimit")):
        return
    for instance, text, _ in inputs:
        (scratch / f"{instance}.qsop").write_text(text)
    survey = Path(__file__).resolve().parents[1] / "scripts" / "survey_rankwidth_generators.py"
    result = subprocess.run([sys.executable, survey, *uncapped, solver, ".", "balanced", "oum"],
                            cwd=scratch, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    rows = {(row["instance"], row["generator"]): row
            for row in csv.DictReader(result.stdout.splitlines())}
    for instance, _, width in inputs:
        balanced, oum = (rows[instance, generator] for generator in ("balanced", "oum"))
        assert oum["status"] == "ok" and int(oum["width"]) == width, oum
        assert int(oum["generation_ns"]) > 0
        for field in ("join_forecast_ns", "peak_forecast_bytes", "planner_candidates"):
            assert oum[field] == balanced[field] and int(oum[field]) >= 0


if __name__ == "__main__":
    executable = Path(sys.argv[1]).resolve()
    with tempfile.TemporaryDirectory(dir=executable.parent) as tmp:
        dump = Path(tmp) / "oum.rwdec"
        test_graphs(executable, dump)
        test_certificate_and_amplitude(executable, dump)
        test_pinned_certificate(executable)
        test_search_limit(executable, dump)
        test_left_deep_candidate(executable, dump)
        test_survey(executable, dump.parent)
