#!/usr/bin/env python3
"""Check default dispatch on small rank-width and treewidth benchmarks."""

from itertools import combinations, product
import os
from pathlib import Path
from random import Random
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from bench_common import import_qsop
import build_external_qasm_manifest as qasm_tools
from gen_rankwidth_families import binary_tree, graph_qsop, qaoa_edges, qaoa_qasm


def run(exe, qsop, *args, env=None):
    result = subprocess.run(
        [exe, "--format", "stats", "--trace", "csv", *args, "-"],
        input=qsop, capture_output=True, text=True, check=True, env=env,
    )
    stats = dict(line.split(": ", 1) for line in result.stdout.splitlines() if ": " in line)
    return stats, result.stderr


def solve(exe, qsop, *args, no_rankwidth_probe=False, env=None):
    stats, trace = run(exe, qsop, *args, env=env)
    if no_rankwidth_probe:
        assert "branch.rankwidth_plan," not in trace
    return stats


def amplitude(stats):
    return complex(float(stats["amplitude_re"]), float(stats["amplitude_im"]))


def check_route(exe, name, qsop, route, best=False, no_rankwidth_probe=False, env=None):
    default = solve(exe, qsop, "--include-result", no_rankwidth_probe=no_rankwidth_probe, env=env)
    if route is not None:
        assert int(default.get(f"{route}_delegations", "0")) == 1, (name, default)
    if best:
        assert int(default.get("rankwidth_planner_candidates", "0")) > 2, (name, default)
    reference = solve(exe, qsop, "--backend", "treewidth", "--solve-mode", "single-fourier")
    assert abs(amplitude(default) - amplitude(reference)) < 1e-10, (name, default, reference)
    return default


def check_rankwidth_failure(exe, qsop, fault_lib, nodes, *args):
    env = dict(os.environ, LD_PRELOAD=fault_lib, DLX_TEST_FAIL_RW_NODES=str(nodes))
    fallback, trace = run(exe, qsop, "--include-result", *args, env=env)
    reference = solve(exe, qsop, "--include-result", "--branch-rw-source", "none", *args)
    assert trace.count("injected rankwidth table allocation failure") == 1, (nodes, fallback)
    assert int(fallback.get("treewidth_delegations", "0")) == 1, fallback
    assert int(fallback.get("rankwidth_delegations", "0")) == 0, fallback
    assert abs(amplitude(fallback) - amplitude(reference)) < 1e-18, (fallback, reference)


def check_seeded_routes(exe):
    for probability in (0.08, 5 / 60):
        rng = Random(1)
        qsop = graph_qsop(60, (pair for pair in combinations(range(60), 2)
                               if rng.random() < probability))
        reference = solve(exe, qsop, "--include-result", "--branch-rw-source", "from-treewidth")
        stats = solve(exe, qsop, "--include-result")
        assert int(stats.get("treewidth_delegations", "0")) == 1, stats
        assert amplitude(stats) == amplitude(reference), (stats, reference)


def check_retained_tree_planning_cost(exe):
    rng = Random(0)
    edges = [e for e in combinations(range(17), 2) if rng.random() < 0.45]
    qsop = graph_qsop(17, edges)
    args = ("--backend", "branch", "--solve-mode", "single-fourier",
            "--branch-tw-fixed-overhead-ns", "500000", "--branch-rw-min-speedup", "1")
    baseline = solve(exe, qsop, *args, "--branch-rw-source", "from-treewidth")
    auto, trace = run(exe, qsop, *args)
    assert auto["rankwidth_delegations"] == baseline["rankwidth_delegations"] == "1"
    assert auto["rankwidth_cutrank_width"] == baseline["rankwidth_cutrank_width"] == "6"
    assert auto["rankwidth_predicted_solve_ns"] == baseline["rankwidth_predicted_solve_ns"]
    assert auto["rankwidth_planner_candidates"] == "3", auto
    estimates = [int(line.split(",")[2]) for line in trace.splitlines()
                 if line.startswith(("branch.rankwidth_best_dh,", "branch.rankwidth_best_extra,"))]
    assert estimates == [6536, 30872], trace
    exact_preparation_ns = (6 * (17 + len(edges)) + 3) // 4
    assert int(auto["rankwidth_planner_estimated_ns"]) == (
        8 * 17 * 17 + sum(estimates) + exact_preparation_ns
    )
    assert amplitude(auto) == amplitude(baseline)


def check_exact_budget(exe):
    rng = Random(0)
    qsop = graph_qsop(16, (e for e in combinations(range(16), 2) if rng.random() < 0.6))
    args = ("--backend", "branch", "--solve-mode", "single-fourier", "--branch-no-qpf",
            "--branch-tw-fixed-overhead-ns", "3000000", "--branch-rw-min-speedup", "1")
    auto, trace = run(exe, qsop, *args)
    reference = solve(exe, qsop, *args, "--branch-rw-source", "none")
    assert auto["rankwidth_delegations"] == "1", auto
    assert "branch.rankwidth_best_extra,9," not in trace, trace
    assert abs(amplitude(auto) - amplitude(reference)) < 1e-10


def check_groundstate_oum(exe):
    fixture = Path(__file__).with_name("golden") / "dispatch_groundstate_12.qsop"
    qsop = fixture.read_text()
    for speedup in ("0.335", "0.37"):
        args = ("--backend", "branch", "--solve-mode", "single-fourier",
                "--branch-rw-min-speedup", speedup)
        baseline = solve(exe, qsop, *args, "--branch-rw-source", "from-treewidth")
        assert baseline["rankwidth_cutrank_width"] == "12", baseline
        auto, trace = run(exe, qsop, *args)
        assert auto["rankwidth_delegations"] == "1" and auto["rankwidth_cutrank_width"] == "8"
        assert "branch.rankwidth_best_extra," not in trace, trace
        (_, _, budget, _), = [line.split(",") for line in trace.splitlines()
                             if line.startswith("branch.rankwidth_best,")]
        assert int(auto["rankwidth_planner_estimated_ns"]) == 8 * 24 * 24 + int(budget), auto
        auto, trace = run(exe, qsop, *args, "--branch-tw-fixed-overhead-ns", "3000000")
        assert auto["rankwidth_delegations"] == "1" and auto["rankwidth_cutrank_width"] == "7"
        assert "branch.rankwidth_best_extra,7,51648," in trace, trace
        assert abs(amplitude(auto) - amplitude(baseline)) < 1e-10


def check_oum_admission(exe):
    for n, route in ((13, "treewidth"), (14, "rankwidth")):
        qsop = (Path(__file__).with_name("golden") / f"dispatch_portfoliovqe_{n}.qsop").read_text()
        stats, trace = run(exe, qsop)
        assert stats[f"{route}_delegations"] == "1", stats
        if n == 13:
            assert "branch.rankwidth_best_extra," not in trace, trace
        else:
            assert "branch.rankwidth_best_extra," in trace, trace
            assert stats["rankwidth_cutrank_width"] == "10", stats


def main():
    exe, importer, *fault_libs = sys.argv[1:]
    fault_lib = str(Path(fault_libs[0]).resolve()) if fault_libs else None
    check_seeded_routes(exe)
    check_retained_tree_planning_cost(exe)
    check_exact_budget(exe)
    check_groundstate_oum(exe)
    check_oum_admission(exe)
    for name, qsop in (
        ("clique", graph_qsop(20, combinations(range(20), 2))),
        ("bipartite", graph_qsop(36, product(range(18), range(18, 36)))),
        ("binary tree", graph_qsop(*binary_tree(2, 8))),
    ):
        stats = check_route(exe, name, qsop, "rankwidth")
        assert int(stats["rankwidth_cutrank_width"]) == 1, stats

    def circuit(qasm, track):
        zero = "0" * qasm_tools.qasm_qubits(qasm)
        qsop, mode, _, _ = import_qsop(importer, qasm, zero, None, qasm_tools)
        assert mode == track, mode
        return qsop

    for graph, size, depth, track, route in (
        ("complete", 22, 2, "exact", "rankwidth"),
        ("dense", 22, 2, "exact", "rankwidth"),
        ("dense", 22, 1, "exact", "treewidth"),
        ("complete", 8, 2, "approx", "treewidth"),
        ("regular", 16, 1, "approx", "treewidth"),
        ("grid", 4, 2, "exact", "treewidth"),
    ):
        nvars = size * size if graph == "grid" else size
        qasm = qaoa_qasm(nvars, qaoa_edges(graph, size, 20261201), depth, track)
        qsop = circuit(qasm, track)
        best = route == "rankwidth"
        stats = check_route(exe, f"{graph} p{depth} {track}", qsop, route, best=best)
        if graph == "grid" and track == "exact":
            args = ("--backend", "branch", "--solve-mode", "single-fourier",
                    "--branch-tw-fixed-overhead-ns", "1290000")
            baseline = solve(exe, qsop, *args, "--branch-rw-source", "from-treewidth")
            assert baseline["rankwidth_delegations"] == "1", baseline
            stats, trace = run(exe, qsop, *args)
            assert stats["treewidth_delegations"] == "1", stats
            assert stats["rankwidth_cutrank_width"] == "9", stats
            assert "branch.rankwidth_best_extra,7,81152," in trace, trace
            assert abs(amplitude(stats) - amplitude(baseline)) < 1e-10
        fault_nodes = {("complete", 22, 2, "exact"): 87, ("dense", 22, 1, "exact"): 43}
        nodes = fault_nodes.get((graph, size, depth, track))
        if fault_lib and nodes is not None:
            args = ("--branch-tw-fixed-overhead-ns", "1000000") if depth == 1 else ()
            check_rankwidth_failure(exe, qsop, fault_lib, nodes, *args)
        if graph == "complete" and track == "exact":
            assert int(stats["rankwidth_cutrank_width"]) == 7, stats
            veto = solve(exe, qsop, "--branch-rw-fixed-overhead-ns", "1000000000000")
            assert int(veto["treewidth_delegations"]) == 1, veto
            assert abs(amplitude(stats) - amplitude(veto)) < 1e-10, (stats, veto)

    nvars = 16
    qasm = ["OPENQASM 2.0;", 'include "qelib1.inc";', f"qreg q[{nvars}];"]
    qasm.extend(f"h q[{v}];" for v in range(nvars))
    qasm.extend(f"cz q[{v}],q[{(v + 1) % nvars}];" for v in range(nvars))
    qasm.extend(f"t q[{v}];" for v in range(nvars))
    qasm.extend(f"h q[{v}];" for v in range(nvars))
    check_route(exe, "T-dressed graphstate", circuit("\n".join(qasm), "exact"), "treewidth")

    # A portfolio layer has separate per-asset phases and weighted couplings.
    qasm = ["OPENQASM 2.0;", 'include "qelib1.inc";', f"qreg q[{nvars}];"]
    qasm.extend(f"u2(0.013,-pi) q[{v}];" for v in range(nvars))
    for angle in (0.731, -0.409, 0.293):
        qasm.extend(f"rzz({angle + 0.001 * right}) q[{left}],q[{right}];"
                    for left, right in combinations(range(nvars), 2))
        qasm.extend(f"rx(0.313) q[{v}];" for v in range(nvars))
    check_route(exe, "portfolio QAOA", circuit("\n".join(qasm), "approx"), "treewidth",
                no_rankwidth_probe=True)


if __name__ == "__main__":
    main()
