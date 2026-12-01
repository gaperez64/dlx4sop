#!/usr/bin/env python3
"""Tests for branch policy CLI options (A3/A4/A5).

Usage: python3 tests/test_branch_policy.py <sop-solve>
"""

from decimal import Decimal
import pathlib
import subprocess
import sys
import tempfile


def _small_qsop_fixture(tmp: pathlib.Path) -> pathlib.Path:
    """8-variable path graph plus 2 chords, with a few unary terms."""
    nvars = 8
    r = 8
    edges = [(i, i + 1) for i in range(nvars - 1)] + [(0, 3), (2, 6)]
    lines = [f"p qsop-sign {r} {nvars} {len(edges)}", "n 0", "cst 1"]
    for i in range(nvars):
        if i % 2 == 0:
            lines.append(f"u {i} {(i % (r - 1)) + 1}")
    for u, v in edges:
        lines.append(f"e {u} {v}")
    path = tmp / "fixture.qsop"
    path.write_text("\n".join(lines) + "\n")
    return path


def _run_sop_solve(sop_solve, qsop, extra_args, timeout=10.0):
    cmd = [
        str(sop_solve),
        "--backend", "branch",
        "--branch-heuristic", "split",
        "--branch-rw-source", "auto",
        "--max-vars", "64",
        "--format", "stats",
    ] + extra_args + [str(qsop)]
    try:
        result = subprocess.run(cmd, capture_output=True, timeout=timeout)
        if result.returncode != 0:
            return {"status": "error", "stderr": result.stderr.decode()[:200]}
        return {"status": "ok", "stdout": result.stdout.decode()}
    except subprocess.TimeoutExpired:
        return {"status": "timeout"}


def test_binary_exists(sop_solve, tmp):
    if not sop_solve.exists():
        raise AssertionError(f"sop-solve not found at {sop_solve}")


def test_removed_threshold_flags_are_rejected(sop_solve, tmp):
    # The unified delegation cost model subsumed these four hand-tuned pre-probe vetoes:
    # a treewidth estimate too small to be worth probing against, or a cut rank small enough
    # that rankwidth obviously wins, both fall out of rw_est * rw_min_speedup < tw_est.
    qsop = _small_qsop_fixture(tmp)
    for flag in (
        "--branch-rw-min-treewidth-width",
        "--branch-rw-min-treewidth-forecast",
        "--branch-rw-min-residual-vars",
        "--branch-rw-low-rank-bypass",
    ):
        result = _run_sop_solve(sop_solve, qsop, [flag, "1"])
        if result["status"] == "ok":
            raise AssertionError(f"{flag} should no longer be accepted: {result}")


def test_branch_rw_min_speedup_high_veto(sop_solve, tmp):
    qsop = _small_qsop_fixture(tmp)
    result = _run_sop_solve(sop_solve, qsop, ["--branch-rw-min-speedup", "1000.0"])
    if result["status"] != "ok":
        raise AssertionError(f"high-speedup run failed: {result}")


def test_branch_no_rankwidth_completes(sop_solve, tmp):
    qsop = _small_qsop_fixture(tmp)
    cmd = [
        str(sop_solve),
        "--backend", "branch",
        "--branch-heuristic", "split",
        "--branch-rw-source", "none",
        "--max-vars", "64",
        "--format", "stats",
        str(qsop),
    ]
    result = subprocess.run(cmd, capture_output=True, timeout=30.0)
    if result.returncode != 0:
        raise AssertionError(f"branch:no-rankwidth failed: {result.stderr.decode()[:200]}")


def test_new_policy_options_parse(sop_solve, tmp):
    qsop = _small_qsop_fixture(tmp)
    policy_args = [
        "--branch-rw-min-speedup", "1.1",
        "--branch-rw-fixed-overhead-ns", "20000",
        "--branch-tw-fixed-overhead-ns", "10000",
        "--branch-rw-memory-penalty-ns", "0",
    ]
    result = _run_sop_solve(sop_solve, qsop, policy_args)
    if result["status"] != "ok":
        raise AssertionError(f"policy args parse failed: {result}")


def test_non_branch_backend_rejects_rw_source(sop_solve, tmp):
    qsop = _small_qsop_fixture(tmp)
    cmd = [
        str(sop_solve),
        "--backend", "treewidth",
        "--max-vars", "64",
        "--branch-rw-source", "auto",
        str(qsop),
    ]
    result = subprocess.run(cmd, capture_output=True, timeout=10.0)
    if result.returncode == 0:
        raise AssertionError("expected error when --branch-rw-source used with non-branch backend")


def test_auto_large_residue_vector_uses_single_fourier(sop_solve, tmp):
    """A scalar with huge R must not allocate the count-table result vector."""
    qsop = tmp / "large-residue.qsop"
    qsop.write_text("p qsop-sign 536870912 0 0\nn 28\ncst 0\n")
    result = subprocess.run(
        [str(sop_solve), "--backend", "branch", "--solve-mode", "auto",
         "--format", "stats", str(qsop)],
        capture_output=True, text=True, timeout=10.0,
    )
    if result.returncode != 0:
        raise AssertionError(f"large-residue auto solve failed: {result.stderr}")
    if "solve_mode_kernel: single-fourier" not in result.stdout:
        raise AssertionError(f"auto did not preflight the count vector:\n{result.stdout}")


def test_branch_rankwidth_delegate_uses_twist_model(sop_solve, tmp):
    """A forced rankwidth delegate must carry the AUTO forecast through execution and stats."""
    edges = (
        (0, 5), (0, 8), (0, 11), (1, 2), (1, 10), (1, 13), (1, 22), (1, 23),
        (1, 25), (1, 26), (2, 5), (2, 10), (2, 22), (2, 27), (3, 9), (3, 16),
        (3, 20), (4, 13), (4, 19), (4, 20), (4, 29), (5, 8), (5, 19), (5, 20),
        (5, 24), (5, 27), (6, 14), (6, 21), (7, 10), (7, 19), (7, 24), (7, 28),
        (8, 11), (8, 15), (9, 23), (9, 26), (10, 12), (10, 23), (12, 21),
        (12, 28), (13, 16), (13, 17), (13, 19), (13, 22), (14, 24), (14, 26),
        (15, 29), (16, 20), (17, 22), (18, 20), (19, 22), (20, 21), (20, 26),
        (23, 25), (24, 27), (24, 29), (26, 27),
    )
    qsop = tmp / "branch-twist.qsop"
    lines = [f"p qsop-sign 8 30 {len(edges)}", "n 0", "cst 0"]
    lines.extend(f"u {vertex} {(3 * vertex + 1) % 8}" for vertex in range(30))
    lines.extend(f"e {left} {right}" for left, right in edges)
    qsop.write_text("\n".join(lines) + "\n")

    branch = subprocess.run(
        [
            str(sop_solve), "--backend", "branch", "--solve-mode", "single-fourier",
            "--branch-rw-source", "from-treewidth", "--branch-no-qpf",
            "--branch-single-propagate", "off", "--branch-single-delegate-max-width", "1",
            "--branch-single-fourier-fallback", "delegate-only", "--max-vars", "64",
            "--format", "stats", str(qsop),
        ],
        capture_output=True, text=True, timeout=20.0,
    )
    if branch.returncode != 0:
        raise AssertionError(f"forced rankwidth delegate failed: {branch.stderr}")
    stats = {
        key.strip(): value.strip()
        for line in branch.stdout.splitlines()
        for key, separator, value in [line.partition(":")]
        if separator
    }
    for field in ("rankwidth_delegations", "rankwidth_twist_join_events",
                  "rankwidth_predicted_twist_join_events", "rankwidth_predicted_solve_ns"):
        if int(stats.get(field, "0")) <= 0:
            raise AssertionError(f"expected positive {field}:\n{branch.stdout}")

    reference = subprocess.run(
        [
            str(sop_solve), "--backend", "treewidth", "--solve-mode", "single-fourier",
            "--max-vars", "64", "--format", "stats", str(qsop),
        ],
        capture_output=True, text=True, timeout=20.0,
    )
    if reference.returncode != 0:
        raise AssertionError(f"treewidth reference failed: {reference.stderr}")
    reference_stats = {
        key.strip(): value.strip()
        for line in reference.stdout.splitlines()
        for key, separator, value in [line.partition(":")]
        if separator
    }
    for component in ("amplitude_re", "amplitude_im"):
        observed = float(stats[component])
        expected = float(reference_stats[component])
        if abs(observed - expected) > 1e-8 * (1.0 + abs(expected)):
            raise AssertionError(
                f"branch twist {component} mismatch: {observed} != {expected}"
            )


def _check_branch_radius(exe, instance, expected_re, expected_im, args=()):
    result = subprocess.run(
        [str(exe), "--backend", "branch", "--solve-mode", "single-fourier", "--format", "stats",
         "--fourier-target-mode", "1", *args, "-"], input=instance, text=True,
        capture_output=True, check=True, timeout=20,
    )
    stats = dict(line.split(": ", 1) for line in result.stdout.splitlines() if ": " in line)
    re, im, radius = (Decimal(stats[k]) for k in
                      ("amplitude_re", "amplitude_im", "numeric_error_bound"))
    distance = ((re - expected_re)**2 + (im - expected_im)**2).sqrt()
    assert radius.is_finite() and distance <= radius, (expected_re, expected_im, re, im, radius)
    return stats


def test_branch_delegate_error_radius(sop_solve, tmp):
    # The unnormalized signs sum to 256 on the 12-cycle with chords and -16384 on the 24-cycle.
    # Isolates double that sum. Disjoint copies multiply it (the last case also hits the cache).
    for n, single_sum, source, copies, isolates in (
        (12, 256, "native", 1, 20), (12, 256, "native", 3, 0),
        (24, -16384, "from-treewidth", 1, 40), (24, -16384, "from-treewidth", 4, 0),
    ):
        edges = [sorted((n * c + i, n * c + (i + d) % n))
                 for c in range(copies) for i in range(n) for d in (1, 2, 5)]
        lines = [f"p qsop-sign 8 {n * copies + isolates} {len(edges)}", "n 0", "cst 0"]
        lines.extend(f"e {u} {v}" for u, v in edges)
        args = ["--single-mode-precision", "double", "--branch-rw-source", source,
                "--branch-no-qpf", "--branch-single-delegate-max-width", "1",
                "--branch-single-fourier-fallback", "delegate-only", "--max-vars", "200"]
        if n == 12:
            args.extend(["--branch-single-cache-min-vars", "60"])
        exact = single_sum ** copies * 2 ** isolates
        stats = _check_branch_radius(sop_solve, "\n".join(lines) + "\n", exact, 0, args)
        assert int(stats["rankwidth_tripartite_join_events"]) > 0
        if n == 24 and copies == 4:
            assert int(stats["cache_hits"]) > 0


def test_exact_zero_component(sop_solve, tmp):
    triangle = "e 0 1\ne 0 2\ne 1 2\n"
    for instance, extra, counter in (
        ("p qsop-sign 4 6 6\nn 0\ncst 0\n" + triangle + "e 3 4\ne 3 5\ne 4 5\n",
         [], "treewidth_delegations"),
        ("p qsop-sign 8 4 3\nn 0\ncst 0\nu 3 1\n" + triangle,
         ["--branch-tw-fixed-overhead-ns", "1000000000", "--branch-rw-source", "none"],
         "qpf_decompositions"),
    ):
        stats = _check_branch_radius(sop_solve, instance, 0, 0,
                                     ["--branch-single-max-search-nodes", "2", *extra])
        assert int(stats["search_nodes"]) == 2 and int(stats[counter]) == 1, stats
        assert Decimal(stats["numeric_error_bound"]) == 0, stats

    # Force the triangle through branch accumulation, where the two children sum to zero.
    stats = _check_branch_radius(
        sop_solve, "p qsop-sign 4 3 3\nn 0\ncst 0\n" + triangle, 0, 0,
        ["--branch-no-qpf", "--branch-rw-source", "none", "--branch-single-propagate", "off",
         "--branch-single-delegate-max-dp-work", "1"],
    )
    assert int(stats["branch_fallthroughs"]) > 0, stats
    assert Decimal(stats["numeric_error_bound"]) == 0, stats


def test_zero_center_component(sop_solve, tmp):
    triangle = "e 0 1\ne 0 2\ne 1 2\n"
    rankwidth = ["--branch-rw-source", "native", "--branch-single-delegate-max-width", "1"]
    triangle_radii = []
    for instance, extra in (
        ("p qsop-sign 8 6 7\nn 0\ncst 0\nu 1 3\nu 3 3\nu 5 1\n"
         "e 3 4\ne 2 4\ne 0 1\ne 1 4\ne 0 2\ne 0 4\ne 1 2\n", []),
        ("p qsop-sign 8 5 4\nn 0\ncst 0\nu 0 6\nu 1 2\nu 2 6\nu 3 2\nu 4 1\n"
         "e 0 1\ne 0 2\ne 0 3\ne 1 2\n", []),
        ("p qsop-sign 8 4 3\nn 0\ncst 0\nu 3 1\n" + triangle, rankwidth),
        ("p qsop-sign 8 5 3\nn 0\ncst 0\nu 3 1\nu 4 1\n" + triangle, rankwidth),
    ):
        stats = _check_branch_radius(sop_solve, instance, 0, 0,
                                     ["--branch-single-max-search-nodes", "2", *extra])
        assert int(stats["search_nodes"]) == 2, stats
        assert int(stats["rankwidth_delegations" if extra else "treewidth_delegations"]) == 1, stats
        assert Decimal(stats["amplitude_re"]) == Decimal(stats["amplitude_im"]) == 0, stats
        if extra:
            triangle_radii.append(Decimal(stats["numeric_error_bound"]))
    # A second skipped bit doubles the bound on the unvisited factors.
    one, two = triangle_radii
    assert abs(two - 2 * one) <= one * Decimal("1e-15"), triangle_radii


def test_branch_phase_radius(sop_solve, tmp):
    for n in (0, 32):
        expected = 2 ** n / Decimal(2).sqrt()
        _check_branch_radius(sop_solve, f"p qsop-sign 8 {n} 0\nn 0\ncst 1\n", expected, expected)


def test_tripartite_zero_component(sop_solve, tmp):
    for n, steps, attached in (
        (15, (1, 3, 6), ()),
        (15, (1, 3, 6), (0, 1)),
        (11, (1, 2, 3), (0, 2)),
    ):
        # Complementing the circulant bits changes the sign and preserves the unaries.
        edges = {tuple(sorted((i, (i + d) % n))) for i in range(n) for d in steps}
        edges.update((i, n) for i in attached)
        isolates = n + bool(attached)
        instance = f"p qsop-sign 8 {isolates + 1} {len(edges)}\nn 0\ncst 0\nu {isolates} 1\n"
        if attached:
            instance += f"u {n} 1\n"
        instance += "".join(f"e {i} {j}\n" for i, j in sorted(edges))
        for extra in ([], ["--single-mode-precision", "long-double",
                           "--branch-single-fourier-fallback", "delegate-only"]):
            stats = _check_branch_radius(
                sop_solve, instance, 0, 0,
                ["--branch-rw-source", "native", "--branch-single-delegate-max-width", "1",
                 "--branch-single-max-search-nodes", "2", *extra],
            )
            assert int(stats["search_nodes"]) == 2, stats
            assert int(stats["rankwidth_delegations"]) == 2, stats
            assert int(stats["rankwidth_tripartite_join_events"]) == 1, stats
            assert Decimal(stats["amplitude_re"]) == Decimal(stats["amplitude_im"]) == 0, stats


def test_edge_free_exact_factors(sop_solve, tmp):
    for instance, mode, expected in (
        ("p qsop-sign 16 33000 0\nn 0\ncst 0\nu 0 4\n", 2, 0),
        ("p qsop-sign 4 32768 0\nn 65536\ncst 0\nu 0 1\n", 2, 0),
        ("p qsop-sign 4 17000 0\nn 34000\ncst 0\n", 0, 1),
    ):
        stats = _check_branch_radius(sop_solve, instance, expected, 0,
                                     ["--fourier-target-mode", str(mode), "--max-vars", "34000"])
        assert int(stats["search_nodes"]) == 1, stats
        assert Decimal(stats["numeric_error_bound"]) == 0, stats


def test_branch_mixed_delegate_error_radius(sop_solve, tmp):
    # Each 30-cycle cancels between its two initial-bit choices (+/-32768i).
    # The 20-vertex path's two final-bit sums are 512-512i and -512+512i.
    for r in (4, 1024):
        if r == 4:
            unaries = ([3] + [1] * 29) * 2 + [0] * 12
            edges = [(c + i, c + (i + 1) % 30) for c in (0, 30) for i in range(30)]
            circulant, width, max_vars = 60, 2, 160
            extra = ["--branch-single-cache-min-vars", "100"]
        else:
            unaries = [256] * 19 + [768] + [0] * 12 + [513]
            edges = [(i, i + 1) for i in range(19)]
            circulant, width, max_vars = 20, 1, 64
            extra = []
        edges.extend((circulant + i, circulant + (i + d) % 12)
                     for i in range(12) for d in (1, 2, 5))
        args = ["--single-mode-precision", "double", "--branch-no-qpf", "--branch-rw-source",
                "native", "--branch-single-delegate-max-width", str(width),
                "--branch-single-fourier-fallback", "delegate-only", "--max-vars", str(max_vars),
                *extra]
        # Exercise the radius of the mixed product in both component orders.
        n = len(unaries)
        for first in (0, circulant):
            lines = [f"p qsop-sign {r} {n} {len(edges)}", "n 0", "cst 0"]
            lines.extend(f"u {(i - first) % n} {u}" for i, u in enumerate(unaries) if u)
            for a, b in edges:
                i, j = sorted(((a - first) % n, (b - first) % n))
                lines.append(f"e {i} {j}")
            stats = _check_branch_radius(sop_solve, "\n".join(lines) + "\n", 0, 0, args)
            assert int(stats["search_nodes"]) == 4, stats
            assert int(stats["treewidth_delegations"]) == (2 if r == 4 else 1), stats
            assert int(stats["rankwidth_delegations"]) == 1, stats
            assert int(stats["rankwidth_tripartite_join_events"]) == 1, stats


def main() -> int:
    if len(sys.argv) < 2:
        print("usage: test_branch_policy.py <sop-solve>", file=sys.stderr)
        return 2

    sop_solve = pathlib.Path(sys.argv[1])
    tests = [
        ("binary_exists", test_binary_exists),
        ("removed_threshold_flags_are_rejected", test_removed_threshold_flags_are_rejected),
        ("branch_rw_min_speedup_high_veto", test_branch_rw_min_speedup_high_veto),
        ("branch_no_rankwidth_completes", test_branch_no_rankwidth_completes),
        ("new_policy_options_parse", test_new_policy_options_parse),
        ("non_branch_backend_rejects_rw_source", test_non_branch_backend_rejects_rw_source),
        ("auto_large_residue_vector_uses_single_fourier",
         test_auto_large_residue_vector_uses_single_fourier),
        ("exact_zero_component", test_exact_zero_component),
        ("zero_center_component", test_zero_center_component),
        ("tripartite_zero_component", test_tripartite_zero_component),
        ("edge_free_exact_factors", test_edge_free_exact_factors),
        ("branch_phase_radius", test_branch_phase_radius),
        ("branch_delegate_error_radius", test_branch_delegate_error_radius),
        ("branch_mixed_delegate_error_radius", test_branch_mixed_delegate_error_radius),
        ("branch_rankwidth_delegate_uses_twist_model",
         test_branch_rankwidth_delegate_uses_twist_model),
    ]
    failed = []
    with tempfile.TemporaryDirectory() as td:
        tmp = pathlib.Path(td)
        for name, fn in tests:
            try:
                fn(sop_solve, tmp)
                print(f"  PASS {name}")
            except Exception as exc:
                print(f"  FAIL {name}: {exc}")
                failed.append(name)
    if failed:
        print(f"\n{len(failed)} test(s) failed: {failed}", file=sys.stderr)
        return 1
    print(f"\n{len(tests)} test(s) passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
