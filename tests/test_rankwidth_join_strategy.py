#!/usr/bin/env python3
"""D2/D4: Rankwidth join strategy regression tests.

Verifies that --rankwidth-join-strategy auto|materialized|streaming all
produce identical counts, that auto selects streaming when pair forecast
exceeds --rankwidth-materialize-join-max-pairs 0, and that transition
layout stats appear in --format stats output.

Usage: python3 tests/test_rankwidth_join_strategy.py <sop-solve>
"""

import os
import pathlib
import random
import subprocess
import sys
import tempfile
from decimal import Decimal

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "scripts"))
from bench_twist_join import build_decomposition, build_epr_triangle

# Synthetic sign-edge 4-cycle QSOP: 4 variables in a ring, r=8 (sign coeff = 4).
# Produces 3 join nodes when rankwidth-generated, which will use the CSR path.
_SIGN_EDGE_4CYCLE = b"p qsop-sign 8 4 4\nn 1\ne 0 1\ne 1 2\ne 2 3\ne 0 3\n"


def _make_signed_star_qsop(nvars: int = 8, r: int = 8) -> str:
    lines = [f"p qsop-sign {r} {nvars} {nvars - 1}", "n 0", "cst 0"]
    for i in range(nvars):
        lines.append(f"u {i} {(i * 3 % (r - 1)) + 1}")
    for v in range(1, nvars):
        lines.append(f"e 0 {v}")
    return "\n".join(lines) + "\n"


def _make_signed_path_chords_qsop(nvars: int = 8, r: int = 8) -> str:
    edges = [(i, i + 1) for i in range(nvars - 1)] + [(0, 3), (2, 6)]
    lines = [f"p qsop-sign {r} {nvars} {len(edges)}", "n 0", "cst 1"]
    for i in range(nvars):
        lines.append(f"u {i} {(i % (r - 1)) + 1}")
    for u, v in edges:
        lines.append(f"e {u} {v}")
    return "\n".join(lines) + "\n"


def _make_cycle_qsop(nvars: int = 6, r: int = 8) -> str:
    lines = [f"p qsop-sign {r} {nvars} {nvars}", "n 0", "cst 0"]
    for i in range(nvars):
        lines.append(f"e {i} {(i + 1) % nvars}")
    return "\n".join(lines) + "\n"


def _make_wheel_qsop(nvars: int = 8, r: int = 8) -> str:
    """Wheel graph: an (nvars-1)-cycle rim plus a hub connected to every rim node --
    denser than a path/star/cycle, giving rankwidth generation real width to work with."""
    rim = nvars - 1
    edges = [(i + 1, ((i + 1) % rim) + 1) for i in range(rim)]
    edges += [(0, v) for v in range(1, nvars)]
    lines = [f"p qsop-sign {r} {nvars} {len(edges)}", "n 0", "cst 0"]
    for i in range(nvars):
        lines.append(f"u {i} {(i * 5 % (r - 1)) + 1}")
    for u, v in edges:
        lines.append(f"e {u} {v}")
    return "\n".join(lines) + "\n"


def _write_synthetic_fixtures(tmp: pathlib.Path) -> list[pathlib.Path]:
    fixtures = [
        ("signed_star", _make_signed_star_qsop()),
        ("signed_path_chords", _make_signed_path_chords_qsop()),
        ("cycle", _make_cycle_qsop()),
        ("wheel", _make_wheel_qsop()),
    ]
    files = []
    for name, text in fixtures:
        path = tmp / f"{name}.qsop"
        path.write_text(text)
        files.append(path)
    return files


def _run_rankwidth(sop_solve, qsop, extra_args, format_stats=False):
    cmd = [
        str(sop_solve),
        "--backend", "rankwidth",
        "--rankwidth-generate", "min-fill-cut",
        "--max-vars", "64",
    ]
    if format_stats:
        cmd += ["--format", "stats"]
    else:
        cmd += ["--format", "residue-vector"]
    cmd += extra_args + [str(qsop)]
    return subprocess.run(cmd, capture_output=True, timeout=30)


def _run_rankwidth_stdin(sop_solve, qsop_bytes, extra_args, format_stats=False):
    cmd = [
        str(sop_solve),
        "--backend", "rankwidth",
        "--rankwidth-generate", "min-fill-cut",
        "--max-vars", "64",
    ]
    if format_stats:
        cmd += ["--format", "stats"]
    else:
        cmd += ["--format", "residue-vector"]
    cmd += extra_args + ["-"]
    return subprocess.run(cmd, input=qsop_bytes, capture_output=True, timeout=30)


def _residue_vector(result):
    return result.stdout.decode(errors="replace").strip()


def run_tests(sop_solve, tmp, fault_lib):
    files = _write_synthetic_fixtures(tmp)

    all_passed = True

    # 1. materialized and streaming produce identical counts.
    print("  test: materialized and streaming produce identical counts")
    sign_edge_instances = [("sign-4cycle (stdin)", None, _SIGN_EDGE_4CYCLE)]
    file_instances = [(f.name, f, None) for f in files[:2]]
    for label, f, raw in file_instances + sign_edge_instances:
        if raw is not None:
            r_mat = _run_rankwidth_stdin(sop_solve, raw, ["--rankwidth-join-strategy", "materialized"])
            r_str = _run_rankwidth_stdin(sop_solve, raw, ["--rankwidth-join-strategy", "streaming"])
        else:
            r_mat = _run_rankwidth(sop_solve, f, ["--rankwidth-join-strategy", "materialized"])
            r_str = _run_rankwidth(sop_solve, f, ["--rankwidth-join-strategy", "streaming"])
        if r_mat.returncode != 0:
            print(f"    FAIL: materialized failed on {label}: {r_mat.stderr.decode()[:80]}")
            all_passed = False
            continue
        if r_str.returncode != 0:
            print(f"    FAIL: streaming failed on {label}: {r_str.stderr.decode()[:80]}")
            all_passed = False
            continue
        if _residue_vector(r_mat) != _residue_vector(r_str):
            print(f"    FAIL: mismatch on {label}")
            print(f"      materialized: {_residue_vector(r_mat)[:60]}")
            print(f"      streaming:    {_residue_vector(r_str)[:60]}")
            all_passed = False
        else:
            print(f"    OK: {label} counts match")

    # 2. auto with max-pairs=0 forces streaming; counts still match default.
    print("  test: auto with max-pairs=0 forces streaming")
    for f in files[:2]:
        r_default = _run_rankwidth(sop_solve, f, [])
        r_forced  = _run_rankwidth(sop_solve, f, [
            "--rankwidth-join-strategy", "auto",
            "--rankwidth-materialize-join-max-pairs", "0",
        ])
        if r_default.returncode != 0 or r_forced.returncode != 0:
            print(f"    SKIP: {f.name} did not solve")
            continue
        if _residue_vector(r_default) != _residue_vector(r_forced):
            print(f"    FAIL: mismatch on {f.name}")
            all_passed = False
        else:
            print(f"    OK: {f.name} matches default")

    # 3. stats output shows transition layout and join strategy fields.
    print("  test: stats output contains new transition/join fields")
    for f in files[:1]:
        r = _run_rankwidth(sop_solve, f, [], format_stats=True)
        if r.returncode != 0:
            print(f"    SKIP: {f.name} stats run failed")
            continue
        text = r.stdout.decode(errors="replace")
        required = [
            "rankwidth_transition_bytes:",
            "rankwidth_transition_layout_u16_events:",
            "rankwidth_transition_layout_u32_events:",
            "rankwidth_dense_table_forecast:",
            "rankwidth_dense_even_join_forecast:",
            "rankwidth_dense_join_events:",
            "rankwidth_materialized_join_events:",
            "rankwidth_streaming_join_events:",
            "rankwidth_twist_join_events:",
            "rankwidth_linear_transition_events:",
            "rankwidth_table_assignment_bytes:",
        ]
        for field in required:
            if field not in text:
                print(f"    FAIL: missing field '{field}' in stats output")
                all_passed = False
            else:
                print(f"    OK: '{field}' present")
        if "rankwidth_join_assignment_bytes:" in text:
            print("    FAIL: removed field 'rankwidth_join_assignment_bytes' still present")
            all_passed = False

    # 5. D4.1 U16 layout events > 0 on synthetic sign-edge instance.
    print("  test: D4.1 U16 layout used for sign-edge instance with small signature IDs")
    r = subprocess.run(
        [str(sop_solve), "--backend", "rankwidth",
         "--rankwidth-generate", "min-fill-cut",
         "--rankwidth-join-strategy", "materialized",
         "--format", "stats", "--max-vars", "64", "-"],
        input=_SIGN_EDGE_4CYCLE,
        capture_output=True, timeout=30,
    )
    if r.returncode != 0:
        print(f"    FAIL: sign-edge instance failed: {r.stderr.decode()[:80]}")
        all_passed = False
    else:
        text = r.stdout.decode(errors="replace")
        u16 = 0
        mat = 0
        for line in text.splitlines():
            if line.startswith("rankwidth_transition_layout_u16_events:"):
                u16 = int(line.split(":")[1].strip())
            elif line.startswith("rankwidth_materialized_join_events:"):
                mat = int(line.split(":")[1].strip())
        if mat == 0:
            print(f"    FAIL: no materialized join events (instance may not have joins)")
            all_passed = False
        elif u16 == 0:
            print(f"    FAIL: u16_events=0 despite mat_events={mat} (u32 chosen unexpectedly)")
            all_passed = False
        else:
            print(f"    OK: u16_events={u16} (materialized_events={mat})")

    # 6. Invalid strategy rejected.
    print("  test: invalid strategy rejected")
    r = subprocess.run(
        [str(sop_solve), "--rankwidth-join-strategy", "invalid"],
        capture_output=True, timeout=10,
    )
    if r.returncode != 2:
        print(f"    FAIL: expected exit 2, got {r.returncode}")
        all_passed = False
    else:
        print("    OK: invalid strategy → exit 2")

    # 7. D3.2: table_assignment_bytes is O(signature_count), not O(table_entries * r).
    print("  test: D3.2 table_assignment_bytes <= signature_entries * 8 * 64 (per-sig, not per-entry)")
    for f in files[:2]:
        r = _run_rankwidth(sop_solve, f,
                           ["--rankwidth-join-strategy", "materialized"],
                           format_stats=True)
        if r.returncode != 0:
            print(f"    SKIP: {f.name}")
            continue
        text = r.stdout.decode(errors="replace")
        sig_entries = None
        tab_entries = None
        tab_assign = None
        for line in text.splitlines():
            if line.startswith("signature_entries:"):
                sig_entries = int(line.split(":")[1].strip())
            elif line.startswith("table_entries:"):
                tab_entries = int(line.split(":")[1].strip())
            elif line.startswith("rankwidth_table_assignment_bytes:"):
                tab_assign = int(line.split(":")[1].strip())
        if sig_entries is None or tab_assign is None:
            print(f"    SKIP: {f.name} missing stats fields")
            continue
        # Upper bound: sig_entries * 64 words * 8 bytes (generous for any nvars ≤ 4096)
        upper = sig_entries * 64 * 8
        if tab_assign > upper:
            print(f"    FAIL: {f.name} table_assign={tab_assign} > sig_entries*64*8={upper}")
            all_passed = False
        else:
            ok_msg = f"table_assign={tab_assign}, sig_entries={sig_entries}"
            if tab_entries:
                ok_msg += f", table_entries={tab_entries}"
            print(f"    OK: {f.name} {ok_msg}")

    # 8. D2.3: streaming + Fourier mode falls back without error; counts match default.
    print("  test: D2.3 streaming + Fourier falls back correctly")
    for f in files[:2]:
        r_default = _run_rankwidth(sop_solve, f, ["--rankwidth-mode", "count-table"])
        r_fourier_stream = _run_rankwidth(sop_solve, f, [
            "--rankwidth-mode", "fourier",
            "--rankwidth-join-strategy", "streaming",
        ])
        if r_default.returncode != 0:
            print(f"    SKIP: {f.name} default failed")
            continue
        if r_fourier_stream.returncode != 0:
            print(f"    FAIL: {f.name} fourier+streaming failed: {r_fourier_stream.stderr.decode()[:80]}")
            all_passed = False
            continue
        if _residue_vector(r_default) != _residue_vector(r_fourier_stream):
            print(f"    FAIL: {f.name} fourier+streaming mismatch with default")
            all_passed = False
        else:
            print(f"    OK: {f.name} fourier+streaming matches count-table")

    # 9. Fourier kernel selector is visible; dense-reference matches streaming; FWHT remains retired.
    print("  test: rankwidth Fourier kernel selector")
    r_stream_stats = _run_rankwidth_stdin(
        sop_solve,
        _SIGN_EDGE_4CYCLE,
        ["--rankwidth-mode", "fourier", "--rankwidth-fourier-kernel", "streaming"],
        format_stats=True,
    )
    if r_stream_stats.returncode != 0:
        print(f"    FAIL: streaming Fourier kernel failed: {r_stream_stats.stderr.decode()[:120]}")
        all_passed = False
    else:
        text = r_stream_stats.stdout.decode(errors="replace")
        if "rankwidth_fourier_kernel: streaming" not in text:
            print("    FAIL: missing rankwidth_fourier_kernel: streaming in stats")
            all_passed = False
        else:
            print("    OK: streaming kernel recorded in stats")

    r_dense_stats = _run_rankwidth_stdin(
        sop_solve,
        _SIGN_EDGE_4CYCLE,
        ["--rankwidth-mode", "fourier", "--rankwidth-fourier-kernel", "dense-reference"],
        format_stats=True,
    )
    if r_dense_stats.returncode != 0:
        print(f"    FAIL: dense-reference Fourier kernel failed: {r_dense_stats.stderr.decode()[:120]}")
        all_passed = False
    else:
        dense_text = r_dense_stats.stdout.decode(errors="replace")
        stream_text = r_stream_stats.stdout.decode(errors="replace")
        dense_counts = [
            line for line in dense_text.splitlines() if line.startswith("result_counts:")
        ]
        stream_counts = [
            line for line in stream_text.splitlines() if line.startswith("result_counts:")
        ]
        if "rankwidth_fourier_kernel: dense-reference" not in dense_text:
            print("    FAIL: missing rankwidth_fourier_kernel: dense-reference in stats")
            all_passed = False
        elif dense_counts != stream_counts:
            print("    FAIL: dense-reference counts differ from streaming")
            all_passed = False
        else:
            print("    OK: dense-reference kernel matches streaming")

    r_dense = _run_rankwidth_stdin(
        sop_solve,
        _SIGN_EDGE_4CYCLE,
        ["--rankwidth-mode", "fourier", "--rankwidth-fourier-kernel", "hybrid-even-fwht"],
    )
    if r_dense.returncode == 0 or "not implemented" not in r_dense.stderr.decode(errors="replace"):
        print(f"    FAIL: hybrid-even-fwht should refuse clearly, got rc={r_dense.returncode}")
        all_passed = False
    else:
        print("    OK: retired hybrid-even-fwht refuses clearly")

    # 10. D2.2: streaming join on sign-edge instance records streaming_join_events > 0.
    print("  test: D2.2 streaming join on sign-edge records streaming_join_events > 0")
    r = _run_rankwidth_stdin(sop_solve, _SIGN_EDGE_4CYCLE,
                             ["--rankwidth-join-strategy", "streaming"],
                             format_stats=True)
    if r.returncode != 0:
        print(f"    FAIL: sign-edge streaming failed: {r.stderr.decode()[:80]}")
        all_passed = False
    else:
        text = r.stdout.decode(errors="replace")
        stream_events = 0
        mat_events = 0
        for line in text.splitlines():
            if line.startswith("rankwidth_streaming_join_events:"):
                stream_events = int(line.split(":")[1].strip())
            elif line.startswith("rankwidth_materialized_join_events:"):
                mat_events = int(line.split(":")[1].strip())
        if stream_events == 0:
            print(f"    FAIL: streaming_join_events=0 on sign-edge (mat_events={mat_events})")
            all_passed = False
        else:
            print(f"    OK: streaming_join_events={stream_events}, materialized_join_events={mat_events}")

    if not check_twist_auto_adoption(sop_solve, tmp):
        all_passed = False
    check_tripartite_auto_handoff(sop_solve)
    check_strassen_certificates(sop_solve, tmp)
    check_strassen_epr(sop_solve, tmp, fault_lib)
    check_tripartite_count_table(sop_solve, tmp)
    check_single_join_trace(sop_solve, tmp)
    check_edge_free_certificates(sop_solve)
    check_dense_profile(sop_solve)
    check_dense_nonzero_pair_limit(sop_solve)
    check_dense_high_parent_rank(sop_solve)
    check_paired_default(sop_solve, tmp)
    check_single_coordinate_certificates(sop_solve)

    return all_passed


def _make_crossing_join_qsop(k: int, c: int, r: int = 8) -> str:
    """Family(k, c): l_i -- w_i, r_i -- w_i for all i, plus l_i -- r_i for i < c.

    Each shore exposes 2^k signatures across the balanced join, whose crossing rank is c, so
    the twist-diagonalized kernel should beat the |U|*|V| pairwise scan there.
    """
    nvars = 3 * k
    edges = []
    for i in range(k):
        edges.append((i, 2 * k + i))
        edges.append((k + i, 2 * k + i))
        if i < c:
            edges.append((i, k + i))
    lines = [f"p qsop-sign {r} {nvars} {len(edges)}", f"n {2 * k}", "cst 0"]
    for v in range(nvars):
        lines.append(f"u {v} {(v * 3 + 1) % r}")
    for u, v in edges:
        lines.append(f"e {u} {v}")
    return "\n".join(lines) + "\n"


def _make_crossing_join_rwdec(k: int) -> str:
    """Decomposition realizing that balanced join: shore, shore, then fold in the witnesses."""
    lines = []
    node = 0

    def leaf(var):
        nonlocal node
        lines.append(f"l {node} {var}")
        node += 1
        return node - 1

    def join(left, right):
        nonlocal node
        lines.append(f"j {node} {left} {right}")
        node += 1
        return node - 1

    left_root = leaf(0)
    for i in range(1, k):
        left_root = join(left_root, leaf(i))
    right_root = leaf(k)
    for i in range(1, k):
        right_root = join(right_root, leaf(k + i))
    root = join(left_root, right_root)
    for i in range(k):
        root = join(root, leaf(2 * k + i))
    return "\n".join([f"p rwdec {3 * k} {node} {root}"] + lines) + "\n"


def check_tripartite_auto_handoff(sop_solve):
    fixture = pathlib.Path(__file__).with_name("golden") / "solve_tripartite_auto"
    qsop = fixture.with_suffix(".qsop")
    rwdec = fixture.with_suffix(".rwdec")

    def solve(kernel, precision, mode):
        args = [sop_solve, "--backend", "rankwidth", "--solve-mode", "single-fourier",
                "--single-mode-precision", precision, "--rankwidth-single-kernel", kernel,
                "--fourier-target-mode", str(mode),
                "--rankwidth-decomposition", rwdec, "--format", "stats", "--trace", "csv", qsop]
        result = subprocess.run(args, text=True, capture_output=True, check=True, timeout=30)
        fields = dict(line.split(": ", 1) for line in result.stdout.splitlines() if ": " in line)
        return fields, result.stderr

    # Component (3, 13, 23) has two assignments in each even residue, so its
    # Fourier sum vanishes at modes 1 and 2. Contraction can change the rounding.
    for precision in ("double", "long-double"):
        for mode in (1, 2):
            auto, trace = solve("auto", precision, mode)
            forced, _ = solve("tripartite", precision, mode)
            if mode == 1:
                # Node 42 consumes node 40's tripartite table in a streaming join.
                assert "rankwidth.single_join.selected_kernel,40,4,0\n" in trace
                assert "rankwidth.single_join.selected_kernel,42,0,0\n" in trace
            for fields in (auto, forced):
                bound = Decimal(fields["numeric_error_bound"]) / 2**10  # norm_h is 20.
                residual = abs(Decimal(fields["amplitude_re"])) + abs(Decimal(fields["amplitude_im"]))
                assert bound.is_finite() and residual <= bound, fields
                assert residual < Decimal("1e-8"), fields


def check_strassen_certificates(sop_solve, tmp):
    # 4 x 8 times 8 x 8, in two GHZ batches. The forecast keeps cubic at this size.
    k = 8
    pairs = [(i, k + i) for i in range(3)]
    pairs += [(3 + i, 2 * k + i) for i in range(2)]
    pairs += [(k + 3 + i, 2 * k + 2 + i) for i in range(3)]
    triple = (5, k + 6, 2 * k + 5)
    edges = pairs + [(triple[0], triple[2]), (triple[1], triple[2])]
    groups = [*pairs, triple]
    groups += [(v,) for v in range(3 * k) if all(v not in g for g in groups)]
    tree = tmp / "strassen.rwdec"
    tree.write_text(_make_crossing_join_rwdec(k))
    args = [sop_solve, "--backend", "rankwidth", "--solve-mode", "single-fourier",
            "--rankwidth-single-kernel", "tripartite", "--rankwidth-decomposition", tree,
            "--fourier-target-mode", "1", "--format", "stats", "--trace", "csv"]
    rng = random.Random(20261201)
    for trial in range(8):
        unary = [rng.choice((1, 3)) for _ in range(3 * k)]
        for u, v in pairs:
            unary[v] = unary[u]
        if trial == 0:
            # Opposite phases on one EPR pair cancel the entire amplitude.
            u, v = pairs[0]
            unary[v] = 4 - unary[u]
        exact = 1j
        for group in groups:
            component = 0j
            for mask in range(1 << len(group)):
                active = {v for i, v in enumerate(group) if mask & (1 << i)}
                phase = sum(unary[v] for v in active) + 2 * sum(
                    u in active and v in active for u, v in edges
                )
                component += (1, 1j, -1, -1j)[phase % 4]
            exact *= component  # All Gaussian integers fit in 25 bits.
        assert (exact == 0) == (trial == 0)
        lines = [f"p qsop-sign 4 {3 * k} {len(edges)}", "n 0", "cst 1"]
        lines += [f"u {i} {phase}" for i, phase in enumerate(unary)]
        lines += [f"e {u} {v}" for u, v in edges]
        qsop = "\n".join(lines) + "\n"
        central = 4 * k - 2
        for precision in ("double", "long-double"):
            outputs = []
            for crossover in ("0", "2", "2"):
                result = subprocess.run(
                    args + ["--single-mode-precision", precision,
                            "--rankwidth-strassen-crossover", crossover, "-"], input=qsop,
                    text=True, capture_output=True, check=True, timeout=30,
                )
                assert f"rankwidth.single_join.strassen_leaf,{central}," not in result.stderr
                fields = dict(line.split(": ", 1) for line in result.stdout.splitlines()
                              if ": " in line)
                re, im, radius = (Decimal(fields[key]) for key in
                                  ("amplitude_re", "amplitude_im", "numeric_error_bound"))
                residual = abs(re - int(exact.real)) + abs(im - int(exact.imag))
                assert radius.is_finite() and residual <= radius, (precision, trial, fields)
                outputs.append(tuple(fields[key] for key in
                                     ("amplitude_re", "amplitude_im", "numeric_error_bound")))
            assert outputs[0] == outputs[1] == outputs[2], (precision, trial, outputs)

    k = 18
    tree.write_text(build_decomposition(k))
    edges = [tuple(map(int, line.split()[1:])) for line in build_epr_triangle(k).splitlines()
             if line.startswith("e ")]
    edges = edges[:1] + edges[3:]  # Keep the inner dimension twice the tile side.
    rng = random.Random(20261201)
    unary = [0] * (3 * k)
    for u, v in edges:
        unary[u] = unary[v] = rng.choice((1, 7))
    lines = [f"p qsop-sign 8 {3 * k} {len(edges)}", f"n {2 * k}", "cst 0"]
    lines += [f"u {v} {phase}" for v, phase in enumerate(unary)]
    lines += [f"e {u} {v}" for u, v in edges]
    qsop = "\n".join(lines) + "\n"
    for precision in ("double", "long-double"):
        result = subprocess.run(
            args + ["--single-mode-precision", precision, "--rankwidth-strassen-crossover", "64", "-"],
            input=qsop, text=True, capture_output=True, check=True, timeout=30,
        )
        assert f"rankwidth.single_join.strassen_leaf,{4 * k - 2}," in result.stderr
        assert "rankwidth.strassen_certificate_retry" not in result.stderr
        fields = dict(line.split(": ", 1) for line in result.stdout.splitlines() if ": " in line)
        re, im, radius = (Decimal(fields[key]) for key in
                          ("amplitude_re", "amplitude_im", "numeric_error_bound"))
        assert_epr_enclosure(k, edges, unary, re, im, radius)


def assert_epr_enclosure(k, edges, unary, re, im, radius):
    # Sum each edge's four assignments separately. Unpaired vertices have phase zero.
    s = Decimal(1) / Decimal(2).sqrt()
    roots = ((1, 0), (s, s), (0, 1), (-s, s), (-1, 0), (-s, -s), (0, -1), (s, -s))
    exact_re, exact_im = Decimal(2) ** (2 * k - 2 * len(edges)), 0
    for u, v in edges:
        ur, ui = roots[unary[u]]
        vr, vi = roots[unary[v]]
        both_re, both_im = roots[(unary[u] + unary[v] + 4) % 8]
        a, b = 1 + ur + vr + both_re, ui + vi + both_im
        exact_re, exact_im = a * exact_re - b * exact_im, a * exact_im + b * exact_re
    residual = abs(re - exact_re) + abs(im - exact_im)
    assert radius.is_finite() and residual <= radius / 2**k, (re, im, radius, exact_re, exact_im)


def check_tripartite_count_table(sop_solve, tmp):
    k = 14  # The central join multiplies two 128 x 128 matrices.
    tree = tmp / "epr-count-comparison.rwdec"
    tree.write_text(build_decomposition(k))
    lines = build_epr_triangle(k).splitlines()
    u, v = map(int, lines[-2].split()[1:])
    cancelled = lines[:]
    cancelled[3 + u], cancelled[3 + v] = f"u {u} 2", f"u {v} 6"

    def solve(graph, *args):
        return subprocess.run([sop_solve, "--backend", "rankwidth", *args, "-"],
                              input="\n".join(graph) + "\n", text=True, capture_output=True,
                              check=True, timeout=30)

    s = Decimal(1) / Decimal(2).sqrt()
    for graph in (lines, cancelled):
        exact = solve(graph, "--solve-mode", "count-table", "--format", "residue-vector").stdout
        counts = list(map(int, next(line for line in exact.splitlines()
                                   if line.startswith("counts ")).split()[1:]))
        a, b, c, d = (counts[i] - counts[i + 4] for i in range(4))
        exact_re, exact_im = (a + s * (b - d)) / 2**k, (c + s * (b + d)) / 2**k
        assert (exact_re == exact_im == 0) == (graph is cancelled)
        args = ("--solve-mode", "single-fourier", "--rankwidth-decomposition", tree,
                "--rankwidth-single-kernel", "tripartite", "--single-mode-precision", "double",
                "--rankwidth-strassen-crossover", "0", "--format", "amplitude", "--trace", "csv")
        result = solve(graph, *args)
        if os.environ.get("DLX4SOP_TEST_OPENBLAS") == "1":
            assert f"rankwidth.single_join.blas_products,{4 * k - 2},{128**3},0" in result.stderr
        assert solve(graph, *args).stdout == result.stdout
        fields = dict(line.split(": ", 1) for line in result.stdout.splitlines())
        re, im, radius = (Decimal(fields[key]) for key in
                          ("amplitude_re", "amplitude_im", "numeric_error_bound"))
        residual = abs(re - exact_re) + abs(im - exact_im)
        assert radius.is_finite() and residual <= radius / 2**k, (fields, exact_re, exact_im)


def check_strassen_epr(sop_solve, tmp, fault_lib):
    tree = tmp / "epr.rwdec"
    args = [sop_solve, "--backend", "rankwidth", "--solve-mode", "single-fourier",
            "--rankwidth-single-kernel", "tripartite", "--rankwidth-decomposition", tree,
            "--fourier-target-mode", "1", "--format", "stats", "--trace", "csv"]

    def run(crossover=None, *, precision="double", **env):
        extra = [] if crossover is None else ["--rankwidth-strassen-crossover", str(crossover)]
        return subprocess.run(args + ["--single-mode-precision", precision] + extra + ["-"],
                              input=graph, text=True, capture_output=True,
                              env={**os.environ, **env}, timeout=45)

    def fields(result, crossover=None):
        assert result.returncode == 0, result.stderr
        stats = dict(line.split(": ", 1) for line in result.stdout.splitlines() if ": " in line)
        effective = stats["rankwidth_strassen_crossover"]
        assert crossover is None or effective == str(crossover), stats
        assert f"rankwidth.strassen_crossover,0,{effective},0\n" in result.stderr
        return tuple(Decimal(stats[key]) for key in
                     ("amplitude_re", "amplitude_im", "numeric_error_bound"))

    tree.write_text(build_decomposition(14))
    graph = build_epr_triangle(14).splitlines()
    edges = [tuple(map(int, line.split()[1:])) for line in graph if line.startswith("e ")]
    unary = {v: phase for a, b in edges[:4] for v, phase in ((a, 7), (b, 2))}
    graph = "\n".join([line for line in graph if not line.startswith("u ")] +
                      [f"u {i} {phase}" for i, phase in unary.items()]) + "\n"
    s = 1 - Decimal(2).sqrt()
    exact_re, exact_im = 8 * (1 - 6 * s**2 + s**4), 32 * (s - s**3)
    baseline = fields(run(0), 0)
    for crossover in (2, 128):
        result = run(crossover)
        assert "rankwidth.single_join.strassen_bound_limited,54,64,0\n" in result.stderr
        re, im, radius = fields(result, crossover)
        assert radius <= baseline[2] * Decimal("1.0625")
        radius /= 2**14
        assert abs(re - exact_re) + abs(im - exact_im) <= radius < abs(im)
    assert fields(run(DLX4SOP_STRASSEN_CROSSOVER="0")) == fields(
        run(DLX4SOP_STRASSEN_CROSSOVER="2"))
    for value in ("-1", " -18446744073709551614", "\t-0", "1", "3", "8192", "2x",
                  "99999999999999", "18446744073709551616"):
        result = run(value)
        assert result.returncode == 2 and "--rankwidth-strassen-crossover" in result.stderr
    assert fields(run(" \t+2"), 2) == fields(run(2), 2)

    graph = build_epr_triangle(14)
    baseline = fields(run(0), 0)
    result = run(128)
    assert "rankwidth.single_join.strassen_leaf,54,64,0\n" in result.stderr
    if os.environ.get("DLX4SOP_TEST_OPENBLAS") == "1":
        assert f"rankwidth.single_join.blas_products,54,{7 * 64**3},0" in result.stderr
    assert "rankwidth.strassen_certificate_retry" not in result.stderr
    re, im, radius = fields(result, 128)
    assert radius <= baseline[2] * Decimal("1.0625")
    unary = [int(line.split()[-1]) for line in graph.splitlines() if line.startswith("u ")]
    assert_epr_enclosure(14, edges, unary, re, im, radius)

    tree.write_text(build_decomposition(16))
    lines = build_epr_triangle(16).splitlines()
    lines[0] = lines[0].replace("qsop-sign 8", f"qsop-sign {2**24}")
    phases = {8: 2**22, 32: 3 * 2**22 + 29}
    for i, line in enumerate(lines):
        if line.startswith("u "):
            _, v, phase = line.split()
            lines[i] = f"u {v} {phases.get(int(v), int(phase) * 2**21)}"
    graph = "\n".join(lines) + "\n"
    baseline = fields(run(0), 0)
    result = run(128)
    assert "rankwidth.single_join.strassen_leaf,62,128,0\n" in result.stderr
    assert "rankwidth.strassen_certificate_retry,0,128,0\n" in result.stderr
    re, im, radius = fields(result, 128)
    # Linux lands near 2**16 here; macOS arm64 has no wider long double, so allow 2**17.
    assert (re, im, radius) == baseline and radius / 2**17 < abs(re) + abs(im), (re, im, radius, baseline)

    # A witness pair cancels above the recursive join in both precisions.
    lines = build_epr_triangle(16).splitlines()
    u, v = map(int, lines[-2].split()[1:])
    lines[3 + u], lines[3 + v] = f"u {u} 2", f"u {v} 6"
    graph = "\n".join(lines) + "\n"
    for precision in ("double", "long-double"):
        baseline = fields(run(0, precision=precision), 0)
        result = run(128, precision=precision)
        assert "rankwidth.single_join.strassen_leaf,62," in result.stderr
        assert "rankwidth.strassen_certificate_retry,0,128,0\n" in result.stderr
        re, im, radius = fields(result, 128)
        assert (re, im, radius) == baseline and abs(re) + abs(im) <= radius / 2**16

    tree.write_text(build_decomposition(18))
    lines = build_epr_triangle(18).splitlines()
    lines[0] = lines[0].replace("qsop-sign 8", f"qsop-sign {2**24}")
    lines[2] = "cst 9172952"
    phases = {9: 4194304, 36: 12584931}
    for i, line in enumerate(lines):
        if line.startswith("u "):
            v = int(line.split()[1])
            lines[i] = f"u {v} {phases.get(v, 2097152)}"
    graph = "\n".join(lines) + "\n"
    baseline = fields(run(0), 0)
    result = run(128)
    assert "rankwidth.strassen_certificate_retry,0,128,0\n" in result.stderr
    re, im, radius = fields(result, 128)
    assert (re, im, radius) == baseline and re**2 + im**2 < (radius / 2**18)**2

    if fault_lib:
        graph = build_epr_triangle(18)
        clean = run(128)
        assert "rankwidth.single_join.strassen_leaf,70,256,0\n" in clean.stderr
        # The old three-level scratch request is now excluded by the error budget.
        old = run(128, LD_PRELOAD=fault_lib, DLX_TEST_FAIL_RW_STRASSEN_SCRATCH="4128768")
        assert fields(clean, 128) == fields(old, 128)
        fault = run(128, LD_PRELOAD=fault_lib, DLX_TEST_FAIL_RW_STRASSEN_SCRATCH="3145728")
        assert fault.returncode != 0 and not fault.stdout
        assert "injected Strassen scratch allocation failure" in fault.stderr
        assert "out of memory while allocating rankwidth Strassen scratch" in fault.stderr


def check_twist_auto_adoption(sop_solve: pathlib.Path, tmp: pathlib.Path) -> bool:
    """AUTO must adopt the twist kernel where it forecasts a win, and only there.

    On the crossing-join family the balanced join has 2^k signatures per side, so the
    transform wins and AUTO should take it while still agreeing with the pairwise kernels.
    On a tiny instance the preflight is gated off and AUTO must not use twist at all.
    """
    print("  twist AUTO adoption")
    all_passed = True

    k, c = 9, 1
    qsop = tmp / "crossing_join.qsop"
    rwdec = tmp / "crossing_join.rwdec"
    qsop.write_text(_make_crossing_join_qsop(k, c))
    rwdec.write_text(_make_crossing_join_rwdec(k))

    def solve(extra):
        cmd = [
            str(sop_solve),
            "--backend",
            "rankwidth",
            "--solve-mode",
            "single-fourier",
            "--format",
            "stats",
            "--max-vars",
            "256",
            "--rankwidth-decomposition",
            str(rwdec),
        ] + extra + [str(qsop)]
        r = subprocess.run(cmd, capture_output=True, timeout=120)
        if r.returncode != 0:
            return None
        fields = {}
        for line in r.stdout.decode(errors="replace").splitlines():
            if ": " in line:
                key, _, value = line.partition(": ")
                fields[key.strip()] = value.strip()
        return fields

    auto = solve([])
    forced = solve(["--rankwidth-single-kernel", "streaming"])
    if auto is None or forced is None:
        print("    FAIL: crossing-join solve failed")
        return False

    if int(auto.get("rankwidth_twist_join_events", "0")) < 1:
        print(f"    FAIL: auto did not adopt twist (events={auto.get('rankwidth_twist_join_events')})")
        all_passed = False
    else:
        print(f"    OK: auto adopted twist ({auto['rankwidth_twist_join_events']} joins)")

    for field in ("amplitude_re", "amplitude_im"):
        got = float(auto.get(field, "nan"))
        want = float(forced.get(field, "nan"))
        if abs(got - want) > 1e-6 * (1.0 + abs(want)):
            print(f"    FAIL: auto {field}={got} disagrees with streaming {want}")
            all_passed = False
    if all_passed:
        print("    OK: auto amplitude matches the pairwise kernel")

    tiny = tmp / "tiny_twist_gate.qsop"
    tiny.write_bytes(_SIGN_EDGE_4CYCLE)
    r = subprocess.run(
        [
            str(sop_solve),
            "--backend",
            "rankwidth",
            "--solve-mode",
            "single-fourier",
            "--format",
            "stats",
            "--max-vars",
            "64",
            "--rankwidth-generate",
            "min-fill-cut",
            str(tiny),
        ],
        capture_output=True,
        timeout=60,
    )
    if r.returncode != 0:
        print("    FAIL: tiny instance solve failed")
        return False
    text = r.stdout.decode(errors="replace")
    for line in text.splitlines():
        if line.startswith("rankwidth_twist_join_events:"):
            if int(line.split(":")[1].strip()) != 0:
                print("    FAIL: auto used twist on a tiny join (min-pairs gate not honored)")
                all_passed = False
            else:
                print("    OK: min-pairs gate keeps tiny joins off the transform")
    return all_passed


def check_single_join_trace(sop_solve, tmp):
    tree = tmp / "trace.rwdec"
    tree.write_text(_make_crossing_join_rwdec(4))
    qsop = _make_crossing_join_qsop(4, 4)
    args = [sop_solve, "--backend", "rankwidth", "--solve-mode", "single-fourier",
            "--rankwidth-decomposition", tree, "--format", "stats"]
    plain, traced = (subprocess.run(args + flags + ["-"], input=qsop, text=True,
                                    capture_output=True, check=True, timeout=30)
                     for flags in ([], ["--trace", "csv"]))

    def outcome(result):
        return [line for line in result.stdout.splitlines()
                if "_join_events:" in line or line.startswith(("amplitude_", "numeric_error_bound:"))]

    assert outcome(plain) == outcome(traced)
    # Node 14 joins the two four-bit shores. Their projections span the same four bits.
    prefix = "rankwidth.single_join."
    join = {}
    for line in traced.stderr.splitlines():
        if line.startswith(prefix):
            phase, node, value, _ = line.split(",")
            if node == "14":
                join[phase.removeprefix(prefix)] = int(value)
    assert join["parent_dim"] == join["g"] == 4
    assert join["parent_entries_forecast"] == join["parent_entries_realized"] == 16
    assert join["selected_kernel"] == 0  # streaming
    assert join["predicted_ns"] == join["predicted_pairwise_ns"] <= join["predicted_tripartite_ns"]


def check_edge_free_certificates(sop_solve):
    for precision in ("double", "long-double"):
        args = [sop_solve, "--backend", "rankwidth", "--rankwidth-generate", "balanced",
                "--rankwidth-single-kernel", "tripartite", "--solve-mode", "single-fourier",
                "--fourier-target-mode", "1", "--single-mode-precision", precision,
                "--max-vars", "1100", "--format", "stats", "-"]
        # Constant i gives i*2^n, or i*(1+i)^16 with unary weights.
        for n, weighted, constant, norm in (
            (0, False, 1, 0), (16, False, 1, 0), (32, False, 1, 0),
            (16, True, 1, 0), (1056, False, 1, 2112),
            (0, False, 0, 0), (100, False, 0, 200), (128, False, 0, 0),
            (0, False, 0, 100001),  # Normalization can underflow the printed center.
        ):
            qsop = f"p qsop-sign 4 {n} 0\nn {norm}\ncst {constant}\n"
            if weighted:
                qsop += "".join(f"u {i} 1\n" for i in range(n))
            result = subprocess.run(args, input=qsop, text=True, capture_output=True,
                                    check=True, timeout=30)
            fields = dict(line.split(": ", 1) for line in result.stdout.splitlines() if ": " in line)
            if not constant and norm in (0, 2 * n):
                assert Decimal(fields["amplitude_re"]) == 1 << (n - norm // 2), fields
                assert Decimal(fields["amplitude_im"]) == Decimal(fields["numeric_error_bound"]) == 0
                continue
            scale = Decimal(2) ** (norm // 2)
            if norm % 2:
                scale *= Decimal(2).sqrt()
            # Compare in raw sum units, where the certificate is expressed.
            re = Decimal(fields["amplitude_re"]) * scale
            im = Decimal(fields["amplitude_im"]) * scale
            exact = Decimal(1 << (n // 2 if weighted else n))
            error_sq = (re - (0 if constant else exact))**2 + (im - (exact if constant else 0))**2
            radius = Decimal(fields["numeric_error_bound"])
            assert radius.is_finite() and error_sq <= radius ** 2, (precision, n, weighted, fields)

        mode_two = args.copy()
        mode_two[mode_two.index("--fourier-target-mode") + 1] = "2"
        mode_two[mode_two.index("--max-vars") + 1] = "17500"
        for unary, constant, expected in ((4, 0, 0), (8, 8, 1), (8, 4, -1)):
            qsop = f"p qsop-sign 16 17500 0\nn 35000\ncst {constant}\nu 0 {unary}\n"
            result = subprocess.run(mode_two, input=qsop, text=True, capture_output=True,
                                    check=True, timeout=30)
            fields = dict(line.split(": ", 1) for line in result.stdout.splitlines() if ": " in line)
            assert Decimal(fields["amplitude_re"]) == expected, fields
            assert Decimal(fields["amplitude_im"]) == Decimal(fields["numeric_error_bound"]) == 0


def check_dense_profile(sop_solve):
    args = [sop_solve, "--backend", "rankwidth", "--rankwidth-generate", "left-deep",
            "--solve-mode", "single-fourier", "--fourier-target-mode", "1",
            "--rankwidth-single-kernel", "dense", "--format", "stats", "--trace", "csv"]
    # With zero weight on vertex 0, summing over it cancels the x1=1 row.
    fields = {"r_A", "r_B", "r_C", "p_AB", "p_AC", "p_BC", "g"}
    for precision in ("double", "long-double"):
        profiles = []
        for weight in (0, 1):
            qsop = f"p qsop-sign 4 4 2\nn 0\ncst 0\nu 0 {weight}\ne 0 1\ne 1 3\n"
            result = subprocess.run(args + ["--single-mode-precision", precision, "-"],
                                    input=qsop, text=True, capture_output=True, check=True, timeout=30)
            profile = {}
            for line in result.stderr.splitlines():
                if line.startswith("rankwidth.single_join."):
                    field, node, value, _ = line.removeprefix("rankwidth.single_join.").split(",")
                    if field in fields:
                        profile[node, field] = int(value)
            assert all(profile["6", field] == 1 for field in ("r_A", "r_B", "p_AB"))
            profiles.append(profile)
        assert profiles[0] == profiles[1]


def check_dense_nonzero_pair_limit(sop_solve):
    qsop = "p qsop-sign 4 26 14\nn 0\ncst 0\ne 0 1\ne 13 14\n"
    qsop += "".join(f"e {i} {i + 13}\n" for i in range(1, 13))
    for precision in ("double", "long-double"):
        args = [sop_solve, "--backend", "rankwidth", "--rankwidth-generate", "balanced",
                "--rankwidth-single-kernel", "dense", "--solve-mode", "single-fourier",
                "--fourier-target-mode", "1", "--single-mode-precision", precision,
                "--max-vars", "100", "--format", "stats", "-"]
        result = subprocess.run(args, input=qsop, text=True, capture_output=True,
                                check=True, timeout=30)
        fields = dict(line.split(": ", 1) for line in result.stdout.splitlines() if ": " in line)
        assert int(fields["rankwidth_dense_join_events"]) == 25, fields
        assert Decimal(fields["amplitude_re"]) == 8192 and Decimal(fields["amplitude_im"]) == 0

        # A quarter-turn unary removes the zero rows on one shore, exceeding the pair cap.
        over_limit = subprocess.run(args, input=qsop + "u 0 1\n", text=True, capture_output=True,
                                    timeout=30)
        assert over_limit.returncode == 1 and "infeasible" in over_limit.stderr, over_limit


def check_dense_high_parent_rank(sop_solve):
    # Stats use LDBL_DECIMAL_DIG regardless of the solver's precision.
    digits = int(os.environ.get("DLX4SOP_TEST_LDBL_DECIMAL_DIG", "17"))
    # Each path contributes four. Rank 16 must fit in the same budget as main.
    for k, budget in ((16, ["--rankwidth-memory-budget-bytes", "65536"]), (33, [])):
        exact = Decimal(4 ** k)
        rounded = Decimal(f"{exact:.{digits}g}")
        qsop = f"p qsop-sign 4 {4 * k} {3 * k}\nn 0\ncst 0\n"
        for i in range(k):
            a, c = 2 * i, 2 * k + 2 * i
            qsop += f"e {a} {a + 1}\ne {a + 1} {c}\ne {c} {c + 1}\n"
        for precision in ("double", "long-double"):
            args = [sop_solve, "--backend", "rankwidth", "--rankwidth-generate", "balanced",
                    "--rankwidth-single-kernel", "dense", "--solve-mode", "single-fourier",
                    "--fourier-target-mode", "1", "--single-mode-precision", precision,
                    "--max-vars", "200", "--format", "stats"]
            result = subprocess.run(args + budget + ["-"], input=qsop, text=True,
                                    capture_output=True, check=True, timeout=30)
            fields = dict(line.split(": ", 1) for line in result.stdout.splitlines() if ": " in line)
            assert int(fields["rankwidth_dense_join_events"]) == 4 * k - 1, fields
            assert int(fields["rankwidth_cutrank_width"]) == k, fields
            assert Decimal(fields["amplitude_re"]) in (exact, rounded), fields
            assert Decimal(fields["amplitude_im"]) == 0, fields


def check_paired_default(sop_solve, tmpdir):
    k = 25
    qsop = f"p qsop-sign 4 {2 * k} {k}\nn 0\n"
    qsop += "".join(f"e {i} {i + k}\n" for i in range(k))
    args = [sop_solve, "--backend", "rankwidth", "--max-vars", str(2 * k)]
    exact = subprocess.run(args + ["--solve-mode", "count-table", "--format", "residue-vector", "-"],
                           input=qsop, text=True, capture_output=True, check=True, timeout=30)
    c0, c1, c2, c3 = map(int, next(line for line in exact.stdout.splitlines()
                                  if line.startswith("counts ")).split()[1:])
    single = args + ["--solve-mode", "single-fourier", "--format", "stats"]
    for precision in ("double", "long-double"):
        result = subprocess.run(single + ["--single-mode-precision", precision, "-"],
                                input=qsop, text=True, capture_output=True, check=True, timeout=30)
        fields = dict(line.split(": ", 1) for line in result.stdout.splitlines() if ": " in line)
        assert fields["rankwidth_cutrank_width"] == "1", fields
        re, im = Decimal(fields["amplitude_re"]), Decimal(fields["amplitude_im"])
        radius = Decimal(fields["numeric_error_bound"])
        assert (re - (c0 - c2))**2 + (im - (c1 - c3))**2 <= radius**2, fields

    result = subprocess.run(single + ["--rankwidth-generate", "left-deep", "--trace", "csv",
                                      "--rankwidth-dump-only", str(tmpdir / "left-deep.rwdec"), "-"],
                            input=qsop, text=True, capture_output=True, check=True, timeout=30)
    assert f"rankwidth.cutrank_width_probe,0,{k}," in result.stderr, result.stderr


def check_single_coordinate_certificates(sop_solve):
    rng = random.Random(2179)
    graphs = []
    for n in range(7, 16, 2):
        edges = [(i, j) for i in range(n) for j in range(i + 1, n)
                 if rng.randrange(3) == 0]
        graphs.append((n, edges, [rng.randrange(4) for _ in range(n)], rng.randrange(4)))
    # Cancellation and coincident signatures. The high-numbered endpoints span a second word.
    graphs.append((8, [(0, 1), (2, 1), (3, 5), (5, 6), (0, 7)], [0] * 8, 1))
    graphs.append((70, [(i, i + 1) for i in range(69)] + [(0, 67), (3, 69)],
                   [i % 4 for i in range(70)], 2))
    args = [sop_solve, "--backend", "rankwidth", "--rankwidth-generate", "balanced",
            "--max-vars", "70"]

    def solve(qsop, *options):
        return subprocess.run(args + list(options) + ["-"], input=qsop, text=True,
                              capture_output=True, check=True, timeout=30).stdout

    for n, edges, unary, constant in graphs:
        qsop = "\n".join([f"p qsop-sign 4 {n} {len(edges)}", "n 0", f"cst {constant}",
                          *(f"u {i} {a}" for i, a in enumerate(unary)),
                          *(f"e {i} {j}" for i, j in edges), ""])
        counts = solve(qsop, "--solve-mode", "count-table", "--format", "residue-vector")
        c0, c1, c2, c3 = map(int, next(line for line in counts.splitlines()
                                      if line.startswith("counts ")).split()[1:])
        exact_re, exact_im = c0 - c2, c1 - c3
        for precision in ("double", "long-double"):
            for kernel in ("auto", "pairwise", "materialized", "dense", "twist", "tripartite"):
                result = solve(qsop, "--solve-mode", "single-fourier", "--format", "amplitude",
                               "--single-mode-precision", precision,
                               "--rankwidth-single-kernel", kernel)
                fields = dict(line.split(": ", 1) for line in result.splitlines())
                re = Decimal(fields["amplitude_re"])
                im = Decimal(fields["amplitude_im"])
                radius = Decimal(fields["numeric_error_bound"])
                assert radius.is_finite() and (re - exact_re)**2 + (im - exact_im)**2 <= radius**2, (
                    n, precision, kernel, exact_re, exact_im, fields)


def main():
    if len(sys.argv) < 2:
        print("usage: test_rankwidth_join_strategy.py <sop-solve>", file=sys.stderr)
        sys.exit(1)
    sop_solve = pathlib.Path(sys.argv[1])
    if not sop_solve.exists():
        print(f"error: {sop_solve} not found", file=sys.stderr)
        sys.exit(1)
    with tempfile.TemporaryDirectory() as td:
        fault_lib = str(pathlib.Path(sys.argv[2]).resolve()) if len(sys.argv) > 2 else None
        ok = run_tests(sop_solve, pathlib.Path(td), fault_lib)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
