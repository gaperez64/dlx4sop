#!/usr/bin/env python3
"""Compare exact counts and certified amplitudes before and after relabelling."""

from decimal import Decimal, localcontext
from io import BytesIO
from pathlib import Path
import shlex
import subprocess
import sys
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
sys.path.insert(0, str(SCRIPTS))
from bench_common import parse_stats
from bench_twist_join import build_epr_triangle
from gen_rankwidth_families import graph_qsop, qaoa_edges, qaoa_qasm
from relabel_qsop import relabel


def run(command, data, context):
    result = subprocess.run(command, input=data, capture_output=True)
    assert result.returncode == 0, (context, shlex.join(command), result.stderr)
    return result.stdout


def cases(qasm2sop):
    golden = ROOT / "tests/golden"
    for name in ("sign_raw", "solve_single", "solve_sign_path", "solve_disconnected",
                 "solve_auto_cancellation"):
        yield name, (golden / (name + ".qsop")).read_bytes()
    yield "pins", (golden / "solve_sign_path.qsop").read_bytes() + b"f 0 1\nf 1 0\n"
    yield "EPR triangle", build_epr_triangle(6).encode()
    qasm = qaoa_qasm(4, qaoa_edges("grid", 2, 0), 2, "exact")
    yield "QAOA grid", run(
        [qasm2sop, "--input", "0000", "--output", "0000", "-"], qasm.encode(), "QAOA grid"
    )
    for seed in (2, 11):
        yield f"random graph {seed}", graph_qsop(10, qaoa_edges("dense", 10, seed)).encode()
    yield "empty", b"p qsop-sign 4 0 0\nn 1\ncst 1\n"


def normalizer(norm_h):
    return Decimal(2) ** (Decimal(norm_h) / 2)


def qsop_parameters(data):
    modulus, norm_h, constant = None, 0, 0
    for line in BytesIO(data):
        fields = line.split()
        if fields[:1] == [b"p"]:
            modulus = int(fields[2])
        elif fields[:1] == [b"n"]:
            norm_h = int(fields[1])
        elif fields[:1] == [b"cst"]:
            constant = int(fields[1])
    return modulus, norm_h, constant % modulus


def exact_amplitude(output, modulus, norm_h):
    header, norm, counts = output.decode().splitlines()
    assert modulus in (2, 4, 8), modulus
    assert header == f"p qsop-result {modulus}" and norm == f"n {norm_h}", output
    scale = normalizer(norm_h)
    # Lift the counts to eighth roots and cancel opposite residues as integers.
    residues = [0] * 8
    residues[::8 // modulus] = map(int, counts.split()[1:])
    a, b, c, d, e, f, g, h = residues
    diagonal = Decimal("0.5").sqrt()
    return ((a - e + (b - d - f + h) * diagonal) / scale,
            (c - g + (b + d - f - h) * diagonal) / scale)


def distance_squared(a, b):
    return (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2


def check_amplitudes(command, name, variants, exact, norm_h, expected_kernel=None, *, reference=None):
    scale = normalizer(norm_h)
    original = None
    for variant, instance in variants:
        context = (name, variant, shlex.join(command))
        stats = parse_stats(run(command, instance, context).decode())
        if expected_kernel is not None:
            assert stats["solve_mode_kernel"] == expected_kernel, (context, expected_kernel, stats)
        if reference is not None and stats["solve_mode_kernel"] == "count-table":
            result = (f"p qsop-result {stats['result_modulus']}\n"
                      f"n {stats['result_norm_h']}\n"
                      f"counts {stats['result_counts']}\n").encode()
            assert result == reference, (context, "count-table result differs from reference",
                                         reference, result)
            if "amplitude_re" not in stats:
                continue
        assert int(stats["norm_h"]) == norm_h, (
            context, "norm_h differs from input", norm_h, stats["norm_h"]
        )
        # The CLI normalizes the center and prints the error bound in raw sum units.
        actual = (Decimal(stats["amplitude_re"]), Decimal(stats["amplitude_im"]),
                  Decimal(stats["numeric_error_bound"]) / scale)
        assert all(value.is_finite() for value in actual) and actual[2] >= 0, (
            context, "uncertified amplitude disk", actual
        )
        if expected_kernel is not None:
            assert (actual[2] > 0) == (expected_kernel == "single-fourier"), (context, actual)
        assert distance_squared(actual, exact) <= actual[2] ** 2, (
            context, "exact amplitude outside disk", exact, actual
        )
        if original is None:
            original = actual
        else:
            assert distance_squared(actual, original) <= (actual[2] + original[2]) ** 2, (
                context, "disjoint disks", original, actual
            )


def test_broken_output():
    template = b"amplitude_re: %s\namplitude_im: 0\nnumeric_error_bound: %s\nnorm_h: %d\n"
    exact = (Decimal("0.5625"), Decimal(0))
    norm_h = 12
    radius = b"4.064e-11"
    shifted = b"0.5625000000304647603384"
    certified = template % (b"0.5625", radius, norm_h)
    variants = [("original", b""), ("seed 1", b"")]
    broken_outputs = [
        (template % (b"42", bad_radius, norm_h), "uncertified amplitude disk")
        for bad_radius in (b"inf", b"NaN", b"-1")
    ]
    broken_outputs.extend([
        (template % (shifted, radius, 0), "norm_h differs from input"),
        (template % (shifted, radius, norm_h), "exact amplitude outside disk"),
    ])
    for broken, reason in broken_outputs:
        for outputs in ([broken, certified], [certified, broken]):
            with patch.object(sys.modules[__name__], "run", side_effect=outputs):
                try:
                    check_amplitudes(["sop-solve"], "fake output", variants, exact, norm_h)
                except AssertionError as error:
                    assert error.args[0][1] == reason, error
                else:
                    raise AssertionError(f"accepted broken output {broken!r}")


def test_preserve_formatting():
    header = b"c formatting test\r\n p\tqsop-sign 8 2 1\r\n"
    spacing = b" " * 4096
    data = header + b"\tu  0" + spacing + b"1 \r\n e 0\t1\nf\t1 1  "
    expected = header + b"\tu  1" + spacing + b"1 \r\n e 1\t0\nf\t0 1  "
    assert relabel(data, 1) == expected

    identity = b"p qsop-sign 8 1 0\r\nu  +000" + spacing + b"1  "
    assert relabel(identity, 1) == identity


def test_padded_ids(solver):
    zeros = b"0" * 4301
    header = b"p qsop-sign 8 +" + zeros + b"2 1\n"
    data = header + b"u +" + zeros + b" 1\ne " + zeros + b" +" + zeros + b"1\n"
    expected = header + b"u +" + zeros[:-1] + b"1 1\ne " + zeros[:-1] + b"1 +" + zeros + b"0\n"
    command = [sys.executable, str(SCRIPTS / "relabel_qsop.py"), "--seed", "1", "-"]
    renamed = run(command, data, "padded IDs")
    assert renamed == expected
    count = [solver, "--format", "residue-vector", "--solve-mode", "count-table", "-"]
    assert run(count, data, "padded IDs") == run(count, renamed, "relabelled padded IDs")


def test_large_ids():
    header = b"p qsop-sign 8 4294967295 1\n"
    renamed = relabel(header + b"u 4294967294 1\ne 2 4294967294\n", 1)
    first, unary, edge = renamed.splitlines()
    u, v = map(int, edge.split()[1:])
    assert first + b"\n" == header
    assert int(unary.split()[1]) == v
    assert 0 <= u < 2**32 - 1 and 0 <= v < 2**32 - 1 and u != v
    assert (u, v) != (2, 4294967294)


def check(solver, name, data):
    variants = [("original", data)] + [(f"seed {seed}", relabel(data, seed)) for seed in (1, 2, 3)]
    if name == "EPR triangle":
        assert len({instance for _, instance in variants}) == len(variants), name

    residue = ["--format", "residue-vector"]
    reference = run([solver, *residue, "--backend", "branch", "--solve-mode", "count-table", "-"],
                    data, name)
    modulus, norm_h, constant = qsop_parameters(data)
    exact = exact_amplitude(reference, modulus, norm_h)
    for variant, instance in variants[1:]:
        _, _, variant_constant = qsop_parameters(instance)
        assert variant_constant == constant, (name, variant, "constant differs from original")

    expected_kernel = "count-table" if name == "solve_auto_cancellation" else None
    check_amplitudes([solver, "--format", "stats", "--include-result", "-"], name, variants,
                     exact, norm_h, expected_kernel, reference=reference)
    for backend in ("branch", "rankwidth", "treewidth", "qpf"):
        modes = ("count-table",) if backend == "qpf" else ("count-table", "fourier")
        for mode in modes:
            command = [solver, *residue, "--backend", backend, "--solve-mode", mode, "-"]
            inputs = variants[1:] if (backend, mode) == ("branch", "count-table") else variants
            for variant, instance in inputs:
                actual = run(command, instance, (name, variant))
                assert actual == reference, (name, variant, shlex.join(command), reference, actual)

    options = [["--backend", "branch", "--solve-mode", "single-fourier",
                "--single-mode-precision", "long-double",
                "--branch-single-fourier-fallback", "delegate-only"]]
    for backend in ("branch", "rankwidth", "treewidth", "qpf"):
        single = ["--backend", backend, "--solve-mode", "single-fourier"]
        if backend in ("rankwidth", "treewidth"):
            for precision in ("double", "long-double"):
                options.append([*single, "--single-mode-precision", precision])
                if backend == "rankwidth":
                    options.append([*options[-1], "--rankwidth-generate", "left-deep"])
        else:
            options.append(single)
    if name == "solve_auto_cancellation":
        check_amplitudes([solver, "--solve-mode", "auto", "-"], name, variants, exact, norm_h,
                         "single-fourier")
    for flags in options:
        check_amplitudes([solver, *flags, "-"], name, variants, exact, norm_h)


def test_reference_metadata():
    data = b"p qsop-sign 8 2 0\nn 4\n"
    output = b"p qsop-result 8\nn 0\ncounts 4 0 0 0 0 0 0 0\n"
    with patch.object(sys.modules[__name__], "run", return_value=output):
        try:
            check("sop-solve", "fake reference", data)
        except AssertionError as error:
            assert error.args == (output,), error
        else:
            raise AssertionError("accepted a reference with normalization that differs from input")


def test_auto_changed_constant(solver):
    name = "solve_auto_cancellation"
    data = (ROOT / "tests/golden" / (name + ".qsop")).read_bytes()
    default_auto = [solver, "--format", "stats", "--include-result", "-"]
    solve = run

    def change_constant(command, instance, context):
        if command == default_auto and context[1] == "seed 1":
            instance = instance.replace(b"\ncst 0\n", b"\ncst 1\n")
        return solve(command, instance, context)

    with patch.object(sys.modules[__name__], "run", side_effect=change_constant):
        try:
            check(solver, name, data)
        except AssertionError as error:
            assert error.args[0][0][:2] == (name, "seed 1"), error
            assert error.args[0][1] == "count-table result differs from reference", error
        else:
            raise AssertionError("accepted a changed constant in the default auto result")


if __name__ == "__main__":
    test_preserve_formatting()
    test_padded_ids(sys.argv[1])
    test_large_ids()
    with localcontext() as context:
        context.prec = 70
        test_broken_output()
        test_reference_metadata()
        test_auto_changed_constant(sys.argv[1])
        for name, data in cases(sys.argv[2]):
            check(sys.argv[1], name, data)
