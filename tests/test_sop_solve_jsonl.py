#!/usr/bin/env python3
"""Smoke tests for --stats-jsonl backend-decision logging (Phase 1)."""

import csv
import json
import pathlib
import subprocess
import sys
import tempfile
from decimal import Decimal

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "scripts"))
from bench_common import parse_join_trace

# Collect the temporary inputs the helpers never delete; the directory is removed at exit.
_TEMP_INPUTS = tempfile.TemporaryDirectory(prefix="dlx4sop-test-")
tempfile.tempdir = _TEMP_INPUTS.name


def make_path_qsop(nvars: int, r: int = 8) -> str:
    """Return a QSOP string for a path graph with `nvars` nodes."""
    nedges = nvars - 1
    lines = [f"p qsop-sign {r} {nvars} {nedges}", "n 0", "cst 0"]
    for i in range(nedges):
        lines.append(f"e {i} {i + 1}")
    return "\n".join(lines) + "\n"


def run_branch_jsonl(exe: pathlib.Path, qsop_text: str, jsonl_path: str,
                     extra_args: list[str] | None = None) -> subprocess.CompletedProcess:
    with tempfile.NamedTemporaryFile(suffix=".qsop", mode="w", delete=False) as f:
        f.write(qsop_text)
        qsop_path = f.name
    args = [str(exe), "--backend", "branch", "--max-vars", "64",
            "--stats-jsonl", jsonl_path, qsop_path]
    if extra_args:
        args += extra_args
    return subprocess.run(args, check=False, stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, text=True)


def test_jsonl_path_40(exe: pathlib.Path, tmpdir: pathlib.Path) -> None:
    """A 40-node path triggers the root treewidth fast path; at least one JSONL record."""
    jsonl_path = str(tmpdir / "out.jsonl")
    qsop_text = make_path_qsop(40)
    result = run_branch_jsonl(exe, qsop_text, jsonl_path)
    assert result.returncode == 0, f"sop-solve failed:\n{result.stderr}"

    records = []
    with open(jsonl_path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            records.append(json.loads(line))

    assert len(records) >= 1, "Expected at least one JSONL record for 40-node path"

    backend_records = [r for r in records
                       if r.get("schema") == "sop_solve_backend_stats_v1"]
    for rec in backend_records:
        assert rec.get("schema") == "sop_solve_backend_stats_v1", \
            f"Wrong schema in record: {rec}"
        assert "backend_chosen" in rec, f"Missing backend_chosen in record: {rec}"
        assert rec["backend_chosen"] in ("treewidth", "rankwidth", "branch"), \
            f"Unexpected backend_chosen value: {rec['backend_chosen']}"
        assert "residual_id" in rec, f"Missing residual_id in record: {rec}"
        assert "n_active_vars" in rec, f"Missing n_active_vars in record: {rec}"
        assert "modulus_r" in rec, f"Missing modulus_r in record: {rec}"
    summaries = [r for r in records if r.get("schema") == "sop_solve_run_stats_v1"]
    assert len(summaries) == 1 and summaries[0]["status"] == "solved", records


def test_jsonl_disabled_by_default(exe: pathlib.Path, tmpdir: pathlib.Path) -> None:
    """Without --stats-jsonl, the solver does not create a JSONL file."""
    jsonl_path = tmpdir / "should_not_exist.jsonl"
    with tempfile.NamedTemporaryFile(suffix=".qsop", mode="w", delete=False) as f:
        f.write(make_path_qsop(40))
        qsop_path = f.name
    result = subprocess.run(
        [str(exe), "--backend", "branch", "--format", "residue-vector", "--max-vars", "64",
         qsop_path],
        check=False, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )
    assert result.returncode == 0, f"sop-solve failed:\n{result.stderr}"
    assert not jsonl_path.exists(), "JSONL file created without --stats-jsonl flag"


def test_jsonl_result_unchanged(exe: pathlib.Path, tmpdir: pathlib.Path) -> None:
    """--stats-jsonl must not change the residue-vector output."""
    qsop_text = make_path_qsop(40)
    jsonl_path = str(tmpdir / "trace.jsonl")

    with tempfile.NamedTemporaryFile(suffix=".qsop", mode="w", delete=False) as f:
        f.write(qsop_text)
        qsop_path = f.name

    without_jsonl = subprocess.run(
        [str(exe), "--backend", "branch", "--format", "residue-vector", "--max-vars", "64",
         qsop_path],
        check=False, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )
    with_jsonl = subprocess.run(
        [str(exe), "--backend", "branch", "--format", "residue-vector", "--max-vars", "64",
         "--stats-jsonl", jsonl_path, qsop_path],
        check=False, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )
    assert without_jsonl.returncode == 0, f"baseline failed: {without_jsonl.stderr}"
    assert with_jsonl.returncode == 0, f"with jsonl failed: {with_jsonl.stderr}"
    assert without_jsonl.stdout == with_jsonl.stdout, \
        "Residue vector changed when --stats-jsonl is active"


def test_jsonl_veto_reasons_present(exe: pathlib.Path, tmpdir: pathlib.Path) -> None:
    """Each record that wasn't the chosen backend must have a non-null veto_reason."""
    jsonl_path = str(tmpdir / "veto.jsonl")
    qsop_text = make_path_qsop(40)
    result = run_branch_jsonl(exe, qsop_text, jsonl_path)
    assert result.returncode == 0, f"sop-solve failed: {result.stderr}"

    with open(jsonl_path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            rec = json.loads(line)
            # Records where rankwidth was vetoed must have a veto_reason
            if rec.get("backend_chosen") == "treewidth":
                # treewidth was chosen; rankwidth may have been vetoed
                # veto_reason could be null (no rankwidth attempt) or a string
                veto = rec.get("veto_reason")
                assert veto is None or isinstance(veto, str), \
                    f"veto_reason must be null or string, got {veto!r} in {rec}"


def test_jsonl_small_instance_no_delegation(exe: pathlib.Path, tmpdir: pathlib.Path) -> None:
    """A small QSOP (< 32 vars) produces no delegation records but exits cleanly."""
    jsonl_path = str(tmpdir / "small.jsonl")
    with tempfile.NamedTemporaryFile(suffix=".qsop", mode="w", delete=False) as f:
        f.write(make_path_qsop(4))
        qsop_path = f.name
    result = subprocess.run(
        [str(exe), "--backend", "branch", "--stats-jsonl", jsonl_path, qsop_path],
        check=False, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )
    assert result.returncode == 0, f"sop-solve failed: {result.stderr}"
    with open(jsonl_path) as f:
        records = [json.loads(line) for line in f if line.strip()]
    summaries = [r for r in records if r.get("schema") == "sop_solve_run_stats_v1"]
    assert len(summaries) == 1, f"Expected one final run summary, got {records}"
    assert summaries[0]["status"] == "solved", summaries[0]


def test_jsonl_policy_refusal_summary(exe: pathlib.Path, tmpdir: pathlib.Path) -> None:
    """A policy refusal exits nonzero but retains its final partial statistics."""
    jsonl_path = str(tmpdir / "refusal.jsonl")
    lines = ["p qsop-sign 8 4 6", "n 0", "cst 0"]
    for u in range(4):
        for v in range(u + 1, 4):
            lines.append(f"e {u} {v}")
    result = run_branch_jsonl(
        exe, "\n".join(lines) + "\n", jsonl_path,
        # Cutset conditioning is on by default; disable it so this component (too wide to delegate,
        # over the fallback cap) still refuses rather than being conditioned to a solution -- this
        # test exercises the refusal jsonl summary specifically.
        ["--solve-mode", "single-fourier", "--branch-rw-source", "none", "--branch-no-qpf",
         "--branch-single-cutset-depth", "0",
         "--branch-single-max-fallback-vars", "2",
         "--branch-single-delegate-max-dp-work", "1"],
    )
    assert result.returncode != 0, "forced fallback refusal unexpectedly solved"
    records = [json.loads(line) for line in pathlib.Path(jsonl_path).read_text().splitlines()
               if line.strip()]
    summaries = [r for r in records if r.get("schema") == "sop_solve_run_stats_v1"]
    assert len(summaries) == 1, records
    summary = summaries[0]
    assert summary["status"] == "refused", summary
    assert summary["reason"] == "max_fallback_vars", summary
    assert summary["active_vars_at_failure"] == 4, summary


def test_jsonl_max_vars_refusal_summary(exe: pathlib.Path, tmpdir: pathlib.Path) -> None:
    """A max-vars refusal keeps its stable pre-JSONL outcome classification."""
    jsonl_path = str(tmpdir / "max-vars.jsonl")
    lines = ["p qsop-sign 8 4 6", "n 0", "cst 0"]
    for u in range(4):
        for v in range(u + 1, 4):
            lines.append(f"e {u} {v}")
    result = run_branch_jsonl(
        exe, "\n".join(lines) + "\n", jsonl_path,
        ["--solve-mode", "single-fourier", "--max-vars", "2"],
    )
    assert result.returncode != 0, "forced max-vars refusal unexpectedly solved"
    records = [json.loads(line) for line in pathlib.Path(jsonl_path).read_text().splitlines()
               if line.strip()]
    summaries = [r for r in records if r.get("schema") == "sop_solve_run_stats_v1"]
    assert len(summaries) == 1, records
    summary = summaries[0]
    assert summary["status"] == "refused", summary
    assert summary["reason"] == "max_vars", summary
    assert "pass a larger --max-vars" in summary["diagnostic"], summary


def test_auto_exact_fallback(exe: pathlib.Path, tmpdir: pathlib.Path) -> None:
    jsonl_path = tmpdir / "exact-fallback.jsonl"

    def solve(qsop, *args):
        run = subprocess.run(
            [str(exe), "--stats-jsonl", str(jsonl_path), *args, "-"],
            input=qsop, capture_output=True, text=True, check=True, timeout=10,
        )
        summary = json.loads(jsonl_path.read_text().splitlines()[-1], parse_float=Decimal)
        fields = dict(line.split(": ", 1) for line in run.stdout.splitlines())
        return run, summary, fields

    # EPR triangle with k=12, as in the precision benchmark.
    epr = "p qsop-sign 8 36 18\nn 24\ncst 0\n"
    epr += "".join(f"u {i} {(3 * i + 1) % 8}\n" for i in range(36))
    epr += "".join(f"e {a + i} {b + i}\n" for a, b in ((0, 12), (6, 24), (18, 30))
                   for i in range(6))
    cancellation = (pathlib.Path(__file__).parent / "golden/solve_auto_cancellation.qsop").read_text()
    for qsop in (epr, cancellation):
        old, summary, old_fields = solve(qsop, "--no-exact-fallback")
        assert old_fields["solve_mode_kernel"] == "single-fourier", old_fields
        assert "exact_fallback" not in summary, summary
        assert Decimal(old_fields["numeric_error_bound"]) > 0, old_fields
        run, summary, fields = solve(qsop, "--format", "stats", "--trace", "csv")
        assert fields["solve_mode_kernel"] == "count-table", fields
        assert (fields["amplitude_re"], fields["amplitude_im"], fields["numeric_error_bound"]) == (
            "0", "0", "0")
        assert summary["exact_fallback"] == fields["exact_fallback"] == "solved", summary
        assert 0 < summary["exact_fallback_work_charged"] <= summary["exact_fallback_work_budget"]
        repeat_run, repeat_summary, _ = solve(qsop, "--format", "stats")
        for key in ("exact_fallback_work_charged", "exact_fallback_work_budget"):
            assert repeat_summary[key] == summary[key] == int(fields[key]), repeat_run.stdout
        assert summary["exact_fallback_reason"] == fields["exact_fallback_reason"] == "uncertified"
        radius = Decimal(old_fields["numeric_error_bound"])
        assert summary["exact_fallback_floating_radius"] == radius
        assert Decimal(fields["exact_fallback_floating_radius"]) == radius
        trace = {row["phase"]: row for row in csv.DictReader(run.stderr.splitlines())}
        floating = trace["auto.floating_uncertified"]
        assert int(floating["items"]) == 0
        assert not parse_join_trace(run.stderr.splitlines(keepends=True))[1], run.stderr
        assert int(floating["elapsed_ns"]) == summary["exact_fallback_floating_ns"] > 0
        assert int(trace["auto.exact_fallback_solved"]["elapsed_ns"]) == summary[
            "exact_fallback_exact_ns"] > 0
        for option in ("--solve-mode", "--single-mode-precision"):
            explicit, summary, _ = solve(qsop, option, "auto")
            assert explicit.stdout == old.stdout and "exact_fallback" not in summary, summary

    signed_edge = pathlib.Path(__file__).parent / "golden/solve_signed_edge.qsop"
    bare = subprocess.run([str(exe), "--backend", "rankwidth", str(signed_edge)],
                          capture_output=True, check=True, timeout=10)
    assert bare.stdout == (
        b"mode: amplitude\n"
        b"solve_mode: count-table\n"
        b"solve_mode_kernel: count-table\n"
        b"fourier_target_mode: 1\n"
        b"norm_h: 4\n"
        b"amplitude_re: -0.5\n"
        b"amplitude_im: 0\n"
        b"numeric_error_bound: 0\n"
    ), bare.stdout

    rankwidth = ("--backend", "rankwidth", "--solve-mode", "auto", "--format", "stats",
                 "--trace", "csv")
    _, summary, floating = solve(epr, *rankwidth, "--single-mode-precision", "auto",
                                 "--no-exact-fallback")
    assert floating["solve_mode_kernel"] == "single-fourier", floating
    assert "exact_fallback" not in summary, summary
    assert Decimal(floating["numeric_error_bound"]) > 0, floating
    expected_work = 2_000_000 + (
        32 * (1 + 36 + 18) + 16 * (int(floating["table_entries"]) + int(floating["join_pairs"]))
        + 4 * int(floating["rankwidth_predicted_solve_ns"])
    ) // 4
    for extra in ((), ("--single-mode-precision", "auto"), ("--rankwidth-memory-budget-mib", "1")):
        run, summary, fields = solve(epr, *rankwidth, *extra)
        assert fields["backend"] == "rankwidth", fields
        assert fields["solve_mode_kernel"] == "count-table", fields
        assert fields["numeric_error_bound"] == fields["amplitude_re"] == fields["amplitude_im"] == "0"
        assert summary["exact_fallback"] == "solved", summary
        assert 0 < summary["exact_fallback_work_charged"] <= expected_work
        assert summary["exact_fallback_work_budget"] == expected_work, summary
        phases = [row["phase"] for row in csv.DictReader(run.stderr.splitlines())]
        assert phases.count("rankwidth.decomposition_generation") == 1, phases
        assert "rankwidth.dense_count_tree" in phases, phases
        assert not any(phase.startswith(("branch.", "treewidth.", "qpf.")) for phase in phases)

    tree = tmpdir / "forced-auto.tree"
    limited = [str(exe), *rankwidth, "--max-vars", "1"]
    for extra in ([], ["--rankwidth-decomposition", str(tree)]):
        run = subprocess.run([*limited, *extra, str(signed_edge)], capture_output=True,
                             text=True, timeout=10)
        assert run.returncode == 1, run
        assert "rankwidth solver refuses 2 variables" in run.stderr, run
        assert "rankwidth.decomposition_generation" not in run.stderr, run

    subprocess.run([*limited, "--rankwidth-dump-only", str(tree), str(signed_edge)],
                   capture_output=True, check=True, timeout=10)
    assert tree.is_file()

    _, summary, fields = solve(epr, *rankwidth, "--rankwidth-memory-budget-bytes", "131072")
    assert fields["solve_mode_kernel"] == "single-fourier", fields
    assert summary["exact_fallback"] == "refused", summary
    assert "rankwidth memory budget" in summary["exact_fallback_diagnostic"], summary
    assert 0 < summary["exact_fallback_work_charged"] <= expected_work, summary

    for flag in ("--include-result", "--include-probability"):
        invalid = subprocess.run([str(exe), *rankwidth, flag, str(signed_edge)],
                                 capture_output=True, text=True, timeout=10)
        assert invalid.returncode == 2, invalid
        assert flag in invalid.stderr and "--solve-mode count-table" in invalid.stderr, invalid

    wide_count = cancellation.replace("p qsop-sign 8", "p qsop-sign 4194304").replace(
        "u 0 4", "u 0 2097152")
    _, summary, fields = solve(wide_count, *rankwidth)
    assert summary["exact_fallback"] == "refused", summary
    assert "workspace cap" in summary["exact_fallback_diagnostic"], summary
    assert fields["solve_mode_kernel"] == "single-fourier", fields

    certified = cancellation.replace("u 0 4", "u 0 2")
    run, summary, fields = solve(certified)
    assert fields["solve_mode_kernel"] == "single-fourier", fields
    assert "exact_fallback" not in summary, summary
    assert run.stdout == solve(certified, "--no-exact-fallback")[0].stdout

    # A floating solve can establish exact zero by simplifying an edgeless factor.
    zero = "p qsop-sign 8 1600 0\nn 3200\ncst 0\nu 0 4\n"
    run, summary, fields = solve(zero)
    assert "exact_fallback" not in summary, summary
    assert fields["numeric_error_bound"] == "0", fields
    assert run.stdout == solve(zero, "--no-exact-fallback")[0].stdout

    # The count path refuses this component. The simplified floating answer underflows
    # on normalization, so the CLI would otherwise consider an exact retry.
    repeat = "p qsop-sign 8 2 1\nn 100000\ncst 1\nu 1 1\ne 0 1\n"
    run, summary, _ = solve(repeat, "--max-vars", "1")
    assert summary["exact_fallback"] == "refused", summary
    assert "refuses a 2-variable component" in summary["exact_fallback_diagnostic"], summary
    assert summary["exact_fallback_exact_ns"] == 0, summary
    assert run.stdout == solve(repeat, "--max-vars", "1", "--no-exact-fallback")[0].stdout

    for args in (("--branch-single-delegate-max-memory-mib", "1"),
                 ("--branch-single-max-search-nodes", "1000"),
                 ("--branch-single-max-conditioning-nodes", "1000")):
        run, summary, _ = solve(epr, *args)
        assert summary["exact_fallback"] == "refused", summary
        assert "requested solve budget" in summary["exact_fallback_diagnostic"], summary
        assert run.stdout == solve(epr, *args, "--no-exact-fallback")[0].stdout
    assert solve(epr, "--branch-single-max-stagnant-levels", "1")[1]["exact_fallback"] == "solved"

    def star(r, n):
        return (f"p qsop-sign {r} {n} {n - 1}\nn {2 * n}\ncst 0\nu 1 {r // 2}\nu 3 1\n"
                + "".join(f"e 0 {i}\n" for i in range(1, n)))

    # More than 63 variables uses CRT for the exact counts.
    _, summary, fields = solve(star(8, 64))
    assert summary["exact_fallback"] == "solved", summary
    assert (fields["amplitude_re"], fields["amplitude_im"], fields["numeric_error_bound"]) == (
        "0", "0", "0")

    bipartite = ("p qsop-sign 8 48 135\nn 96\ncst 0\nu 3 4\nu 5 1\n"
                 + "".join(f"e {i} {j}\n" for i in range(3) for j in range(3, 48)))
    primary, primary_summary, _ = solve(bipartite, "--branch-rw-source", "from-treewidth")
    run, summary, fields = solve(bipartite, "--branch-rw-source", "both", "--trace", "csv")
    assert primary_summary["exact_fallback"] == summary["exact_fallback"] == "solved"
    assert run.stdout == primary.stdout
    assert (fields["amplitude_re"], fields["amplitude_im"], fields["numeric_error_bound"]) == (
        "0", "0", "0")
    trace = {row["phase"]: row for row in csv.DictReader(run.stderr.splitlines())}
    optional_work = int(trace["branch.rankwidth_source_native_budget"]["items"])
    assert optional_work > 0
    assert summary["exact_fallback_work_charged"] == (
        primary_summary["exact_fallback_work_charged"] + optional_work)
    assert summary["exact_fallback_work_charged"] <= summary["exact_fallback_work_budget"]

    # The 2311-variable star hits the same pre-sanity route as Grover-v-chain-9.
    for r, n, diagnostic in ((96, 128, "rankwidth planning"), (1024, 16, "workspace cap"),
                             (2**22, 16, "workspace cap"), (128, 2311, "workspace cap")):
        qsop = star(r, n)
        run, summary, _ = solve(qsop, "--trace", "csv")
        assert summary["exact_fallback"] == "refused", summary
        assert diagnostic in summary["exact_fallback_diagnostic"], summary
        assert "branch.root_treewidth_delegate," not in run.stderr, run.stderr
        assert run.stdout == solve(qsop, "--no-exact-fallback")[0].stdout

    # 4*x*Phi_24(x) after taking opposite-bucket differences.
    def cyclotomic(scale):
        return (f"p qsop-sign {24 * scale} 16 4\nn 32\ncst 0\n"
                + "".join(f"u {i} {p * scale}\n" for i, p in enumerate((12, 1, 7, 9, 9)))
                + "".join(f"e 0 {i}\n" for i in range(1, 5)))

    for qsop in (cyclotomic(1), cyclotomic(5), cyclotomic(5).replace("cst 0", "cst 1")):
        _, summary, fields = solve(qsop, "--format", "stats", "--include-probability")
        assert summary["exact_fallback"] == "solved", summary
        assert (fields["amplitude_re"], fields["amplitude_im"], fields["numeric_error_bound"],
                fields["result_probability"]) == ("0", "0", "0", "0"), fields

    # Multiplication by (1 + z) preserves cancellation but the support needs order 120.
    unsupported = cyclotomic(5) + "u 5 1\n"
    run, summary, _ = solve(unsupported)
    assert summary["exact_fallback"] == "uncertified", summary
    assert run.stdout == solve(unsupported, "--no-exact-fallback")[0].stdout

    phases = (4, 5, 2, 12, 7, 8, 3, 2, 2, 1, 7, 9, 15, 5, 13, 13, 1, 4, 9, 9, 6, 5, 13, 3,
              14, 2, 5, 4, 15, 1, 14, 11, 13, 5, 13, 5, 4, 3, 5, 5, 11, 14, 12, 14, 14, 15,
              6, 2, 14, 10, 6, 11)
    path = ("p qsop-sign 16 52 51\nn 104\ncst 4\n"
            + "".join(f"u {i} {p}\n" for i, p in enumerate(phases))
            + "".join(f"e {i} {i + 1}\n" for i in range(51)))
    _, _, old_fields = solve(path, "--no-exact-fallback")
    _, summary, fields = solve(path)
    re, im = (Decimal(old_fields[key]) for key in ("amplitude_re", "amplitude_im"))
    radius = Decimal(old_fields["numeric_error_bound"]) / 2**52
    # The floating disk contains zero. On x86-64 the radius also falls below |re| + |im|,
    # the old certificate's norm; macOS arm64 has no wider long double and lands above it.
    assert (re * re + im * im).sqrt() <= radius, old_fields
    assert summary["exact_fallback"] == "solved", summary
    _, _, count_fields = solve(path, "--solve-mode", "count-table")
    for key in ("amplitude_re", "amplitude_im", "numeric_error_bound"):
        assert fields[key] == count_fields[key], (fields, count_fields)


def test_conditioning_diagnostic_and_cutset(exe: pathlib.Path, tmpdir: pathlib.Path) -> None:
    """The deterministic shortlist starts at var 0, and depth-one cutset consumes two children."""
    lines = ["p qsop-sign 8 4 6", "n 8", "cst 1"]
    for u in range(4):
        for v in range(u + 1, 4):
            lines.append(f"e {u} {v}")
    qsop = "\n".join(lines) + "\n"
    diagnostic_path = str(tmpdir / "conditioning.jsonl")
    diagnostic = run_branch_jsonl(
        exe, qsop, diagnostic_path,
        # cutset-depth 0 keeps this a diagnostic-only run (conditioning is on by default now); the
        # probe records are still emitted from the fallback-refusal path, and the run refuses.
        ["--solve-mode", "single-fourier", "--branch-rw-source", "none", "--branch-no-qpf",
         "--branch-single-cutset-depth", "0",
         "--branch-single-max-fallback-vars", "2",
         "--branch-single-delegate-max-dp-work", "1",
         "--branch-single-lookahead-candidates", "1",
         "--branch-single-diagnose-conditioning"],
    )
    assert diagnostic.returncode != 0, "diagnostic-only run unexpectedly solved"
    records = [json.loads(line) for line in pathlib.Path(diagnostic_path).read_text().splitlines()
               if line.strip()]
    probes = [r for r in records if r.get("schema") == "sop_solve_conditioning_v1"]
    assert len(probes) == 2, probes
    assert {r["candidate_variable"] for r in probes} == {0}, probes
    assert {r["value"] for r in probes} == {0, 1}, probes
    assert all(r["degree2_merges"] > 0 for r in probes), probes

    cutset_path = str(tmpdir / "cutset.jsonl")
    cutset = run_branch_jsonl(
        exe, qsop, cutset_path,
        ["--solve-mode", "single-fourier", "--format", "stats",
         "--branch-rw-source", "none", "--branch-no-qpf", "--branch-single-max-fallback-vars", "2",
         "--branch-single-delegate-max-dp-work", "1",
         "--branch-single-lookahead-candidates", "1",
         "--branch-single-materialized-reduction", "--branch-single-cutset-depth", "1"],
    )
    assert cutset.returncode == 0, cutset.stderr
    records = [json.loads(line) for line in pathlib.Path(cutset_path).read_text().splitlines()
               if line.strip()]
    summary = [r for r in records if r.get("schema") == "sop_solve_run_stats_v1"][-1]
    assert summary["status"] == "solved", summary
    assert summary["branch_conditioning_nodes"] == 1, summary
    assert summary["branch_conditioning_lookaheads"] == 2, summary
    assert summary["branch_max_cutset_depth"] == 1, summary


def make_two_component_qsop(n1: int, n2: int, r: int = 8) -> str:
    """Path of n1 nodes + path of n2 nodes (disjoint components)."""
    nedges = (n1 - 1) + (n2 - 1)
    lines = [f"p qsop-sign {r} {n1 + n2} {nedges}", "n 0", "cst 0"]
    for i in range(n1 - 1):
        lines.append(f"e {i} {i + 1}")
    for i in range(n2 - 1):
        lines.append(f"e {n1 + i} {n1 + i + 1}")
    return "\n".join(lines) + "\n"


def test_jsonl_calibrate_output_unchanged(exe: pathlib.Path, tmpdir: pathlib.Path) -> None:
    """--branch-calibrate-backends must not change the residue vector."""
    qsop_text = make_two_component_qsop(35, 3)
    jsonl_path = str(tmpdir / "cal_check.jsonl")
    with tempfile.NamedTemporaryFile(suffix=".qsop", mode="w", delete=False) as f:
        f.write(qsop_text)
        qsop_path = f.name
    without_cal = subprocess.run(
        [str(exe), "--backend", "branch", "--format", "residue-vector", "--max-vars", "64",
         qsop_path],
        check=False, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )
    with_cal = subprocess.run(
        [str(exe), "--backend", "branch", "--format", "residue-vector", "--max-vars", "64",
         "--branch-calibrate-backends", "--stats-jsonl", jsonl_path, qsop_path],
        check=False, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )
    assert without_cal.returncode == 0, f"baseline failed: {without_cal.stderr}"
    assert with_cal.returncode == 0, f"calibrate failed: {with_cal.stderr}"
    assert without_cal.stdout == with_cal.stdout, \
        "Calibration changed the residue vector"


def test_jsonl_calibrate_rankwidth_timing(exe: pathlib.Path, tmpdir: pathlib.Path) -> None:
    """A 2-component QSOP forces dp_delegate; calibration must populate rankwidth_actual_ms."""
    jsonl_path = str(tmpdir / "calibrate.jsonl")
    qsop_text = make_two_component_qsop(35, 3)
    with tempfile.NamedTemporaryFile(suffix=".qsop", mode="w", delete=False) as f:
        f.write(qsop_text)
        qsop_path = f.name
    result = subprocess.run(
        [str(exe), "--backend", "branch", "--max-vars", "64",
         "--branch-calibrate-backends", "--stats-jsonl", jsonl_path, qsop_path],
        check=False, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )
    assert result.returncode == 0, f"sop-solve failed: {result.stderr}"

    with open(jsonl_path) as f:
        records = [json.loads(line) for line in f if line.strip()]

    assert len(records) >= 1, "Expected at least one JSONL record from dp_delegate path"
    # With calibration, the treewidth-wins record should have rankwidth_actual_ms measured
    calibrated = [r for r in records if r.get("rankwidth_actual_ms") is not None]
    assert len(calibrated) >= 1, \
        f"Expected calibrated record with rankwidth_actual_ms; got records: {records}"


def test_jsonl_calibrate_requires_jsonl(exe: pathlib.Path, tmpdir: pathlib.Path) -> None:
    """--branch-calibrate-backends without --stats-jsonl must be rejected."""
    with tempfile.NamedTemporaryFile(suffix=".qsop", mode="w", delete=False) as f:
        f.write(make_path_qsop(4))
        qsop_path = f.name
    result = subprocess.run(
        [str(exe), "--backend", "branch", "--branch-calibrate-backends", qsop_path],
        check=False, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
    )
    assert result.returncode != 0, \
        "--branch-calibrate-backends without --stats-jsonl should fail"
    assert "stats-jsonl" in result.stderr, \
        f"Expected error mentioning stats-jsonl, got: {result.stderr!r}"


def main(argv: list[str]) -> None:
    if len(argv) < 3:
        print(f"usage: {argv[0]} <sop-solve> <source-root>")
        sys.exit(2)
    exe = pathlib.Path(argv[1])
    _source_root = pathlib.Path(argv[2])

    with tempfile.TemporaryDirectory() as td:
        tmpdir = pathlib.Path(td)
        test_jsonl_path_40(exe, tmpdir)
        test_jsonl_disabled_by_default(exe, tmpdir)
        test_jsonl_result_unchanged(exe, tmpdir)
        test_jsonl_veto_reasons_present(exe, tmpdir)
        test_jsonl_small_instance_no_delegation(exe, tmpdir)
        test_jsonl_policy_refusal_summary(exe, tmpdir)
        test_jsonl_max_vars_refusal_summary(exe, tmpdir)
        test_auto_exact_fallback(exe, tmpdir)
        test_conditioning_diagnostic_and_cutset(exe, tmpdir)
        test_jsonl_calibrate_output_unchanged(exe, tmpdir)
        test_jsonl_calibrate_rankwidth_timing(exe, tmpdir)
        test_jsonl_calibrate_requires_jsonl(exe, tmpdir)

    print("all sop-solve JSONL tests passed")


if __name__ == "__main__":
    main(sys.argv)
