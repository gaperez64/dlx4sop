#!/usr/bin/env python3
"""Check relabelling benchmark refusals and launcher errors."""

import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def main(solver):
    script = Path(__file__).resolve().parents[1] / "scripts" / "bench_relabel.py"
    uncapped = ("--mem-max-gib", "0") if os.environ.get("DLX4SOP_TEST_ASAN") == "1" else ()
    with tempfile.TemporaryDirectory(prefix="bench-relabel-") as directory:
        workdir = Path(directory)
        path = workdir / "exceeds.qsop"
        command = [str(script), "--workdir", directory,
                   "--mode", "rankwidth-count", "--seeds", "1"]

        def run(build, *flags, python=(), input_path=path):
            return subprocess.run(
                [sys.executable, *python, *command, "--build", str(build), *flags, str(input_path)],
                capture_output=True, text=True, timeout=10, env=dict(os.environ, PATH=""),
            )

        def expect_failure(result, *messages):
            assert result.returncode != 0 and not result.stdout, result
            assert all(message in result.stderr for message in messages), result

        for filename in (b"exceeds.qsop", b"exceeds\rname.qsop", b"exceeds\xffname.qsop"):
            input_path = workdir / os.fsdecode(filename)
            input_path.write_text("p qsop-sign 4294967296 1 0\nu 0 1\n")
            result = run(solver.parent, *uncapped, input_path=input_path)
            assert result.returncode == 0, result
            row = json.loads(result.stdout)
            assert not row["outcome_changes"], row
            assert row["original"]["outcome"] == row["relabelled"][0]["outcome"] == "error:other", row
            diagnostic_path = os.fsencode(input_path.resolve()).decode(errors="replace")
            assert f"error: {diagnostic_path}:" in row["original"]["diagnostic"], row
            assert "refuses modulus" in row["original"]["diagnostic"], row

        for invalid in ("1e-10", "1e-324", "nan", "inf", "1e308"):
            expect_failure(run(solver.parent, "--mem-max-gib", invalid),
                           "--mem-max-gib", "at least one byte")

        path.write_text("p qsop-sign 8 2 1\ne 0 1\n")
        for invalid in ("-1", "4294967296"):
            expect_failure(run(solver.parent, "--count-max-vars", invalid),
                           "--count-max-vars", "nonnegative uint32")
        result = run(solver.parent, *uncapped, "--count-max-vars", "4294967295")
        assert result.returncode == 0, result
        row = json.loads(result.stdout)
        assert row["original"]["outcome"] == row["relabelled"][0]["outcome"] == "solved", row
        assert row["original"]["kernel"] == row["relabelled"][0]["kernel"] == "count-table", row

        fail_setrlimit = """
import os
import resource
import runpy
import sys

def fail(*args):
    raise OSError("address-space limits disabled")

resource.setrlimit = fail
sys.argv = sys.argv[1:]
sys.path.insert(0, os.path.dirname(sys.argv[0]))
runpy.run_path(sys.argv[0], run_name="__main__")
"""
        expect_failure(run(solver.parent, python=("-c", fail_setrlimit)),
                       "cannot apply the address-space cap", "--version")

        build = workdir / "fake-build"
        build.mkdir()
        launcher = build / "sop-solve"
        expect_failure(run(build), "sop-solve not found")
        launcher.symlink_to("/bin/true")
        expect_failure(run(build), "without solver stats")
        launcher.unlink()
        launcher.write_text("#!/bin/sh\nexit 0\n")
        launcher.chmod(0o644)
        expect_failure(run(build), "sop-solve is not executable")

        launcher.chmod(0o755)
        launcher.write_text(f"#!{build / 'missing-interpreter'}\n")
        expect_failure(run(build), "cannot launch", "sop-solve")
        launcher.write_text("#!/bin/sh\necho 'startup failed' >&2\nexit 1\n")
        expect_failure(run(build), "--version", "address-space cap", "startup failed")

        startup_ok = '#!/bin/sh\nif [ "$1" = --version ]; then exit 0; fi\n'
        for code in (125, 126, 127):
            launcher.write_text(startup_ok + f"echo 'broken launcher' >&2\nexit {code}\n")
            expect_failure(run(build), f"exit {code}", "broken launcher")

        launcher.write_text(startup_ok + "echo 'error: unknown option --format' >&2\nexit 2\n")
        expect_failure(run(build), "rejected the solver invocation", "exit 2", "unknown option")

        launcher.write_text(startup_ok + "exec /bin/sleep 5\n")
        result = run(build, "--timeout", "0.1")
        assert result.returncode == 0, result
        row = json.loads(result.stdout)
        assert row["original"]["outcome"] == row["relabelled"][0]["outcome"] == "timeout", row


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())
