#!/usr/bin/env python3
"""Measure rank-decomposition generation and join forecasts on a QSOP corpus."""

import argparse
import csv
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=Path)
    parser.add_argument("corpus", type=Path)
    parser.add_argument("generators", nargs="+")
    parser.add_argument("--no-mem-limit", action="store_true",
                        help="run without the 5 GiB address-space cap")
    args = parser.parse_args()
    paths = sorted(args.corpus.glob("*.qsop"))
    if not paths:
        parser.error(f"no QSOP files in {args.corpus}")

    launcher = ["timeout", "20"]
    if not args.no_mem_limit:
        launcher += ["prlimit", "--as=5368709120", "--"]
    writer = csv.writer(sys.stdout)
    writer.writerow(["instance", "generator", "status", "width", "join_forecast_ns",
                     "generation_ns", "peak_forecast_bytes", "planner_candidates",
                     "tree_sha256", "diagnostic"])
    with tempfile.TemporaryDirectory(dir=".") as scratch:
        tree = Path(scratch) / "survey.tree"
        for generator in args.generators:
            for path in paths:
                result = subprocess.run(
                    [*launcher,
                     str(args.solver.resolve()), "--backend", "rankwidth", "--solve-mode",
                     "single-fourier", "--single-mode-precision", "double",
                     "--rankwidth-single-kernel", "tripartite", "--rankwidth-generate", generator,
                     "--trace", "csv", "--rankwidth-dump-only", str(tree), str(path)],
                    stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True,
                )
                trace = {row[0]: row[2:] for row in csv.reader(result.stderr.splitlines())
                         if len(row) == 4 and row[0].startswith("rankwidth.")}
                generation = trace.get("rankwidth.decomposition_generation", ("", ""))[1]
                if result.returncode:
                    status = "timeout" if result.returncode == 124 else "error"
                    diagnostic = next((line for line in result.stderr.splitlines()
                                       if "error:" in line), "")
                    writer.writerow([path.stem, generator, status, "", "", generation, "", "",
                                     "", diagnostic])
                else:
                    width = trace["rankwidth.cutrank_width_probe"][0]
                    join_ns = int(trace["rankwidth.single_predicted_join_ns"][0])
                    peak = trace["rankwidth.single_predicted_peak_bytes"][0]
                    candidates = trace["rankwidth.planner_candidates"][0]
                    status = "forecast-infeasible" if join_ns == 2**64 - 1 else "ok"
                    writer.writerow([path.stem, generator, status, width,
                                     join_ns if status == "ok" else "", generation, peak,
                                     candidates, hashlib.sha256(tree.read_bytes()).hexdigest(), ""])
                sys.stdout.flush()


if __name__ == "__main__":
    main()
