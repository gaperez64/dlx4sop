#!/usr/bin/env python3
"""Compare single-Fourier kernels on GHZ, EPR triangle and twist join profiles."""

import argparse
import csv
import pathlib
import sys

from bench_common import (
    AMPLITUDE_FIELDS, COMPARISON_KERNELS, KERNEL_COUNTS, RANKWIDTH_SINGLE_ARGS, TRACE_FIELDS,
    plan_decomposition, run_traced_solver,
)


SOLVER_FIELDS = ["join_pairs", "decomposition_width", "max_signature_entries", "solve_mode_kernel"]
FIELDS = [
    "instance", "family", "k", "c", "nvars", "kernel", "outcome", "wall_s", "peak_rss_kib",
    "decomposition_search_ns",
] + AMPLITUDE_FIELDS + SOLVER_FIELDS + KERNEL_COUNTS + TRACE_FIELDS + ["message"]


def build_instance(k: int, c: int, modulus: int = 8) -> str:
    """Return QSOP text for Family(k, c). Variables: l_i = i, r_i = k + i, w_i = 2k + i."""
    edges = []
    for i in range(k):
        left, right, witness = i, k + i, 2 * k + i
        edges.append((left, witness))
        edges.append((right, witness))
        if i < c:
            edges.append((left, right))
    return qsop_text(k, edges, modulus)


def build_epr_triangle(k: int) -> str:
    half = k // 2
    edges = []
    for i in range(half):
        edges.extend(((i, k + i), (half + i, 2 * k + i), (k + half + i, 2 * k + half + i)))
    return qsop_text(k, edges, 8)


def qsop_text(k: int, edges: list[tuple[int, int]], modulus: int) -> str:
    nvars = 3 * k
    lines = [f"p qsop-sign {modulus} {nvars} {len(edges)}", f"n {2 * k}", "cst 0"]
    # Unary phases: an odd coefficient on every witness keeps mode 1 non-degenerate.
    for v in range(nvars):
        lines.append(f"u {v} {(v * 3 + 1) % modulus}")
    for u, v in edges:
        lines.append(f"e {u} {v}")
    return "\n".join(lines) + "\n"


def build_decomposition(k: int) -> str:
    """Explicit decomposition forcing the balanced k-vs-k join the family is designed around.

    Left shore l_1..l_k is contracted into one subtree, right shore r_1..r_k into another, and
    the two meet at a single join whose children each expose 2^k signatures; the witnesses
    w_1..w_k are then folded in one at a time above it. Left to its own devices the generator
    finds a cheaper tree that never realizes this join, which is exactly the shape the
    theorem is about.
    """
    nvars = 3 * k
    lines = []
    next_node = 0

    def leaf(var: int) -> int:
        nonlocal next_node
        node = next_node
        next_node += 1
        lines.append(f"l {node} {var}")
        return node

    def join(left: int, right: int) -> int:
        nonlocal next_node
        node = next_node
        next_node += 1
        lines.append(f"j {node} {left} {right}")
        return node

    left_root = leaf(0)
    for i in range(1, k):
        left_root = join(left_root, leaf(i))
    right_root = leaf(k)
    for i in range(1, k):
        right_root = join(right_root, leaf(k + i))
    root = join(left_root, right_root)
    for i in range(k):
        root = join(root, leaf(2 * k + i))
    header = f"p rwdec {nvars} {next_node} {root}"
    return "\n".join([header] + lines) + "\n"


def run_case(
    exe: pathlib.Path,
    path: pathlib.Path,
    kernel: str,
    timeout: float,
    decomposition: pathlib.Path,
) -> dict:
    cmd = [
        str(exe),
        *RANKWIDTH_SINGLE_ARGS,
        "--format",
        "stats",
        "--max-vars",
        "256",
        "--rankwidth-decomposition",
        str(decomposition),
        "--rankwidth-single-kernel",
        kernel,
        str(path),
    ]
    code, stats, result, diagnostic = run_traced_solver(cmd, timeout, path.parent)
    if code == 0:
        result.update(outcome="ok")
        result.update({key: stats[key] for key in SOLVER_FIELDS if key in stats})
    elif code == 124:
        result.update(outcome="timeout")
    else:
        result.update(outcome="error", message=diagnostic or f"exit status {code}")
    return result


def amplitudes_agree(left: dict, right: dict) -> bool:
    return close_enough(left["amplitude_re"], right["amplitude_re"]) and close_enough(
        left["amplitude_im"], right["amplitude_im"]
    )


def close_enough(left: str, right: str, tol: float = 1e-6) -> bool:
    try:
        return abs(float(left) - float(right)) <= tol * (1.0 + abs(float(left)))
    except (TypeError, ValueError):
        return False


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("solver", type=pathlib.Path)
    parser.add_argument("output", type=pathlib.Path)
    parser.add_argument("--kmin", type=int, default=3)
    parser.add_argument("--kmax", type=int, default=9)
    parser.add_argument("--crossings", default="1,2,4")
    parser.add_argument("--timeout", type=float, default=60.0)
    parser.add_argument("--kernels", default=",".join(COMPARISON_KERNELS))
    parser.add_argument(
        "--reference-kernel",
        default="pairwise",
        help="kernel whose amplitude every other kernel is checked against",
    )
    parser.add_argument("--workdir", type=pathlib.Path, default=None)
    parser.add_argument(
        "--generated-decomposition",
        action="store_true",
        help="generate one best decomposition per instance",
    )
    args = parser.parse_args()

    crossings = [int(x) for x in args.crossings.split(",") if x.strip()]
    kernels = [x for x in args.kernels.split(",") if x.strip()]
    if not 1 <= args.kmin <= args.kmax or not kernels or any(c < 0 for c in crossings):
        parser.error("use positive ranks, nonnegative crossings and at least one kernel")
    if not args.timeout > 0:
        parser.error("use a positive timeout")
    compare = len(set(kernels)) > 1
    if compare and args.reference_kernel not in kernels:
        parser.error("--kernels must include the reference kernel for amplitude comparisons")
    workdir = args.workdir or args.output.parent / "twist_bench_instances"
    workdir.mkdir(parents=True, exist_ok=True)

    row_count = 0
    mismatches = 0
    errors = 0
    unverified = 0
    checked = 0
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        for k in range(args.kmin, args.kmax + 1):
            instances = [("ghz", 0, build_instance(k, 0))]
            if k % 2 == 0:
                instances.append(("epr_triangle", k // 2, build_epr_triangle(k)))
            instances.extend(("twist", c, build_instance(k, c)) for c in crossings if c <= k)

            decomposition = None
            if not args.generated_decomposition:
                decomposition = workdir / f"k{k}.rwdec"
                decomposition.write_text(build_decomposition(k))
            for family, c, qsop in instances:
                stem = f"family_k{k}_c{c}" if family == "twist" else f"{family}_k{k}"
                path = workdir / f"{stem}.qsop"
                path.write_text(qsop)
                search_ns = ""
                if args.generated_decomposition:
                    decomposition = workdir / f"{stem}.rwdec"
                    code, _, measurements, diagnostic = plan_decomposition(
                        args.solver, path, decomposition, args.timeout, workdir
                    )
                    search_ns = measurements.get("decomposition_search_ns", "")
                solved = {}
                for kernel in kernels:
                    if args.generated_decomposition and code != 0:
                        result = dict(outcome="timeout" if code == 124 else "error",
                                      message=diagnostic or f"decomposition search exited with status {code}")
                    else:
                        result = run_case(args.solver, path, kernel, args.timeout, decomposition)
                    writer.writerow(dict(instance=stem, family=family, k=k, c=c, nvars=3 * k,
                                         kernel=kernel, decomposition_search_ns=search_ns, **result))
                    handle.flush()
                    row_count += 1
                    if result["outcome"] == "ok":
                        solved[kernel] = result
                    elif result["outcome"] == "error":
                        errors += 1
                        print(f"ERROR {stem} {kernel}: {result['message']}", file=sys.stderr)
                reference = solved.pop(args.reference_kernel, None)
                if reference is None:
                    unverified += len(solved)
                else:
                    for kernel, result in solved.items():
                        checked += 1
                        if not amplitudes_agree(result, reference):
                            mismatches += 1
                            print(f"MISMATCH {stem} {kernel} vs {args.reference_kernel}",
                                  file=sys.stderr)

    print(f"wrote {row_count} rows to {args.output}")
    if compare:
        print(f"checked {checked} amplitudes against {args.reference_kernel}")
    if unverified:
        print(f"{unverified} runs unverified against {args.reference_kernel}", file=sys.stderr)
    if compare and not checked:
        print("no amplitudes checked", file=sys.stderr)
    if mismatches or errors or (compare and not checked):
        print(f"{mismatches} amplitude mismatches, {errors} solver errors", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
