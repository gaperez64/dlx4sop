#!/usr/bin/env python3
"""Freeze rank-width benchmark instances and their import manifest."""

import argparse
import hashlib
from itertools import combinations, product
import json
from pathlib import Path
import random

import build_external_qasm_manifest as qasm_tools
from bench_common import import_qsop


def graph_qsop(nvars, edges):
    edges = list(edges)
    lines = [f"p qsop-sign 8 {nvars} {len(edges)}", f"n {2 * nvars}", "cst 0"]
    lines.extend(f"u {v} 1" for v in range(nvars))
    lines.extend(f"e {u} {v}" for u, v in edges)
    return "\n".join(lines) + "\n"


def binary_tree(h, s, preorder=False):
    nodes = range(2 ** (h + 1) - 1)
    order = sorted(nodes, key=lambda i: bin(i + 1)) if preorder else nodes
    cliques = {node: range(i * s, (i + 1) * s) for i, node in enumerate(order)}
    edges = [edge for clique in cliques.values() for edge in combinations(clique, 2)]
    for i in range(1, len(cliques)):
        edges.extend(product(cliques[(i - 1) // 2], cliques[i]))
    return len(cliques) * s, edges


def qaoa_edges(graph, size, seed):
    if graph == "grid":
        return [
            (i * size + j, i * size + j + step)
            for i, j in product(range(size), repeat=2)
            for step, fits in ((1, j + 1 < size), (size, i + 1 < size))
            if fits
        ]
    if graph == "complete":
        return list(combinations(range(size), 2))
    rng = random.Random(seed)
    if graph == "dense":
        return [(u, v) for u, v in combinations(range(size), 2) if rng.random() < 0.5]
    stubs = list(range(size)) * 3
    while True:
        rng.shuffle(stubs)
        edges = {tuple(sorted(pair)) for pair in zip(stubs[::2], stubs[1::2])}
        if len(edges) == len(stubs) // 2 and all(u != v for u, v in edges):
            return sorted(edges)


def qaoa_qasm(nvars, edges, depth, track):
    # RZZ(pi/2) gives sign edges. RX(pi/2) and the global RZZ phases fit modulus 8.
    angles = ("pi/2", "-pi/2") if track == "exact" else ("0.731", "-0.409")
    mixers = ("pi/2", "-pi/2") if track == "exact" else ("0.313", "0.227")
    lines = ["OPENQASM 2.0;", 'include "qelib1.inc";', f"qreg q[{nvars}];"]
    lines.extend(f"h q[{v}];" for v in range(nvars))
    for k in range(depth):
        lines.extend(f"rzz({angles[k]}) q[{u}],q[{v}];" for u, v in edges)
        lines.extend(f"t q[{v}];" for v in range(nvars))
        lines.extend(f"rx({mixers[k]}) q[{v}];" for v in range(nvars))
    return "\n".join(lines) + "\n"


def mqt_circuits(dataset):
    patterns = ("graphstate_*", "qaoa_*", "portfolioqaoa_*")
    for path in sorted(path for pattern in patterns for path in dataset.glob(pattern + ".qasm")):
        family, _, size = path.stem.rsplit("_", 2)
        family = family.split("_", 1)[0]
        lines = path.read_text().splitlines()
        # The QASM exports end in readout instructions, which the gauntlet drops.
        while lines and lines[-1].strip().startswith(("measure ", "barrier ")):
            lines.pop()
        qasm = "\n".join(lines) + "\n"
        yield path, family, int(size), qasm
        if family == "graphstate" and int(size) in (16, 32, 64, 130):
            dressed = [*lines, *(f"t q[{v}];" for v in range(int(size))),
                       *(f"h q[{v}];" for v in range(int(size)))]
            yield path, "graphstate-magic", int(size), "\n".join(dressed) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--qasm2sop", type=Path, required=True)
    parser.add_argument("--mqt-big", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    rows = []

    def freeze(name, family, parameters, qsop, source, mode, seed=None):
        header = next(line for line in qsop.splitlines() if line.startswith("p "))
        _, _, modulus, nvars, _ = header.split()
        path = args.output / f"{name}.qsop"
        path.write_text(qsop)
        rows.append(dict(file=path.name, family=family, parameters=parameters, seed=seed,
                         source=str(source), import_mode=mode, nvars=int(nvars),
                         modulus=int(modulus), sha256=hashlib.sha256(qsop.encode()).hexdigest()))

    def freeze_qasm(name, family, parameters, qasm, source=None, track=None, seed=None):
        qasm = qasm_tools.inline_simple_gates(qasm)
        zero = "0" * qasm_tools.qasm_qubits(qasm)
        qsop, mode, _, _ = import_qsop(str(args.qasm2sop.resolve()), qasm, zero, None, qasm_tools)
        if track and (mode != track or (track == "exact" and qsop.split()[2] != "8")):
            raise ValueError(f"{name}: unexpected import mode or modulus")
        qasm_path = args.output / f"{name}.qasm"
        qasm_path.write_text(qasm)
        freeze(name, family, parameters, qsop, source or qasm_path.name, mode, seed)
        rows[-1]["openqasm"] = qasm_path.name

    for n in (12, 20, 25, 28, 32):
        freeze(f"clique-{n}", "clique", dict(n=n),
               graph_qsop(n, combinations(range(n), 2)), "generated", "native-exact")
    for n in (10, 18, 24, 27, 32):
        freeze(f"bipartite-{n}", "bipartite", dict(n=n),
               graph_qsop(2 * n, product(range(n), range(n, 2 * n))), "generated", "native-exact")
    for s in (4, 8, 11, 14, 16):
        freeze(f"binary-tree-2-{s}", "binary-tree", dict(h=2, s=s),
               graph_qsop(*binary_tree(2, s)), "generated", "native-exact")

    freeze("binary-tree-7-12", "binary-tree", dict(h=7, s=12, order="preorder"),
           graph_qsop(*binary_tree(7, 12, preorder=True)), "generated", "native-exact")

    for graph, sizes in (("complete", (8, 22, 30)), ("dense", (8, 22, 34)),
                         ("regular", (8, 16)), ("grid", (3, 4))):
        for size in sizes:
            nqubits = size * size if graph == "grid" else size
            seed = 20261201 if graph in ("dense", "regular") else None
            edges = qaoa_edges(graph, size, seed)
            for depth, track in product((1, 2), ("exact", "approx")):
                name = f"qaoa-{graph}-{size}-p{depth}-{track}"
                freeze_qasm(name, f"qaoa-{graph}", dict(size=size, depth=depth, qubits=nqubits,
                                 t_dressing="T on every qubit between the cost and mixer in each layer"),
                            qaoa_qasm(nqubits, edges, depth, track), track=track, seed=seed)

    for path, family, size, qasm in mqt_circuits(args.mqt_big.resolve()):
        freeze_qasm(f"mqt-big-{family}-{size}", f"mqt-big-{family}", dict(qubits=size),
                    qasm, source=path)
    if not any(row["family"].startswith("mqt-big-") for row in rows):
        parser.error("no matching OpenQASM files in --mqt-big")
    (args.output / "manifest.json").write_text(json.dumps(rows, indent=2) + "\n")


if __name__ == "__main__":
    main()
