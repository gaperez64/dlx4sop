#!/usr/bin/env python3
"""Randomly renumber the variables in a QSOP."""

import argparse
from io import BytesIO
from pathlib import Path
from random import Random
import re
import sys


def uint32(token: bytes) -> int:
    digits = token.removeprefix(b"+")
    significant = digits.lstrip(b"0") or b"0"
    if not digits or len(significant) > 10 or not significant.isdigit():
        raise ValueError(f"invalid uint32 value {token!r}")
    value = int(significant)
    if value >= 2**32:
        raise ValueError(f"invalid uint32 value {token!r}")
    return value


def relabel(data: bytes, seed: int) -> bytes:
    rng = Random(seed)
    nvars = None
    permutation = None
    sparse = {}
    assigned = set()
    result = []
    for line in BytesIO(data):
        body, terminator, tail = line.partition(b"\0")
        # Captured tokens are at odd indices. Keep the surrounding bytes intact.
        fields = re.split(rb"(\S+)", body, maxsplit=4)
        directive = fields[1] if len(fields) > 1 else b""
        if directive == b"p":
            nvars = uint32(fields[7])
            if nvars <= len(data):
                permutation = list(range(nvars))
                rng.shuffle(permutation)
        elif directive in (b"u", b"e", b"f"):
            if nvars is None:
                raise ValueError("variable reference before the QSOP header")
            for index in ((3, 5) if directive == b"e" else (3,)):
                token = fields[index]
                vertex = uint32(token)
                if vertex >= nvars:
                    raise ValueError(f"variable {vertex} is outside the QSOP header's range")
                if permutation is None:
                    # For sparse inputs, draw only the images the file uses.
                    if vertex not in sparse:
                        replacement = rng.randrange(nvars)
                        while replacement in assigned:
                            replacement = rng.randrange(nvars)
                        sparse[vertex] = replacement
                        assigned.add(replacement)
                    replacement = sparse[vertex]
                else:
                    replacement = permutation[vertex]
                if replacement != vertex:
                    prefix = token[:-len(str(vertex))]
                    fields[index] = prefix + str(replacement).encode("ascii")
            line = b"".join(fields) + terminator + tail
        elif directive not in (b"", b"c", b"n", b"cst"):
            raise ValueError(f"unknown QSOP directive {directive!r}")
        result.append(line)
    if nvars is None:
        raise ValueError("missing QSOP header")
    return b"".join(result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", help="QSOP file or - for standard input")
    parser.add_argument("--seed", type=int, required=True)
    args = parser.parse_args()
    try:
        data = sys.stdin.buffer.read() if args.input == "-" else Path(args.input).read_bytes()
        output = relabel(data, args.seed)
    except (OSError, ValueError, IndexError) as error:
        parser.error(str(error))
    sys.stdout.buffer.write(output)


if __name__ == "__main__":
    main()
