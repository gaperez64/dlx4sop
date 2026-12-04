# Join benchmarks

Run these commands from the repository root on Linux or macOS with Python 3
and Meson.

```sh
work=build_scratch/tripartite-bench
meson setup "$work/rel" --buildtype release
meson compile -C "$work/rel" -j 4
scripts/bench_twist_join.py "$work/rel/sop-solve" "$work/controlled.csv" \
    --kmin 2 --kmax 9 --crossings 1,2,4 --timeout 60
```

The four kernels share one decomposition per rank. At the central join all
three cuts have rank `k`. The GHZ case has `g = k`. The EPR triangle has
`k/2` pairs on each party pair and runs at even ranks. For the twist family,
`c` is the crossing rank between the two children.

Set `corpus` to the directory of frozen gauntlet QSOP files. The first run
uses the default route end to end. The second runs the single-Fourier
`best` planner once per input with AUTO, saves the tree, and loads it for
each of the four kernels.

```sh
corpus="$work/gauntlet/inputs"
python3 scripts/bench_frozen_qsop.py "$corpus" --build "$work/rel" \
    --timeout 120 --mem-max-gib 6 -o "$work/gauntlet-default.csv" \
    --solve-arg=--format --solve-arg=amplitude
python3 scripts/bench_frozen_qsop.py "$corpus" --build "$work/rel" \
    --timeout 120 --mem-max-gib 6 -o "$work/gauntlet-kernels.csv" \
    --compare-kernels
```

The controlled and forced rank-width runs use double precision. In the
kernel sweep, `wall_s` includes loading the saved tree. The shared planner
time is repeated in `decomposition_search_ns` for each kernel. Count it once
per instance. Default-route wall time includes planning, and the CSV shows
the rank-width search time when the solver reports it.

Both runners time with tracing on and use `/usr/bin/time` to report the
solver's peak RSS in KiB. Linux runs use GNU time and apply memory caps
with `prlimit`. The trace gives total single-Fourier join time and provides
coordinate, compile, transform and product timings for tripartite joins. The `sum_*`
columns add the samples the trace provides. The `max_*` columns come from
the first profiled join with the largest `r_A + r_B + r_C`. Missing samples
leave blank cells.

The solver prints the amplitude after normalization and gives the error
bound in raw sum units. Multiply the bound by `2^(-norm_h/2)` to compare it
with the printed amplitude.

## Strassen crossover

Intel Core i7-11850H, GCC 16.2.1, Meson release build. Double used AVX-512
and long double used scalar. The product timer includes clearing the output,
allocating scratch, packing, multiplying and combining tiles.

```sh
meson compile -C "$work/rel" -j 4 bench-tripartite
taskset -c 4 timeout 90 "$work/rel/bench-tripartite" double 7 0 4 9
taskset -c 4 timeout 90 "$work/rel/bench-tripartite" double 7 128 4 9
```

These runs time `128 × 512` by `512 × 128` on logical CPU 4. The arguments
after the precision are log₂ tile side, crossover, iterations and optional
log₂ inner dimension. The CSV gives precision, tile side, inner dimension,
actual leaf side, product nanoseconds and the first real output entry. A
nonzero leaf is forced by the benchmark, bypassing the solver's cost and
error checks.

The pinned sweep ran squares in ascending order from 32 to 1024 first.
It then ran (side, inner) pairs (64, 256), (128, 512), (256, 1024),
(64, 128), (128, 256), (64, 512) and (128, 1024). At each shape, double
ran before long double. The candidate crossovers were zero, the tile side,
half the tile side and the precision's default if it fit. Each repeat ran
the candidates in ascending order, then descending order on the next repeat.
Each process used the same inputs and contributed its last sample. Sides up
to 256 used six repeats with three warm-up iterations each. Side 512 used
four repeats and side 1024 used two, both with one warm-up iteration.
The 2048 and 4096 square rows use one pinned sample per setting from the
original sweep, with a 420-second timeout.

Square medians in milliseconds. The Strassen leaf side is in parentheses.

| Side | Double cubic / Strassen | Long double cubic / Strassen |
| ---: | ---: | ---: |
| 32 | 0.0079 / 0.0101 (16) | 0.143 / 0.149 (16) |
| 64 | 0.0618 / 0.0686 (32) | 1.132 / 1.093 (32) |
| 128 | 0.503 / 0.496 (64) | 9.116 / 8.090 (32) |
| 256 | 5.129 / 3.947 (64) | 73.74 / 58.31 (32) |
| 512 | 47.01 / 30.61 (64) | 598.0 / 423.4 (32) |
| 1024 | 391.5 / 234.8 (64) | 4874 / 3039 (32) |
| 2048 | 3394 / 1715 (64) | 41401 / 23782 (32) |
| 4096 | 29212 / 12464 (64) | 351215 / 179914 (32) |

Boundary and rectangular runs in milliseconds, as median [min, max].

| Precision | Side × inner | Cubic | Strassen (leaf) |
| --- | ---: | ---: | ---: |
| double | 128 × 128 | 0.503 [0.501, 0.511] | 0.496 [0.489, 0.509] (64) |
| double | 128 × 512 | 2.176 [2.138, 2.181] | 2.197 [2.173, 2.199] (64) |
| double | 256 × 1024 | 21.54 [21.48, 21.62] | 16.51 [16.44, 16.54] (64) |
| long double | 64 × 64 | 1.132 [1.125, 1.151] | 1.093 [1.075, 1.099] (32) |
| long double | 64 × 256 | 4.693 [4.691, 4.703] | 4.608 [4.585, 4.624] (32) |
| long double | 128 × 512 | 37.71 [37.55, 38.26] | 33.55 [33.49, 33.66] (32) |

Double first wins at side 128 by 1.4% on the square median. The ranges
overlap. Long double first wins at side 64 by 3.4%. These are the first
tile sizes the defaults consider when tripartite is forced. The forecast uses
the square medians per multiply-add for leaf rates and the rectangular runs
for the cost of inner tiles. Split overhead comes from subtracting seven
half-size cubic timings from the single-split timing. At 128 × 512 in double,
the forecast is 2.18 ms cubic and 2.27 ms Strassen before any retry. AUTO
uses cubic directly. BEST adds the cubic retry cost when scoring a tree
with tripartite forced and a split selected.

### EPR triangle

The inputs and fixed trees come from `scripts/bench_twist_join.py`. The
table uses forced tripartite solves on logical CPU 2 under a 100-second timeout.
Cubic sets `--rankwidth-strassen-crossover 0`. Product time sums the product
phases, including any retry. Width is twice the radius in normalized amplitude
units, `2 * radius * 2^(-norm_h/2)`.

| Rank | Precision | Wall, cubic / default (s) | Product, cubic / default (s) | Width, cubic / default | Strassen joins kept |
| ---: | --- | ---: | ---: | ---: | ---: |
| 16 | double | 0.0153 / 0.0142 | 0.00683 / 0.00577 | 0.512 / 0.529 | 1 |
| 16 | long-double | 0.14 / 0.134 | 0.0765 / 0.0702 | 0.000206 / 0.00021 | 1 |
| 18 | double | 0.0856 / 0.0791 | 0.0533 / 0.0461 | 13.2 / 13.8 | 1 |
| 18 | long-double | 0.892 / 0.825 | 0.612 / 0.546 | 0.00526 / 0.00542 | 1 |
| 20 | double | 0.582 / 0.945 | 0.422 / 0.772 | 331 / 331 | 0 |
| 20 | long-double | 6.28 / 10.7 | 4.88 / 9.18 | 0.132 / 0.132 | 0 |
| 22 | double | 5.72 / 10.86 | 3.70 / 6.81 | 8.31e+03 / 8.31e+03 | 0 |
| 22 | long-double | 46.94 / 42.09 | 39.98 / 35.23 | 3.28 / 3.39 | 1 |

All 16 bounds enclose the sum obtained independently from the EPR edge
factors in the eighth roots of unity. At rank 20 the exact amplitude is zero.
The forced tripartite solve retries the product with cubic and returns the
cubic width. With AUTO, both crossovers 0 and 128 had the same workspace
forecast and certificate. Their measured product times were 0.330 and 0.327 s.

At rank 22 in double, the certificate still includes zero after the whole-tree
cubic retry. Long double excludes zero and keeps the Strassen product. The
scalar coverage test checks the radius cap on rank 14, where the optimized
solve keeps a Strassen product with leaf side 64.

### Dense QAOA

The `qaoa-complete-*` and `qaoa-dense-*` dispatch families ran in double
on logical CPU 2, one solve at a time under a 40-second timeout. Wall time
includes `--rankwidth-generate best` with the tripartite kernel forced
and `--max-vars 2048`. All completed products had tile sides at most 64.
Both settings returned the same amplitudes and widths. The timeout row
sums the product phases completed before the deadline.

| Instance | Wall, cubic / default (s) | Product, cubic / default (ms) | Width (both) |
| --- | ---: | ---: | ---: |
| `qaoa-complete-22-p1-approx` | 2.43 / 2.96 | 177 / 194 | 1.44e+24 |
| `qaoa-complete-22-p1-exact` | 0.00248 / 0.00204 | 0.00111 / 0.00108 | 2.68e-11 |
| `qaoa-complete-22-p2-approx` | 0.0931 / 0.0948 (BEST limit) | — | — |
| `qaoa-complete-22-p2-exact` | 0.00805 / 0.00808 | 0.0107 / 0.01 | 1.35e-06 |
| `qaoa-complete-30-p1-approx` | 0.0771 / 0.077 (BEST limit) | — | — |
| `qaoa-complete-30-p1-exact` | 0.00316 / 0.00263 | 0.00274 / 0.00266 | 1.21e-10 |
| `qaoa-complete-30-p2-approx` | 0.408 / 0.399 (BEST limit) | — | — |
| `qaoa-complete-30-p2-exact` | 0.0164 / 0.0165 | 0.0142 / 0.014 | 0.000556 |
| `qaoa-complete-8-p1-approx` | 0.00437 / 0.00434 | 0.0137 / 0.0134 | 7.74e-06 |
| `qaoa-complete-8-p1-exact` | 0.00171 / 0.00169 | 0.000741 / 0.000678 | 1.65e-12 |
| `qaoa-complete-8-p2-approx` | 0.00802 / 0.00837 | 0.033 / 0.0354 | 7.87 |
| `qaoa-complete-8-p2-exact` | 0.0023 / 0.00217 | 0.00283 / 0.00279 | 1.29e-10 |
| `qaoa-dense-22-p1-approx` | 0.502 / 0.497 | 0.389 / 0.378 | 4.86e+04 |
| `qaoa-dense-22-p1-exact` | 0.00285 / 0.00282 | 0.0046 / 0.00434 | 1.61e-11 |
| `qaoa-dense-22-p2-approx` | 40 / 40 (timeout) | 2.5e+03 / 2.51e+03 | — |
| `qaoa-dense-22-p2-exact` | 0.0164 / 0.015 | 0.975 / 0.899 | 3.43e-07 |
| `qaoa-dense-34-p1-approx` | 0.0517 / 0.0516 (BEST limit) | — | — |
| `qaoa-dense-34-p1-exact` | 0.00642 / 0.00628 | 0.0659 / 0.0681 | 7.12e-11 |
| `qaoa-dense-34-p2-approx` | 0.161 / 0.16 (BEST limit) | — | — |
| `qaoa-dense-34-p2-exact` | 0.0438 / 0.0434 (BEST limit) | — | — |
| `qaoa-dense-8-p1-approx` | 0.00241 / 0.00227 | 0.00271 / 0.00237 | 5.39e-10 |
| `qaoa-dense-8-p1-exact` | 0.0017 / 0.00162 | 0.000619 / 0.000658 | 1.97e-12 |
| `qaoa-dense-8-p2-approx` | 0.0035 / 0.0035 | 0.00573 / 0.00563 | 1.11e-06 |
| `qaoa-dense-8-p2-exact` | 0.00201 / 0.00193 | 0.00157 / 0.00147 | 2.2e-11 |

Five alternating repeats of `qaoa-dense-22-p2-exact` with crossovers 0 and
64 gave median product times of 1.02 and 1.00 ms. Both settings chose cubic.
