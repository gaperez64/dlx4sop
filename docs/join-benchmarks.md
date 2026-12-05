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

On the EPR k=18 graph, setting the modulus to `2^24`, the constant to
9172952, and all unary phases to `2^21` except vertex 9 (`2^22`) and vertex
36 (12584931) gives a Strassen radius of 75.327 in normalized units. The
center has Euclidean magnitude 53.277 and component magnitudes summing to
75.345. The corrected test retries with cubic, whose radius of 73.880 still
includes zero. In 13 alternating GCC release pairs on CPU 4, forced
tripartite double with crossover 128 took a median 189.6 ms with the
Euclidean test and 94.3 ms on `3da6bce`, which accepted the Strassen disk.
The per-join cubic radius uses the current child tables. It cannot determine
whether recomputing the full tree will produce a disk that excludes zero.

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

## OpenBLAS zgemm

GCC 16.2.1 release builds ran on logical CPU 4 of the i7-11850H. The
native build used AVX-512. OpenBLAS 0.3.29 used its serial SkylakeX kernel.
The product timer includes packing and unpacking the solver's split real
and imaginary planes. To run one comparison with OpenBLAS installed:

```sh
meson setup "$work/blas" --buildtype release -Dblas=enabled
meson compile -C "$work/blas" -j 4 bench-tripartite sop-solve
taskset -c 4 timeout 300 "$work/blas/bench-tripartite" double 9 0 5
taskset -c 4 timeout 300 "$work/blas/bench-tripartite" double 9 512 5
```

Square product medians in milliseconds. Each setting ran in three processes
in alternating order. Sides up to 256 used four timed iterations after one
warm-up, 512 and 1024 used two, and 2048 and 4096 used one cold iteration.
Native Strassen used leaf 64 where possible and one split on smaller sides.
BLAS Strassen tried one to three splits with leaves of at least 32.

| Side | Native cubic | Native Strassen | `zgemm` | Fastest BLAS Strassen (leaf) |
| ---: | ---: | ---: | ---: | ---: |
| 32 | 0.007781 | 0.01030 | 0.005943 | — |
| 64 | 0.06195 | 0.06876 | 0.03882 | 0.06018 (32) |
| 128 | 0.5029 | 0.4943 | 0.2831 | 0.3510 (64) |
| 256 | 5.102 | 3.953 | 2.171 | 2.413 (128) |
| 512 | 46.80 | 29.98 | 18.45 | 18.00 (256) |
| 1024 | 386.8 | 227.2 | 145.8 | 142.9 (256) |
| 2048 | 3391 | 1722 | 1145 | 1113 (1024) |
| 4096 | 29956 | 12563 | 9008 | 8206 (1024) |

Cubic `zgemm` beat native cubic by 1.31–3.33× and native Strassen by
1.39–1.82×. With BLAS leaves, the first winning Strassen crossover was
512. At that size the three runs took 18.00–18.02 ms with one split and
18.42–18.46 ms with cubic BLAS. At 4096, a leaf of 1024 saved 8.9%.

### End-to-end solves

Each solve ran alone on CPU 4 under `timeout 300` and `ulimit -v 6291456`.
All runs forced double-precision rank-width single-Fourier and tripartite
joins. The EPR inputs and fixed trees came from `scripts/bench_twist_join.py`.
Each EPR setting ran three times in alternating order.

Cells list median wall seconds, product seconds and peak RSS in MiB.

| EPR rank | Native cubic | Native crossover 128 | BLAS cubic | BLAS crossover 128 |
| ---: | ---: | ---: | ---: | ---: |
| 18 | 0.091 / 0.057 / 15.3 | 0.083 / 0.049 / 18.3 | 0.065 / 0.028 / 31.8 | 0.064 / 0.027 / 24.8 |
| 20 | 0.607 / 0.443 / 51.2 | 0.988 / 0.806 / 63.2 | 0.351 / 0.184 / 104.9 | 0.515 / 0.334 / 105.1 |
| 22 | 5.641 / 3.621 / 195.2 | 10.777 / 6.738 / 243.2 | 3.329 / 1.292 / 394.8 | 6.632 / 2.545 / 395.5 |

At ranks 20 and 22 both builds at crossover 128 retried with cubic. The
cubic disk widths were 13.2, 331 and 8.31e3 in rank order, with the same
widths on both builds. At rank 18 the split stayed and gave width 13.8.
All 36 EPR runs enclosed the exact rank-width count-table amplitude. Each
setting printed an identical center and radius on all three runs.

Each of the 43 QAOA inputs in `dispatch/dispatch-families` ran once per
build with `--rankwidth-generate best --max-vars 2048`. Both builds
completed 37 and hit the same six BEST memory limits. The completed solves
took 159.84 s native and 183.40 s with BLAS, mostly on dense 22-p2-approx.
The other 36 took 3.73 s and 3.80 s in total. The two builds printed the same
amplitude and radius on 35 inputs. The disks overlapped on the other two.

<details>
<summary>QAOA timings by input</summary>

Each cell lists native crossover 128 followed by BLAS cubic. A dash marks
a BEST memory limit.

| Input | Wall (s) | Product (ms) |
| --- | ---: | ---: |
| `mqt-big-portfolioqaoa-16` | 0.295 / 0.295 | 24.921 / 24.912 |
| `mqt-big-portfolioqaoa-17` | 0.599 / 0.604 | 54.999 / 55.364 |
| `mqt-big-qaoa-16` | 0.004 / 0.006 | 0.010 / 0.010 |
| `qaoa-complete-22-p1-approx` | 2.012 / 2.013 | 156.996 / 148.462 |
| `qaoa-complete-22-p1-exact` | 0.003 / 0.004 | 0.001 / 0.001 |
| `qaoa-complete-22-p2-approx` | 0.087 / 0.087 | — |
| `qaoa-complete-22-p2-exact` | 0.007 / 0.008 | 0.006 / 0.006 |
| `qaoa-complete-30-p1-approx` | 0.068 / 0.067 | — |
| `qaoa-complete-30-p1-exact` | 0.002 / 0.003 | 0.001 / 0.001 |
| `qaoa-complete-30-p2-approx` | 0.368 / 0.372 | — |
| `qaoa-complete-30-p2-exact` | 0.015 / 0.017 | 0.008 / 0.008 |
| `qaoa-complete-8-p1-approx` | 0.003 / 0.004 | 0.007 / 0.007 |
| `qaoa-complete-8-p1-exact` | 0.002 / 0.003 | <0.001 / <0.001 |
| `qaoa-complete-8-p2-approx` | 0.005 / 0.007 | 0.019 / 0.020 |
| `qaoa-complete-8-p2-exact` | 0.002 / 0.004 | 0.002 / 0.002 |
| `qaoa-dense-22-p1-approx` | 0.480 / 0.481 | 0.364 / 0.383 |
| `qaoa-dense-22-p1-exact` | 0.003 / 0.004 | 0.003 / 0.003 |
| `qaoa-dense-22-p2-approx` | 156.113 / 179.604 | 9302.272 / 9967.866 |
| `qaoa-dense-22-p2-exact` | 0.018 / 0.020 | 1.145 / 1.048 |
| `qaoa-dense-34-p1-approx` | 0.058 / 0.060 | — |
| `qaoa-dense-34-p1-exact` | 0.008 / 0.010 | 0.080 / 0.157 |
| `qaoa-dense-34-p2-approx` | 0.179 / 0.181 | — |
| `qaoa-dense-34-p2-exact` | 0.051 / 0.053 | — |
| `qaoa-dense-8-p1-approx` | 0.003 / 0.005 | 0.003 / 0.003 |
| `qaoa-dense-8-p1-exact` | 0.002 / 0.005 | 0.001 / 0.001 |
| `qaoa-dense-8-p2-approx` | 0.004 / 0.006 | 0.007 / 0.007 |
| `qaoa-dense-8-p2-exact` | 0.003 / 0.005 | 0.002 / 0.002 |
| `qaoa-grid-3-p1-approx` | 0.003 / 0.005 | 0.004 / 0.004 |
| `qaoa-grid-3-p1-exact` | 0.003 / 0.005 | 0.001 / 0.001 |
| `qaoa-grid-3-p2-approx` | 0.004 / 0.006 | 0.064 / 0.009 |
| `qaoa-grid-3-p2-exact` | 0.003 / 0.005 | 0.002 / 0.003 |
| `qaoa-grid-4-p1-approx` | 0.012 / 0.014 | 0.008 / 0.008 |
| `qaoa-grid-4-p1-exact` | 0.003 / 0.005 | 0.002 / 0.002 |
| `qaoa-grid-4-p2-approx` | 0.096 / 0.098 | 0.021 / 0.021 |
| `qaoa-grid-4-p2-exact` | 0.006 / 0.008 | 0.010 / 0.013 |
| `qaoa-regular-16-p1-approx` | 0.013 / 0.015 | 0.007 / 0.007 |
| `qaoa-regular-16-p1-exact` | 0.003 / 0.005 | 0.002 / 0.003 |
| `qaoa-regular-16-p2-approx` | 0.094 / 0.096 | 0.022 / 0.020 |
| `qaoa-regular-16-p2-exact` | 0.009 / 0.011 | 0.006 / 0.006 |
| `qaoa-regular-8-p1-approx` | 0.003 / 0.005 | 0.003 / 0.003 |
| `qaoa-regular-8-p1-exact` | 0.003 / 0.005 | 0.001 / 0.001 |
| `qaoa-regular-8-p2-approx` | 0.004 / 0.006 | 0.038 / 0.038 |
| `qaoa-regular-8-p2-exact` | 0.003 / 0.006 | 0.002 / 0.003 |

</details>

Keep OpenBLAS opt-in with `-Dblas=enabled`. It pays off on large double
products, with a higher memory peak for the interleaved buffers. The BLAS
build defaults to a double crossover of zero because the square-kernel
gain from Strassen is small and the EPR retries cost a full extra pass.
The planner uses the native product timing model for both builds.

## Exact count-table profile

The measured count-table routes have no dense product large enough for
Strassen. The explicit rank-width runs use the CLI's left-deep generator.
The default runs start in the branch solver, which selects a route for each
residual.

I ran the three QAOA dispatch inputs and the EPR triangles using the
precision ablation's command line and limits. Each solve ran on its own
under `timeout 300` and `ulimit -v 6291456`. [EPR generator](../scripts/bench_twist_join.py#L34)

```sh
sop-solve --solve-mode count-table --max-vars 4096 --format amplitude --trace csv input.qsop
sop-solve --backend rankwidth --solve-mode count-table --max-vars 4096 --format amplitude --trace csv input.qsop
```

The release build used GCC 16.2.1 on an Intel i7-11850H. I sampled CPU time
with `perf record -e cpu-clock:u -F 499` on commit `13129bd`. The table
uses a second run with extra trace events in a scratch build to count operand
rows, time conversion, and record both CRT passes. The default EPR runs
were too short for CPU samples. All 11 successful runs printed the same
amplitude output in both builds. A wall time of 0.00 s is below the
resolution of the printed timing.

| Input | Rank-width wall (s) | Rank-width peak RSS (KiB) | Default wall (s) | Default peak RSS (KiB) |
| --- | ---: | ---: | ---: | ---: |
| `qaoa-dense-22-p2-exact` | 20.75 | 818,956 | 75.22 | 14,292 |
| `qaoa-complete-30-p2-exact` | 14.56 (allocation failed) | 5,005,424 | 1.31 | 9,516 |
| `qaoa-dense-34-p1-exact` | 4.90 | 24,964 | 5.36 | 7,744 |
| EPR k=18 | 0.66 | 61,580 | 0.00 | 2,940 |
| EPR k=20 | 2.25 | 238,944 | 0.00 | 2,888 |
| EPR k=22 | 17.16 | 953,116 | 0.00 | 2,952 |

### Explicit rank-width

The linear DP visits one variable at a time. Each step reads a signature
row, chooses two destinations, and adds a length-eight count vector to
each, with a cyclic residue shift on the selected branch. The shape below
is input rows × choices → output rows at the slowest step. This path has
no separate leaf tables or binary joins. [Linear count-table DP](../src/solve/rankwidth_dp_counts.c#L696)

| Input | Linear DP (s) | Slowest step |
| --- | ---: | --- |
| Dense-22-p2 | 20.70 | 2,097,152 × 2 → 4,194,304 |
| Complete-30-p2 | 8.50 in completed steps | 8,388,608 × 2 → 16,777,216 |
| Dense-34-p1 | 4.90 | 65,536 × 2 → 65,536 |
| EPR k=18 | 0.66 | 262,144 × 2 → 131,072 |
| EPR k=20 | 2.23 | 1,048,576 × 2 → 524,288 |
| EPR k=22 | 17.06 across two CRT passes | 4,194,304 × 2 → 2,097,152 |

Signature interning, hash-table rebuilding and row indexing account for
about 78% of sampled CPU time at EPR k=22 and at least 95% on the two
completed QAOA inputs. Complete-30-p2 failed while growing the linear
table under the memory cap. A lower-width variable order would reduce
row counts and memory pressure. Compact GF(2) coordinates could also
reduce the cost of indexing each row.

### Default backend

- **Dense-22-p2.** Branch sent 1,024 residuals to treewidth. Across
  199,680 factor products, multiplication took 68.60 s, summing out
  variables took 3.72 s, and building the initial factors took 9.4 ms.
  The most expensive shape was 32,768 × 4 → 32,768 assignment rows,
  at 23.44 s in total. Products with at most four right-hand rows
  accounted for 60.67 s.
- **Complete-30-p2.** Branch sent eight residuals to treewidth. Of the
  1.31 s wall time, factor multiplication took 0.736 s and variable
  selection took 0.438 s. Summing out variables took 39.7 ms and
  building factors took 0.069 ms. The most expensive shape was
  16,384 × 4 → 16,384 assignment rows, at 0.407 s in total.
- **Dense-34-p1.** Branch sent 512 residuals to rank-width. The
  delegates spent 2.70 s building transition maps, 0.625 s applying
  the maps, 1.18 s sorting tables, and 3.0 ms building leaves. Across
  12,288 joins, the largest child pair count was 8,192. The most
  expensive shape was 4,096 × 2 → 2,048 signature rows, at 0.738 s
  for mapping and accumulation. Every join had at least one child
  with fewer than 64 signature rows.
- **EPR k=18, 20, 22.** Branch split the graph into 27, 30 and 33
  two-vertex components. The solver combined them with 27, 30 and
  66 length-eight cyclic convolutions respectively, counting both
  CRT passes at k=22. Convolutions took 5 to 13 µs per solve and
  edge-free leaves took at most 1.5 µs.

Converting counts to an amplitude took at most 46 µs across successful
runs. At EPR k=22, CRT reconstruction took another 15 µs in rank-width
and 6 µs in the default backend.

### Monomial factor products

I timed each QAOA input once per release build with the default backend and
`--solve-mode count-table --max-vars 4096 --format amplitude`. The builds
used the compiler, machine, and limits above, with tracing off. Both builds
printed the same amplitude for each input.

| Input | Before wall (s), `516e6b0` | After wall (s) | Speedup |
| --- | ---: | ---: | ---: |
| `qaoa-dense-22-p2-exact` | 74.70 | 29.28 | 2.55× |
| `qaoa-complete-30-p2-exact` | 1.31 | 0.78 | 1.68× |
| `qaoa-dense-34-p1-exact` | 5.29 | 5.32 | 0.99× |

On a four-vertex clique with 1,048,576 residues, five alternating
treewidth count-table runs per build gave median wall times of 0.13 s
before and 0.14 s after. Both builds had a median peak RSS of 19,032 KiB
and printed the same residue vector.

### Compact GF(2) row indexes

I ran each input once per release build on the same machine and compiler,
with `--backend rankwidth --solve-mode count-table --max-vars 4096 --format amplitude`
under `timeout 300` and `ulimit -v 6291456`.

| Input | Before wall (s), `3210dca` | Before peak RSS (KiB) | After wall (s) | After peak RSS (KiB) |
| --- | ---: | ---: | ---: | ---: |
| `qaoa-dense-22-p2-exact` | 20.28 | 818,740 | 0.52 | 395,896 |
| `qaoa-complete-30-p2-exact` | 14.78 (allocation failed) | 5,005,156 | 0.00 | 3,020 |
| `qaoa-dense-34-p1-exact` | 4.98 | 24,848 | 0.01 | 10,680 |
| EPR k=18 | 0.67 | 61,536 | 0.04 | 27,064 |
| EPR k=20 | 2.26 | 238,940 | 0.19 | 100,984 |
| EPR k=22 | 17.30 | 952,952 | 1.62 | 395,764 |

Every signature in a cut's span is reachable. The dense buffers use one
row per coordinate and have a combined 1 GiB cap. The solver tries pairing
adjacent vertices with few shared neighbors when a single-word graph
exceeds that cap. This reduced the maximum cut rank from 30 to 3 on
complete-30-p2. The other five runs kept their given order. The hashed
path handles cases where the dense buffers still exceed the cap or
allocation fails. On multiword graphs, the solver builds an inverse order
after 32 pivot insertions and then finds pivots by visiting the set bits
in each reduced row. By then the old signature pool would have held
enough rows to cover the inverse order and basis.

All five inputs that finished in both builds printed identical
amplitudes. The complete-30-p2 amplitude matched the baseline's default
backend in count-table mode. All six default-mode runs printed the same
amplitude in both builds. A time of 0.00 s is below the timer's display
precision.

On a 4,096-vertex path at modulus eight, three alternating runs through
the public count-table API gave median wall times of 0.29 s before and
0.05 s after. Median peak RSS fell from 12,788 to 9,104 KiB. The residue
vectors matched byte for byte.

### Tree decompositions for exact counts

For count-table solves on graphs with edges, BEST starts with the linear
order. It adopts a candidate only if the branch solver's count cost estimate
is lower. If the estimate is unavailable, the solve stays with the linear
order. An explicit decomposition or generator takes precedence.

The dense tree join shares GF(2) reduction and the 1 GiB dense allocation cap
with the linear solver. The hashed join handles wider residue vectors, trees
above the cap, and dense allocation failures.

The GCC 16.2.1 release builds ran on an i7-11850H, one solve at a time under
`timeout 300` and `ulimit -v 6291456`.

```sh
sop-solve --backend rankwidth --solve-mode count-table --max-vars 4096 --format amplitude input.qsop
```

| Input | `cb2f4f6` wall (s) | Peak RSS (KiB) | Round 3 wall (s) | Peak RSS (KiB) | Current wall (s) | Peak RSS (KiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `qaoa-dense-22-p2-exact` | 0.53 | 395,764 | 0.24 | 133,936 | 0.24 | 134,108 |
| `qaoa-complete-30-p2-exact` | <0.01 | 3,028 | <0.01 | 3,060 | 0.01 | 3,044 |
| `qaoa-dense-34-p1-exact` | 0.01 | 10,872 | 0.01 | 9,196 | 0.01 | 9,116 |
| `qaoa-dense-34-p2-exact` | 13.14 (allocation failed) | 5,148,192 | 12.87 (allocation failed) | 5,194,760 | 12.76 (allocation failed) | 5,210,032 |
| `binary-tree-7-12` | 7.04 | 7,760 | 0.11 | 6,920 | 0.13 | 7,340 |
| EPR k=18 | 0.04 | 27,256 | <0.01 | 3,268 | <0.01 | 3,152 |
| EPR k=20 | 0.19 | 100,984 | <0.01 | 2,888 | <0.01 | 3,088 |
| EPR k=22 | 1.63 | 395,824 | <0.01 | 3,060 | <0.01 | 3,288 |

All three builds printed byte-identical amplitudes on seven inputs.
Dense 34-p2 exhausted the signature pool in all three under the 6 GiB limit.

DHAT measured 10,480 bytes of peak live heap on the 24-variable band
graph both before and after the change. On the 160-variable near-path,
peak live heap fell from 47,492 to 44,284 bytes. Both cases used the
linear DP and produced identical residue vectors.

### Product shapes

Treewidth projects each union-scope assignment to one row of each factor
and multiplies those two polynomials in `Z[x]/(x^8 - 1)`. The assignment
rows give independent products. With residue-vector entries, fixing the
shared variables gives an outer product with inner dimension one.
Eliminating a variable sums two slices. The large row counts in the
profile come from the number of assignments. For up to eight residues,
the join checks right-hand factors of up to four rows once per product.
If each row has at most one nonzero coefficient, the join rotates and
scales the corresponding left-hand row, writing only nonzero counts.
Wider rows use convolution. [Treewidth factor product](../src/solve/treewidth.c#L539)

The binary rank-width kernel maps each child signature pair to a parent
row and cyclically convolves the residue vectors, shifted by four when
the crossing parity is odd. A tripartite change of basis could expose
matrix products for a suitable join. In the default dense-34-p1 runs,
one child's cut rank is always at most five. That rank bounds the sum of
the two EPR exponents incident to that child, so at least one of the
three matrix dimensions is at most four. Reducing transition-map and
sorting costs would target more of the delegate time. [Rank-width join](../src/solve/rankwidth_dp_counts.c#L1001)

The forced EPR decomposition used in the floating-point benchmark can
expose a square product of side `2^(k/2)`. The ablation uses the left-deep
rank-width route and the default component split, so it never executes
that join.

### GF(2) indexes for floating tables

On the i7-11850H, `perf record -F 199 -e cycles:u` sampled the first five
seconds of each baseline solve or the whole solve if it finished sooner.
The shares below sum samples attributed to signature interning and hash
index functions. Inline lookup code can also appear under its caller.

| Input | Double | Long double | Other hot code |
| --- | ---: | ---: | --- |
| `qaoa-complete-22-p2-exact` | 88% | 56% | Tripartite transforms |
| `qaoa-dense-22-p2-exact` | 89% | 59% | Tripartite transforms |
| `qaoa-complete-30-p2-exact` | 61% | 37% | Pair joins and tripartite transforms |
| `qaoa-dense-34-p1-exact` | 97% | 96% | Walsh-Hadamard transforms |
| `binary-tree-7-12` | <1% | <1% | Cut-rank calculation (84% in each precision) |
| EPR k=18 | 47% | 38% | Walsh-Hadamard transforms |
| EPR k=20 | 43% | 29% | Walsh-Hadamard transforms |
| EPR k=22 | 24% | 19% | Walsh-Hadamard transforms and reachability in double, plus tripartite transforms in long double |

Pair joins use a cut coordinate to find the first-seen parent row. Twist
joins scatter in their existing coordinate order. The tripartite path
keeps signatures and witnesses for the generators, then expands them by
XOR when a later join needs all rows. Floating tables store witnesses
without per-row assignment weights. Local signatures are freed with
their child tables. The dense allocation cap is 1 GiB. Sparse pair joins
and tables above the cap keep the hashed path.

The default left-deep generator tries the count-table pairing order on
graphs with at most 64 vertices when the largest table is forecast to
exceed the cap or a smaller user budget. It uses the new order when it
fits the configured budget and lowers both the cut rank and predicted
peak memory. An explicit generator or decomposition file takes priority.

The GCC 16.2.1 release builds ran one solve at a time on logical CPU 4.
The four HEAD timeouts come from the original benchmark runs with the
same limits. A disk excludes zero if the magnitude of the printed
center exceeds the radius after multiplying the radius by `2^(-norm_h/2)`.

```sh
ulimit -v 6291456
taskset -c 4 /usr/bin/time -f '%e %M %x' timeout 300 sop-solve \
    --backend rankwidth --solve-mode single-fourier --single-mode-precision double \
    --max-vars 4096 --format amplitude input.qsop
```

| Input | Precision | Before wall (s), `4967f8f` | Before RSS (KiB) | Before excludes zero | After wall (s) | After RSS (KiB) | After excludes zero |
| --- | --- | ---: | ---: | :---: | ---: | ---: | :---: |
| `qaoa-complete-22-p2-exact` | double | 300.01 (timeout) | 179,424 | n/a | 2.94 | 454,204 | no |
| `qaoa-complete-22-p2-exact` | long-double | 300.01 (timeout) | 243,172 | n/a | 6.16 | 716,860 | no |
| `qaoa-dense-22-p2-exact` | double | 300.01 (timeout) | 200,300 | n/a | 2.91 | 454,136 | no |
| `qaoa-dense-22-p2-exact` | long-double | 300.01 (timeout) | 260,072 | n/a | 6.01 | 716,776 | no |
| `qaoa-complete-30-p2-exact` | double | 30.34 (allocation failed) | 4,902,056 | n/a | 0.00 | 3,220 | yes |
| `qaoa-complete-30-p2-exact` | long-double | 30.82 (allocation failed) | 5,225,328 | n/a | 0.00 | 3,072 | yes |
| `qaoa-dense-34-p1-exact` | double | 2.91 | 29,924 | no | 0.06 | 15,104 | no |
| `qaoa-dense-34-p1-exact` | long-double | 2.98 | 37,472 | yes | 0.12 | 22,428 | yes |
| `binary-tree-7-12` | double | 7.25 | 35,044 | no | 7.16 | 10,436 | no |
| `binary-tree-7-12` | long-double | 7.25 | 34,956 | no | 7.15 | 10,428 | no |
| EPR k=18 | double | 0.79 | 67,788 | no | 0.40 | 42,648 | no |
| EPR k=18 | long-double | 1.25 | 88,828 | no | 0.77 | 62,288 | no |
| EPR k=20 | double | 3.51 | 265,676 | no | 1.85 | 161,284 | no |
| EPR k=20 | long-double | 5.27 | 349,316 | no | 3.73 | 233,332 | no |
| EPR k=22 | double | 16.56 | 1,172,668 | no | 9.63 | 707,680 | no |
| EPR k=22 | long-double | 20.45 | 1,191,412 | no | 15.13 | 814,484 | no |

All ten solves that finished in both builds printed byte-identical
amplitudes and error bounds. Their combined wall time fell from 68.22 s
to 46.00 s. All sixteen completed runs with GF(2) indexing enclosed the
exact count-table value. Pairing reduced complete-30-p2's cut rank from
30 to 3 and changed the floating-point summation order. Both disks
enclosed the exact value and excluded zero.

Explicit generator runs on `qaoa-complete-30-p2-exact` used the same
limits. The unpaired left-deep order needs 16 GiB for the double value
planes alone. BEST reached cut rank 7 in both builds.

| Generator | Precision | Before wall (s), `4967f8f` | Before RSS (KiB) | Before excludes zero | After wall (s) | After RSS (KiB) | After excludes zero |
| --- | --- | ---: | ---: | :---: | ---: | ---: | :---: |
| `left-deep` | double | 30.34 (allocation failed) | 4,902,056 | n/a | 27.75 (allocation failed) | 5,115,144 | n/a |
| `left-deep` | long-double | 30.82 (allocation failed) | 5,225,328 | n/a | 28.47 (allocation failed) | 4,983,832 | n/a |
| `best` | double | 0.01 | 3,616 | yes | 0.01 | 3,068 | yes |
| `best` | long-double | 0.01 | 3,396 | yes | 0.01 | 3,360 | yes |

### Exact fallback in the default solve mode

The GCC 16.2.1 release build ran one solve at a time on logical CPU 4 of the
i7-11850H under `timeout 300` and a 6 GiB address-space limit. Runs alternated
between default options and `--no-exact-fallback`, each with `--stats-jsonl`.
Wall times are medians, including startup, and RSS is the largest peak across
seven runs per setting. Dense 34-p2 used one run per setting. EPR k=12 came from
`controlled-work` and k=20 and k=22 from `controlled-large-work`. The QAOA inputs
came from `dispatch-families` and the last three inputs from `corpus`.

With fallback disabled, none of the runs had retry work or a retry budget.

| Input | Default wall (ms) | Disabled wall (ms) | Default RSS (KiB) | Disabled RSS (KiB) | Default retry | Work charged / budget | Default certificate |
| --- | ---: | ---: | ---: | ---: | --- | ---: | --- |
| EPR k=12 | 1.631 | 1.644 | 3,440 | 3,272 | Solved, 40.5 µs | 176,856 / 2,000,944 | Exact zero |
| EPR k=20 | 1.573 | 1.556 | 3,280 | 3,376 | Solved, 51.7 µs | 417,720 / 2,001,568 | Exact zero |
| EPR k=22 | 1.548 | 1.512 | 3,376 | 3,216 | None | 0 / 0 | Disk excludes zero |
| `qaoa-dense-34-p2-exact` | 52,024 | 50,785 | 552,836 | 552,720 | Prior refusal reused, 0 µs | 0 / 0 | Disk contains zero |
| `qaoa-complete-30-p2-exact` | 10.648 | 10.656 | 3,464 | 3,568 | None | 0 / 0 | Disk excludes zero |
| `qaoa-dense-22-p2-exact` | 16.204 | 16.205 | 5,644 | 5,572 | None | 0 / 0 | Disk excludes zero |
| `alg85__vqe_real_amp_large.approx` | 1.759 | 1.757 | 3,632 | 3,632 | Modulus guard, 1.7 µs | 0 / 0 | Disk contains zero |
| `mqt2040__su2random_indep_qiskit_24.approx` | 1.891 | 1.911 | 3,632 | 3,632 | Modulus guard, 1.8 µs | 0 / 0 | Disk contains zero |
| `mqt-easy__grover-v-chain_indep_qiskit_9` | 10.181 | 10.113 | 8,132 | 8,140 | Workspace cap, 2.6 µs | 0 / 3,532,340 | Disk contains zero |

Both EPR zeros lie inside the disabled runs' floating disks. The other seven
inputs printed byte-identical answers with either setting. Dense 34-p2 kept
its normalized radius of 158.3 after the count dispatcher refused the
68-variable component at the default count limit. Wall time varied by 1.24 s
in that pair, with zero retry work in either run.

The fixed 2,000,000-unit allowance covered the two EPR retries. The
additional allowance comes from the floating solve's operation counts and
cost estimate. The 8 MiB forecast cap rejected Grover-v-chain-9 before
planning.

The 320-variable modulus-256 star refused before either retry width probe,
with 55,232 of 2,015,324 units charged. Across 31 pairs, the retry took a
median 8.4 µs. Median wall was 2.417 ms with fallback and 2.523 ms with it
disabled. Both settings printed the same floating disk.

On the modulus-8 `K₃,₄₅` review input, the exact retry proved zero with
either rank-width source. `from-treewidth` used 1,400,302 work units.
`both` used 1,640,044 of 2,009,324, including 239,742 spent on the native
probe before it ran out of its own allowance.
