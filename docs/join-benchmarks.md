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
