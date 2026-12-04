# Rank decomposition survey

On the frozen qccq-gauntlet corpus, progressive BEST often skipped the
elimination-tree generator because its estimate scaled as the cube of the
vertex count times the bitset length. On
`inferq603__82b2fe98`, the standalone generator took about 21 ms and cut
the tripartite forecast from 2.86 s to 3.85 ms. The tree's width fell from
19 to 7.

## Generators and scoring

`left-deep` and `balanced` use the input order. `min-fill` balances over
the greedy elimination order. `min-fill-cut` splits intervals of that order
by child cut rank, with balance as a tie breaker. `min-fill-search` starts with
a left-deep tree in elimination order and tests adjacent swaps against
the legacy table and pair forecasts. `from-treewidth` builds an elimination
tree from the filled graph and joins each vertex with its child subtrees.

`dh` builds a decomposition of width at most one for distance-hereditary
graphs. It prunes pendant vertices and twins in each connected component,
then builds the tree by replaying the deletions in reverse. If pruning
stalls, the error gives the number of vertices left in that component.

`--rankwidth-generate exact` minimizes the width of each connected component
and joins the component trees. The default limit is 16 vertices per component.
Use `--rankwidth-exact-max-vars N` to set a limit from 1 to 20. On an `n`-vertex
component, the search takes up to `O(3^n)` time and uses `O(2^n)` memory.
The rank-width memory budget covers the two subset tables, which use 320 KiB
at 16 vertices and 5 MiB at 20. The graph and finished tree use additional
memory. Use `--trace csv` with `--rankwidth-dump-only` to see the tree's width.

The cut rank is the GF(2) rank of the adjacency matrix across a cut.
Oum and Seymour use the maximum cut rank to measure a decomposition and
give an algorithm to approximate the minimum over all decompositions.
Bodlaender and Koster cover upper bounds from elimination heuristics such
as minimum fill. The ordering-based generators use heuristics.
[Oum and Seymour, 2006](https://doi.org/10.1016/j.jctb.2005.10.006),
[Bodlaender and Koster, 2010](https://doi.org/10.1016/j.ic.2009.03.008).

Single-Fourier BEST compares complete trees with the requested kernel's
forecast. The tripartite model charges for the three signature dimensions.
It also charges for `2^(p_AB + p_AC + p_BC + g)` multiply-adds across the GHZ
assignments.
Two trees of the same width can incur very different costs across their joins.
[Cost model](../src/solve/rankwidth_cost.c).

## Oum's approximation

`--backend rankwidth --rankwidth-generate oum --rankwidth-oum-k K` uses
Oum's algorithm (Theorem 3.7). It produces a tree of width at most
`3K + 1` or proves that the graph's rank-width exceeds `K`. Omit
`--rankwidth-oum-k` to try successive values starting at 1. The automatic
search can reuse an input-order left-deep tree for a component once its
measured width fits the bound. Otherwise it runs Oum's separator search.
The number of terminal partitions grows quickly with `K`, even though
the algorithm takes `O(n^4)` for fixed `K`.
[Oum, 2008](https://sangil.dimag.kr/pdf/2006approxfullrev.pdf).

Use `--rankwidth-oum-max-k K` to cap the automatic search. If Oum
certifies that rank-width exceeds `K`, the solver reports that lower bound
and exits with status 1. The cap limits which values of `K` are tried.

With `--trace csv`, `rankwidth.oum_k` reports the successful value in
`items`, and `rankwidth.cutrank_width_probe` reports the measured width.
Each `rankwidth.oum_certificate` row gives the failed `K` in `depth`
and the witness size in `items`. The following
`rankwidth.oum_certificate_vertex` rows list the witness vertices in
`items`, using the variable IDs from the input file. In the graph induced
by the unpinned variables, every cut with at least `K + 1` witness vertices
on each side has rank greater than `K`. A fixed-`K` failure exits with status 1.

## Survey

The table uses the archived release build at `940de33`. Each of the 491
QSOPs ran once per generator under `timeout 20` with a 5 GiB address-space
cap. To collect the same measurements with the current solver, run these
commands from the repository root.

```sh
bench=/path/to/wmc-for-quantum/artifacts/tqc-20261201/bench
meson setup build_scratch/rankwidth-survey/release --buildtype release
meson compile -C build_scratch/rankwidth-survey/release -j 4 sop-solve
cd build_scratch/rankwidth-survey
python3 ../../scripts/survey_rankwidth_generators.py release/sop-solve "$bench/corpus" \
  left-deep balanced min-fill min-fill-cut min-fill-search from-treewidth best > survey.csv
```

The script uses the stock solver's dump-only CSV trace and runs one input
at a time with the same limits. The join forecast excludes leaf charges.
Generation time includes structural scoring and ends before the tree is
written. Empty and edge-free graphs have zero join cost. A width above 22
puts the forced kernel outside its forecast range.

| Generator | Finite | Above width cap | Refused | Timed out | Median width / forecast ms / generation ms | Same medians on 255 shared inputs |
|---|---:|---:|---:|---:|---:|---:|
| `left-deep` | 410 | 81 | 0 | 0 | 5 / 0.918 / 0.119 | 2 / 0.064 / 0.022 |
| `balanced` | 357 | 134 | 0 | 0 | 6 / 0.285 / 0.052 | 3 / 0.078 / 0.023 |
| `min-fill` | 258 | 233 | 0 | 0 | 3 / 0.097 / 0.029 | 3 / 0.097 / 0.029 |
| `min-fill-cut` | 289 | 175 | 0 | 27 | 3 / 0.104 / 0.106 | 2 / 0.085 / 0.078 |
| `min-fill-search` | 272 | 190 | 0 | 29 | 2 / 0.092 / 0.217 | 2 / 0.078 / 0.183 |
| `from-treewidth` | 472 | 19 | 0 | 0 | 4 / 0.423 / 0.204 | 2 / 0.061 / 0.027 |
| `best` | 472 | 0 | 19 | 0 | 4 / 0.484 / 0.537 | 2 / 0.059 / 0.072 |

Medians use finite forecasts. On those runs, the 90th-percentile generation
time was 7.18 ms for `from-treewidth` and 345 ms for BEST. BEST considered
only the input-order candidates on 209 of its 472 finite runs.

The campaign archive at `$bench/generators-evidence` contains the seven
`baseline-*.csv` files and the combined `survey.csv` with all 3,437
baseline attempts. The combined CSV includes wall time and treewidth
counters from `$bench/gauntlet-default.csv` at `8db8a81`. The archived
default solved 476 inputs and delegated 377 to treewidth. It made zero
rank-width delegations.

## Planner change

Progressive BEST sets the optional budget from the input-order winner's
solve forecast (20%, up to five seconds). Each packed trial runs within
its reserved estimate. If the packed `from-treewidth` trial did not produce
a score, BEST can try the sparse order at
`16 * n * n * ceil(n / 64)` estimated ns. Half that estimate caps sparse
elimination work, including scans of adjacency lists enlarged by fill.
Sparse replay and scoring can draw on the remaining budget. The planner
counts work such as fill-in scans and words processed during cut-rank
elimination. If a trial runs out of work, BEST keeps its current winner.
Standalone generators that try sparse min-fill fall back to the packed order
when the sparse order runs out of work.

DH, Oum and exact share the balance left after the packed and sparse
trials. BEST caps Oum's separator work and skips exact when the cost of
the component subset searches exceeds the possible solve-time savings. BEST
compares solve forecast first, then peak memory, table pressure, join pairs
and cut-rank width.

## Corpus rerun after the review

The release rerun covered all 491 inputs under the survey limits. Against
the archived `940de33` run, BEST again lowered the join forecast on 88
inputs and kept the same tree on 384. Nine of the lower forecasts used
wider trees. Both builds refused the same 19 inputs. All 491 standalone
`from-treewidth` dumps matched, including the 19 above the forecast cap.
No run timed out.

Median generation time on the 472 inputs with finite forecasts went
from 0.58 to 0.68 ms for BEST and from 0.25 to 0.23 ms for
`from-treewidth`. These are single runs per input.

## Forced tripartite solves from the first planner prototype

These are progressive BEST runs with the same Fourier mode and kernel as the
survey. Times are medians of three or five runs, except for the single
`mqt2040__qnn` sample. Every invocation had a 20 s limit and a 5 GiB
address-space cap. Solving from a dump includes loading the tree. One-shot
wall time includes generation. The local default replays use the same release
build as the after measurements. Each pair reads before / after, except for
the labeled default column. Full instance names and samples are in
`$bench/generators-evidence/comparison.csv`. The after column uses the
earlier planner prototype, which revised the budget after a winner changed.

| Instance | Rank-decomposition width | Join forecast (ms) | Generation (ms) | Solve from dump (ms) | One-shot (ms) | Default archived / local (ms) |
|---|---:|---:|---:|---:|---:|---:|
| `mqt-easy__qaoa_indep_qiskit_15` | 13 / 6 | 10.19 / 1.04 | 1.45 / 1.68 | 6.17 / 2.44 | 7.82 / 3.69 | 3.06 / 1.48 |
| `inferq603__82b2fe98` | 19 / 7 | 2862.01 / 3.85 | 44.71 / 54.92 | 2916.07 / 19.34 | 2926.23 / 63.90 | 11.19 / 2.35 |
| `inferq603__c779146e` | 14 / 10 | 26.59 / 3.97 | 2.25 / 2.93 | 13.04 / 3.91 | 14.67 / 6.26 | 5.70 / 1.83 |
| `mqt-easy__qnn_indep_qiskit_15` | 22 / 16 | 3891.73 / 550.03 | 53.49 / 62.49 | 5048.57 / 356.54 | 4983.75 / 380.62 | 33.37 / 19.71 |
| `mqt-easy__portfolioqaoa_indep_qiskit_14` | 15 / 15 | 4435.13 / 686.95 | 103.84 / 122.49 | 3430.36 / 455.70 | 3076.79 / 553.01 | 21.34 / 9.72 |
| `mqt2040__qnn_indep_qiskit_20` | 21 / 21 | 328961.55 / 21965.04 | 256.26 / 290.53 | timeout / timeout | n/a / n/a | 452.18 / n/a |
| `mqt-fixed__groundstate_large_indep_qiskit_14` | 10 / 10 | 1.67 / 1.67 | 1.00 / 0.71 | 2.28 / 1.95 | 2.95 / 2.82 | 12.99 / 5.02 |
| `inferq603__948c76c7` | 10 / 4 | 2.35 / 0.54 | 0.75 / 1.10 | 2.33 / 1.73 | 2.92 / 2.53 | 4.56 / 1.17 |
| `inferq603__6fc70d95` | 4 / 4 | 0.46 / 0.34 | 0.25 / 0.39 | 1.39 / 1.33 | 1.49 / 1.65 | 3.82 / 1.02 |
| `alg85__sat_small` | 10 / 5 | 1.71 / 0.59 | 0.93 / 1.27 | 2.06 / 1.65 | 2.84 / 2.68 | 5.00 / 1.21 |
| `mqt-easy__qaoa_indep_qiskit_16` | 11 / 6 | 5.78 / 0.99 | 1.33 / 1.84 | 3.89 / 2.16 | 5.03 / 3.61 | 4.43 / 1.23 |
| `supermarq__qaoa_fermionic_n6` | 7 / 6 | 0.50 / 0.33 | 0.27 / 0.26 | 1.30 / 1.24 | 1.52 / 1.44 | 3.84 / 1.02 |
| `inferq603__b15a7b07` | 11 / 11 | 6.05 / 6.05 | 10.65 / 10.50 | 5.75 / 5.53 | 15.28 / 15.21 | 8.37 / 1.78 |
| `mqt-easy__qwalk-noancilla_indep_qiskit_6` | 11 / 11 | 14.24 / 14.24 | 108.77 / 110.92 | 19.28 / 18.86 | 122.15 / 123.84 | 15.07 / 3.42 |
| `mqt2040__realamprandom_indep_qiskit_22` | 4 / 4 | 1.28 / 1.28 | 3272.31 / 4.12 | 4.18 / 4.12 | 3230.15 / 6.52 | 2.29 / 2.10 |
| `mqt-easy__portfoliovqe_indep_qiskit_16` | 17 / 17 | 1645.77 / 1645.77 | 2934.45 / 3016.90 | 1058.06 / 1216.27 | 3967.72 / 4033.33 | 33.73 / 33.89 |

BEST lowered the forecast on 11 of the 16 inputs and returned the same tree
as `from-treewidth` on 13. The standalone `from-treewidth` dumps matched
byte for byte across the two builds on all 16. The extra BEST generation on
`inferq603__82b2fe98`, `qnn_15`, and `portfolioqaoa_14` was less than 1%
of the saved solve time on each. The 413 amplitude comparisons agreed within
the reported error bounds. On `realamprandom_22`, the budget fell
after the elimination tree won, which cut generation from 3.27 s to 4.12 ms
with the same final tree. `portfoliovqe_16` still spent about 3 s planning.

The closest new trees to the local default came from small graphs with
low cut ranks. With `from-treewidth` selected directly,
`supermarq__qaoa_fermionic_n6` took 1.24 ms against the default's 1.02 ms,
and `inferq603__6fc70d95` took 1.38 ms against 1.02 ms. On the latter, BEST
spent more on the extra search than it saved in the solve.
`groundstate_large_14` was already faster with forced BEST and remained so
at 2.82 ms against 5.02 ms. Its rank-decomposition width is 10.

The large forecast reductions did not make those larger cases faster than
the default. For `inferq603__82b2fe98`, selecting `from-treewidth` directly
took 20.24 ms against 2.35 ms. The width-21 `mqt2040__qnn_20` still timed out
with the new tree.
