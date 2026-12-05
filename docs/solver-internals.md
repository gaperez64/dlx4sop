# Solver internals

This guide explains how `sop-solve` chooses a solver. It covers the branch
backend and its treewidth, rank-width, and quadratic phase function (QPF)
delegates. See the [README](../README.md) for the QSOP format and normal CLI
usage.

## Implementation and references

Treewidth orders come from the in-tree
[min-fill implementation](../src/core/min_fill.c). It includes min-degree and
max-degree tie breakers. For the underlying upper-bound heuristics, see
Bodlaender and Koster,
[*Treewidth computations I. Upper bounds*](https://doi.org/10.1016/j.ic.2009.03.008),
*Information and Computation* 208(3), 2010.

Rank decompositions come from the in-tree
[rank-decomposition generators](../src/solve/rankwidth_decomp.c). The
`from-treewidth`, `min-fill-cut`, adjacent-swap, and best-of-candidates builders
are project-specific. They use the cut-rank framework of Oum and Seymour,
[*Approximating clique-width and branch-width*](https://doi.org/10.1016/j.jctb.2005.10.006),
*Journal of Combinatorial Theory, Series B* 96(4), 2006.

The whole-amplitude simplifier implements the path-sum `[HH]` and `[omega]`
rules in [`qsop_simplify.c`](../src/core/qsop_simplify.c). For these rules and
their use before a complete solver, see Huang et al.,
[*Equivalence Checking of Quantum Circuits via Path-Sum and Weighted Model
Counting*](https://doi.org/10.1007/978-3-032-22749-2_21), TACAS 2026, pp.
419--439.

## Dispatch

The branch backend is a dispatcher, not another DP algorithm. It simplifies
the residual QSOP and splits disconnected components. It sends each component
to the cheapest admitted delegate. If none wins, it branches or conditions.

```mermaid
flowchart TD
    A[residual QSOP] --> B[cache lookup and exact reductions]
    B --> C{variables or edges exhausted?}
    C -->|yes| D[direct terminal]
    C -->|no| E{disconnected?}
    E -->|yes| F[solve components and combine]
    E -->|no| G[applicability and cost estimates]
    G --> H{minimum-cost route}
    H -->|treewidth| TW[treewidth DP]
    H -->|rank-width| RW[rank-width DP]
    H -->|QPF| Q[QPF terminal]
    H -->|none| I{bounded fallback?}
    I -->|small| BR[residual branching]
    I -->|large single-Fourier| CS[cutset conditioning]
    I -->|budget stop| X[refusal]
```

The active residual phase is

```text
P(x) = c + sum_v a_v x_v + (r/2) sum_{uv in E} x_u x_v  (mod r).
```

The solver handles two terminal cases directly:

- With no active variables, earlier assignments are part of `c`. The histogram
  has one assignment in bucket `c`. Fourier mode `t` is `omega^(t*c)`.
- With variables but no edges, the variables are independent. The count path
  convolves by `delta_0 + delta_a_v` for each variable. The single-Fourier path
  computes `omega^(t*c) * product_v (1 + omega^(t*a_v))`.

An edge-free residual can still have unary phases and many assignments.

The two result shapes have different resource profiles:

| Path | Result | Residue-axis cost | Component with no delegate |
| --- | --- | --- | --- |
| count-table or all modes | exact count histogram | DP tables carry a factor of `r` | branch within `--max-vars`, otherwise refuse |
| single-Fourier | one coefficient and a certified numeric bound | no `r`-sized table | branch through the fallback limit, then condition within budgets or refuse |

With `--backend branch`, `--solve-mode auto` uses exact counting when practical.
Width and count-vector preflights may choose single-Fourier first. The solver
also retries safe count-path refusals in single-Fourier mode.
`--format residue-vector` always requests the exact count-table path.

In the default mode, a floating error disk that includes zero can trigger an
exact count through the same dispatcher. A retry gets 2,000,000 work units
plus one quarter of the floating solve's estimated work, rounded down.
The estimate adds 32 units per variable and edge (plus 32), 256 per search
node, 16 per DP table entry or join operation, and four per nanosecond of
predicted rank-width solve cost. These are the same work units used by
rank-width BEST, calibrated at four units per nanosecond. The elapsed
times have no effect on the budget.

The dispatcher charges graph scans, component builds, CRT work, and
conversion before they run. A retry uses ordered cache keys and skips
permutation-based canonicalization. Before probing a rank decomposition,
the dispatcher charges the equivalent of at least
`24 × nvars² × ceil(nvars / 64)` predicted nanoseconds before building any
order for that probe. At a connected root, the count cost comparison can
reuse the floating min-fill work estimate and refuse before computing an
elimination order. The generator and scorer charge their steps to the same
budget. Each count kernel is charged using its forecast.

With `--branch-rw-source both`, the optional native probe gets half of
the work left after reserving the primary kernel's forecast. If the optional
probe runs out of work, the dispatcher charges what it spent and keeps the
primary decomposition. Other charges that exceed the remaining allowance
stop the retry.

The count-vector guard rejects moduli of `2^28` and above. The retry caps its
workspace forecast at 8 MiB, including graph scratch, live count tables, join
scratch, count vectors, and CRT storage. A route without a usable forecast is
refused. The normal count limit from `--max-vars` still applies. The retry is
also skipped for nonzero values of these limits, which apply to floating solves:

- `--rankwidth-memory-budget-mib` and `--rankwidth-memory-budget-bytes`
- `--branch-single-delegate-max-memory-mib` and `--branch-single-cache-budget-mib`
- `--branch-single-delegate-max-width` and `--branch-single-max-fallback-vars`
- `--branch-single-delegate-max-dp-work` and `--branch-single-cutset-delegate-max-dp-work`
- `--branch-single-max-search-nodes` and `--branch-single-max-conditioning-nodes`

`--branch-single-max-stagnant-levels`, `--branch-single-cutset-depth`, and
the lookahead and reprobe options apply to floating cutset conditioning.
`--no-exact-fallback`, an explicit `--solve-mode`, or an explicit
`--single-mode-precision` disables the retry.

The solver keeps the original floating answer and radius after a refusal,
failure, or uncertified conversion. It reuses any refusal from the initial
count attempt. A result already known to be exactly zero needs no retry.
The count result replaces the floating answer if its converted disk excludes
zero or the counts prove exact zero. To check for exact cancellation, the
solver uses the occupied phase buckets to reduce the order before trying
cyclotomic arithmetic. A proved zero has zero radius and zero probability.

`--format stats` and `--stats-jsonl` report the retry status in `exact_fallback`,
the raw radius in `exact_fallback_floating_radius`, and both times in
nanoseconds from a monotonic clock. `exact_fallback_work_charged` and
`exact_fallback_work_budget` report the work spent and its limit. The retry
time is zero when auto reuses a prior refusal.
`--trace csv` records the times in `auto.floating_uncertified` and
`auto.exact_fallback_*` rows. Both rows have `items=0`.

For each connected residual, dispatch proceeds as follows:

1. Apply enabled exact reductions and consult the residual cache.
2. Evaluate variable-free and edge-free terminals.
3. Split disconnected support graphs and combine component results.
4. Compute QPF applicability and forecast the treewidth and rank-width costs.
   The first rank-width estimate includes the cost of the probe.
5. Generate a rank decomposition only if the shared route chooser says the
   optimistic rank-width estimate wins. Call the same chooser again with the
   measured rank-width forecast.
6. Run the selected delegate, or apply the mode-specific bounded fallback.

Count mode skips rank-width probing below 16 active variables. Two root
shortcuts can enter treewidth before residual recursion. They use the same
optimistic rank-width comparison so a plausible rank-width case still enters
the orchestrator.

## Delegation admission

These limits apply to the branch backend. Direct backends have separate
resource controls.

| Delegate | Count-table or all-modes path | Single-Fourier path |
| --- | --- | --- |
| treewidth | min-fill width at most 14, plus a width-18 root fast path through 2500 variables | min-fill width at most 26, DP work at most `4.0e9`, and forecast memory at most 12 GiB |
| rank-width | generated cut-rank at most 12 | AUTO checks live memory and work on wider cuts. Other sources use a cut-rank limit of 12 |

The single-Fourier CLI fast path takes treewidth on a root of width 25 or
less if the forecast rules out a rank-width probe. Width 26 enters the branch
path. Treewidth follows the
elimination-order convention, so a width-`w` factor may contain `w + 1`
variables. The memory forecast is `2^w * 128 bytes`. The 128-byte factor is a
calibrated peak estimate that includes live join data. The solver rejects an
over-budget delegate before allocation.

`--max-vars` is an exhaustive-search bound, not a width bound. The CLI defaults
to 24 on the exact count path and raises an unset value to `2^24` for
single-Fourier and auto. Width, work, and memory admission still govern large
low-width components.

## Unified cost model and rank-width joins

### Applicability and route selection

Treewidth and rank-width apply whenever they pass their admission checks. QPF
also needs a compatible result path, a supported phase order, and a
stabilizer-term bound within `--qpf-max-terms` for every requested Fourier
mode. Magic vertices raise this bound; they are not a separate gate. A route
that fails either check gets the estimate `UINT64_MAX` and is ignored.

A shared function chooses the lowest of `tw_est`, `rw_est`, and `qpf_est`.
Treewidth wins an exact tie with QPF. Rank-width must beat the cheapest other
route by `rw_min_speedup`. The solver runs this choice before and after a
rank-decomposition probe.

Define:

- `W_tw` as min-fill `sum 2^(bag size)`, multiplied by `r` on the count path.
- `T_rw`, `J_rw`, and `S_rw` as count-path rank-width table, join-pair, and
  signature forecasts.
- `T_single` as the sum of selected per-join costs for a single-Fourier rank
  decomposition, including its mix of join kernels.
- `Q` as the QPF stabilizer-term sum for the requested modes.
- `P_rw = C_rw_probe * nvars^2 * ceil(nvars / 64)` as rank-decomposition probe
  cost.
- `P_best` as the measured time spent on the optional BEST search.

The estimates are

```text
tw_est = tw_fixed_overhead_ns + C_tw_table * W_tw

qpf_est = qpf_fixed_overhead_ns + C_qpf_term_ns * Q

rw_est_count = rw_fixed_overhead_ns + rw_memory_penalty_ns
             + C_rw_table * T_rw
             + C_rw_join  * J_rw
             + C_rw_sig   * S_rw
             + P_rw

rw_est_single = rw_fixed_overhead_ns + rw_memory_penalty_ns
              + T_single + P_rw + P_best

rank-width wins iff rw_est * rw_min_speedup < min(tw_est, qpf_est)
```

Before the probe, the count path assumes the lowest possible cut-rank and
leaves out join work. It uses the measured structure after the probe and drops
the cost already paid. Single-Fourier budgets one minimum-cost join per internal
node before probing and prices the selected join mix once it has a decomposition.
AUTO starts with the elimination tree. It tries more BEST candidates when the
cheapest available route leaves room in the planning budget. BEST limits each
trial by work counted during construction and scoring. The dispatcher adds
the estimates for every attempted trial, including misses, to the rank-width
cost. If rank-width hits a resource limit, the dispatcher tries
the remaining delegates or the configured residual fallback.
Cuts above 12 must fit the rank-width memory forecast and cost at most the
forecast for the default treewidth work budget. Delegate-only solves keep the
cut-rank limit of 12 when treewidth and QPF are unavailable.

The default policy is:

| Parameter | Default |
| --- | ---: |
| `tw_fixed_overhead_ns` | 10000 |
| `rw_fixed_overhead_ns` | 20000 |
| `C_tw_table` | 4 on the count path, 16 on the single-Fourier path |
| `C_rw_table` | 80 |
| `C_rw_join` | 40 |
| `C_rw_sig` | 2000 |
| `C_rw_probe` | 2 on the count path, 8 on the single-Fourier path |
| `C_qpf_term_ns` | 250000 |
| `qpf_fixed_overhead_ns` | 20000 |
| `rw_min_speedup` | 1.1 |
| `rw_memory_penalty_ns` | 0 |

The fixed overheads, speedup threshold, and memory penalty have
`--branch-tw-*` or `--branch-rw-*` flags. The default rates are private constants in [`branch.c`](../src/solve/branch.c).

The CLI defaults to `--branch-rw-source auto`. To use only the elimination
tree, set `from-treewidth`. The `native` source uses `min-fill-cut` and
`both` compares sources where supported. The zero-initialized library API
defaults to `none`, which disables rank-width probing.

Treewidth preflight uses plain min-fill. The solve builds a
`min-fill-max-degree` order only when needed, then checks width and memory
again. If that order fails but an existing rank decomposition passes,
single-Fourier dispatch can use rank-width instead.

### Quadratic phase function tables

For rank-decomposition node `u`, let `rho_u` be cut-rank, `tau_u` the number of
magic vertices, and `chi_u` the number of retained QPF terms. The hybrid bound is

```text
chi_u <= min(stabilizer_terms(tau_u), chi_left * chi_right, 2^rho_u).
```

A node can rebuild a QPF list from its unary phase, join child lists and their
crossing form, keep the point signature table, or collapse QPF terms back to
points. A QPF record stores a mod-4 linear phase, an upper-triangular quadratic
form, and an affine binary subspace. Count mode uses exact arithmetic in
`Z[zeta_lcm(r,8)][1/2]`. The checked limits are `lcm(r,8) <= 64` and 96
variables.

For `r = 8`, groups of six T-equivalent phases use the verified six-term
decomposition from Eq. (5) of
[Qassim, Pashayan, and Gosset](https://quantum-journal.org/papers/q-2021-12-20-606/).
Other magic vertices use the two-term basis. This gives the bound
`6^(tau/6) * 2^(tau mod 6)`. QPF joins require cubic binary linear algebra in
the boundary dimension, so the term budget is still the main limit.

### Rank-width join kernels

A single-Fourier rank-width join computes

```text
H(w) = sum over P u + Q v = w of F(u) G(v) (-1)^{B(u,v)},
```

where `B` is the crossing parity. The available kernels are:

- `streaming`, which scans child signature pairs and accumulates each result
  directly in the parent table.
- `materialized`, which builds surviving transitions before batched evaluation.
- `dense`, which reads the child tables in binary coordinate order and skips zero products.
- `twist`, which factors the crossing form through rank `c` and applies
  Walsh-Hadamard transforms over the parent dimension `p` and twist dimension
  `c`.
- `tripartite`, which changes basis on all three signature tables and runs a
  matrix product for each shared GHZ assignment.

Twist costs `O(2^(p+c)(p+c) + |U| + |V|)`. A pairwise join costs
`|U| * |V|`. Even Fourier modes have `c = 0`, so twist becomes one XOR
convolution. The implementation caps `p + c` at 22.

`pairwise` chooses among streaming, materialized, and dense. `auto` compares
that choice with twist and tripartite using the model for `--rankwidth-generate best`.
It builds a twist plan only at 4096 or more forecast pairs, requires a predicted
speedup of at least 10 percent, and caps twist workspace at 512 MiB. An
explicit `twist` request removes this workspace cap. The dimension cap and any
explicit rank-width memory budget still apply. If AUTO cannot allocate the
twist plan, it uses the pairwise kernel it selected for that join.

`--rankwidth-generate best` profiles complete decompositions with the selected
join policy. Progressive search always evaluates left-deep and balanced trees,
then admits packed generators by estimated cost. The optional budget is one
fifth of the initial solve forecast, capped at five seconds. Packed trials
reserve their estimates. Sparse elimination and scoring can use the balance.

DH, Oum and exact can use whatever work remains. Oum tries values of `k` whose
`3k+1` bound can beat the current width. Exact checks subset-table memory and
prices the cut-rank passes and split search across all components. BEST compares
solve forecast first and uses peak memory to break forecast ties.
`--rankwidth-best-search exhaustive` evaluates the original generator portfolio.

The branch dispatcher uses the same candidate portfolio and work accounting.
It checks the competing route costs before admitting trials and charges for
each attempt, including trials that keep the incumbent.

Use `--rankwidth-dump-only PATH` to save the tree and exit before solving so
you can reuse it with `--rankwidth-decomposition PATH`.

Pair marking or an exact modular transform finds reachable parent coordinates.
The solver never uses numerical magnitude to test reachability.

#### Tripartite joins

For a join with signature dimensions `a`, `b`, and `c`, the compiler reads
the two parent projections and the crossing signs on pairs of basis vectors.
It reduces the signed stabilizers to local factors, EPR pairs, and GHZ triples.
It tracks one nonzero entry through the reduction to fix the scalar phase.

Each child keeps a value row for every reachable signature, including zero
amplitudes. Values stay in binary coordinate order. Full tables store basis
metadata at indices 1, 2, 4, and so on. Tripartite tables store the zero entry
followed by the basis signatures and witnesses. Pairwise and twist joins expand
this compact metadata before reading individual rows.

The three EPR counts set the shape of the product. For each of the `2^g` GHZ
assignments, a `2^p_AC × 2^p_AB` matrix multiplies a `2^p_AB × 2^p_BC`
matrix. The kernel transforms each child table in place with the transposed
local Clifford gates, then restores the parent basis and scalar. It uses the
selected floating-point precision throughout the table operations. For a large
product the kernel divides the rectangle into square tiles with side equal to
its smallest dimension. Strassen splits each tile into seven products and
reuses one scratch buffer across the tiles and GHZ assignments. The existing
blocked kernel multiplies the leaves by default. `-Dblas=enabled` uses
single-threaded OpenBLAS `cblas_zgemm` for double products whose three
dimensions are at least 32. The join packs interleaved complex values into
one buffer, reuses it across GHZ assignments and Strassen leaves, and uses
the blocked kernel if that buffer does not fit. With an OpenMP build of
OpenBLAS, the call also sets and restores the caller's OpenMP thread limit.

The default crossover is 128 for double, zero for double in an OpenBLAS
build, and 64 for long double.
`--rankwidth-strassen-crossover N` overrides it for one rank-width
single-Fourier solve. Use zero for cubic or a power of two from 2 to 4096.
The Meson options `strassen_f64_crossover` and `strassen_long_double_crossover`
set the build defaults. With tripartite forced, the planner reserves scratch
for splits that fit the memory budget and have a faster product forecast than
cubic. Failure to allocate selected scratch ends the solve with an error.

Each table carries an absolute error bound. The solver checks the computed input
and constant phases against a Taylor expansion after exact modular reduction.
A join accounts for rounding in the Hadamard gates, each matrix dot product,
and the final scalar. It also propagates each child's error through multiplication
by the other child. The solver rescales the bound with the table and reports it
in units of the unnormalized Fourier sum. This radius bounds Euclidean error.
Several kernels derive it by bounding the sum of absolute component errors,
which also bounds the Euclidean error. The CLI and the Strassen retry test
whether the Euclidean magnitude exceeds the radius, with a margin for rounding.
The CLI adds the rounding needed to normalize and print the amplitude.
This test can trigger a whole-tree cubic retry even in explicit
single-Fourier mode. For the modified EPR k=18 input, the Strassen pass
gives a normalized radius of 75.327 around a center of magnitude 53.277.
The old test used 75.345, the sum of the component magnitudes, and accepted
the Strassen result. The cubic retry reduces the radius to 73.880, which
still includes zero.
Median wall time rose from 94.3 ms to 189.6 ms on that input.
See the [EPR benchmark](join-benchmarks.md#strassen-crossover).

Each component of a cubic complex dot with inner dimension `k` sums `2k`
signed real products. In any addition tree, a term goes through at most
`2k - 1` additions and one product rounding. Fusing a multiply and add
replaces two roundings with one. `zgemm` uses exact coefficients one and
zero for the product and incoming output, respectively. Packing is exact.
The sum of absolute products in either component is bounded by the dot of
the operand magnitudes. The error fits the cubic allowance of `8 eps` per
inner index, where `eps` is machine epsilon. Each nonzero rescaled input
has norm at least one. With at most 22 bits per register, charging one
minimum normal per real operation also fits that allowance.

For Strassen, let `L` be the actual split depth, `b` the leaf side and `t`
the number of tiles along the inner dimension. Each term has a rounding
budget of `D eps`, where `D = b + 2 + 6L + (t if t > 1 else 0)`. This counts
the dot product, one input addition per operand and up to four output additions
per split, and the sum of tiles when needed. Copies are exact.

To bound the magnitude of the expanded terms, replace the quadrants of each
operand by their Frobenius norms and replace every sign in the seven products
by a plus. Each output quadrant then has a bilinear form in the two vectors of
four norms. The four coefficient matrices have squared Frobenius norms
`22, 6, 6, 22`. Cauchy-Schwarz bounds the combined norm by
`sqrt(56) ||A||_F ||B||_F`, so each split costs at most a factor of eight.
The same inequality on the tile norms combines the rectangles and GHZ batches.

The relative error along a term is at most `2D eps` when `D eps <= 1/2`.
Each real and imaginary component of an
unsigned complex product is bounded by the product of the operand magnitudes.
For a BLAS leaf, at most `2b` rounds at unit roundoff `eps/2` fit within the
dot product's `b + 2` contribution to `D eps`.
The code allows `16 eps D 8^L` for their combined contribution. Both products
use the smaller of the input's sum of absolute components and the square root
of twice that sum as a Frobenius norm bound. Each stored component has magnitude
below two. The bound includes the Hadamard and final scalar factors. The factor
`|gamma| sqrt(2^c)`, rounded up to a power of two, converts the error to the
parent table's sum of magnitudes. Child errors propagate through the exact
signed join.

The join compares both radii with the same child errors and output scale.
It limits the increase over cubic to one sixteenth of the cubic radius.
It tries fewer splits or uses cubic to meet that limit. If the Strassen
radius reaches half the computed output's sum of absolute components, the
join retries with cubic using the already transformed inputs. If the solve
kept a Strassen product and the final certificate cannot exclude zero after
allowing for output rounding, it retries the same tree with cubic throughout.

Underflow adds at most one minimum normal per rounded operation. With at most
22 bits per register, a Hadamard contributes at most `2^16` minimum normals
in Frobenius norm. The input gate sequence gains at most two under the
rounding-layer bound. The at most 11 Strassen splits amplify input errors by
at most `2^22`, and operand components stay below `2^28`. This gives at
most `2^70` minimum normals per leaf multiply, times one plus the gate
count. The leaf dot, output additions, tile sums and final transform and
scaling amplify that allowance by at most `2^26`, `2^44`, `2^24` and
`2^60`, respectively. The code allows `2^256` minimum normals times one
plus the gate count, then rounds the combined radius outwards.

Treewidth tracks rounding in each factor. QPF tracks it in each complex scalar.
When the CLI converts a count table, it subtracts counts for opposite phases
as integers before rounding the difference. An exactly cancelled pair has zero
radius. Branch can stop at an exact zero component without solving the rest.

To force this kernel, pass `--rankwidth-single-kernel tripartite`. Each
register can hold up to 22 bits. AUTO compares the kernels at the same parent
rank and budgets their workspace after accounting for live tables and signatures.
It chooses tripartite when it fits and beats both eligible alternatives.
The Strassen forecast charges seven subproducts plus tile packing and additions
at each split. BEST also charges the cubic product that may follow a rejected
split when tripartite is forced. AUTO uses cubic directly to avoid this retry
cost. See [join benchmarks](join-benchmarks.md#strassen-crossover) for the
crossover measurements.
In a CSV trace, `rankwidth.single_join.r_A`, `r_B`, and `r_C` give the
entangled bits at each register. The same prefix covers `p_AB`, `p_AC`,
`p_BC`, and `g`. When the signature geometry is unavailable, the join emits
`rankwidth.single_join.profile_unavailable` and omits those seven fields.
For tripartite joins, the `elapsed_ns` column records
coordinate setup under `coordinates`, normal-form compilation under `compile`,
basis changes and scaling under `transforms`, and multiplication under `products`.
`blas_products` counts the complex multiply-adds done by OpenBLAS at that join.
The `rankwidth.strassen_crossover` event and `rankwidth_strassen_crossover`
stat report the effective threshold. The `strassen_leaf` event reports the
leaf side kept at that join. `strassen_bound_limited` reports the forecast
leaf when the error check chose a shallower split or cubic. A whole-tree
retry emits `rankwidth.strassen_certificate_retry`. Phase timings include
both passes.

## Single-Fourier fallback and conditioning

Odd Fourier modes first apply exact degree-0/1 propagation when the unary
coefficient is `0` or `r/2`. This can cascade, expose a delegate, or prove the
subtree zero. The identity does not apply to even target modes.

When a connected component has no delegate:

- `--branch-single-fourier-fallback delegate-only` refuses immediately.
- A component through `--branch-single-max-fallback-vars`, default 64, uses
  cached residual branching.
- A larger component uses bounded cutset conditioning when
  `--branch-single-cutset-depth` is nonzero.

The CLI uses depth 16 and permits 30 stagnant levels. The zero-initialized
library API leaves conditioning off. At each node, lookahead scores both
children of each candidate. It prefers exact-zero children, then smaller
worst-child components, variable counts, and edge counts. Enabled propagation
and optional materialized `[HH]` reduction run during lookahead. The solver
rechecks delegation as residuals shrink.

The default shortlist ranks Hadamard unlock counts, then degree. An unlock is a
neighbor one pin away from an exact `[HH]` reduction. If there is no unlock
signal, `--branch-shadow auto|on` can use a coefficient-free shadow graph. The
graph removes degree-0/1 vertices and series-reduces degree-2 vertices. It only
ranks real candidates; the solver never sends it to a delegate. The CLI
default is `off`.

Important conditioning defaults are:

| Option | Default |
| --- | ---: |
| `--branch-single-cutset-depth` | 16 |
| `--branch-single-lookahead-candidates` | 8 |
| `--branch-single-max-conditioning-nodes` | 4096 |
| `--branch-single-delegate-reprobe-interval` | 2 |
| `--branch-single-max-stagnant-levels` | 30 |
| `--branch-single-max-search-nodes` | 10000000 |
| `--branch-single-cache-budget-mib` | 256 |
| `--branch-single-cache-min-vars` | 12 |

The solver refuses when a budget runs out.

## Weighted model counting export

`sop2wmc --encoding auto` uses `peel1` preprocessing unless disabled. It chooses
`amp-soft` or `amp-block` from structural coverage and expected output size.
WPCNF is weighted DIMACS CNF. The concrete encodings are:

| Encoding | Contract |
| --- | --- |
| `residue-accumulator` | one DIMACS CNF for each residue, usable with an integer model counter |
| `amp-and` | one WPCNF with hard Tseitin AND constraints and auxiliary complex weights |
| `amp-soft` | one WPCNF with implication auxiliaries weighted by `omega^b - 1` |
| `residue-fourier` | one WPCNF block per Fourier exponent followed by an outer inverse transform |
| `amp-block` | one WPCNF that compresses eligible complete bipartite sign-edge blocks |

Amplitude encodings satisfy

```text
raw_amplitude = weighted_model_count * amplitude_factor
amplitude = raw_amplitude * 2^(-normalization_h / 2).
```

For residue encodings,

```text
raw_amplitude = sum_k counts[k] * exp(2*pi*i*k/r).
```

Metadata comments record the encoding, variable map, normalization, and
reconstruction rule. Run `sop2wmc --help` for preprocessing, Fourier-inner,
and block-threshold options.

## Runtime controls

Run `sop-solve --help-advanced` for the full flag list. The main groups are:

- Backend and mode: `--backend`, `--solve-mode`, `--max-vars`,
  `--treewidth-order`, `--fourier-target-mode`, and `--qpf-max-terms`.
- Cost policy: `--branch-rw-source`, `--branch-rw-min-speedup`, fixed overheads,
  and the rank-width memory penalty.
- Single-Fourier admission: delegate width, DP work, and memory limits.
- Search: fallback, propagation, materialized reduction, conditioning, cache,
  and shadow controls.
- Standalone rank-width policy: memory, join strategy, single-mode kernel,
  best-search policy, and Fourier kernel.
- Observability: `--format stats`, `--trace csv`, and `--stats-jsonl PATH`.

The process reads no solver-tuning environment variables.

## Calibrating the cost model

Branch calibration supports the count-table path:

```sh
build/sop-solve --backend branch --solve-mode count-table \
  --branch-calibrate-backends --stats-jsonl calib.jsonl instance.qsop
```

Calibration ignores the cost comparison but keeps delegate caps. JSONL records
contain forecasts, actual times, probe time, and decomposition-generation time
for both DP backends. For twist calibration, use
`scripts/calibrate_rankwidth_cost.py`. It records join structure, predicted
cost, workspace, and actual time.

## Observing a run

`--format stats` reports delegate counts, skips, widths, table and join work,
QPF activity, and conditioning termination. The main rank-width fields are
`rankwidth_predicted_solve_ns`, `rankwidth_predicted_peak_bytes`, predicted
join counts by kernel, and the `rankwidth_planner_*` counters.
`rankwidth_streaming_join_events`, `rankwidth_materialized_join_events`,
`rankwidth_dense_join_events`, `rankwidth_twist_join_events`, and
`rankwidth_tripartite_join_events` report the realized kernel mix.

`join_pairs` counts arithmetic work. A pairwise join counts child signature
pairs. A twist join includes Walsh-Hadamard butterflies and binned rows.

`--trace csv` writes `phase,depth,items,elapsed_ns` records to stderr. Per-node
`rankwidth.single_join.*` phases report dimensions, predicted time, workspace,
the selected kernel, and actual join time. `--stats-jsonl PATH` adds route and
veto data for each decision. Conditioning child records require
`--branch-single-diagnose-conditioning`.
