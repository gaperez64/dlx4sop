/* Shared single-Fourier join cost model. Decomposition planning calls this with structural
 * forecasts. The realized join selector calls it with the table sizes and ranks it observes.
 * Keeping the decision in one place prevents the planner and executor from optimizing for
 * different algorithms. */
#include "../core/qsop_internal.h"
#include "rankwidth_internal.h"
#include "rankwidth_tripartite.h"

#include <limits.h>

/* Nanosecond coefficients fitted from the controlled twist family at k = 6 through 10. The
 * calibration used no real benchmark case. scripts/calibrate_rankwidth_cost.py emits the
 * structural features, realized join times, and robust per-unit summaries needed to refit them.
 * The cache-pressure term models the measured increase in pair cost once the two dense shore
 * spaces outgrow the near caches. */
#define RW_COST_JOIN_FIXED_NS UINT64_C(2500)
#define RW_COST_TABLE_STATE_NS UINT64_C(35)
#define RW_COST_STREAM_PAIR_NS UINT64_C(52)
#define RW_COST_MATERIALIZED_PAIR_NS UINT64_C(153)
#define RW_COST_DENSE_PAIR_NS UINT64_C(54)
#define RW_COST_TWIST_OP_NS UINT64_C(3)
#define RW_COST_TWIST_PLAN_WORD_NS UINT64_C(24)
#define RW_COST_TWIST_BIN_NS UINT64_C(120)
#define RW_COST_STREAM_CACHE_DIVISOR UINT64_C(5)
#define RW_COST_MATERIALIZED_CACHE_DIVISOR UINT64_C(3)
#define RW_COST_DENSE_CACHE_DIVISOR UINT64_C(5)

uint64_t rw_single_minimum_join_ns(uint32_t nvars) {
  return nvars == 0 ? 0 : (nvars - 1U) * RW_COST_JOIN_FIXED_NS;
}

static uint64_t pow2_saturating(uint32_t exponent) {
  return exponent >= 64U ? UINT64_MAX : UINT64_C(1) << exponent;
}

static uint64_t add_cost(uint64_t fixed, uint64_t coefficient, uint64_t units) {
  return qsop_saturating_add_u64(fixed, qsop_saturating_mul_u64(coefficient, units));
}

static uint64_t pair_cache_cost(uint64_t pairs, uint64_t left_dense, uint64_t right_dense,
                                uint64_t divisor) {
  const uint64_t dense_shores = qsop_saturating_add_u64(left_dense, right_dense);
  const uint64_t pressure = dense_shores / divisor;
  return qsop_saturating_mul_u64(pairs, pressure);
}

static bool reserve_pair_lookups(uint64_t *workspace, uint64_t lookups, uint64_t limit) {
  if (!lookups || *workspace > limit || lookups > limit - *workspace) {
    return false;
  }
  *workspace += lookups;
  return true;
}

/* Signature-pool entries survive child table reclamation. Charge one pool entry per
 * table row, as in the structural forecast, where pool interning is not simulated. */
uint64_t rw_single_live_bytes(uint64_t pool_rows, uint64_t table_rows, size_t words,
                              size_t value_size) {
  const uint64_t pool_stride = (uint64_t)(words + 1U) * sizeof(uint64_t);
  const uint64_t table_stride = (uint64_t)words * sizeof(uint64_t) + 32U + 2U * value_size;
  return qsop_saturating_add_u64(qsop_saturating_mul_u64(pool_rows, pool_stride),
                                 qsop_saturating_mul_u64(table_rows, table_stride));
}

bool rw_single_workspace_limit(uint64_t budget, uint64_t live_bytes, uint64_t *workspace) {
  if (budget == 0U) {
    *workspace = UINT64_MAX;
    return true;
  }
  *workspace = budget >= live_bytes ? budget - live_bytes : 0U;
  return budget >= live_bytes;
}

bool rw_speedup_margin_wins(uint64_t candidate, uint64_t baseline) {
  const uint64_t quotient = baseline / RW_SINGLE_AUTO_MIN_SPEEDUP_NUM;
  const uint64_t remainder = baseline % RW_SINGLE_AUTO_MIN_SPEEDUP_NUM;
  const uint64_t threshold =
      quotient * RW_SINGLE_AUTO_MIN_SPEEDUP_DEN +
      (remainder * RW_SINGLE_AUTO_MIN_SPEEDUP_DEN) / RW_SINGLE_AUTO_MIN_SPEEDUP_NUM;
  return candidate <= threshold;
}

/* The plan's pivot rows and coordinates stay live throughout the contraction. */
static uint64_t twist_workspace_bytes(uint32_t parent_dim, uint32_t crossing_rank, uint32_t nvars,
                                      bool want_twist, size_t value_size) {
  const uint64_t words = qsop_bitset_words(nvars);
  const uint64_t basis = (uint64_t)nvars * (words + 1U) * sizeof(uint64_t);
  const uint64_t plan = want_twist ? 2U * basis + RW_TWIST_MAX_DIM * sizeof(uint32_t) : basis;
  const uint64_t n_pc = UINT64_C(1) << (parent_dim + crossing_rank);
  const uint64_t n_p = UINT64_C(1) << parent_dim;
  const uint64_t planes = (4U * n_pc + 2U * n_p) * value_size;
  const uint64_t coords = 6U * n_p * sizeof(uint32_t);
  const uint64_t reach =
      (3U * n_p + 2U * qsop_bitset_words((uint32_t)n_p) + 2U * words) * sizeof(uint64_t);
  return plan + planes + coords + reach;
}

rw_single_join_forecast_t
rw_single_join_forecast(qsop_rankwidth_single_kernel_t kernel, uint64_t left_entries,
                        uint64_t right_entries, uint64_t parent_entries, uint32_t left_dim,
                        uint32_t right_dim, uint32_t parent_dim, uint32_t crossing_rank,
                        uint32_t nvars, bool want_twist,
                        qsop_rankwidth_single_precision_t precision, uint64_t materialize_max_pairs,
                        uint64_t workspace_limit, uint64_t realized_dense_pairs) {
  rw_single_join_forecast_t out = {
      .feasible = true,
      .selected = RW_SINGLE_JOIN_STREAMING,
      .pairwise_ns = UINT64_MAX,
      .twist_ns = UINT64_MAX,
      .tripartite_ns = UINT64_MAX,
      .selected_ns = UINT64_MAX,
      .left_entries = left_entries,
      .right_entries = right_entries,
      .parent_entries = parent_entries,
      .left_dim = left_dim,
      .right_dim = right_dim,
      .parent_dim = parent_dim,
      .crossing_rank = crossing_rank,
  };
  const uint64_t pairs = qsop_saturating_mul_u64(left_entries, right_entries);
  const uint64_t states =
      qsop_saturating_add_u64(qsop_saturating_add_u64(left_entries, right_entries), parent_entries);
  const uint64_t state_cost = qsop_saturating_mul_u64(RW_COST_TABLE_STATE_NS, states);
  const uint64_t left_dense = pow2_saturating(left_dim);
  const uint64_t right_dense = pow2_saturating(right_dim);
  uint64_t stream_ns = add_cost(RW_COST_JOIN_FIXED_NS, RW_COST_STREAM_PAIR_NS, pairs);
  stream_ns = qsop_saturating_add_u64(
      stream_ns, pair_cache_cost(pairs, left_dense, right_dense, RW_COST_STREAM_CACHE_DIVISOR));
  stream_ns = qsop_saturating_add_u64(stream_ns, state_cost);

  /* The CSR keeps its items and offsets through construction and execution.
   * f64 trades the two construction cursors for four execution row buffers. */
  const bool f64 = precision == QSOP_RANKWIDTH_SINGLE_PRECISION_F64;
  const uint64_t offsets = add_cost(sizeof(uint32_t), sizeof(uint32_t), left_entries);
  const uint64_t cursors =
      qsop_saturating_mul_u64(left_entries, (f64 ? 2U : 1U) * sizeof(uint32_t));
  const uint64_t rows = f64 ? qsop_saturating_mul_u64(right_entries, 4U * sizeof(double)) : 0U;
  const uint64_t transition_bytes = add_cost(
      qsop_saturating_add_u64(offsets, cursors > rows ? cursors : rows), UINT64_C(16), pairs);
  uint64_t materialized_ns = UINT64_MAX;
  if (pairs <= UINT32_MAX && (materialize_max_pairs == 0U || pairs <= materialize_max_pairs) &&
      transition_bytes <= workspace_limit) {
    materialized_ns = add_cost(RW_COST_JOIN_FIXED_NS, RW_COST_MATERIALIZED_PAIR_NS, pairs);
    materialized_ns = qsop_saturating_add_u64(
        materialized_ns,
        pair_cache_cost(pairs, left_dense, right_dense, RW_COST_MATERIALIZED_CACHE_DIVISOR));
    materialized_ns = qsop_saturating_add_u64(materialized_ns, state_cost);
  }

  const uint64_t dense_pairs =
      min_u64(qsop_saturating_mul_u64(left_dense, right_dense), realized_dense_pairs);
  out.dense_pairs = dense_pairs;
  uint64_t dense_ns = UINT64_MAX;
  if (dense_pairs <= RW_DENSE_REFERENCE_MAX_VALUES) {
    dense_ns = add_cost(RW_COST_JOIN_FIXED_NS, RW_COST_DENSE_PAIR_NS, dense_pairs);
    dense_ns =
        qsop_saturating_add_u64(dense_ns, pair_cache_cost(dense_pairs, left_dense, right_dense,
                                                          RW_COST_DENSE_CACHE_DIVISOR));
    dense_ns = qsop_saturating_add_u64(dense_ns, state_cost);
  }

  rw_single_join_kind_t pair_kind = RW_SINGLE_JOIN_STREAMING;
  uint64_t pair_ns = stream_ns;
  uint64_t pair_bytes = 0U;
  if (materialized_ns < pair_ns) {
    pair_kind = RW_SINGLE_JOIN_MATERIALIZED;
    pair_ns = materialized_ns;
    pair_bytes = transition_bytes;
  }
  if (dense_ns < pair_ns) {
    pair_kind = RW_SINGLE_JOIN_DENSE;
    pair_ns = dense_ns;
    pair_bytes = 0U;
  }
  out.pairwise_ns = pair_ns;
  out.pairwise_workspace_bytes = pair_bytes;
  out.pairwise = pair_kind;

  if (parent_dim + crossing_rank <= RW_TWIST_MAX_DIM &&
      (!rw_single_kernel_is_auto(kernel) || pairs >= RW_TWIST_AUTO_MIN_PAIRS)) {
    const uint32_t pc = parent_dim + crossing_rank;
    const uint64_t transform_ops = qsop_saturating_add_u64(
        qsop_saturating_mul_u64(pow2_saturating(pc), (uint64_t)pc + 1U),
        qsop_saturating_mul_u64(pow2_saturating(parent_dim), (uint64_t)parent_dim + 1U));
    out.twist_ops = qsop_saturating_add_u64(transform_ops,
                                            qsop_saturating_add_u64(left_entries, right_entries));
    out.twist_workspace_bytes = twist_workspace_bytes(parent_dim, crossing_rank, nvars, want_twist,
                                                      rw_single_value_size(precision));
    const uint64_t plan_units = qsop_saturating_mul_u64(
        qsop_bitset_words(nvars), (uint64_t)left_dim + right_dim + parent_dim + crossing_rank + 1U);
    uint64_t twist_ns = add_cost(RW_COST_JOIN_FIXED_NS, RW_COST_TWIST_OP_NS, out.twist_ops);
    twist_ns = qsop_saturating_add_u64(
        twist_ns, qsop_saturating_mul_u64(RW_COST_TWIST_PLAN_WORD_NS, plan_units));
    twist_ns =
        qsop_saturating_add_u64(twist_ns, qsop_saturating_mul_u64(RW_COST_TWIST_BIN_NS, states));
    out.twist_ns = twist_ns;
    const uint64_t twist_limit = rw_single_kernel_is_auto(kernel)
                                     ? min_u64(workspace_limit, RW_TWIST_AUTO_MAX_BYTES)
                                     : workspace_limit;
    out.twist_feasible = out.twist_workspace_bytes <= twist_limit;
  }

  switch (kernel) {
  case QSOP_RANKWIDTH_SINGLE_KERNEL_STREAMING:
    out.selected = RW_SINGLE_JOIN_STREAMING;
    out.selected_ns = stream_ns;
    out.selected_workspace_bytes = 0U;
    break;
  case QSOP_RANKWIDTH_SINGLE_KERNEL_MATERIALIZED:
    out.selected = RW_SINGLE_JOIN_MATERIALIZED;
    out.selected_ns = materialized_ns;
    out.selected_workspace_bytes = transition_bytes;
    out.feasible = materialized_ns != UINT64_MAX;
    break;
  case QSOP_RANKWIDTH_SINGLE_KERNEL_DENSE:
    out.selected = RW_SINGLE_JOIN_DENSE;
    out.selected_ns = dense_ns;
    out.selected_workspace_bytes = 0U;
    out.feasible = dense_ns != UINT64_MAX;
    break;
  case QSOP_RANKWIDTH_SINGLE_KERNEL_TWIST:
    out.selected = RW_SINGLE_JOIN_TWIST;
    out.selected_ns = out.twist_ns;
    out.selected_workspace_bytes = out.twist_workspace_bytes;
    out.feasible = out.twist_feasible;
    break;
  case QSOP_RANKWIDTH_SINGLE_KERNEL_TRIPARTITE:
    out.selected = RW_SINGLE_JOIN_TRIPARTITE;
    out.feasible = false; /* rw_consider_tripartite adds the profile-dependent candidate. */
    break;
  case QSOP_RANKWIDTH_SINGLE_KERNEL_PAIRWISE:
    out.selected = pair_kind;
    out.selected_ns = pair_ns;
    out.selected_workspace_bytes = pair_bytes;
    break;
  case QSOP_RANKWIDTH_SINGLE_KERNEL_AUTO:
  default:
    out.selected = pair_kind;
    out.selected_ns = pair_ns;
    out.selected_workspace_bytes = pair_bytes;
    if (out.twist_feasible && rw_speedup_margin_wins(out.twist_ns, pair_ns)) {
      out.selected = RW_SINGLE_JOIN_TWIST;
      out.selected_ns = out.twist_ns;
      out.selected_workspace_bytes = out.twist_workspace_bytes;
    }
    break;
  }
  /* Complete tables can use full signatures when the projection, crossing and
   * parent-signature lookups do not fit alongside the kernel's other scratch. */
  if (left_dim <= RW_DENSE_REFERENCE_MAX_DIM && right_dim <= RW_DENSE_REFERENCE_MAX_DIM &&
      parent_dim <= RW_DENSE_REFERENCE_MAX_DIM) {
    const uint64_t lookups = (left_dense + 2U * right_dense) * sizeof(uint64_t) +
                             pow2_saturating(parent_dim) * sizeof(uint32_t);
    out.use_pair_lookups =
        reserve_pair_lookups(&out.pairwise_workspace_bytes, lookups, workspace_limit);
    if (out.selected != RW_SINGLE_JOIN_TWIST && out.selected != RW_SINGLE_JOIN_TRIPARTITE) {
      out.use_pair_lookups =
          reserve_pair_lookups(&out.selected_workspace_bytes, lookups, workspace_limit);
    }
  }
  return out;
}

/* Product-only fit to the pinned square and inner-tiled sweeps in join-benchmarks.md. */
static uint64_t tripartite_product_ps(size_t side, bool f64) {
  if (f64) {
    return side < 256 ? 240 : side == 256 ? 305 : side == 512 ? 350 : 365;
  }
  return side < 512 ? 4350 : side == 512 ? 4450 : 4540;
}

uint64_t rw_tripartite_product_ns(size_t side, size_t inner, uint64_t products, size_t leaf,
                                  qsop_rankwidth_single_precision_t precision) {
  const bool f64 = precision == QSOP_RANKWIDTH_SINGLE_PRECISION_F64;
  if (!leaf) {
    if (side == 1) {
      return 9 * products; /* Keep the preexisting estimate for the skinny products. */
    }
    const uint64_t ps = tripartite_product_ps(side, f64) + (inner > side ? (f64 ? 20 : 150) : 0);
    return (products * ps + 999) / 1000;
  }
  uint64_t tile_ps = tripartite_product_ps(leaf, f64) * leaf * leaf * leaf;
  for (size_t h = leaf; h < side; h *= 2) {
    const size_t n = 2 * h;
    const uint64_t combine_ns = f64 ? (n < 256 ? 11 + n / 32 : 10 + n / 13)
                                    : (n < 256 ? 55 + n / 2 : 65 + n * 2 / 5);
    tile_ps = 7 * tile_ps + 1000 * combine_ns * h * h;
  }
  if (inner > side) {
    tile_ps += 1000 * (f64 ? 4 : 12 + side / 16) * side * side;
  }
  return (tile_ps * (products / ((uint64_t)side * side * side)) + 999) / 1000;
}

void rw_consider_tripartite(rw_single_join_forecast_t *forecast,
                            qsop_rankwidth_single_kernel_t kernel, uint32_t a, uint32_t b,
                            uint32_t c, const rw_tripartite_profile_t *profile,
                            qsop_rankwidth_single_precision_t precision, size_t crossover,
                            uint64_t workspace_limit) {
  const bool force = kernel == QSOP_RANKWIDTH_SINGLE_KERNEL_TRIPARTITE;
  if (a > RW_DENSE_REFERENCE_MAX_DIM || b > RW_DENSE_REFERENCE_MAX_DIM ||
      c > RW_DENSE_REFERENCE_MAX_DIM) {
    return;
  }
  const uint64_t left = pow2_saturating(a), right = pow2_saturating(b), parent = pow2_saturating(c);
  const uint64_t states = left + right + parent;
  const uint64_t d = (uint64_t)a + b + c + 1U;
  const uint64_t square = d * d;
  const uint64_t limit =
      force ? workspace_limit : min_u64(workspace_limit, RW_TWIST_AUTO_MAX_BYTES);
  /* The gate list and product scratch coexist. On a tight budget use the cubic product. */
  uint64_t bytes = UINT64_C(32768) + 20U * square;
  size_t leaf = 0, scratch = 0;
  uint64_t product_ns = 0;
  bool use_blas = false;
  if (profile) {
    const uint64_t products = pow2_saturating(
        profile->p_ab + profile->p_ac + profile->p_bc + profile->g);
    const size_t inner = (size_t)1 << profile->p_ab;
    const size_t side =
        rw_strassen_side((size_t)1 << profile->p_ac, inner, (size_t)1 << profile->p_bc);
#ifdef HAVE_OPENBLAS
    if (precision == QSOP_RANKWIDTH_SINGLE_PRECISION_F64 && bytes <= limit) {
      const size_t blas_bytes = rw_tripartite_blas_workspace((size_t)1 << profile->p_ac, inner,
                                                           (size_t)1 << profile->p_bc);
      if (blas_bytes && blas_bytes <= limit - bytes) {
        bytes += blas_bytes;
        use_blas = true;
      }
    }
#endif
    product_ns = rw_tripartite_product_ns(side, inner, products, 0, precision);
    /* A rejected product adds a full cubic product. AUTO uses cubic directly. */
    if (force && crossover >= 2 && bytes <= limit) {
      uint64_t fastest = product_ns;
      for (size_t trial = crossover / 2; trial < side; trial *= 2) {
        const uint64_t ns = rw_tripartite_product_ns(side, inner, products, trial, precision);
        const size_t needed =
            rw_strassen_workspace(side, inner, trial, rw_single_value_size(precision));
        if (ns < fastest && needed <= limit - bytes) {
          fastest = ns;
          leaf = trial;
          scratch = needed;
        }
      }
      if (leaf) {
        product_ns = qsop_saturating_add_u64(product_ns, fastest);
      }
    }
  }
  bytes += scratch;
  /* Controlled f64 central joins: compile p90 at k = 3..22 and transform medians at k = 8..22. */
  uint64_t ns = RW_COST_JOIN_FIXED_NS + square * square / 4U + square * states / 135U + product_ns;
  ns = add_cost(ns, 192U, states);
  forecast->tripartite_ns = ns;
  if (!force && kernel != QSOP_RANKWIDTH_SINGLE_KERNEL_AUTO) {
    return;
  }

  const bool feasible = bytes <= limit;
  if (force || (feasible && ns < forecast->pairwise_ns &&
                (!forecast->twist_feasible || ns < forecast->twist_ns))) {
    forecast->selected = RW_SINGLE_JOIN_TRIPARTITE;
    forecast->selected_ns = ns;
    forecast->selected_workspace_bytes = bytes;
    forecast->strassen_leaf = leaf;
    forecast->use_blas = use_blas;
    forecast->feasible = feasible;
  }
}
