#include "cost.h"
#include "../core/qsop_internal.h"
#include "rankwidth_tripartite.h"

#include <limits.h>
#include <stdlib.h>

/* Nanosecond coefficients from the controlled twist family at k = 6 through 10.
 * scripts/calibrate_rankwidth_cost.py emits the measurements for refitting.
 * The cache term prices pairs once the two dense shores outgrow the near caches. */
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

uint64_t rw_binary_signature_bound(uint32_t exponent) {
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
  const uint64_t left_dense = rw_binary_signature_bound(left_dim);
  const uint64_t right_dense = rw_binary_signature_bound(right_dim);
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
        qsop_saturating_mul_u64(rw_binary_signature_bound(pc), (uint64_t)pc + 1U),
        qsop_saturating_mul_u64(rw_binary_signature_bound(parent_dim), (uint64_t)parent_dim + 1U));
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
                             rw_binary_signature_bound(parent_dim) * sizeof(uint32_t);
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
    const uint64_t combine_ns =
        f64 ? (n < 256 ? 11 + n / 32 : 10 + n / 13) : (n < 256 ? 55 + n / 2 : 65 + n * 2 / 5);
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
  const uint64_t left = rw_binary_signature_bound(a), right = rw_binary_signature_bound(b),
                 parent = rw_binary_signature_bound(c);
  const uint64_t states = left + right + parent;
  const uint64_t d = (uint64_t)a + b + c + 1U;
  const uint64_t square = d * d;
  const uint64_t limit =
      force ? workspace_limit : min_u64(workspace_limit, RW_TWIST_AUTO_MAX_BYTES);
  /* The gate list and product scratch coexist. On a tight budget use the cubic product. */
  uint64_t bytes = UINT64_C(32768) + 20U * square;
  size_t leaf = 0, scratch = 0;
  uint64_t product_ns = 0;
  if (profile) {
    const uint64_t products =
        rw_binary_signature_bound(profile->p_ab + profile->p_ac + profile->p_bc + profile->g);
    const size_t inner = (size_t)1 << profile->p_ab;
    const size_t side =
        rw_strassen_side((size_t)1 << profile->p_ac, inner, (size_t)1 << profile->p_bc);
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
    forecast->feasible = feasible;
  }
}

static qsop_rankwidth_decomposition_options_t
normalize_single_decomposition_options(const qsop_rankwidth_decomposition_options_t *options) {
  qsop_rankwidth_decomposition_options_t normalized = {0};
  if (options != NULL) {
    normalized = *options;
  }
  if (normalized.kernel > RW_SINGLE_KERNEL_LEGACY_AUTO) {
    normalized.kernel = QSOP_RANKWIDTH_SINGLE_KERNEL_AUTO;
  }
  if (normalized.precision > QSOP_RANKWIDTH_SINGLE_PRECISION_LONG_DOUBLE) {
    normalized.precision = QSOP_RANKWIDTH_SINGLE_PRECISION_F64;
  }
  return normalized;
}

/* Both forecasts measure the same cuts. Count tables cap reachable signatures by
 * the child pair count and track linear rows. Single-Fourier prices each join's
 * kernel from its full signature spaces and accounts for live workspace. */
static bool decomposition_structure(const qsop_instance_t *qsop,
                                    const qsop_rankwidth_decomposition_t *decomposition,
                                    const uint64_t *adj,
                                    const qsop_rankwidth_decomposition_options_t *o,
                                    uint32_t crossover, rw_decomposition_score_t *out,
                                    uint64_t *join_ns_out, qsop_work_budget_t *budget,
                                    qsop_error_t *error) {
  uint64_t *owned_adj = NULL;
  const size_t words = decomposition->words;
  if (adj == NULL) {
    adj = owned_adj = rw_adjacency_bitsets_bounded(qsop, words, budget, error);
    if (adj == NULL) {
      return false;
    }
  }
  const bool single = o != NULL;
  const size_t nnodes = decomposition->nnodes ? decomposition->nnodes : 1U;
  uint64_t *all = calloc(words ? words : 1U, sizeof(*all));
  uint64_t *right = calloc(words ? words : 1U, sizeof(*right));
  void *geometry = calloc(nnodes, single ? sizeof(uint32_t) : sizeof(uint64_t));
  uint32_t *cut_ranks = geometry;
  uint64_t *signature_counts = geometry;
  bool ok = all != NULL && right != NULL && geometry != NULL;
  if (!ok) {
    if (single) {
      qsop_delegate_refuse(error,
                           "out of memory while scoring rankwidth single-mode decomposition");
    } else {
      qsop_rankwidth_refuse(error, "out of memory while forecasting rankwidth table pressure");
    }
    goto done;
  }
  for (uint32_t v = 0; v < decomposition->nvars; v++) {
    qsop_bitset_set(all, v);
  }

  rw_decomposition_score_t score = {.single_feasible = single};
  const size_t value_size = single ? rw_single_value_size(o->precision) : 0U;
  uint64_t pool_rows = 0, live_rows = 0, join_ns = 0, cubic_join_ns = 0, leaf_ns = 0;
  bool may_retry = false, left_deep = true;
  uint64_t linear_rows = 1U;
  for (uint32_t i = 0; i < decomposition->postorder_len; i++) {
    if (!qsop_charge_work(budget, 1U + 2U * words)) {
      ok = false;
      break;
    }
    const uint32_t node_id = decomposition->postorder[i];
    const rw_node_t *node = &decomposition->nodes[node_id];
    uint32_t cut_rank = 0U;
    if (node_id != decomposition->root) {
      const uint64_t *left = node_vars_const(decomposition, node_id);
      qsop_bitset_copy(right, all, words);
      qsop_bitset_and_not(right, left, words);
      cut_rank = rw_cut_rank_bitsets_bounded(decomposition->nvars, adj, left, right, words, NULL,
                                             budget, error);
      if (cut_rank == UINT32_MAX) {
        ok = false;
        break;
      }
    }
    if (cut_rank > score.cutrank_width) {
      score.cutrank_width = cut_rank;
    }
    uint64_t signatures = rw_binary_signature_bound(cut_rank);
    if (!single) {
      uint64_t reachable = 2U;
      if (node->kind == RW_NODE_JOIN) {
        reachable =
            qsop_saturating_mul_u64(signature_counts[node->left], signature_counts[node->right]);
        qsop_add_saturating_u64(&score.join_pair_forecast, reachable);
        left_deep &= decomposition->nodes[node->right].kind == RW_NODE_LEAF;
        qsop_add_saturating_u64(&linear_rows, signature_counts[node->left]);
      }
      signatures = signature_counts[node_id] = min_u64(signatures, reachable);
    } else {
      cut_ranks[node_id] = cut_rank;
      qsop_add_saturating_u64(&pool_rows, signatures);
      qsop_add_saturating_u64(&live_rows, signatures);
      uint64_t live = rw_single_live_bytes(pool_rows, live_rows, words, value_size);
      uint64_t workspace_limit;
      if (!rw_single_workspace_limit(o->memory_budget_bytes, live, &workspace_limit)) {
        score.single_feasible = false;
      }
      if (node->kind == RW_NODE_LEAF) {
        leaf_ns = add_cost(leaf_ns, RW_COST_TABLE_STATE_NS, signatures);
      } else {
        const uint64_t left_count = rw_binary_signature_bound(cut_ranks[node->left]);
        const uint64_t right_count = rw_binary_signature_bound(cut_ranks[node->right]);
        qsop_add_saturating_u64(&score.join_pair_forecast,
                                qsop_saturating_mul_u64(left_count, right_count));
        const uint32_t crossing_rank = rw_cut_rank_bitsets_bounded(
            decomposition->nvars, adj, node_vars_const(decomposition, node->left),
            node_vars_const(decomposition, node->right), decomposition->words, NULL, budget, error);
        if (crossing_rank == UINT32_MAX) {
          ok = false;
          break;
        }
        rw_single_join_forecast_t join = rw_single_join_forecast(
            o->kernel, left_count, right_count, signatures, cut_ranks[node->left],
            cut_ranks[node->right], cut_rank, o->even_target_mode ? 0U : crossing_rank, qsop->nvars,
            !o->even_target_mode, o->precision, RW_MATERIALIZE_JOIN_MAX_PAIRS_DEFAULT,
            workspace_limit, UINT64_MAX);
        const uint32_t dims[] = {cut_ranks[node->left], cut_ranks[node->right], cut_rank};
        rw_single_join_forecast_t trial = join;
        rw_consider_tripartite(&trial, o->kernel, dims[0], dims[1], dims[2], NULL, o->precision,
                               crossover, workspace_limit);
        if (trial.selected == RW_SINGLE_JOIN_TRIPARTITE && !trial.feasible) {
          join = trial;
        } else if (trial.selected == RW_SINGLE_JOIN_TRIPARTITE) {
          if (node_id == decomposition->root) {
            qsop_bitset_zero(right, decomposition->words);
          }
          const uint64_t *shores[] = {node_vars_const(decomposition, node->left),
                                      node_vars_const(decomposition, node->right), right};
          rw_tripartite_profile_t profile;
          const bool require_profile =
              budget != NULL || o->kernel == QSOP_RANKWIDTH_SINGLE_KERNEL_TRIPARTITE;
          if (rw_structural_tripartite_profile_bounded(adj, qsop->nvars, decomposition->words,
                                                       shores, dims, o->even_target_mode, &profile,
                                                       budget, require_profile ? error : NULL)) {
            rw_consider_tripartite(&join, o->kernel, dims[0], dims[1], dims[2], &profile,
                                   o->precision, crossover, workspace_limit);
            if (join.strassen_leaf) {
              may_retry = true;
              rw_consider_tripartite(&trial, o->kernel, dims[0], dims[1], dims[2], &profile,
                                     o->precision, 0, workspace_limit);
            }
          } else if (require_profile) {
            ok = false;
            break;
          }
        }
        if (!join.feasible) {
          score.single_feasible = false;
        } else if (score.single_feasible) {
          join_ns = qsop_saturating_add_u64(join_ns, join.selected_ns);
          cubic_join_ns = qsop_saturating_add_u64(
              cubic_join_ns, join.strassen_leaf ? trial.selected_ns : join.selected_ns);
        }
        live = qsop_saturating_add_u64(live, join.selected_workspace_bytes);
        if (live_rows != UINT64_MAX) {
          live_rows -= left_count + right_count;
        }
        if (join.selected == RW_SINGLE_JOIN_TWIST) {
          score.single_twist_joins++;
        } else if (join.selected == RW_SINGLE_JOIN_TRIPARTITE) {
          score.single_tripartite_joins++;
        } else {
          score.single_pairwise_joins++;
        }
      }
      if (live > score.single_peak_bytes) {
        score.single_peak_bytes = live;
      }
    }
    const uint64_t entries = qsop_saturating_mul_u64(signatures, qsop->r);
    if (entries > score.table_forecast) {
      score.table_forecast = entries;
    }
  }
  if (ok) {
    if (single) {
      /* A rejected certificate reruns the tree with cubic products and the same live tables. */
      if (may_retry) {
        qsop_add_saturating_u64(&join_ns, cubic_join_ns);
        qsop_add_saturating_u64(&leaf_ns, leaf_ns);
      }
      *join_ns_out = score.single_feasible ? join_ns : UINT64_MAX;
      score.single_predicted_ns = qsop_saturating_add_u64(*join_ns_out, leaf_ns);
    } else {
      score.linear_count_rows = left_deep ? linear_rows : 0U;
    }
    *out = score;
  }
done:
  free(owned_adj);
  free(all);
  free(right);
  free(geometry);
  return ok;
}

bool rw_decomposition_count_structure(const qsop_instance_t *qsop,
                                      const qsop_rankwidth_decomposition_t *decomposition,
                                      const uint64_t *adj, rw_decomposition_score_t *out,
                                      qsop_work_budget_t *budget, qsop_error_t *error) {
  if (qsop->nedges == 0) {
    *out = (rw_decomposition_score_t){.table_forecast = qsop->nvars == 0 ? 1U : qsop->r};
    return true;
  }

  return decomposition_structure(qsop, decomposition, adj, NULL, 0, out, NULL, budget, error);
}

bool rw_decomposition_single_score_bounded(const qsop_instance_t *qsop,
                                           qsop_rankwidth_decomposition_t *decomposition,
                                           const qsop_rankwidth_decomposition_options_t *options,
                                           rw_decomposition_score_t *out,
                                           qsop_work_budget_t *budget, qsop_error_t *error) {
  if (qsop == NULL || decomposition == NULL || out == NULL) {
    qsop_set_error(error, "internal error: null single-mode decomposition score argument");
    return false;
  }
  if (decomposition->nvars != qsop->nvars) {
    qsop_set_error(error, "rankwidth decomposition variable count does not match QSOP");
    return false;
  }
  const qsop_rankwidth_decomposition_options_t o = normalize_single_decomposition_options(options);
  const uint32_t crossover =
      o.strassen_crossover_set ? o.strassen_crossover : rw_strassen_default_crossover(o.precision);
  if (!rw_strassen_crossover_valid(crossover)) {
    qsop_set_error(error, "invalid rankwidth Strassen crossover");
    return false;
  }
  if (decomposition->single_score_cached && decomposition->cached_single_kernel == o.kernel &&
      decomposition->cached_single_precision == o.precision &&
      decomposition->cached_single_strassen_crossover == crossover &&
      decomposition->cached_single_even_target_mode == o.even_target_mode &&
      decomposition->cached_single_memory_budget_bytes == o.memory_budget_bytes) {
    *out = decomposition->cached_score;
    return true;
  }

  uint64_t join_ns = 0;
  if (qsop->nvars == 0U || qsop->nedges == 0U) {
    /* The edge-free product never allocates a DP table. */
    *out = (rw_decomposition_score_t){
        .table_forecast = qsop->nvars == 0U ? 1U : qsop->r,
        .single_feasible = true,
        .single_predicted_ns = RW_COST_TABLE_STATE_NS,
    };
  } else if (!decomposition_structure(qsop, decomposition, NULL, &o, crossover, out, &join_ns,
                                      budget, error)) {
    return false;
  }

  decomposition->cached_score = *out;
  decomposition->single_score_cached = true;
  decomposition->cached_single_kernel = o.kernel;
  decomposition->cached_single_precision = o.precision;
  decomposition->cached_single_strassen_crossover = crossover;
  decomposition->cached_single_even_target_mode = o.even_target_mode;
  decomposition->cached_single_memory_budget_bytes = o.memory_budget_bytes;
  decomposition->cached_single_predicted_join_ns = out->single_feasible ? join_ns : UINT64_MAX;
  return true;
}
bool rw_decomposition_single_score(const qsop_instance_t *qsop,
                                   qsop_rankwidth_decomposition_t *decomposition,
                                   const qsop_rankwidth_decomposition_options_t *options,
                                   rw_decomposition_score_t *out, qsop_error_t *error) {
  return rw_decomposition_single_score_bounded(qsop, decomposition, options, out, NULL, error);
}
void rw_dense_fourier_forecast(const qsop_instance_t *qsop,
                               const qsop_rankwidth_decomposition_t *decomposition,
                               uint32_t cutrank_width, uint64_t *dense_table_out,
                               uint64_t *dense_even_join_out) {
  const uint64_t dense_signatures = rw_binary_signature_bound(cutrank_width);
  const uint64_t dense_table = qsop_saturating_mul_u64(dense_signatures, qsop->r);
  uint64_t join_nodes = 0;
  for (uint32_t i = 0; i < decomposition->nnodes; i++) {
    if (decomposition->nodes[i].kind == RW_NODE_JOIN) {
      join_nodes++;
    }
  }
  const uint64_t even_modes = qsop->r / 2U;
  const uint64_t width_work = qsop_saturating_mul_u64(cutrank_width, dense_signatures);
  const uint64_t per_join =
      qsop_saturating_mul_u64(qsop_saturating_mul_u64(3U, even_modes), width_work);
  if (dense_table_out != NULL) {
    *dense_table_out = dense_table;
  }
  if (dense_even_join_out != NULL) {
    *dense_even_join_out = qsop_saturating_mul_u64(join_nodes, per_join);
  }
}
bool qsop_rankwidth_decomposition_width(const qsop_instance_t *qsop,
                                        qsop_rankwidth_decomposition_t *decomposition,
                                        uint32_t *cutrank_width_out, qsop_error_t *error) {
  if (qsop == NULL || decomposition == NULL || cutrank_width_out == NULL) {
    qsop_set_error(error, "internal error: null rankwidth width argument");
    return false;
  }
  if (decomposition->nvars != qsop->nvars) {
    qsop_set_error(error, "rankwidth decomposition variable count does not match QSOP");
    return false;
  }
  rw_decomposition_score_t score;
  if (!rw_decomposition_count_structure(qsop, decomposition, NULL, &score, NULL, error)) {
    return false;
  }
  *cutrank_width_out = score.cutrank_width;
  return true;
}

bool qsop_rankwidth_decomposition_forecast(const qsop_instance_t *qsop,
                                           const qsop_rankwidth_decomposition_t *decomposition,
                                           uint64_t *max_table_entries_out,
                                           uint64_t *join_pairs_out, qsop_error_t *error) {
  if (qsop == NULL || decomposition == NULL ||
      (max_table_entries_out == NULL && join_pairs_out == NULL)) {
    qsop_refuse(error, "internal error: null rankwidth forecast argument");
    return false;
  }
  if (decomposition->nvars != qsop->nvars) {
    qsop_set_error(error, "rankwidth decomposition variable count does not match QSOP");
    return false;
  }
  rw_decomposition_score_t score = {0};
  if (!rw_decomposition_count_structure(qsop, decomposition, NULL, &score, NULL, error)) {
    return false;
  }
  if (max_table_entries_out != NULL) {
    *max_table_entries_out = score.table_forecast;
  }
  if (join_pairs_out != NULL) {
    *join_pairs_out = score.join_pair_forecast;
  }
  return true;
}

#define BRANCH_POLICY_DEFAULT_RW_FIXED_OVERHEAD_NS 20000UL
#define BRANCH_POLICY_DEFAULT_TW_FIXED_OVERHEAD_NS 10000UL
#define BRANCH_POLICY_DEFAULT_C_RW_TABLE 80UL
#define BRANCH_POLICY_DEFAULT_C_RW_JOIN 40UL
#define BRANCH_POLICY_DEFAULT_C_RW_SIG 2000UL
/* ns per treewidth DP table entry *touched*, summed over every elimination step (see
 * qsop_stats_t.min_fill_dp_work). The unit changed with the unified model: it used to price the
 * peak table, 2^(width+1), with a separate per-nvars join term on top. Calibrated against the
 * fixtures whose right answer is known -- a 32-var path and a 6x6 grid must stay on treewidth,
 * K12,12 / K16,16 / K20,20 must go to rankwidth, and qwalk-noancilla_9 / grover-v-chain_13 must
 * not be probed; any value in [2,8] satisfies all of them, 20 does not. */
#define BRANCH_POLICY_DEFAULT_C_TW_TABLE 4UL
/* Single-Fourier timings include all bucket joins and sums for each forecast bag. */
#define BRANCH_POLICY_DEFAULT_C_TW_SINGLE_TABLE 16UL
#define BRANCH_POLICY_DEFAULT_C_RW_PROBE 2UL
/* A single-mode probe also scores crossings and profiles prospective joins. */
#define BRANCH_POLICY_DEFAULT_C_RW_SINGLE_PROBE 8UL
#define BRANCH_POLICY_DEFAULT_RW_MIN_SPEEDUP 1.1
/* ns per QPF stabilizer-list term (summed over modes). Calibrated on the width x magic breakpoint:
 * qpf ~250 us/term, which crosses the (retuned) treewidth cost 4*(2^tw * r) near term_sum =
 * 2^(tw-13). */
#define BRANCH_POLICY_DEFAULT_C_QPF_TERM_NS 250000UL
#define BRANCH_POLICY_DEFAULT_QPF_FIXED_OVERHEAD_NS                                                \
  20000UL /* Fill every zero field with its built-in default so callers read fields directly. */
qsop_branch_policy_t branch_policy_normalize(const qsop_branch_policy_t *in) {
  qsop_branch_policy_t p = in != NULL ? *in : (qsop_branch_policy_t){0};
  if (!p.rw_fixed_overhead_ns) {
    p.rw_fixed_overhead_ns = BRANCH_POLICY_DEFAULT_RW_FIXED_OVERHEAD_NS;
  }
  if (!p.tw_fixed_overhead_ns) {
    p.tw_fixed_overhead_ns = BRANCH_POLICY_DEFAULT_TW_FIXED_OVERHEAD_NS;
  }
  if (!p.C_rw_table) {
    p.C_rw_table = BRANCH_POLICY_DEFAULT_C_RW_TABLE;
  }
  if (!p.C_rw_join) {
    p.C_rw_join = BRANCH_POLICY_DEFAULT_C_RW_JOIN;
  }
  if (!p.C_rw_sig) {
    p.C_rw_sig = BRANCH_POLICY_DEFAULT_C_RW_SIG;
  }
  if (!p.C_tw_table) {
    p.C_tw_table = BRANCH_POLICY_DEFAULT_C_TW_TABLE;
  }
  if (!p.C_rw_probe) {
    p.C_rw_probe = BRANCH_POLICY_DEFAULT_C_RW_PROBE;
  }
  if (p.rw_min_speedup <= 0.0) {
    p.rw_min_speedup = BRANCH_POLICY_DEFAULT_RW_MIN_SPEEDUP;
  }
  if (!p.C_qpf_term_ns) {
    p.C_qpf_term_ns = BRANCH_POLICY_DEFAULT_C_QPF_TERM_NS;
  }
  if (!p.qpf_fixed_overhead_ns) {
    p.qpf_fixed_overhead_ns = BRANCH_POLICY_DEFAULT_QPF_FIXED_OVERHEAD_NS;
  }
  return p;
}

qsop_branch_policy_t branch_single_policy_normalize(const qsop_branch_policy_t *in) {
  qsop_branch_policy_t p = branch_policy_normalize(in);
  if (in == NULL || !in->C_tw_table) {
    p.C_tw_table = BRANCH_POLICY_DEFAULT_C_TW_SINGLE_TABLE;
  }
  if (in == NULL || !in->C_rw_probe) {
    p.C_rw_probe = BRANCH_POLICY_DEFAULT_C_RW_SINGLE_PROBE;
  }
  return p;
}

uint64_t treewidth_table_forecast(uint32_t width, uint32_t r) {
  const uint32_t bag_vars = width >= UINT32_MAX ? UINT32_MAX : width + 1U;
  return qsop_saturating_mul_u64(rw_binary_signature_bound(bag_vars), r);
}

/* Price peak live memory at 128 bytes per signature. */
qsop_cost_t qsop_cost_treewidth(const qsop_branch_policy_t *pol, bool usable, uint32_t width,
                                uint64_t tw_dp_work) {
  return (qsop_cost_t){
      .ns = usable ? add_cost(pol->tw_fixed_overhead_ns, pol->C_tw_table, tw_dp_work) : UINT64_MAX,
      .peak_bytes = qsop_saturating_mul_u64(rw_binary_signature_bound(width), 128U),
  };
}

uint64_t qsop_cost_qpf_term_bound(uint64_t modulus, uint32_t magic) {
  if (modulus != 8U || magic < 6U) {
    return rw_binary_signature_bound(magic);
  }
  uint64_t blocks = 1U;
  for (uint32_t i = 0; i < magic / 6U; i++) {
    if (blocks > UINT64_MAX / 6U) {
      return UINT64_MAX;
    }
    blocks *= 6U;
  }
  return qsop_saturating_mul_u64(blocks, rw_binary_signature_bound(magic % 6U));
}

uint64_t qsop_cost_qpf_ns(const qsop_branch_policy_t *pol, bool affordable, uint64_t term_sum) {
  return affordable && term_sum != UINT64_MAX
             ? add_cost(pol->qpf_fixed_overhead_ns, pol->C_qpf_term_ns, term_sum)
             : UINT64_MAX;
}

/* Nanoseconds for the rankwidth solve. probe_ns is the cost of the decomposition probe: charged
 * before the probe has run, zero afterwards. */
static uint64_t branch_rankwidth_estimate_ns(const qsop_branch_policy_t *pol, uint64_t rw_table,
                                             uint64_t rw_join, uint64_t rw_sig, uint64_t probe_ns) {
  const qsop_branch_policy_t defaults = branch_policy_normalize(NULL);
  if (pol == NULL) {
    pol = &defaults;
  }
  uint64_t est = qsop_saturating_mul_u64(pol->C_rw_table, rw_table);
  qsop_add_saturating_u64(&est, qsop_saturating_mul_u64(pol->C_rw_join, rw_join));
  qsop_add_saturating_u64(&est, qsop_saturating_mul_u64(pol->C_rw_sig, rw_sig));
  qsop_add_saturating_u64(&est, pol->rw_fixed_overhead_ns);
  qsop_add_saturating_u64(&est, pol->rw_memory_penalty_ns);
  qsop_add_saturating_u64(&est, probe_ns);
  return est;
}

uint64_t branch_rankwidth_single_cost_ns(const qsop_branch_policy_t *pol, uint64_t solve_ns,
                                         uint64_t plan_ns) {
  uint64_t estimate = qsop_saturating_add_u64(solve_ns, plan_ns);
  qsop_add_saturating_u64(&estimate, pol->rw_fixed_overhead_ns);
  qsop_add_saturating_u64(&estimate, pol->rw_memory_penalty_ns);
  return estimate;
}

qsop_cost_t qsop_cost_rankwidth_single(const qsop_branch_policy_t *pol,
                                       const rw_decomposition_score_t *score, uint64_t plan_ns,
                                       uint32_t width_cap, uint64_t wide_budget_ns) {
  uint64_t ns = branch_rankwidth_single_cost_ns(pol, score->single_predicted_ns, plan_ns);
  if (!score->single_feasible || score->cutrank_width > width_cap ||
      (score->cutrank_width > BRANCH_RANKWIDTH_DELEGATE_MAX_WIDTH && ns > wide_budget_ns)) {
    ns = UINT64_MAX;
  }
  return (qsop_cost_t){.ns = ns, .peak_bytes = score->single_peak_bytes};
}

/* At the width guaranteed by Oum, price about one table of work per join. */
uint64_t branch_oum_forecast_ns(uint32_t nvars, uint32_t k) {
  return qsop_saturating_mul_u64(64ULL * (nvars - 1U), rw_binary_signature_bound(3U * k + 1U));
}

/* Predicted cost of *deciding* whether rankwidth wins: generate a rank decomposition, then measure
 * the cut rank at each of its ~2*nvars nodes, each a GF(2) rank over nvars-bit rows. That is
 * O(nvars^2 * words) bitset work, superlinear in the component size and with a large constant. */
uint64_t rankwidth_probe_estimate_ns(const qsop_branch_policy_t *pol, uint32_t nvars) {
  const uint64_t words = ((uint64_t)nvars + 63U) / 64U;
  uint64_t units = qsop_saturating_mul_u64((uint64_t)nvars, (uint64_t)nvars);
  units = qsop_saturating_mul_u64(units, words == 0 ? 1U : words);
  return qsop_saturating_mul_u64(units, pol->C_rw_probe);
}

uint64_t branch_rankwidth_probe_work(const qsop_branch_policy_t *pol, uint32_t nvars) {
  /* The width-one star probe took about 19 ns per n^2 * words. Allow for
   * planner overhead before the generator and scorer start charging their steps. */
  qsop_branch_policy_t conservative = *pol;
  if (conservative.C_rw_probe < 24U) {
    conservative.C_rw_probe = 24U;
  }
  return qsop_search_budget(QSOP_BUDGET_PROBE, rankwidth_probe_estimate_ns(&conservative, nvars));
}

/* Use width zero when the prefix cut rank is zero and one otherwise. A different order can
 * reduce even a large prefix cut rank to one. The probe supplies the join cost later. */
uint64_t branch_rankwidth_preprobe_estimate_ns(const qsop_branch_policy_t *pol, uint32_t nvars,
                                               uint32_t prefix_cut_rank, uint64_t table_r_factor) {
  const uint32_t optimistic_width = prefix_cut_rank == 0 ? 0U : 1U;
  const uint64_t rw_sig = rw_binary_signature_bound(optimistic_width);
  const uint64_t rw_table = qsop_saturating_mul_u64(rw_sig, table_r_factor);
  return branch_rankwidth_estimate_ns(pol, rw_table, 0, rw_sig,
                                      rankwidth_probe_estimate_ns(pol, nvars));
}

static uint64_t count_retry_primes(uint32_t nvars) {
  return nvars >= 64U ? qsop_crt_count_primes_required(nvars) : 0U;
}

static uint64_t count_retry_work(uint32_t nvars, uint64_t pass_work) {
  const uint64_t primes = count_retry_primes(nvars);
  return primes == 0 ? pass_work : qsop_saturating_mul_u64(pass_work, primes);
}

qsop_cost_t qsop_cost_rankwidth_count(const qsop_branch_policy_t *pol, const qsop_instance_t *qsop,
                                      const rw_decomposition_score_t *score,
                                      qsop_count_cost_t mode) {
  const uint64_t r = qsop->r;
  const bool best = mode == QSOP_COUNT_COST_BEST_AUTO || mode == QSOP_COUNT_COST_BEST_PAIR;
  uint64_t joins = score->join_pair_forecast;
  if (mode == QSOP_COUNT_COST_BEST_AUTO && score->linear_count_rows != 0) {
    joins = qsop_saturating_mul_u64(score->linear_count_rows, r);
  } else if (best) {
    joins = qsop_saturating_mul_u64(joins, r * r);
  }
  const uint64_t ns = branch_rankwidth_estimate_ns(
      pol, score->table_forecast, joins, rw_binary_signature_bound(score->cutrank_width), 0);
  if (best) {
    return (qsop_cost_t){.ns = ns};
  }
  const size_t words = qsop_bitset_words(qsop->nvars);
  const uint64_t entries = qsop_saturating_mul_u64(score->table_forecast, 2ULL * qsop->nvars);
  const uint64_t pairs =
      qsop_saturating_mul_u64(score->join_pair_forecast, qsop_saturating_mul_u64(4U * r, r));
  const uint64_t setup = qsop_saturating_mul_u64(32ULL * qsop->nvars * words, qsop->nvars);
  const uint64_t work = qsop_saturating_add_u64(
      qsop_saturating_add_u64(setup, qsop_saturating_add_u64(entries, pairs)),
      qsop_saturating_mul_u64(ns, QSOP_WORK_PER_NS));
  return (qsop_cost_t){
      .ns = ns,
      .peak_bytes = qsop_saturating_mul_u64(
          qsop_saturating_add_u64(entries, score->join_pair_forecast), 128U + 16U * words),
      .work = mode == QSOP_COUNT_COST_RETRY ? count_retry_work(qsop->nvars, work) : work,
  };
}

uint64_t qsop_cost_count_table_bytes(const qsop_instance_t *qsop, uint64_t entries) {
  return entries * qsop->r * sizeof(uint64_t);
}

int compare_decomposition_scores(rw_decomposition_score_t left, rw_decomposition_score_t right) {
  if (left.table_forecast != right.table_forecast) {
    return left.table_forecast < right.table_forecast ? -1 : 1;
  }
  if (left.join_pair_forecast != right.join_pair_forecast) {
    return left.join_pair_forecast < right.join_pair_forecast ? -1 : 1;
  }
  if (left.cutrank_width != right.cutrank_width) {
    return left.cutrank_width < right.cutrank_width ? -1 : 1;
  }
  return 0;
}

uint64_t best_budget_forecast(rw_decomposition_score_t balanced,
                              rw_decomposition_score_t left_deep) {
  if (balanced.single_feasible != left_deep.single_feasible) {
    return balanced.single_feasible ? balanced.single_predicted_ns : left_deep.single_predicted_ns;
  }
  if (balanced.single_feasible) {
    if (rw_speedup_margin_wins(balanced.single_predicted_ns, left_deep.single_predicted_ns)) {
      return balanced.single_predicted_ns;
    }
    if (rw_speedup_margin_wins(left_deep.single_predicted_ns, balanced.single_predicted_ns)) {
      return left_deep.single_predicted_ns;
    }
    if (balanced.single_peak_bytes != left_deep.single_peak_bytes) {
      return balanced.single_peak_bytes < left_deep.single_peak_bytes
                 ? balanced.single_predicted_ns
                 : left_deep.single_predicted_ns;
    }
  }
  return compare_decomposition_scores(balanced, left_deep) < 0 ? balanced.single_predicted_ns
                                                               : left_deep.single_predicted_ns;
}

uint64_t generator_estimated_ns(const qsop_instance_t *qsop, qsop_rankwidth_generator_t generator) {
  const uint64_t n = qsop->nvars;
  const uint64_t words = ((uint64_t)qsop->nvars + 63U) / 64U;
  uint64_t cube = qsop_saturating_mul_u64(qsop_saturating_mul_u64(n, n), n);
  cube = qsop_saturating_mul_u64(cube, words == 0U ? 1U : words);
  switch (generator) {
  case QSOP_RANKWIDTH_GENERATOR_MIN_FILL:
    return cube;
  case QSOP_RANKWIDTH_GENERATOR_FROM_TREEWIDTH:
    return qsop_saturating_mul_u64(cube, 2U);
  case QSOP_RANKWIDTH_GENERATOR_MIN_FILL_CUT:
    return qsop_saturating_mul_u64(cube, 4U);
  case QSOP_RANKWIDTH_GENERATOR_MIN_FILL_SEARCH:
    return qsop_saturating_mul_u64(cube, n > 1U ? n : 1U);
  default:
    return qsop_saturating_mul_u64(qsop_saturating_mul_u64(n, n), words == 0U ? 1U : words);
  }
}

uint64_t dispatch_candidate_budget_ns(const qsop_instance_t *qsop,
                                      qsop_rankwidth_generator_t generator) {
  /* Generation and structural scoring both touch packed rows. Allow for tripartite profiling
   * on top of construction and give the more expensive min-fill candidates cubic budgets. */
  const uint64_t score_ns =
      qsop_saturating_mul_u64(generator_estimated_ns(qsop, QSOP_RANKWIDTH_GENERATOR_BALANCED), 64U);
  return qsop_saturating_add_u64(
      score_ns, qsop_saturating_mul_u64(generator_estimated_ns(qsop, generator), 8U));
}

uint64_t qsop_cost_exact_generator_scoring_ns(const qsop_instance_t *qsop) {
  return qsop_saturating_mul_u64(generator_estimated_ns(qsop, QSOP_RANKWIDTH_GENERATOR_BALANCED),
                                 16U);
}

/* Reserve half the estimate for the sparse order and half for replay and scoring. */
uint64_t sparse_treewidth_estimated_ns(const qsop_instance_t *qsop) {
  return qsop_saturating_mul_u64(generator_estimated_ns(qsop, QSOP_RANKWIDTH_GENERATOR_BALANCED),
                                 16U);
}

uint64_t best_extra_estimate_ns(const qsop_instance_t *qsop, qsop_rankwidth_generator_t generator) {
  const uint64_t rows = generator_estimated_ns(qsop, QSOP_RANKWIDTH_GENERATOR_BALANCED);
  if (generator == QSOP_RANKWIDTH_GENERATOR_DH) {
    return qsop_saturating_add_u64(qsop_saturating_mul_u64(rows, 8U),
                                   64U * ((uint64_t)qsop->nvars + qsop->nedges));
  }
  return qsop_saturating_add_u64(qsop_saturating_mul_u64(rows, 48U), 1000ULL * qsop->nvars);
}

qsop_work_budget_t qsop_cost_work_budget(uint64_t estimated_ns) {
  return (qsop_work_budget_t){.left = qsop_search_budget(QSOP_BUDGET_PROBE, estimated_ns)};
}

qsop_cost_t qsop_cost_exact_component(uint32_t size) {
  if (size <= 1U) {
    return (qsop_cost_t){0};
  }
  uint64_t power = 1U;
  for (uint32_t i = 0; i < size; i++) {
    power *= 3U;
  }
  /* One split per unordered pair of disjoint nonempty subsets in the worst case. */
  const uint64_t entries = UINT64_C(1) << size;
  const uint64_t pairs = (power - 2U * entries + 1U) / 2U;
  /* Two row insertions can each visit every pivot. */
  const uint64_t cut_ns = rw_estimated_ns_for_work(7U + 2U * size) * entries;
  /* The two subset tables are live together, one component at a time. */
  return (qsop_cost_t){.ns = pairs + cut_ns,
                       .peak_bytes = entries * (sizeof(uint8_t) + sizeof(uint32_t))};
}

uint64_t exact_retry_work_budget(const qsop_instance_t *qsop, const qsop_solve_stats_t *floating) {
  uint64_t work = 32ULL * (1ULL + qsop->nvars + qsop->nedges);
  qsop_add_saturating_u64(&work, qsop_saturating_mul_u64(256U, floating->search_nodes));
  qsop_add_saturating_u64(&work, qsop_saturating_mul_u64(16U, floating->table_entries));
  qsop_add_saturating_u64(&work, qsop_saturating_mul_u64(16U, floating->join_pairs));
  qsop_add_saturating_u64(
      &work, qsop_saturating_mul_u64(QSOP_WORK_PER_NS, floating->rankwidth_predicted_solve_ns));
  return qsop_search_budget(QSOP_BUDGET_EXACT_RETRY, work);
}

uint64_t qsop_search_budget(qsop_budget_policy_t policy, uint64_t forecast) {
  enum {
    IMPLICIT_BEST_DIVISOR = 20,
    EXPLICIT_BEST_DIVISOR = 5,
    EXACT_RETRY_DIVISOR = 4,
    EXACT_RETRY_BASE_WORK = 2000000
  };
  switch (policy) {
  case QSOP_BUDGET_IMPLICIT_BEST:
    return min_u64(forecast / IMPLICIT_BEST_DIVISOR, RW_BEST_OPTIONAL_BUDGET_CAP_NS);
  case QSOP_BUDGET_EXPLICIT_BEST:
    return min_u64(forecast / EXPLICIT_BEST_DIVISOR, RW_BEST_OPTIONAL_BUDGET_CAP_NS);
  case QSOP_BUDGET_DISPATCH_BEST:
    return forecast / EXPLICIT_BEST_DIVISOR;
  case QSOP_BUDGET_PROBE:
    return qsop_saturating_mul_u64(forecast, QSOP_WORK_PER_NS);
  case QSOP_BUDGET_EXACT_RETRY:
    return EXACT_RETRY_BASE_WORK + forecast / EXACT_RETRY_DIVISOR;
  case QSOP_BUDGET_HALF:
    return forecast / 2U;
  }
  return 0;
}

qsop_cost_t qsop_cost_treewidth_retry(const qsop_instance_t *qsop,
                                      const qsop_branch_policy_t *policy, uint32_t width,
                                      uint64_t dp_work, bool full_solve) {
  const uint32_t r = (uint32_t)qsop->r;
  const uint64_t factors = (uint64_t)qsop->nvars + qsop->nedges + 1U;
  const uint64_t table = treewidth_table_forecast(width, r);
  const uint64_t entries = qsop_saturating_mul_u64(dp_work, r);
  /* Initial unary and edge factors, all produced factors, and the multiply scratch. */
  uint64_t bytes = qsop_saturating_mul_u64(entries, sizeof(uint64_t));
  qsop_add_saturating_u64(&bytes, factors * (4U * r * sizeof(uint64_t) + 128U));
  qsop_add_saturating_u64(&bytes, qsop_saturating_mul_u64(table, 4U * sizeof(uint64_t)));
  /* Charge even a dense residue convolution for every factor multiplication. */
  const uint64_t convolution = qsop_saturating_mul_u64(table, factors * 4U * r);
  const uint64_t estimate = qsop_cost_treewidth(policy, true, width, entries).ns;
  const uint64_t work = add_cost(qsop_saturating_add_u64(convolution, 4U * qsop->nvars * factors),
                                 QSOP_WORK_PER_NS, estimate);
  return (qsop_cost_t){.peak_bytes = bytes,
                       .work = full_solve ? count_retry_work(qsop->nvars, work) : work};
}

qsop_cost_t qsop_cost_exact_retry_base(const qsop_instance_t *qsop) {
  const uint64_t n = qsop->nvars;
  const uint64_t shape = n + qsop->nedges + 1U;
  const uint64_t primes = count_retry_primes(qsop->nvars);
  /* Reserve the graph, base count buffers, CRT residues and decimal result, and conversion. */
  const uint64_t graph = qsop_saturating_mul_u64(n * n, 32U);
  const uint64_t counts = qsop->r * (64U + 8U * primes + (primes ? n / 3U + 48U : 0U));
  return (qsop_cost_t){.peak_bytes = qsop_saturating_add_u64(graph, 512U * shape + counts),
                       .work = 8U * qsop->r * (1U + primes)};
}

uint64_t qsop_cost_exact_retry_scan_work(const qsop_instance_t *qsop) {
  return qsop->r * (32U + 16ULL * (qsop->nvars / 3U + 1U));
}

uint64_t qsop_cost_exact_retry_conversion_work(uint64_t modulus, uint64_t scan_work) {
  return scan_work + 256U * modulus;
}

uint64_t qsop_cost_exact_retry_proof_work(uint32_t occupied, uint64_t order, uint64_t scan_work) {
  /* The first proof may also initialize the shared cyclotomic polynomial cache. */
  return scan_work + 65536U + 4U * occupied * order * order;
}

bool qsop_exact_retry_reserve(qsop_work_budget_t *budget, uint64_t *bytes_left, qsop_cost_t cost,
                              uint64_t workspace_cap, qsop_error_t *error) {
  if (cost.peak_bytes > *bytes_left) {
    qsop_refuse(error, workspace_cap < QSOP_EXACT_RETRY_WORKSPACE_BYTES
                           ? "exact retry exceeds the requested rankwidth memory budget"
                           : "exact retry exceeds the 8 MiB workspace cap");
    budget->exhausted = true;
    return false;
  }
  if (!qsop_charge_work(budget, cost.work)) {
    return false;
  }
  *bytes_left -= cost.peak_bytes;
  return true;
}
