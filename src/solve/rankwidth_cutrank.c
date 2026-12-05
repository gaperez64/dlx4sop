/* Cut-rank computation over a rank decomposition, and the width/forecast diagnostics built on top
 * of it.
 *
 * Part of the rankwidth.c file split (pure movement, no logic changes) -- see
 * rankwidth_internal.h for the shared types and cross-TU declarations. */
#include "../core/qsop_internal.h"
#include "dlx4sop/bitset.h"
#include "dlx4sop/qsop_solve.h"
#include "dlx4sop/residue.h"
#include "dlx4sop/simd.h"
#include "rankwidth_internal.h"
#include "rankwidth_tripartite.h"
#include "trace.h"

#include <float.h>
#include <inttypes.h>
#include <limits.h>
#include <math.h>
#include <stdarg.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void note_rankwidth_bitset_ops(qsop_solve_stats_t *stats, const qsop_simd_vtable_t *simd,
                                      size_t words, uint64_t calls) {
  if (stats == NULL || calls == 0) {
    return;
  }
  const uint64_t ops =
      words != 0 && calls > UINT64_MAX / words ? UINT64_MAX : calls * (uint64_t)words;
  if (simd != qsop_simd_scalar_vtable() && qsop_bitset_simd_worthwhile(simd, words)) {
    qsop_add_saturating_u64(&stats->simd_vectorized_ops, ops);
  } else {
    qsop_add_saturating_u64(&stats->simd_scalar_fallback_ops, ops);
  }
}
bool rw_refuse_large_modulus(const qsop_instance_t *qsop, qsop_error_t *error) {
  if (qsop != NULL && qsop->r > UINT32_MAX) {
    qsop_set_error(error,
                   "rankwidth count-table/all-modes-Fourier solve refuses modulus > 2^32-1; use "
                   "--solve-mode single-fourier");
    return false;
  }
  return true;
}
uint64_t *rw_adjacency_bitsets_bounded(const qsop_instance_t *qsop, size_t words,
                                       qsop_work_budget_t *budget, qsop_error_t *error) {
  if (!qsop_charge_work(budget, qsop->nvars * (uint64_t)words + 2ULL * qsop->nedges)) {
    return NULL;
  }
  uint64_t *adj = calloc((qsop->nvars == 0 ? 1U : qsop->nvars) * words, sizeof(*adj));
  if (adj == NULL) {
    qsop_set_error(error, "out of memory while allocating rankwidth adjacency bitsets");
    return NULL;
  }
  for (uint32_t e = 0; e < qsop->nedges; e++) {
    qsop_bitset_set(qsop_bitset_row(adj, words, qsop->edge_u[e]), qsop->edge_v[e]);
    qsop_bitset_set(qsop_bitset_row(adj, words, qsop->edge_v[e]), qsop->edge_u[e]);
  }
  return adj;
}
uint64_t *rw_adjacency_bitsets(const qsop_instance_t *qsop, size_t words, qsop_error_t *error) {
  return rw_adjacency_bitsets_bounded(qsop, words, NULL, error);
}
uint32_t rw_cut_rank_bitsets_bounded(uint32_t nvars, const uint64_t *adj, const uint64_t *left,
                                     const uint64_t *right, size_t words, qsop_solve_stats_t *stats,
                                     qsop_work_budget_t *budget, qsop_error_t *error) {
  if (!qsop_charge_work(budget, nvars)) {
    return UINT32_MAX;
  }
  uint64_t *rows = calloc((nvars == 0 ? 1U : nvars) * words, sizeof(*rows));
  if (rows == NULL) {
    qsop_set_error(error, "out of memory while computing rankwidth cut rank");
    return UINT32_MAX;
  }
  const qsop_simd_vtable_t *simd = rankwidth_bitset_simd();
  uint32_t nrows = 0;
  for (uint32_t v = 0; v < nvars; v++) {
    if (qsop_bitset_get(left, v)) {
      if (!qsop_charge_work(budget, 3U * words)) {
        free(rows);
        return UINT32_MAX;
      }
      const uint64_t *source = qsop_bitset_const_row(adj, words, v);
      uint64_t *target = qsop_bitset_row(rows, words, nrows);
      qsop_bitset_copy(target, source, words);
      qsop_bitset_and_simd(target, right, words, simd);
      uint32_t first;
      if (stats != NULL || rw_bitset_first_set_limited(target, words, nvars, &first)) {
        nrows++;
      }
    }
  }
  note_rankwidth_bitset_ops(stats, simd, words, nrows);
  const uint32_t rank =
      budget == NULL ? qsop_gf2_rank_bitsets_simd(rows, nrows, nvars, words, simd)
                     : qsop_gf2_rank_bitsets_bounded(rows, nrows, nvars, words, simd, budget);
  free(rows);
  return rank;
}
uint32_t rw_cut_rank_bitsets(uint32_t nvars, const uint64_t *adj, const uint64_t *left,
                             const uint64_t *right, size_t words, qsop_solve_stats_t *stats,
                             qsop_error_t *error) {
  return rw_cut_rank_bitsets_bounded(nvars, adj, left, right, words, stats, NULL, error);
}
uint32_t rw_decomposition_width(const qsop_rankwidth_decomposition_t *decomposition,
                                const uint64_t *adj, qsop_solve_stats_t *stats,
                                qsop_error_t *error) {
  uint64_t *all = calloc(decomposition->words == 0 ? 1U : decomposition->words, sizeof(*all));
  uint64_t *right = calloc(decomposition->words == 0 ? 1U : decomposition->words, sizeof(*right));
  if (all == NULL || right == NULL) {
    free(all);
    free(right);
    qsop_set_error(error, "out of memory while computing rankwidth decomposition width");
    return UINT32_MAX;
  }
  for (uint32_t v = 0; v < decomposition->nvars; v++) {
    qsop_bitset_set(all, v);
  }
  uint32_t width = 0;
  for (uint32_t i = 0; i < decomposition->nnodes; i++) {
    if (i == decomposition->root) {
      continue;
    }
    const uint64_t *left = node_vars_const(decomposition, i);
    qsop_bitset_copy(right, all, decomposition->words);
    qsop_bitset_and_not(right, left, decomposition->words);
    const uint32_t rank = rw_cut_rank_bitsets(decomposition->nvars, adj, left, right,
                                              decomposition->words, stats, error);
    if (rank == UINT32_MAX) {
      free(all);
      free(right);
      return UINT32_MAX;
    }
    if (rank > width) {
      width = rank;
    }
  }
  free(all);
  free(right);
  return width;
}
uint32_t rw_decomposition_width_only(const qsop_instance_t *qsop,
                                     const qsop_rankwidth_decomposition_t *decomposition,
                                     qsop_error_t *error) {
  if (qsop->nedges == 0) {
    return 0;
  }
  uint64_t *adj = rw_adjacency_bitsets(qsop, decomposition->words, error);
  if (adj == NULL) {
    return UINT32_MAX;
  }
  const uint32_t width = rw_decomposition_width(decomposition, adj, NULL, error);
  free(adj);
  return width;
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
  if (normalized.best_search > QSOP_RANKWIDTH_BEST_EXHAUSTIVE) {
    normalized.best_search = QSOP_RANKWIDTH_BEST_PROGRESSIVE;
  }
  return normalized;
}

/* A basis of exterior cut rows gives independent linear functionals on the parent
 * signature space. Reading the child rows at these vertices gives P,Q in an
 * invertible parent coordinate system, so the profile agrees with the realized DP. */
static bool structural_tripartite_profile(const uint64_t *adj, uint32_t nvars, size_t words,
                                          const uint64_t *shores[3], const uint32_t ranks[3],
                                          bool even, rw_tripartite_profile_t *profile,
                                          qsop_work_budget_t *budget, qsop_error_t *error) {
  /* With no known rank, stop at the first row beyond the profile limit. */
  const uint32_t max_rows = RW_SIGNATURE_INDEX_BITS + 1U;
  uint32_t gen[3][RW_SIGNATURE_INDEX_BITS + 1U];
  uint32_t dims[3] = {0};
  for (uint32_t s = 0; s < 3U; s++) {
    const uint32_t limit = ranks ? ranks[s] : max_rows;
    if (limit > max_rows) {
      return false;
    }
    if (limit == 0U) {
      continue;
    }
    if (!qsop_charge_work(budget, limit * words)) {
      return false;
    }
    uint64_t *rows = malloc((size_t)limit * words * sizeof(*rows));
    if (rows == NULL) {
      qsop_set_error(error, "out of memory while profiling rankwidth tripartite join");
      return false;
    }
    uint32_t pivots[RW_SIGNATURE_INDEX_BITS + 1U], rank = 0;
    for (uint32_t v = 0; v < nvars && rank < limit; v++) {
      if (!qsop_charge_work(budget, 1U)) {
        free(rows);
        return false;
      }
      if (!qsop_bitset_get(shores[s], v)) {
        continue;
      }
      if (!qsop_charge_work(budget, 3U * words + rank)) {
        free(rows);
        return false;
      }
      uint64_t *row = qsop_bitset_row(rows, words, rank);
      qsop_bitset_copy(row, qsop_bitset_const_row(adj, words, v), words);
      qsop_bitset_and_not(row, shores[s], words);
      for (uint32_t i = 0; i < rank; i++) {
        if (qsop_bitset_get(row, pivots[i])) {
          if (!qsop_charge_work(budget, words)) {
            free(rows);
            return false;
          }
          qsop_bitset_xor(row, qsop_bitset_const_row(rows, words, i), words);
        }
      }
      if (rw_bitset_first_set_limited(row, words, nvars, &pivots[rank])) {
        gen[s][rank++] = v;
      }
    }
    free(rows);
    if (rank > RW_SIGNATURE_INDEX_BITS || (ranks && rank != limit)) {
      qsop_set_error(error, "rankwidth tripartite cut basis has unexpected dimension");
      return false;
    }
    dims[s] = rank;
  }
  if (!qsop_charge_work(budget,
                        (uint64_t)(dims[0] + dims[1]) * dims[2] + (uint64_t)dims[0] * dims[1])) {
    return false;
  }
  uint64_t projection[2][RW_SIGNATURE_INDEX_BITS] = {{0}};
  uint64_t cross[RW_SIGNATURE_INDEX_BITS] = {0};
  for (uint32_t s = 0; s < 2U; s++) {
    for (uint32_t i = 0; i < dims[s]; i++) {
      const uint64_t *neighbors = qsop_bitset_const_row(adj, words, gen[s][i]);
      for (uint32_t j = 0; j < dims[2]; j++) {
        projection[s][i] |= (uint64_t)qsop_bitset_get(neighbors, gen[2][j]) << j;
      }
      if (s == 0U && !even) {
        for (uint32_t j = 0; j < dims[1]; j++) {
          cross[i] |= (uint64_t)qsop_bitset_get(neighbors, gen[1][j]) << j;
        }
      }
    }
  }
  *profile = rw_tripartite_profile(dims[0], dims[1], dims[2], projection[0], projection[1], cross);
  return true;
}

bool rw_structural_tripartite_profile(const uint64_t *adj, uint32_t nvars, size_t words,
                                      const uint64_t *shores[3], const uint32_t ranks[3], bool even,
                                      rw_tripartite_profile_t *profile, qsop_error_t *error) {
  return structural_tripartite_profile(adj, nvars, words, shores, ranks, even, profile, NULL,
                                       error);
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
  const uint32_t crossover = o.strassen_crossover_set ? o.strassen_crossover
                                                     : rw_strassen_default_crossover(o.precision);
  if (!rw_strassen_crossover_valid(crossover)) {
    qsop_set_error(error, "invalid rankwidth Strassen crossover");
    return false;
  }
  if (decomposition->single_score_cached && decomposition->cached_single_kernel == o.kernel &&
      decomposition->cached_single_precision == o.precision &&
      decomposition->cached_single_strassen_crossover == crossover &&
      decomposition->cached_single_even_target_mode == o.even_target_mode &&
      decomposition->cached_single_memory_budget_bytes == o.memory_budget_bytes) {
    *out = (rw_decomposition_score_t){
        .cutrank_width = decomposition->cached_cutrank_width,
        .table_forecast = decomposition->cached_table_forecast,
        .join_pair_forecast = decomposition->cached_join_pair_forecast,
        .single_feasible = decomposition->cached_single_feasible,
        .single_predicted_ns = decomposition->cached_single_predicted_ns,
        .single_peak_bytes = decomposition->cached_single_peak_bytes,
        .single_pairwise_joins = decomposition->cached_single_pairwise_joins,
        .single_twist_joins = decomposition->cached_single_twist_joins,
        .single_tripartite_joins = decomposition->cached_single_tripartite_joins,
    };
    return true;
  }

  const size_t value_size = rw_single_value_size(o.precision);
  uint64_t join_ns = 0U, cubic_join_ns = 0U, leaf_ns = 0U;
  bool may_retry = false;
  if (qsop->nvars == 0U || qsop->nedges == 0U) {
    /* The edge-free product never allocates a DP table. */
    *out = (rw_decomposition_score_t){
        .cutrank_width = 0U,
        .table_forecast = qsop->nvars == 0U ? 1U : qsop->r,
        .join_pair_forecast = 0U,
        .single_feasible = true,
        .single_predicted_ns = UINT64_C(35),
    };
    goto cache;
  }

  uint64_t *adj = rw_adjacency_bitsets_bounded(qsop, decomposition->words, budget, error);
  if (adj == NULL) {
    return false;
  }
  uint64_t *all = calloc(decomposition->words == 0U ? 1U : decomposition->words, sizeof(*all));
  uint64_t *right = calloc(decomposition->words == 0U ? 1U : decomposition->words, sizeof(*right));
  uint32_t *cut_ranks =
      calloc(decomposition->nnodes == 0U ? 1U : decomposition->nnodes, sizeof(*cut_ranks));
  if (all == NULL || right == NULL || cut_ranks == NULL) {
    free(adj);
    free(all);
    free(right);
    free(cut_ranks);
    qsop_set_error(error, "out of memory while scoring rankwidth single-mode decomposition");
    return false;
  }
  for (uint32_t v = 0; v < decomposition->nvars; v++) {
    qsop_bitset_set(all, v);
  }

  rw_decomposition_score_t score = {.single_feasible = true};
  uint64_t pool_rows = 0U, live_rows = 0U;
  bool ok = true;
  for (uint32_t i = 0; i < decomposition->postorder_len; i++) {
    if (!qsop_charge_work(budget, 1U + 2U * decomposition->words)) {
      ok = false;
      break;
    }
    const uint32_t node_id = decomposition->postorder[i];
    const rw_node_t *node = &decomposition->nodes[node_id];
    uint32_t cut_rank = 0U;
    if (node_id != decomposition->root) {
      const uint64_t *left = node_vars_const(decomposition, node_id);
      qsop_bitset_copy(right, all, decomposition->words);
      qsop_bitset_and_not(right, left, decomposition->words);
      cut_rank = rw_cut_rank_bitsets_bounded(decomposition->nvars, adj, left, right,
                                             decomposition->words, NULL, budget, error);
      if (cut_rank == UINT32_MAX) {
        ok = false;
        break;
      }
    }
    cut_ranks[node_id] = cut_rank;
    if (cut_rank > score.cutrank_width) {
      score.cutrank_width = cut_rank;
    }

    const uint64_t signatures = rw_binary_signature_bound(cut_rank);
    pool_rows = qsop_saturating_add_u64(pool_rows, signatures);
    live_rows = qsop_saturating_add_u64(live_rows, signatures);
    uint64_t live = rw_single_live_bytes(pool_rows, live_rows, decomposition->words, value_size);
    uint64_t workspace_limit;
    if (!rw_single_workspace_limit(o.memory_budget_bytes, live, &workspace_limit)) {
      score.single_feasible = false;
    }
    if (node->kind == RW_NODE_LEAF) {
      leaf_ns = qsop_saturating_add_u64(leaf_ns, qsop_saturating_mul_u64(signatures, UINT64_C(35)));
    } else {
      const uint64_t left_count = rw_binary_signature_bound(cut_ranks[node->left]);
      const uint64_t right_count = rw_binary_signature_bound(cut_ranks[node->right]);
      const uint64_t pairs = qsop_saturating_mul_u64(left_count, right_count);
      score.join_pair_forecast = qsop_saturating_add_u64(score.join_pair_forecast, pairs);
      const uint32_t crossing_rank = rw_cut_rank_bitsets_bounded(
          decomposition->nvars, adj, node_vars_const(decomposition, node->left),
          node_vars_const(decomposition, node->right), decomposition->words, NULL, budget, error);
      if (crossing_rank == UINT32_MAX) {
        ok = false;
        break;
      }
      rw_single_join_forecast_t join = rw_single_join_forecast(
          o.kernel, left_count, right_count, signatures, cut_ranks[node->left],
          cut_ranks[node->right], cut_rank, o.even_target_mode ? 0U : crossing_rank, qsop->nvars,
          !o.even_target_mode, o.precision, RW_MATERIALIZE_JOIN_MAX_PAIRS_DEFAULT, workspace_limit,
          UINT64_MAX);
      const uint32_t dims[] = {cut_ranks[node->left], cut_ranks[node->right], cut_rank};
      rw_single_join_forecast_t trial = join;
      rw_consider_tripartite(&trial, o.kernel, dims[0], dims[1], dims[2], NULL, o.precision,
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
            budget != NULL || o.kernel == QSOP_RANKWIDTH_SINGLE_KERNEL_TRIPARTITE;
        if (structural_tripartite_profile(adj, qsop->nvars, decomposition->words, shores, dims,
                                          o.even_target_mode, &profile, budget,
                                          require_profile ? error : NULL)) {
          rw_consider_tripartite(&join, o.kernel, dims[0], dims[1], dims[2], &profile, o.precision,
                                 crossover, workspace_limit);
          if (join.strassen_leaf) {
            may_retry = true;
            rw_consider_tripartite(&trial, o.kernel, dims[0], dims[1], dims[2], &profile,
                                   o.precision, 0, workspace_limit);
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
    const uint64_t legacy_entries = qsop_saturating_mul_u64(signatures, qsop->r);
    if (legacy_entries > score.table_forecast) {
      score.table_forecast = legacy_entries;
    }
    if (live > score.single_peak_bytes) {
      score.single_peak_bytes = live;
    }
  }
  free(adj);
  free(all);
  free(right);
  free(cut_ranks);
  if (!ok) {
    return false;
  }
  if (may_retry) {
    /* A rejected final certificate reruns the tree after freeing the first pass.
     * The cubic pass has the same live tables and no Strassen scratch. */
    join_ns = qsop_saturating_add_u64(join_ns, cubic_join_ns);
    leaf_ns = qsop_saturating_add_u64(leaf_ns, leaf_ns);
  }
  score.single_predicted_ns =
      score.single_feasible ? qsop_saturating_add_u64(join_ns, leaf_ns) : UINT64_MAX;
  *out = score;

cache:
  decomposition->cached_cutrank_width = out->cutrank_width;
  decomposition->cached_table_forecast = out->table_forecast;
  decomposition->cached_join_pair_forecast = out->join_pair_forecast;
  decomposition->single_score_cached = true;
  decomposition->cached_single_feasible = out->single_feasible;
  decomposition->cached_single_kernel = o.kernel;
  decomposition->cached_single_precision = o.precision;
  decomposition->cached_single_strassen_crossover = crossover;
  decomposition->cached_single_even_target_mode = o.even_target_mode;
  decomposition->cached_single_memory_budget_bytes = o.memory_budget_bytes;
  decomposition->cached_single_predicted_ns = out->single_predicted_ns;
  decomposition->cached_single_predicted_join_ns = out->single_feasible ? join_ns : UINT64_MAX;
  decomposition->cached_single_peak_bytes = out->single_peak_bytes;
  decomposition->cached_single_pairwise_joins = out->single_pairwise_joins;
  decomposition->cached_single_twist_joins = out->single_twist_joins;
  decomposition->cached_single_tripartite_joins = out->single_tripartite_joins;
  return true;
}
bool rw_decomposition_single_score(const qsop_instance_t *qsop,
                                   qsop_rankwidth_decomposition_t *decomposition,
                                   const qsop_rankwidth_decomposition_options_t *options,
                                   rw_decomposition_score_t *out, qsop_error_t *error) {
  return rw_decomposition_single_score_bounded(qsop, decomposition, options, out, NULL, error);
}
uint64_t rw_binary_signature_bound(uint32_t width) {
  if (width >= 64U) {
    return UINT64_MAX;
  }
  return UINT64_C(1) << width;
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
bool rw_decomposition_legacy_score(const qsop_instance_t *qsop,
                                   const qsop_rankwidth_decomposition_t *decomposition,
                                   const uint64_t *adj, rw_decomposition_score_t *out,
                                   qsop_work_budget_t *budget, qsop_error_t *error) {
  if (qsop->nedges == 0) {
    *out = (rw_decomposition_score_t){.table_forecast = qsop->nvars == 0 ? 1U : qsop->r};
    return true;
  }

  uint64_t *owned_adj = NULL;
  if (adj == NULL) {
    adj = owned_adj = rw_adjacency_bitsets_bounded(qsop, decomposition->words, budget, error);
    if (adj == NULL) {
      return false;
    }
  }
  uint64_t *all = NULL;
  uint64_t *right = NULL;
  uint64_t *signature_counts = NULL;
  all = calloc(decomposition->words == 0 ? 1U : decomposition->words, sizeof(*all));
  right = calloc(decomposition->words == 0 ? 1U : decomposition->words, sizeof(*right));
  signature_counts =
      calloc(decomposition->nnodes == 0 ? 1U : decomposition->nnodes, sizeof(*signature_counts));
  if (all == NULL || right == NULL || signature_counts == NULL) {
    free(owned_adj);
    free(all);
    free(right);
    free(signature_counts);
    qsop_set_error(error, "out of memory while forecasting rankwidth table pressure");
    return false;
  }
  for (uint32_t v = 0; v < decomposition->nvars; v++) {
    qsop_bitset_set(all, v);
  }

  rw_decomposition_score_t score = {0};
  bool left_deep = true;
  uint64_t linear_rows = 1U;
  bool ok = true;
  for (uint32_t i = 0; i < decomposition->postorder_len; i++) {
    if (!qsop_charge_work(budget, 1U + 2U * decomposition->words)) {
      ok = false;
      break;
    }
    const uint32_t node_id = decomposition->postorder[i];
    const rw_node_t *node = &decomposition->nodes[node_id];

    uint64_t signature_cap = 1;
    if (node_id != decomposition->root) {
      const uint64_t *left = node_vars_const(decomposition, node_id);
      qsop_bitset_copy(right, all, decomposition->words);
      qsop_bitset_and_not(right, left, decomposition->words);
      const uint32_t width = rw_cut_rank_bitsets_bounded(decomposition->nvars, adj, left, right,
                                                         decomposition->words, NULL, budget, error);
      if (width == UINT32_MAX) {
        ok = false;
        break;
      }
      if (width > score.cutrank_width) {
        score.cutrank_width = width;
      }
      signature_cap = rw_binary_signature_bound(width);
    }

    uint64_t signatures = 0;
    if (node->kind == RW_NODE_LEAF) {
      signatures = min_u64(2U, signature_cap);
    } else {
      const uint64_t pair_count =
          qsop_saturating_mul_u64(signature_counts[node->left], signature_counts[node->right]);
      score.join_pair_forecast = qsop_saturating_add_u64(score.join_pair_forecast, pair_count);
      left_deep &= decomposition->nodes[node->right].kind == RW_NODE_LEAF;
      qsop_add_saturating_u64(&linear_rows, signature_counts[node->left]);
      signatures = min_u64(pair_count, signature_cap);
    }
    signature_counts[node_id] = signatures;
    const uint64_t table_entries = qsop_saturating_mul_u64(signatures, qsop->r);
    if (table_entries > score.table_forecast) {
      score.table_forecast = table_entries;
    }
  }

  free(owned_adj);
  free(all);
  free(right);
  free(signature_counts);
  if (ok) {
    score.linear_count_rows = left_deep ? linear_rows : 0U;
    *out = score;
  }
  return ok;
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
  if (!rw_decomposition_legacy_score(qsop, decomposition, NULL, &score, NULL, error)) {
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
    qsop_set_error(error, "internal error: null rankwidth forecast argument");
    return false;
  }
  if (decomposition->nvars != qsop->nvars) {
    qsop_set_error(error, "rankwidth decomposition variable count does not match QSOP");
    return false;
  }
  rw_decomposition_score_t score = {0};
  if (!rw_decomposition_legacy_score(qsop, decomposition, NULL, &score, NULL, error)) {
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
bool rw_record_decomposition_diagnostics(const qsop_instance_t *qsop,
                                         const qsop_rankwidth_decomposition_t *decomposition,
                                         const rw_decomposition_score_t *structural_score,
                                         bool single_mode, qsop_solve_stats_t *stats,
                                         qsop_solve_trace_t *trace, qsop_error_t *error) {
  if (stats == NULL && trace == NULL) {
    return true;
  }

  const uint64_t start = qsop_trace_begin(trace);

  rw_decomposition_score_t score = {0};
  const bool use_single_score = single_mode && decomposition->single_score_cached;
  if (structural_score != NULL) {
    if (structural_score->table_forecast == 0U) {
      qsop_trace_emit(trace, "rankwidth.width_probe_unavailable", 0, 0, 0);
      return true;
    }
    score = *structural_score;
  } else if (use_single_score) {
    score.cutrank_width = decomposition->cached_cutrank_width;
    score.table_forecast = decomposition->cached_table_forecast;
    score.join_pair_forecast = decomposition->cached_join_pair_forecast;
  } else {
    qsop_error_t *probe_error = stats != NULL ? error : NULL;
    if (!rw_decomposition_legacy_score(qsop, decomposition, NULL, &score, NULL, probe_error)) {
      qsop_trace_emit(trace, "rankwidth.width_probe_unavailable", 0, 0, 0);
      return stats == NULL;
    }
  }

  if (stats != NULL) {
    stats->rankwidth_cutrank_width = score.cutrank_width;
    stats->rankwidth_table_forecast = score.table_forecast;
    stats->rankwidth_join_pair_forecast = score.join_pair_forecast;
    rw_dense_fourier_forecast(qsop, decomposition, score.cutrank_width,
                              &stats->rankwidth_dense_table_forecast,
                              &stats->rankwidth_dense_even_join_forecast);
    if (use_single_score) {
      stats->rankwidth_predicted_solve_ns = decomposition->cached_single_predicted_ns;
      stats->rankwidth_predicted_peak_bytes = decomposition->cached_single_peak_bytes;
      stats->rankwidth_predicted_pairwise_join_events = decomposition->cached_single_pairwise_joins;
      stats->rankwidth_predicted_twist_join_events = decomposition->cached_single_twist_joins;
      stats->rankwidth_predicted_tripartite_join_events =
          decomposition->cached_single_tripartite_joins;
      stats->rankwidth_planner_candidates = decomposition->planner_candidates;
      stats->rankwidth_planner_estimated_ns = decomposition->planner_estimated_ns;
      stats->rankwidth_planner_budget_ns = decomposition->planner_budget_ns;
      stats->rankwidth_planner_budget_exhaustions = decomposition->planner_budget_exhaustions;
    }
  }
  qsop_trace_emit_elapsed(trace, "rankwidth.width_probe", 0, score.cutrank_width, start);
  qsop_trace_emit(trace, "rankwidth.cutrank_width_probe", 0, score.cutrank_width, 0);
  qsop_trace_emit(trace, "rankwidth.table_forecast", 0, score.table_forecast, 0);
  qsop_trace_emit(trace, "rankwidth.join_pair_forecast", 0, score.join_pair_forecast, 0);
  if (stats != NULL) {
    qsop_trace_emit(trace, "rankwidth.dense_table_forecast", 0,
                    stats->rankwidth_dense_table_forecast, 0);
    qsop_trace_emit(trace, "rankwidth.dense_even_join_forecast", 0,
                    stats->rankwidth_dense_even_join_forecast, 0);
    if (use_single_score) {
      qsop_trace_emit(trace, "rankwidth.single_predicted_ns", 0,
                      decomposition->cached_single_predicted_ns, 0);
      qsop_trace_emit(trace, "rankwidth.single_predicted_peak_bytes", 0,
                      decomposition->cached_single_peak_bytes, 0);
      qsop_trace_emit(trace, "rankwidth.single_predicted_twist_joins", 0,
                      decomposition->cached_single_twist_joins, 0);
      qsop_trace_emit(trace, "rankwidth.single_predicted_tripartite_joins", 0,
                      decomposition->cached_single_tripartite_joins, 0);
      qsop_trace_emit(trace, "rankwidth.planner_candidates", 0, decomposition->planner_candidates,
                      0);
    }
  }
  return true;
}
