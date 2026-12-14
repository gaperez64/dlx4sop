/* Public qsop_solve_rankwidth_... and qsop_rankwidth_decomposition_... entry points that dispatch
 * to the DP families above.
 *
 * Part of the rankwidth.c file split (pure movement, no logic changes) -- see
 * rankwidth_internal.h for the shared types and cross-TU declarations. */
#include "../core/qsop_internal.h"
#include "cost.h"
#include "dlx4sop/bitset.h"
#include "dlx4sop/qpf.h"
#include "dlx4sop/qsop_solve.h"
#include "dlx4sop/qsop_stats.h"
#include "dlx4sop/residue.h"
#include "dlx4sop/simd.h"
#include "qpf_magic.h"
#include "trace.h"

#include <inttypes.h>
#include <limits.h>
#include <stdarg.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static bool rankwidth_qpf_count_affordable(const qsop_instance_t *qsop, uint64_t max_terms) {
  const uint64_t budget = qsop_qpf_term_budget(max_terms);
  if (!qsop_qpf_phase_order_supported(qsop->r, QSOP_QPF_CYCLOTOMIC_MAX_ORDER) ||
      qsop->nvars > 96U) {
    return false;
  }
  for (uint64_t mode = 0; mode < qsop->r; mode++) {
    const uint64_t bound = qsop_qpf_stabilizer_term_bound(qsop, mode);
    if (bound == UINT64_MAX || bound > budget) {
      return false;
    }
  }
  return true;
}

static bool rankwidth_try_qpf_single(const qsop_instance_t *qsop,
                                     const qsop_rankwidth_decomposition_t *decomposition,
                                     uint32_t target_mode, uint64_t max_terms, bool *out_handled,
                                     qsop_amplitude_t *out, qsop_solve_stats_t *stats,
                                     qsop_error_t *error) {
  *out_handled = false;
  if (!qsop_qpf_phase_order_supported(qsop->r, UINT32_MAX)) {
    return true;
  }
  uint64_t *adj = NULL;
  if (qsop->nedges != 0U) {
    adj = rw_adjacency_bitsets(qsop, decomposition->words, error);
    if (adj == NULL) {
      return false;
    }
  }
  const bool ok = rw_qpf_hybrid_single_mode(qsop, decomposition, adj, target_mode, max_terms,
                                            out_handled, out, stats, error);
  free(adj);
  return ok;
}

bool rw_solve_count_mod_with_decomposition_score(
    const qsop_instance_t *qsop, const qsop_rankwidth_decomposition_t *decomposition,
    const rw_decomposition_score_t *score, uint64_t count_modulus, uint64_t *counts,
    qsop_solve_stats_t *stats, qsop_solve_trace_t *trace, qsop_error_t *error) {
  if (stats != NULL) {
    *stats = (qsop_solve_stats_t){0};
  }
  if (qsop == NULL || decomposition == NULL || counts == NULL) {
    qsop_set_error(error, "internal error: null rankwidth modular solve argument");
    return false;
  }
  if (decomposition->nvars != qsop->nvars) {
    qsop_set_error(error, "rankwidth decomposition variable count does not match QSOP");
    return false;
  }
  if (!rw_refuse_large_modulus(qsop, error)) {
    return false;
  }
  qsop_counts_clear((uint32_t)qsop->r, counts);
  if (qsop->nvars == 0) {
    return rw_solve_constant_mod(qsop, count_modulus, counts, stats, trace);
  }
  if (!rw_record_decomposition_diagnostics(qsop, decomposition, score, false, stats, trace,
                                           error)) {
    return false;
  }

  if (count_modulus == 0) {
    if (qsop->nvars >= 64U) {
      qsop_refuse(error, "rankwidth exact count-table handoff requires fewer than 64 variables");
      return false;
    }
    if (qsop->nedges == 0) {
      return rw_solve_no_edges_count_table_mod_once(qsop, 0, counts, stats, trace, error);
    }
    qsop_result_t *result = NULL;
    uint64_t *adj = rw_adjacency_bitsets(qsop, decomposition->words, error);
    if (adj == NULL) {
      return false;
    }
    const bool ok = rw_solve_count_table(qsop, decomposition, adj, QSOP_RANKWIDTH_JOIN_AUTO, 0,
                                         &result, stats, trace, NULL, error);
    free(adj);
    if (!ok) {
      qsop_result_free(result);
      return false;
    }
    memcpy(counts, result->counts, (size_t)qsop->r * sizeof(*counts));
    qsop_result_free(result);
    return true;
  }
  if (qsop->nedges == 0) {
    return rw_solve_no_edges_count_table_mod_once(qsop, count_modulus, counts, stats, trace, error);
  }

  uint64_t *adj = rw_adjacency_bitsets(qsop, decomposition->words, error);
  if (adj == NULL) {
    return false;
  }
  const bool ok = rw_solve_count_table_mod_once(qsop, decomposition, adj, count_modulus, counts,
                                                stats, trace, error);
  free(adj);
  return ok;
}
bool qsop_solve_rankwidth_count_table_mod_stats(const qsop_instance_t *qsop,
                                                const qsop_rankwidth_decomposition_t *decomposition,
                                                uint64_t count_modulus, uint64_t *counts,
                                                qsop_solve_stats_t *stats,
                                                qsop_solve_trace_t *trace, qsop_error_t *error) {
  return rw_solve_count_mod_with_decomposition_score(qsop, decomposition, NULL, count_modulus,
                                                     counts, stats, trace, error);
}
bool rw_solve_with_decomposition_score(const qsop_instance_t *qsop,
                                       const qsop_rankwidth_decomposition_t *decomposition,
                                       uint32_t max_vars, qsop_rankwidth_solve_mode_t mode,
                                       const qsop_rankwidth_solve_options_t *options,
                                       const rw_decomposition_score_t *score, qsop_result_t **out,
                                       qsop_solve_stats_t *stats, qsop_solve_trace_t *trace,
                                       qsop_work_budget_t *budget, uint64_t retry_memory_budget,
                                       qsop_error_t *error) {
  if (stats != NULL) {
    *stats = (qsop_solve_stats_t){0};
  }
  if (out == NULL) {
    qsop_set_error(error, "internal error: null result pointer");
    return false;
  }
  *out = NULL;
  if (qsop == NULL || decomposition == NULL) {
    qsop_set_error(error, "internal error: null rankwidth solve argument");
    return false;
  }
  if (qsop->nvars != decomposition->nvars) {
    qsop_set_error(error, "rankwidth decomposition variable count does not match QSOP");
    return false;
  }
  const qsop_rankwidth_solve_options_t o =
      options != NULL ? *options : (qsop_rankwidth_solve_options_t){0};
  if (qsop->nvars > max_vars) {
    if (budget == NULL && rankwidth_qpf_count_affordable(qsop, o.qpf_max_terms)) {
      return qsop_solve_qpf(qsop, o.qpf_max_terms, out, stats, error);
    }
    qsop_set_refusal(error, QSOP_REFUSAL_RANKWIDTH | QSOP_REFUSAL_MAX_VARS,
                     "rankwidth solver refuses %" PRIu32 " variables; pass a larger --max-vars",
                     qsop->nvars);
    return false;
  }
  if (!rw_refuse_large_modulus(qsop, error)) {
    return false;
  }
  rw_decomposition_score_t retry_score;
  if (budget != NULL) {
    const uint64_t workspace_cap =
        retry_memory_budget == 0 ? QSOP_EXACT_RETRY_WORKSPACE_BYTES
                                 : min_u64(retry_memory_budget, QSOP_EXACT_RETRY_WORKSPACE_BYTES);
    uint64_t workspace = workspace_cap;
    const qsop_cost_t base = qsop_cost_exact_retry_base(qsop);
    if (!qsop_exact_retry_reserve(budget, &workspace, base, workspace_cap, error) ||
        !rw_decomposition_count_structure(qsop, decomposition, NULL, &retry_score, budget, error)) {
      return false;
    }
    const qsop_cost_t cost =
        qsop_cost_rankwidth_count(NULL, qsop, &retry_score, QSOP_COUNT_COST_RETRY);
    if (!qsop_exact_retry_reserve(budget, &workspace, cost, workspace_cap, error)) {
      return false;
    }
    score = &retry_score;
  }
  if (qsop->nvars == 0) {
    return rw_solve_constant_result(qsop, out, stats, trace, error);
  }
  if (!rw_record_decomposition_diagnostics(qsop, decomposition, score, false, stats, trace,
                                           error)) {
    return false;
  }
  const qsop_rankwidth_join_strategy_t js = o.join_strategy;
  const uint64_t mp = o.materialize_join_max_pairs;
  const qsop_rankwidth_fourier_kernel_t fk = o.fourier_kernel;
  if (qsop->nedges == 0) {
    return mode == QSOP_RANKWIDTH_SOLVE_FOURIER
               ? rw_solve_fourier(qsop, decomposition, NULL, fk, out, stats, trace, error)
               : rw_solve_no_edges_count_table(qsop, out, stats, trace, budget, error);
  }

  uint64_t *adj = rw_adjacency_bitsets(qsop, decomposition->words, error);
  if (adj == NULL) {
    return false;
  }
  /* Fourier path does not support streaming; count-table path does. */
  const bool ok = mode == QSOP_RANKWIDTH_SOLVE_FOURIER
                      ? rw_solve_fourier(qsop, decomposition, adj, fk, out, stats, trace, error)
                      : rw_solve_count_table(qsop, decomposition, adj, js, mp, out, stats, trace,
                                             budget, error);
  free(adj);
  return ok;
}
bool qsop_solve_rankwidth_options_mode_trace_stats(
    const qsop_instance_t *qsop, const qsop_rankwidth_decomposition_t *decomposition,
    uint32_t max_vars, qsop_rankwidth_solve_mode_t mode,
    const qsop_rankwidth_solve_options_t *options, qsop_result_t **out, qsop_solve_stats_t *stats,
    qsop_solve_trace_t *trace, qsop_error_t *error) {
  return rw_solve_with_decomposition_score(qsop, decomposition, max_vars, mode, options, NULL, out,
                                           stats, trace, NULL, 0, error);
}
bool qsop_solve_rankwidth_mode_trace_stats(const qsop_instance_t *qsop,
                                           const qsop_rankwidth_decomposition_t *decomposition,
                                           uint32_t max_vars, qsop_rankwidth_solve_mode_t mode,
                                           qsop_result_t **out, qsop_solve_stats_t *stats,
                                           qsop_solve_trace_t *trace, qsop_error_t *error) {
  return qsop_solve_rankwidth_options_mode_trace_stats(qsop, decomposition, max_vars, mode, NULL,
                                                       out, stats, trace, error);
}
static bool configure_strassen(const qsop_rankwidth_single_mode_options_t *options,
                               qsop_rankwidth_single_precision_t precision, uint32_t *crossover,
                               qsop_solve_stats_t *stats, qsop_solve_trace_t *trace,
                               qsop_error_t *error) {
  *crossover = options->strassen_crossover_set ? options->strassen_crossover
                                               : rw_strassen_default_crossover(precision);
  if (!rw_strassen_crossover_valid(*crossover)) {
    qsop_set_error(error, "invalid rankwidth Strassen crossover");
    return false;
  }
  if (stats) {
    stats->rankwidth_strassen_crossover = *crossover;
  }
  qsop_trace_emit(trace, "rankwidth.strassen_crossover", 0, *crossover, 0);
  return true;
}

static bool solve_rankwidth_single_mode(const qsop_instance_t *qsop,
                                        const qsop_rankwidth_decomposition_t *decomposition,
                                        uint32_t max_vars, uint32_t target_mode,
                                        const qsop_rankwidth_single_mode_options_t *options,
                                        qsop_rankwidth_single_precision_t precision,
                                        qsop_amplitude_t *out, qsop_solve_stats_t *stats,
                                        qsop_solve_trace_t *trace, qsop_error_t *error) {
  if (stats != NULL) {
    *stats = (qsop_solve_stats_t){0};
  }
  if (out == NULL) {
    qsop_set_error(error, "internal error: null amplitude result pointer");
    return false;
  }
  *out = (qsop_amplitude_t){0};
  if (qsop == NULL || decomposition == NULL) {
    qsop_set_error(error, "internal error: null rankwidth solve argument");
    return false;
  }
  if (qsop->r == 0) {
    qsop_set_error(error, "internal error: QSOP instance has a zero modulus");
    return false;
  }
  if (qsop->nvars != decomposition->nvars) {
    qsop_set_error(error, "rankwidth decomposition variable count does not match QSOP");
    return false;
  }
  const qsop_rankwidth_single_mode_options_t o =
      options != NULL ? *options : (qsop_rankwidth_single_mode_options_t){0};
  uint32_t crossover;
  if (!configure_strassen(&o, precision, &crossover, stats, trace, error)) {
    return false;
  }
  if (qsop->nvars > max_vars) {
    bool handled = false;
    if (!rankwidth_try_qpf_single(qsop, decomposition, target_mode, o.qpf_max_terms, &handled, out,
                                  stats, error)) {
      return false;
    }
    if (handled) {
      return true;
    }
    qsop_set_refusal(error, QSOP_REFUSAL_RANKWIDTH | QSOP_REFUSAL_MAX_VARS,
                     "rankwidth solver refuses %" PRIu32 " variables; pass a larger --max-vars",
                     qsop->nvars);
    return false;
  }
  if (!rw_record_decomposition_diagnostics(qsop, decomposition, NULL, true, stats, trace, error)) {
    return false;
  }

  uint64_t *adj = NULL;
  if (qsop->nedges != 0) {
    adj = rw_adjacency_bitsets(qsop, decomposition->words, error);
    if (adj == NULL) {
      return false;
    }
  }

  qsop_solve_stats_t initial_stats;
  if (stats) {
    initial_stats = *stats;
  }
  bool ok;
  for (;;) {
    qsop_amplitude_t amplitude = {0};
    int scale_exp2 = 0;
    bool used_strassen = false;
    if (precision == QSOP_RANKWIDTH_SINGLE_PRECISION_F64) {
      ok = rw_solve_single_mode_once_f64(
          qsop, decomposition, adj, target_mode, &scale_exp2, &amplitude.re, &amplitude.im,
          &amplitude.numeric_error_bound, o.kernel, o.materialize_join_max_pairs,
          o.memory_budget_bytes, crossover, &used_strassen, o.simd, stats, trace, error);
    } else {
      ok = rw_solve_single_mode_once(qsop, decomposition, adj, target_mode, &scale_exp2,
                                     &amplitude.re, &amplitude.im, &amplitude.numeric_error_bound,
                                     o.kernel, o.materialize_join_max_pairs, o.memory_budget_bytes,
                                     crossover, &used_strassen, stats, trace, error);
    }
    if (!ok) {
      break;
    }
    amplitude.scale_exp2 = scale_exp2;
    if (!used_strassen || qsop_amplitude_certificate_excludes_zero(&amplitude, qsop->norm_h)) {
      *out = amplitude;
      break;
    }
    qsop_trace_emit(trace, "rankwidth.strassen_certificate_retry", 0, crossover, 0);
    crossover = 0;
    if (stats) {
      /* Keep the work timings from both passes and report the retry's join counts. */
      initial_stats.rankwidth_tripartite_coordinate_ns = stats->rankwidth_tripartite_coordinate_ns;
      initial_stats.rankwidth_tripartite_compile_ns = stats->rankwidth_tripartite_compile_ns;
      initial_stats.rankwidth_tripartite_transform_ns = stats->rankwidth_tripartite_transform_ns;
      initial_stats.rankwidth_tripartite_product_ns = stats->rankwidth_tripartite_product_ns;
      *stats = initial_stats;
    }
  }
  free(adj);
  return ok;
}

bool qsop_solve_rankwidth_single_mode_options(const qsop_instance_t *qsop,
                                              const qsop_rankwidth_decomposition_t *decomposition,
                                              uint32_t max_vars, uint32_t target_mode,
                                              const qsop_rankwidth_single_mode_options_t *options,
                                              qsop_amplitude_t *out, qsop_solve_stats_t *stats,
                                              qsop_solve_trace_t *trace, qsop_error_t *error) {
  return solve_rankwidth_single_mode(qsop, decomposition, max_vars, target_mode, options,
                                     QSOP_RANKWIDTH_SINGLE_PRECISION_LONG_DOUBLE, out, stats, trace,
                                     error);
}
bool qsop_solve_rankwidth_single_mode(const qsop_instance_t *qsop,
                                      const qsop_rankwidth_decomposition_t *decomposition,
                                      uint32_t max_vars, uint32_t target_mode,
                                      qsop_amplitude_t *out, qsop_solve_stats_t *stats,
                                      qsop_solve_trace_t *trace, qsop_error_t *error) {
  return qsop_solve_rankwidth_single_mode_options(qsop, decomposition, max_vars, target_mode, NULL,
                                                  out, stats, trace, error);
}
bool qsop_solve_rankwidth_single_mode_f64_options(
    const qsop_instance_t *qsop, const qsop_rankwidth_decomposition_t *decomposition,
    uint32_t max_vars, uint32_t target_mode, const qsop_rankwidth_single_mode_options_t *options,
    qsop_amplitude_t *out, qsop_solve_stats_t *stats, qsop_solve_trace_t *trace,
    qsop_error_t *error) {
  return solve_rankwidth_single_mode(qsop, decomposition, max_vars, target_mode, options,
                                     QSOP_RANKWIDTH_SINGLE_PRECISION_F64, out, stats, trace, error);
}
bool qsop_solve_rankwidth_single_mode_f64(const qsop_instance_t *qsop,
                                          const qsop_rankwidth_decomposition_t *decomposition,
                                          uint32_t max_vars, uint32_t target_mode,
                                          const qsop_simd_vtable_t *simd, qsop_amplitude_t *out,
                                          qsop_solve_stats_t *stats, qsop_solve_trace_t *trace,
                                          qsop_error_t *error) {
  const qsop_rankwidth_single_mode_options_t options = {
      .simd = simd,
  };
  return qsop_solve_rankwidth_single_mode_f64_options(qsop, decomposition, max_vars, target_mode,
                                                      &options, out, stats, trace, error);
}
