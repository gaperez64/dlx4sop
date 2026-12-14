#include "../../src/core/qsop_internal.h"
#include "dlx4sop/qsop.h"
#include "dlx4sop/qsop_solve.h"
#include "dlx4sop/qsop_stats.h"

#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Defined further down; forward-declared so the memory-gate test (placed near the other
 * single-mode gate tests) can build a clique and solve it. */
static qsop_instance_t *make_complete(uint32_t n);
static bool solve_complete_single(const qsop_instance_t *q,
                                  const qsop_branch_single_mode_options_t *options,
                                  qsop_amplitude_t *amp, qsop_solve_stats_t *stats,
                                  qsop_error_t *error);

/* A tiny 3-variable QSOP instance.  nvars < BRANCH_TREEWIDTH_DELEGATE_MIN_VARS (16),
 * so branch_try_root_treewidth_fast_path returns immediately with root_handled=false,
 * which lets the main branch_solve_counts_once path run on every test call. */
static qsop_instance_t make_tiny(void) {
  static uint64_t unary[] = {1, 2, 5};
  static uint32_t edge_u[] = {0, 1};
  static uint32_t edge_v[] = {1, 2};
  return (qsop_instance_t){
      .r = 8,
      .nvars = 3,
      .norm_h = 4,
      .constant = 7,
      .unary = unary,
      .nedges = 2,
      .edge_u = edge_u,
      .edge_v = edge_v,
  };
}

static qsop_instance_t make_k10_10(uint64_t unary[20], uint32_t edge_u[100], uint32_t edge_v[100]) {
  for (uint32_t i = 0; i < 20; ++i) {
    unary[i] = 0;
  }
  uint32_t edge = 0;
  for (uint32_t u = 0; u < 10; ++u) {
    for (uint32_t v = 10; v < 20; ++v) {
      edge_u[edge] = u;
      edge_v[edge] = v;
      ++edge;
    }
  }
  return (qsop_instance_t){
      .r = 8,
      .nvars = 20,
      .norm_h = 0,
      .constant = 0,
      .unary = unary,
      .nedges = 100,
      .edge_u = edge_u,
      .edge_v = edge_v,
  };
}

/* qsop_solve_branch with NULL options — zero-init defaults (split, auto, count-table). */
static int test_null_options(void) {
  qsop_instance_t inst = make_tiny();
  qsop_result_t *res = NULL;
  qsop_error_t err = {0};
  if (!qsop_solve_branch(&inst, 64, NULL, &res, NULL, &err)) {
    fprintf(stderr, "FAIL null_options: %s\n", err.message[0] ? err.message : "(no message)");
    return 1;
  }
  qsop_result_free(res);
  fprintf(stderr, "PASS null_options\n");
  return 0;
}

/* qsop_solve_branch with explicit stats. */
static int test_with_stats(void) {
  qsop_instance_t inst = make_tiny();
  qsop_result_t *res = NULL;
  qsop_solve_stats_t stats = {0};
  qsop_error_t err = {0};
  if (!qsop_solve_branch(&inst, 64, NULL, &res, &stats, &err)) {
    fprintf(stderr, "FAIL with_stats: %s\n", err.message[0] ? err.message : "(no message)");
    return 1;
  }
  qsop_result_free(res);
  fprintf(stderr, "PASS with_stats\n");
  return 0;
}

/* qsop_solve_branch with rw_source=none (no rankwidth delegation). */
static int test_rw_source_none(void) {
  qsop_instance_t inst = make_tiny();
  qsop_result_t *res = NULL;
  qsop_error_t err = {0};
  if (!qsop_solve_branch(&inst, 64,
                         &(qsop_branch_solve_options_t){
                             .heuristic = QSOP_BRANCH_HEURISTIC_SPLIT,
                             .rw_source = QSOP_BRANCH_RW_SOURCE_NONE,
                             .mode = QSOP_SOLVE_MODE_COUNT_TABLE,
                         },
                         &res, NULL, &err)) {
    fprintf(stderr, "FAIL rw_source_none: %s\n", err.message[0] ? err.message : "(no message)");
    return 1;
  }
  qsop_result_free(res);
  fprintf(stderr, "PASS rw_source_none\n");
  return 0;
}

/* rw_source=none on a low-cutrank K10,10 must skip rankwidth and delegate to treewidth. */
static int test_rw_source_none_treewidth_delegate(void) {
  uint64_t unary[20];
  uint32_t edge_u[100];
  uint32_t edge_v[100];
  qsop_instance_t inst = make_k10_10(unary, edge_u, edge_v);
  qsop_result_t *res = NULL;
  qsop_solve_stats_t stats = {0};
  qsop_error_t err = {0};
  if (!qsop_solve_branch(&inst, 64,
                         &(qsop_branch_solve_options_t){
                             .heuristic = QSOP_BRANCH_HEURISTIC_SPLIT,
                             .rw_source = QSOP_BRANCH_RW_SOURCE_NONE,
                             .mode = QSOP_SOLVE_MODE_COUNT_TABLE,
                         },
                         &res, &stats, &err)) {
    fprintf(stderr, "FAIL rw_source_none_treewidth_delegate: %s\n",
            err.message[0] ? err.message : "(no message)");
    return 1;
  }
  if (stats.treewidth_delegations != 1 || stats.rankwidth_delegations != 0 ||
      stats.branch_fallthroughs != 0 || stats.max_residual_vars != 20) {
    fprintf(stderr,
            "FAIL rw_source_none_treewidth_delegate: tw=%" PRIu64 " rw=%" PRIu64
            " fallthrough=%" PRIu64 " max_vars=%" PRIu32 "\n",
            stats.treewidth_delegations, stats.rankwidth_delegations, stats.branch_fallthroughs,
            stats.max_residual_vars);
    qsop_result_free(res);
    return 1;
  }
  qsop_result_free(res);
  fprintf(stderr, "PASS rw_source_none_treewidth_delegate\n");
  return 0;
}

/* Error path: out == NULL must be rejected. */
static int test_null_out_rejected(void) {
  qsop_instance_t inst = make_tiny();
  qsop_error_t err = {0};
  if (qsop_solve_branch(&inst, 64, NULL, NULL, NULL, &err)) {
    fprintf(stderr, "FAIL null_out_rejected: expected false\n");
    return 1;
  }
  fprintf(stderr, "PASS null_out_rejected\n");
  return 0;
}

/* Error path: nvars > max_vars must be rejected. */
static int test_nvars_exceeds_max(void) {
  qsop_instance_t inst = make_tiny(); /* nvars = 3 */
  qsop_result_t *res = NULL;
  qsop_error_t err = {0};
  if (qsop_solve_branch(&inst, 2, NULL, &res, NULL, &err)) {
    fprintf(stderr, "FAIL nvars_exceeds_max: expected false\n");
    return 1;
  }
  fprintf(stderr, "PASS nvars_exceeds_max\n");
  return 0;
}

/* Error path: null out with explicit options. */
static int test_null_out_with_options(void) {
  qsop_instance_t inst = make_tiny();
  qsop_error_t err = {0};
  if (qsop_solve_branch(&inst, 64,
                        &(qsop_branch_solve_options_t){
                            .rw_source = QSOP_BRANCH_RW_SOURCE_NONE,
                        },
                        NULL, NULL, &err)) {
    fprintf(stderr, "FAIL null_out_with_options: expected false\n");
    return 1;
  }
  fprintf(stderr, "PASS null_out_with_options\n");
  return 0;
}

/* Error path: qsop == NULL must be rejected after the result pointer is validated. */
static int test_null_qsop_rejected(void) {
  qsop_result_t *res = NULL;
  qsop_error_t err = {0};
  if (qsop_solve_branch(NULL, 64, NULL, &res, NULL, &err)) {
    fprintf(stderr, "FAIL null_qsop_rejected: expected false\n");
    qsop_result_free(res);
    return 1;
  }
  fprintf(stderr, "PASS null_qsop_rejected\n");
  return 0;
}

/* Error path: unsupported residual solve modes must be rejected before search starts. */
static int test_unsupported_mode_rejected(void) {
  qsop_instance_t inst = make_tiny();
  qsop_result_t *res = NULL;
  qsop_error_t err = {0};
  if (qsop_solve_branch(&inst, 64,
                        &(qsop_branch_solve_options_t){
                            .mode = (qsop_solve_mode_t)99,
                        },
                        &res, NULL, &err)) {
    fprintf(stderr, "FAIL unsupported_mode_rejected: expected false\n");
    qsop_result_free(res);
    return 1;
  }
  fprintf(stderr, "PASS unsupported_mode_rejected\n");
  return 0;
}

/* The single-Fourier treewidth delegate is admitted by min-fill DP work, not raw width. K10,10
 * (treewidth 10, tiny DP work) delegates to treewidth under a generous budget, but must fall back
 * to branching once the DP-work budget is set below its cost -- even though width 10 is far under
 * the ceiling. The amplitude must be identical across the two paths: the gate changes the route,
 * not the answer. */
static int solve_single_k10(uint64_t dp_work_budget, qsop_amplitude_t *amp,
                            qsop_solve_stats_t *stats) {
  uint64_t unary[20];
  uint32_t edge_u[100];
  uint32_t edge_v[100];
  qsop_instance_t inst = make_k10_10(unary, edge_u, edge_v);
  qsop_error_t err = {0};
  return qsop_solve_branch_single_mode(
      &inst, 64U, 1U,
      &(qsop_branch_single_mode_options_t){
          .fallback = QSOP_BRANCH_SINGLE_FALLBACK_ALWAYS,
          .max_fallback_vars = 64,
          .rankwidth_delegate_max_width = 1, /* rw_source defaults to none; keep rankwidth out */
          .treewidth_delegate_max_dp_work = dp_work_budget,
          .policy.qpf_disabled =
              true, /* isolate the treewidth gate: K10,10 is otherwise QPF's niche */
      },
      amp, stats, &err);
}

/* K15 has zero magic and enough treewidth work for the QPF terminal to win the cost model. Verify
 * that the branch boundary preserves the selected route's statistics and that its result agrees
 * with the treewidth path. */
static int test_single_mode_qpf_cost_axis(void) {
  qsop_instance_t *inst = make_complete(15U);
  if (inst == NULL) {
    return 1;
  }
  qsop_amplitude_t qpf_amp = {0};
  qsop_solve_stats_t qpf_stats = {0};
  qsop_error_t error = {0};
  if (!qsop_solve_branch_single_mode(inst, 64U, 1U,
                                     &(qsop_branch_single_mode_options_t){
                                         .rw_source = QSOP_BRANCH_RW_SOURCE_NONE,
                                         .fallback = QSOP_BRANCH_SINGLE_FALLBACK_DELEGATE_ONLY,
                                         .treewidth_delegate_max_memory_mib = 64U,
                                     },
                                     &qpf_amp, &qpf_stats, &error)) {
    fprintf(stderr, "FAIL single_mode_qpf_cost_axis: QPF solve failed: %s\n", error.message);
    qsop_free(inst);
    return 1;
  }
  if (qpf_stats.qpf_decompositions == 0U || qpf_stats.qpf_max_terms == 0U ||
      qpf_stats.treewidth_delegations != 0U || qpf_stats.rankwidth_delegations != 0U) {
    fprintf(stderr,
            "FAIL single_mode_qpf_cost_axis: qpf=%" PRIu64 " max_terms=%" PRIu64 " tw=%" PRIu64
            " rw=%" PRIu64 "\n",
            qpf_stats.qpf_decompositions, qpf_stats.qpf_max_terms, qpf_stats.treewidth_delegations,
            qpf_stats.rankwidth_delegations);
    qsop_free(inst);
    return 1;
  }

  qsop_amplitude_t treewidth_amp = {0};
  qsop_solve_stats_t treewidth_stats = {0};
  if (!solve_complete_single(inst,
                             &(qsop_branch_single_mode_options_t){
                                 .rw_source = QSOP_BRANCH_RW_SOURCE_NONE,
                                 .fallback = QSOP_BRANCH_SINGLE_FALLBACK_DELEGATE_ONLY,
                                 .treewidth_delegate_max_dp_work = UINT64_MAX,
                                 .treewidth_delegate_max_memory_mib = 64U,
                             },
                             &treewidth_amp, &treewidth_stats, &error)) {
    fprintf(stderr, "FAIL single_mode_qpf_cost_axis: treewidth reference failed\n");
    qsop_free(inst);
    return 1;
  }
  long double qpf_re = 0.0L;
  long double qpf_im = 0.0L;
  long double treewidth_re = 0.0L;
  long double treewidth_im = 0.0L;
  if (!qsop_amplitude_normalized(&qpf_amp, inst->norm_h, &qpf_re, &qpf_im) ||
      !qsop_amplitude_normalized(&treewidth_amp, inst->norm_h, &treewidth_re, &treewidth_im) ||
      fabsl(qpf_re - treewidth_re) > 1e-9L || fabsl(qpf_im - treewidth_im) > 1e-9L) {
    fprintf(stderr, "FAIL single_mode_qpf_cost_axis: amplitude differs from treewidth\n");
    qsop_free(inst);
    return 1;
  }
  qsop_free(inst);
  fprintf(stderr, "PASS single_mode_qpf_cost_axis\n");
  return 0;
}

static int test_single_mode_dp_work_gate(void) {
  qsop_amplitude_t amp_wide = {0};
  qsop_solve_stats_t wide = {0};
  if (!solve_single_k10(UINT64_MAX, &amp_wide, &wide)) {
    fprintf(stderr, "FAIL single_mode_dp_work_gate: generous-budget solve failed\n");
    return 1;
  }
  if (wide.treewidth_delegations != 1 || wide.branch_fallthroughs != 0) {
    fprintf(stderr,
            "FAIL single_mode_dp_work_gate: expected treewidth delegate under a generous budget, "
            "got tw=%" PRIu64 " fallthrough=%" PRIu64 "\n",
            wide.treewidth_delegations, wide.branch_fallthroughs);
    return 1;
  }

  qsop_amplitude_t amp_tight = {0};
  qsop_solve_stats_t tight = {0};
  if (!solve_single_k10(1U, &amp_tight, &tight)) {
    fprintf(stderr, "FAIL single_mode_dp_work_gate: tight-budget solve failed\n");
    return 1;
  }
  if (tight.treewidth_delegations != 0 || tight.branch_fallthroughs == 0) {
    fprintf(stderr,
            "FAIL single_mode_dp_work_gate: expected branch fallback once DP work exceeds the "
            "budget, got tw=%" PRIu64 " fallthrough=%" PRIu64 "\n",
            tight.treewidth_delegations, tight.branch_fallthroughs);
    return 1;
  }

  long double re_wide = 0, im_wide = 0, re_tight = 0, im_tight = 0;
  if (!qsop_amplitude_normalized(&amp_wide, 0, &re_wide, &im_wide) ||
      !qsop_amplitude_normalized(&amp_tight, 0, &re_tight, &im_tight) ||
      fabsl(re_wide - re_tight) > 1e-9L || fabsl(im_wide - im_tight) > 1e-9L) {
    fprintf(stderr, "FAIL single_mode_dp_work_gate: amplitude differs across gate paths\n");
    return 1;
  }
  fprintf(stderr, "PASS single_mode_dp_work_gate\n");
  return 0;
}

/* Memory-safety gate: a component whose forecast peak DP memory (2^width * 128 B) exceeds the
 * budget is refused *gracefully* (branch fallback) rather than letting the treewidth DP fail its
 * own allocation mid-run. make_complete(15) has treewidth 14 -> forecast 2^14 * 128 = 2 MiB, so a
 * 1 MiB budget rejects it while a 64 MiB budget admits it; the amplitude must agree either way. */
static int test_single_mode_memory_gate(void) {
  qsop_instance_t *k15 = make_complete(15U);
  if (k15 == NULL) {
    return 1;
  }
  int failures = 0;
  const qsop_branch_single_mode_options_t generous = {
      .rw_source = QSOP_BRANCH_RW_SOURCE_NONE,
      .fallback = QSOP_BRANCH_SINGLE_FALLBACK_ALWAYS,
      .max_fallback_vars = 64U,
      .treewidth_delegate_max_dp_work = UINT64_MAX,
      .treewidth_delegate_max_memory_mib = 64U, /* >= 2 MiB forecast */
      .policy.qpf_disabled =
          true, /* isolate the treewidth memory gate: K15 is otherwise QPF's niche */
  };
  qsop_amplitude_t amp_wide = {0};
  qsop_solve_stats_t wide = {0};
  qsop_error_t error = {0};
  if (!solve_complete_single(k15, &generous, &amp_wide, &wide, &error)) {
    fprintf(stderr, "FAIL single_mode_memory_gate: generous-budget solve failed: %s\n",
            error.message);
    qsop_free(k15);
    return 1;
  }
  if (wide.treewidth_delegations != 1U) {
    fprintf(stderr,
            "FAIL single_mode_memory_gate: expected treewidth delegate under a generous memory "
            "budget, got tw=%" PRIu64 " fallthrough=%" PRIu64 "\n",
            wide.treewidth_delegations, wide.branch_fallthroughs);
    failures++;
  }

  const qsop_branch_single_mode_options_t tight = {
      .rw_source = QSOP_BRANCH_RW_SOURCE_NONE,
      .fallback = QSOP_BRANCH_SINGLE_FALLBACK_ALWAYS,
      .max_fallback_vars = 64U,
      .treewidth_delegate_max_dp_work = UINT64_MAX,
      .treewidth_delegate_max_memory_mib = 1U, /* < 2 MiB forecast -> memory miss */
      .policy.qpf_disabled = true,
  };
  qsop_amplitude_t amp_tight = {0};
  qsop_solve_stats_t tstats = {0};
  error = (qsop_error_t){0};
  if (!solve_complete_single(k15, &tight, &amp_tight, &tstats, &error)) {
    fprintf(stderr, "FAIL single_mode_memory_gate: tight-budget solve failed: %s\n", error.message);
    qsop_free(k15);
    return failures + 1;
  }
  /* The full width-14 clique (forecast 2 MiB) must be refused by the memory gate, forcing at least
   * one branch fallback at the root. Sub-cliques created by that branching are narrower (width 13,
   * forecast 1 MiB) and may legitimately delegate again, so only branch_fallthroughs -- which is 0
   * in the generous case -- distinguishes the gate firing. */
  if (tstats.branch_fallthroughs == 0U) {
    fprintf(stderr,
            "FAIL single_mode_memory_gate: expected a branch fallback once forecast memory exceeds "
            "the budget, got tw=%" PRIu64 " fallthrough=%" PRIu64 "\n",
            tstats.treewidth_delegations, tstats.branch_fallthroughs);
    failures++;
  }

  long double re_wide = 0, im_wide = 0, re_tight = 0, im_tight = 0;
  if (!qsop_amplitude_normalized(&amp_wide, 0, &re_wide, &im_wide) ||
      !qsop_amplitude_normalized(&amp_tight, 0, &re_tight, &im_tight) ||
      fabsl(re_wide - re_tight) > 1e-9L || fabsl(im_wide - im_tight) > 1e-9L) {
    fprintf(stderr, "FAIL single_mode_memory_gate: amplitude differs across gate paths\n");
    failures++;
  }
  qsop_free(k15);
  if (failures == 0) {
    fprintf(stderr, "PASS single_mode_memory_gate\n");
  }
  return failures;
}

static int expect_treewidth_preference(const char *name, uint32_t prefix_cut_rank, uint32_t nvars,
                                       uint64_t dp_work, bool expected) {
  const bool actual =
      qsop_branch_single_treewidth_clearly_preferred(prefix_cut_rank, nvars, dp_work, NULL);
  if (actual != expected) {
    fprintf(stderr,
            "FAIL policy_%s: prefix=%" PRIu32 " nvars=%" PRIu32 " dp_work=%" PRIu64
            " expected treewidth_preferred=%d, got %d\n",
            name, prefix_cut_rank, nvars, dp_work, expected, actual);
    return 1;
  }
  fprintf(stderr, "PASS policy_%s\n", name);
  return 0;
}

/* Guard the pre-probe model with shapes measured from the regression corpora. Prefix cut-rank is
 * intentionally only a zero/nonzero signal here: the InferQ graph's natural order has rank 21,
 * but the generated decomposition has width 10. Conversely, the two huge Shor graphs remain cheap
 * enough for treewidth that the O(n^2 * words) probe cost excludes rankwidth even at best-case
 * generated width one. The complete-bipartite win and cheap treewidth cases pin the old boundaries.
 */
static int test_rankwidth_preprobe_policy(void) {
  int failures = 0;
  failures += expect_treewidth_preference("inferq_472592", 21U, 123U, UINT64_C(4206906), false);
  failures += expect_treewidth_preference("shor_15_4", 11U, 23768U, UINT64_C(53768770), true);
  failures += expect_treewidth_preference("shor_9_4", 11U, 25992U, UINT64_C(99438302), true);
  failures += expect_treewidth_preference("k12_12", 1U, 24U, UINT64_C(106494), false);
  failures += expect_treewidth_preference("path32", 1U, 32U, UINT64_C(126), true);
  failures += expect_treewidth_preference("grid6", 6U, 36U, UINT64_C(1374), true);
  return failures;
}

static qsop_instance_t *make_complete(uint32_t n) {
  qsop_instance_t *q = calloc(1, sizeof(*q));
  const uint32_t m = n * (n - 1U) / 2U;
  if (q == NULL) {
    return NULL;
  }
  q->r = 8U;
  q->nvars = n;
  q->norm_h = 2U * n;
  q->constant = 1U;
  q->nedges = m;
  q->unary = calloc(n, sizeof(*q->unary));
  q->edge_u = malloc((m == 0U ? 1U : m) * sizeof(*q->edge_u));
  q->edge_v = malloc((m == 0U ? 1U : m) * sizeof(*q->edge_v));
  if (q->unary == NULL || q->edge_u == NULL || q->edge_v == NULL) {
    qsop_free(q);
    return NULL;
  }
  uint32_t e = 0;
  for (uint32_t u = 0; u < n; u++) {
    for (uint32_t v = u + 1U; v < n; v++) {
      q->edge_u[e] = u;
      q->edge_v[e] = v;
      e++;
    }
  }
  return q;
}

static bool solve_complete_single(const qsop_instance_t *q,
                                  const qsop_branch_single_mode_options_t *options,
                                  qsop_amplitude_t *amp, qsop_solve_stats_t *stats,
                                  qsop_error_t *error) {
  /* These tests build complete graphs to exercise the treewidth/cutset/memory mechanisms. A
   * complete graph (treewidth n-1, zero magic) is exactly QPF's niche, so disable the QPF terminal
   * here to keep the mechanism under test on the delegation path. */
  qsop_branch_single_mode_options_t opts = *options;
  opts.policy.qpf_disabled = true;
  return qsop_solve_branch_single_mode(q, 64U, 1U, &opts, amp, stats, error);
}

static int test_materialized_cutset(void) {
  int failures = 0;
  qsop_instance_t *k4 = make_complete(4U);
  if (k4 == NULL) {
    return 1;
  }
  const qsop_branch_single_mode_options_t exhaustive_options = {
      .rw_source = QSOP_BRANCH_RW_SOURCE_NONE,
      .fallback = QSOP_BRANCH_SINGLE_FALLBACK_ALWAYS,
      .max_fallback_vars = 64U,
      .treewidth_delegate_max_dp_work = 1U,
  };
  qsop_amplitude_t want = {0};
  qsop_solve_stats_t want_stats = {0};
  qsop_error_t error = {0};
  if (!solve_complete_single(k4, &exhaustive_options, &want, &want_stats, &error)) {
    fprintf(stderr, "FAIL materialized_cutset reference: %s\n", error.message);
    qsop_free(k4);
    return 1;
  }

  const qsop_branch_single_mode_options_t cutset_options = {
      .rw_source = QSOP_BRANCH_RW_SOURCE_NONE,
      .fallback = QSOP_BRANCH_SINGLE_FALLBACK_ALWAYS,
      .max_fallback_vars = 2U,
      .treewidth_delegate_max_dp_work = 1U,
      .materialized_reduction = true,
      .max_cutset_depth = 1U,
      .lookahead_candidates = 1U,
  };
  qsop_amplitude_t got = {0};
  qsop_solve_stats_t got_stats = {0};
  error = (qsop_error_t){0};
  if (!solve_complete_single(k4, &cutset_options, &got, &got_stats, &error)) {
    fprintf(stderr, "FAIL materialized_cutset solve: %s\n", error.message);
    failures++;
  } else {
    const long double want_re = ldexpl(want.re, want.scale_exp2);
    const long double want_im = ldexpl(want.im, want.scale_exp2);
    const long double got_re = ldexpl(got.re, got.scale_exp2);
    const long double got_im = ldexpl(got.im, got.scale_exp2);
    if (fabsl(want_re - got_re) > 1e-9L || fabsl(want_im - got_im) > 1e-9L ||
        got_stats.branch_conditioning_nodes != 1U ||
        got_stats.branch_conditioning_lookaheads != 2U ||
        got_stats.branch_materialized_degree2_merges == 0U ||
        got_stats.branch_max_cutset_depth != 1U) {
      fprintf(stderr,
              "FAIL materialized_cutset result/counters: nodes=%" PRIu64 " lookaheads=%" PRIu64
              " merges=%" PRIu64 " depth=%" PRIu32 "\n",
              got_stats.branch_conditioning_nodes, got_stats.branch_conditioning_lookaheads,
              got_stats.branch_materialized_degree2_merges, got_stats.branch_max_cutset_depth);
      failures++;
    }
  }

  qsop_amplitude_t refused_amp = {0};
  qsop_solve_stats_t refused_stats = {0};
  error = (qsop_error_t){0};
  const qsop_branch_single_mode_options_t depth0 = {
      .rw_source = QSOP_BRANCH_RW_SOURCE_NONE,
      .fallback = QSOP_BRANCH_SINGLE_FALLBACK_ALWAYS,
      .max_fallback_vars = 2U,
      .treewidth_delegate_max_dp_work = 1U,
  };
  if (solve_complete_single(k4, &depth0, &refused_amp, &refused_stats, &error) ||
      refused_stats.termination_reason != QSOP_SOLVE_TERMINATION_MAX_FALLBACK_VARS) {
    fprintf(stderr, "FAIL materialized_cutset depth0 refusal\n");
    failures++;
  }
  qsop_free(k4);

  qsop_instance_t *k5 = make_complete(5U);
  if (k5 == NULL) {
    return failures + 1;
  }
  const qsop_branch_single_mode_options_t node_limited = {
      .rw_source = QSOP_BRANCH_RW_SOURCE_NONE,
      .fallback = QSOP_BRANCH_SINGLE_FALLBACK_ALWAYS,
      .max_fallback_vars = 2U,
      .treewidth_delegate_max_dp_work = 1U,
      .materialized_reduction = true,
      .max_cutset_depth = 3U,
      .lookahead_candidates = 1U,
      .max_conditioning_nodes = 1U,
  };
  refused_stats = (qsop_solve_stats_t){0};
  error = (qsop_error_t){0};
  if (solve_complete_single(k5, &node_limited, &refused_amp, &refused_stats, &error) ||
      refused_stats.termination_reason != QSOP_SOLVE_TERMINATION_CUTSET_BUDGET ||
      refused_stats.branch_conditioning_nodes != 1U) {
    fprintf(stderr, "FAIL materialized_cutset node budget\n");
    failures++;
  }
  qsop_free(k5);
  if (failures == 0) {
    fprintf(stderr, "PASS materialized_cutset\n");
  }
  return failures;
}

static uint64_t cutset_xorshift(uint64_t *state) {
  uint64_t x = *state;
  x ^= x << 13;
  x ^= x >> 7;
  x ^= x << 17;
  *state = x;
  return x;
}

static int test_cutset_differential(void) {
  uint64_t seed = UINT64_C(0x91e10da5c79e7b1d);
  for (uint32_t trial = 0; trial < 100U; trial++) {
    const uint32_t n = 3U + (uint32_t)(cutset_xorshift(&seed) % 4U);
    qsop_instance_t *q = make_complete(n);
    if (q == NULL) {
      return 1;
    }
    q->constant = cutset_xorshift(&seed) % q->r;
    for (uint32_t v = 0; v < n; v++) {
      q->unary[v] = cutset_xorshift(&seed) % q->r;
    }
    const qsop_branch_single_mode_options_t reference_options = {
        .rw_source = QSOP_BRANCH_RW_SOURCE_NONE,
        .fallback = QSOP_BRANCH_SINGLE_FALLBACK_ALWAYS,
        .max_fallback_vars = 64U,
        .treewidth_delegate_max_dp_work = 1U,
    };
    const qsop_branch_single_mode_options_t cutset_options = {
        .rw_source = QSOP_BRANCH_RW_SOURCE_NONE,
        .fallback = QSOP_BRANCH_SINGLE_FALLBACK_ALWAYS,
        .max_fallback_vars = 2U,
        .treewidth_delegate_max_dp_work = 1U,
        .materialized_reduction = true,
        .max_cutset_depth = 8U,
        .lookahead_candidates = 3U,
        .max_conditioning_nodes = 4096U,
        .max_stagnant_levels = 8U,
    };
    qsop_amplitude_t reference = {0}, cutset = {0};
    qsop_solve_stats_t reference_stats = {0}, cutset_stats = {0};
    qsop_error_t error = {0};
    if (!solve_complete_single(q, &reference_options, &reference, &reference_stats, &error) ||
        !solve_complete_single(q, &cutset_options, &cutset, &cutset_stats, &error)) {
      fprintf(stderr, "FAIL cutset differential trial %" PRIu32 ": %s\n", trial, error.message);
      qsop_free(q);
      return 1;
    }
    const long double rr = ldexpl(reference.re, reference.scale_exp2);
    const long double ri = ldexpl(reference.im, reference.scale_exp2);
    const long double cr = ldexpl(cutset.re, cutset.scale_exp2);
    const long double ci = ldexpl(cutset.im, cutset.scale_exp2);
    if (fabsl(rr - cr) > 1e-8L || fabsl(ri - ci) > 1e-8L) {
      fprintf(stderr, "FAIL cutset differential trial %" PRIu32 ": (%Lg,%Lg) != (%Lg,%Lg)\n", trial,
              rr, ri, cr, ci);
      qsop_free(q);
      return 1;
    }
    qsop_free(q);
  }
  fprintf(stderr, "PASS cutset_differential\n");
  return 0;
}

typedef struct retry_trace {
  const qsop_work_budget_t *budget;
  bool rankwidth_planned;
  bool width_probed;
  uint32_t built_components;
  uint32_t combined_components;
  uint64_t left_after_first_component;
} retry_trace_t;

static void record_retry_work(void *user, const qsop_solve_trace_event_t *event) {
  retry_trace_t *trace = user;
  if (strcmp(event->phase, "branch.rankwidth_probe") == 0) {
    trace->rankwidth_planned = true;
  }
  if (strcmp(event->phase, "branch.root_width_probe") == 0 ||
      strcmp(event->phase, "branch.width_probe") == 0 ||
      strcmp(event->phase, "branch.treewidth_order_probe") == 0) {
    trace->width_probed = true;
  }
  if (event->depth == 0) {
    if (strcmp(event->phase, "branch.component_build") == 0) {
      trace->built_components++;
    }
    if (strcmp(event->phase, "branch.convolution") == 0) {
      trace->combined_components++;
      if (trace->combined_components == 1) {
        trace->left_after_first_component = trace->budget->left;
      }
    }
  }
}

static bool expect_retry_refusal(const qsop_instance_t *qsop, uint64_t root_min_fill_dp_work,
                                 qsop_work_budget_t *budget, retry_trace_t *record,
                                 qsop_error_t *error) {
  const uint64_t limit = budget->left;
  record->budget = budget;
  qsop_solve_trace_t trace = {.emit = record_retry_work, .user = record};
  const qsop_branch_solve_options_t options = {.mode = QSOP_SOLVE_MODE_COUNT_TABLE,
                                               .rw_source = QSOP_BRANCH_RW_SOURCE_AUTO,
                                               .trace = &trace};
  qsop_result_t *result = NULL;
  const bool solved = qsop_solve_branch_bounded(qsop, 32, &options, &result, NULL,
                                                root_min_fill_dp_work, budget, error);
  const bool refused = !solved && result == NULL && budget->exhausted;
  qsop_result_free(result);
  /* The rejected step is never debited. A subtraction that wrapped would exceed the limit. */
  return refused && budget->left < limit;
}

static int test_exact_retry_work_budget(void) {
  enum { star_vars = 320, clique_vars = 201, clique_edges = 400 };
  uint64_t unary[star_vars] = {0};
  uint32_t u[clique_edges], v[clique_edges];
  for (uint32_t i = 0; i < star_vars - 1; i++) {
    u[i] = 0;
    v[i] = i + 1U;
  }
  unary[1] = 128;
  unary[3] = 1;
  qsop_instance_t qsop = {.r = 256,
                          .nvars = star_vars,
                          .norm_h = 2 * star_vars,
                          .nedges = star_vars - 1,
                          .edge_u = u,
                          .edge_v = v,
                          .unary = unary};
  qsop_work_budget_t budget = {.left = 2000000};
  retry_trace_t trace = {0};
  qsop_error_t error = {0};
  qsop_stats_t floating_stats;
  if (!qsop_compute_stats(&qsop, &floating_stats, &error) ||
      !floating_stats.width_diagnostics_available ||
      !expect_retry_refusal(&qsop, floating_stats.min_fill_dp_work, &budget, &trace, &error) ||
      trace.width_probed || trace.rankwidth_planned ||
      strstr(error.message, "rankwidth planning") == NULL) {
    fprintf(stderr, "FAIL exact retry star preflight: %s\n", error.message);
    return 1;
  }

  uint32_t edge = 0;
  for (uint32_t first = 1; first < clique_vars; first += 5) {
    for (uint32_t i = first; i < first + 5; i++) {
      for (uint32_t j = i + 1; j < first + 5; j++) {
        u[edge] = i;
        v[edge++] = j;
      }
    }
  }
  unary[0] = 4;
  unary[1] = unary[3] = 0;
  qsop.r = 8;
  qsop.nvars = clique_vars;
  qsop.norm_h = 2 * clique_vars;
  qsop.nedges = edge;
  budget = (qsop_work_budget_t){.left = 2000000};
  trace = (retry_trace_t){0};
  error = (qsop_error_t){0};
  if (!expect_retry_refusal(&qsop, 0, &budget, &trace, &error) || trace.combined_components == 0 ||
      trace.combined_components >= 41) {
    fprintf(stderr, "FAIL exact retry component budget after %" PRIu32 " components: %s\n",
            trace.combined_components, error.message);
    return 1;
  }

  /* The first convolution is followed directly by the next component's debit. */
  const uint64_t component_charge = 4U * qsop.r * qsop.r + 128U * (qsop.nvars + qsop.nedges);
  budget = (qsop_work_budget_t){.left = 2000000 - trace.left_after_first_component +
                                        component_charge - 1U};
  trace = (retry_trace_t){0};
  error = (qsop_error_t){0};
  if (!expect_retry_refusal(&qsop, 0, &budget, &trace, &error) || trace.built_components != 1 ||
      trace.combined_components != 1 || budget.left != component_charge - 1U) {
    fprintf(stderr, "FAIL exact retry started work on a component it could not afford\n");
    return 1;
  }
  return 0;
}

int main(void) {
  int failures = 0;
  failures += test_null_options();
  failures += test_with_stats();
  failures += test_rw_source_none();
  failures += test_rw_source_none_treewidth_delegate();
  failures += test_null_out_rejected();
  failures += test_nvars_exceeds_max();
  failures += test_null_out_with_options();
  failures += test_null_qsop_rejected();
  failures += test_unsupported_mode_rejected();
  failures += test_single_mode_qpf_cost_axis();
  failures += test_single_mode_dp_work_gate();
  failures += test_single_mode_memory_gate();
  failures += test_rankwidth_preprobe_policy();
  failures += test_materialized_cutset();
  failures += test_cutset_differential();
  failures += test_exact_retry_work_budget();
  if (failures > 0) {
    fprintf(stderr, "\n%d test(s) FAILED\n", failures);
    return 1;
  }
  fprintf(stderr, "\n16 test(s) passed\n");
  return 0;
}
