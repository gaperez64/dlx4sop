/* A left-deep rank decomposition can be as deep as the number of variables. Validation must use
 * an explicit work stack: recursive validation overflowed the 8 MiB process stack on real imported
 * circuits with more than 100,000 variables. Run the generator on a deliberately small thread
 * stack so the regression stays cheap enough for the ordinary and Valgrind unit suites. */
#define _POSIX_C_SOURCE 200809L

#include "../../src/core/qsop_internal.h"
#include "../../src/solve/rankwidth_internal.h"
#include "dlx4sop/qsop.h"
#include "dlx4sop/qsop_solve.h"

#include <errno.h>
#include <pthread.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define STRESS_VARS 4096U
#define STRESS_STACK_BYTES (256U * 1024U)

typedef struct validation_stress_result {
  bool ok;
  char error[256];
} validation_stress_result_t;

static void *generate_left_deep(void *opaque) {
  validation_stress_result_t *result = opaque;
  const qsop_instance_t qsop = {
      .r = 8U,
      .nvars = STRESS_VARS,
  };
  qsop_rankwidth_decomposition_t *decomposition = NULL;
  qsop_error_t error = {0};
  result->ok = qsop_rankwidth_decomposition_generate(&qsop, QSOP_RANKWIDTH_GENERATOR_LEFT_DEEP,
                                                     &decomposition, &error);
  if (!result->ok) {
    snprintf(result->error, sizeof(result->error), "%s", error.message);
  }
  qsop_rankwidth_decomposition_free(decomposition);
  return NULL;
}

static qsop_instance_t make_biclique(uint32_t shore, uint32_t *u, uint32_t *v) {
  for (uint32_t i = 0; i < shore; i++) {
    for (uint32_t j = 0; j < shore; j++) {
      u[i * shore + j] = i;
      v[i * shore + j] = shore + j;
    }
  }
  return (qsop_instance_t){
      .r = 8U, .nvars = 2U * shore, .nedges = shore * shore, .edge_u = u, .edge_v = v};
}

static bool test_sparse_fill_exhaustion(void) {
  uint32_t u[36], v[36], order[12];
  const qsop_instance_t qsop = make_biclique(6, u, v);
  for (uint32_t i = 0; i < qsop.nvars; i++) {
    order[i] = UINT32_MAX;
  }
  qsop_work_budget_t budget = {.left = 1030U};
  qsop_error_t error = {0};
  /* The first elimination densifies one shore. The cap allows setup but stops during fill. */
  if (!qsop_min_fill_order_bounded(&qsop, &budget, order, &error) || !budget.exhausted ||
      order[0] != 0U || order[11] != UINT32_MAX || error.message[0] != '\0') {
    fprintf(stderr, "expected sparse min-fill to exhaust its budget during elimination\n");
    return false;
  }
  return true;
}

static bool same_tree(const qsop_rankwidth_decomposition_t *a,
                      const qsop_rankwidth_decomposition_t *b) {
  if (a->nnodes != b->nnodes || a->root != b->root) {
    return false;
  }
  for (uint32_t i = 0; i < a->nnodes; i++) {
    const rw_node_t left = a->nodes[i], right = b->nodes[i];
    if (left.kind != right.kind || left.var != right.var || left.left != right.left ||
        left.right != right.right) {
      return false;
    }
  }
  return true;
}

static bool test_best_work_budget(void) {
  /* The sparse order fits both allowances. Scoring the long chain of isolated
   * vertices in the sparse tree needs the larger one. */
  enum { n = 752, edges = 17 };
  uint32_t u[edges], v[edges], order[n];
  for (uint32_t i = 0; i < edges; i++) {
    u[i] = i;
    v[i] = n - edges + i;
  }
  const qsop_instance_t qsop = {.r = 8, .nvars = n, .nedges = edges, .edge_u = u, .edge_v = v};
  const qsop_rankwidth_decomposition_options_t options = {
      .kernel = QSOP_RANKWIDTH_SINGLE_KERNEL_TRIPARTITE,
      .precision = QSOP_RANKWIDTH_SINGLE_PRECISION_F64,
  };
  qsop_rankwidth_decomposition_t *winner = NULL, *expected = NULL;
  rw_decomposition_score_t score = {0};
  qsop_error_t error = {0};
  rw_best_plan_t small = {.left_ns = 5120000U}, large = {.left_ns = 10240000U};
  const rw_best_trial_t sparse = {.generator = QSOP_RANKWIDTH_GENERATOR_FROM_TREEWIDTH,
                                  .options = options,
                                  .estimate_ns = 20000U};
  qsop_work_budget_t elimination = {.left = sparse.estimate_ns};
  bool passed =
      qsop_min_fill_order_bounded(&qsop, &elimination, order, &error) && !elimination.exhausted &&
      qsop_rankwidth_decomposition_generate_options(&qsop, QSOP_RANKWIDTH_GENERATOR_BALANCED,
                                                    &options, &winner, &error) &&
      rw_decomposition_single_score(&qsop, winner, &options, &score, &error) &&
      qsop_rankwidth_decomposition_generate(&qsop, sparse.generator, &expected, &error);
  if (passed) {
    qsop_rankwidth_decomposition_t *incumbent = winner;
    passed =
        !rw_decomposition_best_select(&qsop, &sparse, false, &small, &winner, &score, &error) &&
        winner == incumbent && score.cutrank_width == edges && small.candidates == 1U &&
        small.scored == 0U && small.exhaustions == 1U && small.left_ns <= 16U &&
        rw_decomposition_best_select(&qsop, &sparse, false, &large, &winner, &score, &error) &&
        large.candidates == 1U && large.scored == 1U && large.exhaustions == 0U &&
        large.estimated_ns > sparse.estimate_ns && large.left_ns < large.estimated_ns &&
        score.cutrank_width == 1U && same_tree(winner, expected);
  }
  qsop_rankwidth_decomposition_free(winner);
  qsop_rankwidth_decomposition_free(expected);
  if (!passed) {
    fprintf(stderr, "expected BEST to retain its incumbent when sparse scoring exhausts work: %s\n",
            error.message);
  }
  return passed;
}

static bool test_best_strassen_retry_score(void) {
  /* The rank-16 EPR triangle from the certificate retry smoke test. */
  enum { k = 16, n = 3 * k, nnodes = 2 * n - 1 };
  uint32_t u[n / 2], v[n / 2];
  for (uint32_t i = 0; i < k / 2; i++) {
    u[3 * i] = i;
    v[3 * i] = k + i;
    u[3 * i + 1] = k / 2 + i;
    v[3 * i + 1] = 2 * k + i;
    u[3 * i + 2] = k + k / 2 + i;
    v[3 * i + 2] = 2 * k + k / 2 + i;
  }
  const qsop_instance_t qsop = {
      .r = 1U << 24, .nvars = n, .nedges = n / 2, .edge_u = u, .edge_v = v};
  rw_node_t nodes[nnodes];
  uint64_t shores[nnodes];
  uint32_t postorder[nnodes], next = 0;
  for (uint32_t var = 0; var < n; var++) {
    if (var == 2 * k) {
      nodes[next] = (rw_node_t){.kind = RW_NODE_JOIN, .left = 2 * k - 2, .right = next - 1};
      shores[next] = shores[2 * k - 2] | shores[next - 1];
      next++;
    }
    const uint32_t leaf = next++;
    nodes[leaf] = (rw_node_t){.kind = RW_NODE_LEAF, .var = var};
    shores[leaf] = UINT64_C(1) << var;
    if (var != 0 && var != k) {
      nodes[next] = (rw_node_t){.kind = RW_NODE_JOIN, .left = leaf - 1, .right = leaf};
      shores[next] = shores[leaf - 1] | shores[leaf];
      next++;
    }
  }
  for (uint32_t i = 0; i < nnodes; i++) {
    postorder[i] = i;
  }
  qsop_rankwidth_decomposition_t tree = {.nvars = n,
                                         .nnodes = nnodes,
                                         .root = nnodes - 1,
                                         .words = 1,
                                         .nodes = nodes,
                                         .node_vars = shores,
                                         .postorder = postorder,
                                         .postorder_len = nnodes};
  qsop_rankwidth_decomposition_options_t options = {
      .kernel = QSOP_RANKWIDTH_SINGLE_KERNEL_TRIPARTITE,
      .precision = QSOP_RANKWIDTH_SINGLE_PRECISION_F64,
      .strassen_crossover_set = true,
  };
  const rw_tripartite_profile_t profile = {.p_ab = k / 2, .p_ac = k / 2, .p_bc = k / 2};
  rw_single_join_forecast_t cubic_join = {0}, strassen_join = {0};
  rw_consider_tripartite(&cubic_join, options.kernel, k, k, k, &profile, options.precision, 0,
                         UINT64_MAX);
  rw_consider_tripartite(&strassen_join, options.kernel, k, k, k, &profile, options.precision, 128,
                         UINT64_MAX);

  rw_decomposition_score_t cubic, strassen, tight;
  qsop_error_t error = {0};
  if (!rw_decomposition_single_score(&qsop, &tree, &options, &cubic, &error)) {
    fprintf(stderr, "cubic tree score failed: %s\n", error.message);
    return false;
  }
  const uint64_t cubic_join_ns = tree.cached_single_predicted_join_ns;
  const uint64_t extra_ns = strassen_join.selected_ns - cubic_join.selected_ns;
  const uint64_t scratch =
      strassen_join.selected_workspace_bytes - cubic_join.selected_workspace_bytes;
  options.strassen_crossover = 128;
  const bool retry_charged =
      rw_decomposition_single_score(&qsop, &tree, &options, &strassen, &error) &&
      cubic.single_feasible && strassen_join.strassen_leaf && strassen.single_feasible &&
      tree.cached_single_predicted_join_ns == 2 * cubic_join_ns + extra_ns &&
      strassen.single_predicted_ns == 2 * cubic.single_predicted_ns + extra_ns &&
      strassen.single_peak_bytes == cubic.single_peak_bytes + scratch;
  options.memory_budget_bytes = cubic.single_peak_bytes;
  const bool cubic_only = rw_decomposition_single_score(&qsop, &tree, &options, &tight, &error) &&
                          tight.single_feasible &&
                          tight.single_peak_bytes == cubic.single_peak_bytes &&
                          tight.single_predicted_ns == cubic.single_predicted_ns;
  if (!retry_charged || !cubic_only) {
    fprintf(stderr, "expected BEST to price a full cubic retry within the Strassen peak: %s\n",
            error.message);
  }
  return retry_charged && cubic_only;
}

static bool test_certificate_norm(void) {
  qsop_amplitude_t amplitude = {.re = 3, .im = 4, .numeric_error_bound = 6};
  if (qsop_amplitude_certificate_excludes_zero(&amplitude, 0)) {
    fprintf(stderr, "the Euclidean error disk contains zero\n");
    return false;
  }
  amplitude.numeric_error_bound = 4;
  return qsop_amplitude_certificate_excludes_zero(&amplitude, 0);
}

static bool test_dispatch_work_budget(void) {
  enum { n = 7, edges = 10 };
  uint32_t u[edges] = {0, 0, 0, 0, 1, 1, 2, 2, 3, 5};
  uint32_t v[edges] = {2, 3, 4, 5, 3, 6, 3, 4, 6, 6};
  uint32_t order[n];
  const qsop_instance_t qsop = {.r = 8, .nvars = n, .nedges = edges, .edge_u = u, .edge_v = v};
  const qsop_rankwidth_decomposition_options_t options = {0};
  qsop_rankwidth_decomposition_t *incumbent = NULL;
  rw_decomposition_score_t score = {0};
  qsop_error_t error = {0};
  bool passed = qsop_min_fill_order_bounded(&qsop, NULL, order, &error) &&
                rw_decomposition_probe_bounded(&qsop, order, &options, &incumbent, &score, &error);
  if (passed) {
    qsop_rankwidth_decomposition_t *winner = incumbent;
    rw_best_plan_t small = {.left_ns = n * n};
    rw_decomposition_best_bounded(&qsop, &options, &small, &winner, &score);
    passed = winner == incumbent && small.candidates == 1U && small.scored == 0U &&
             small.estimated_ns == n * n && small.exhaustions == 4U;
    if (winner != incumbent) {
      qsop_rankwidth_decomposition_free(winner);
    }
    rw_best_plan_t large = {.left_ns = rw_decomposition_best_budget_ns(&qsop)};
    winner = incumbent;
    rw_decomposition_best_bounded(&qsop, &options, &large, &winner, &score);
    passed &= large.candidates == 4U && large.scored == 4U && winner->single_score_cached;
    if (winner != incumbent) {
      qsop_rankwidth_decomposition_free(winner);
    }
  }
  qsop_rankwidth_decomposition_free(incumbent);
  if (!passed) {
    fprintf(stderr, "expected dispatch BEST to exhaust an admitted candidate: %s\n", error.message);
  }
  return passed;
}

static bool test_exact_work_budget(void) {
  enum { n = 16, edges = n * (n - 1) / 2, entries = 1U << n };
  uint32_t u[edges], v[edges], e = 0;
  for (uint32_t i = 0; i < n; i++) {
    for (uint32_t j = i + 1U; j < n; j++) {
      u[e] = i;
      v[e++] = j;
    }
  }
  const qsop_instance_t qsop = {.r = 8, .nvars = n, .nedges = edges, .edge_u = u, .edge_v = v};
  const uint64_t setup = 8ULL * (n + edges);
  const uint64_t limits[] = {setup + 2U * entries + 13U, setup + 4U * entries,
                             setup + 5U * entries - n - 1U};
  for (size_t i = 0; i < sizeof(limits) / sizeof(limits[0]); i++) {
    qsop_work_budget_t work = {.left = limits[i]};
    qsop_error_t error = {0};
    qsop_rankwidth_decomposition_t *tree =
        rw_generate_exact(&qsop, n, 0, NULL, NULL, &work, &error);
    const bool passed =
        tree == NULL && work.exhausted && work.left < 3U && error.message[0] == '\0';
    qsop_rankwidth_decomposition_free(tree);
    if (!passed) {
      fprintf(stderr, "expected the K16 cut-rank pass to exhaust its work budget\n");
      return false;
    }
  }
  const qsop_rankwidth_decomposition_options_t options = {.exact_max_vars = n};
  const rw_decomposition_score_t incumbent = {.cutrank_width = 1U,
                                              .single_predicted_ns = 10000000U};
  rw_best_plan_t plan = {.left_ns = 4096U};
  rw_best_trial_t trial;
  size_t next = 0;
  const bool admitted =
      rw_decomposition_best_next(&qsop, &options, incumbent, &next, &plan, &trial);
  rw_exact_graph_free(trial.exact);
  if (admitted || plan.candidates != 0U || plan.estimated_ns == 0U ||
      plan.left_ns + plan.estimated_ns != 4096U) {
    fprintf(stderr, "expected the refused K16 exact preflight to debit the work budget\n");
    return false;
  }

  qsop_error_t error = {0};
  uint64_t estimate;
  rw_exact_graph_t *graph = rw_exact_prepare(&qsop, n, 0, NULL, &estimate, NULL, &error);
  if (graph == NULL) {
    return false;
  }
  qsop_work_budget_t work = {.left = 4U * estimate};
  qsop_rankwidth_decomposition_t *tree = rw_generate_exact(&qsop, n, 0, NULL, graph, &work, &error);
  rw_exact_graph_free(graph);
  const bool passed = tree != NULL && !work.exhausted;
  qsop_rankwidth_decomposition_free(tree);
  return passed;
}

static bool test_oum_separator_work_budget(void) {
  enum { half = 12, n = 2 * half, edges = half * half };
  uint32_t u[edges], v[edges], e = 0;
  for (uint32_t i = 0; i < half; i++) {
    for (uint32_t j = i + 1U; j < half; j++) {
      u[e] = i;
      v[e++] = j;
      u[e] = i + half;
      v[e++] = j + half;
    }
    u[e] = i;
    v[e++] = i + half;
  }
  const qsop_instance_t qsop = {.r = 8, .nvars = n, .nedges = e, .edge_u = u, .edge_v = v};
  rw_node_t nodes[2 * n - 1] = {0};
  qsop_rankwidth_decomposition_t tree = {.nvars = n, .words = 1, .nodes = nodes};
  qsop_work_budget_t small = {.left = 3500U}, large = {.left = 10000U};
  qsop_error_t error = {0};
  uint32_t k = 0;
  if (rw_oum_build(&qsop, &tree, &k, 1, &small, NULL, &error) || !small.exhausted ||
      error.message[0] != '\0') {
    fprintf(stderr, "expected Oum to exhaust work while looking for a separator: %s\n",
            error.message);
    return false;
  }
  k = 0;
  return rw_oum_build(&qsop, &tree, &k, 2, &large, NULL, &error) && !large.exhausted && k == 2U;
}

static bool test_dh_simple_adjacency(void) {
  uint32_t square_u[] = {0, 0, 1, 0, 1, 2}, square_v[] = {1, 3, 0, 1, 2, 3};
  uint32_t house_u[] = {0, 0, 1, 1, 2, 2, 0, 0, 1}, house_v[] = {1, 3, 2, 4, 3, 4, 3, 3, 4};
  uint32_t loop_u[] = {0, 1, 2, 3, 0, 1, 4}, loop_v[] = {1, 2, 3, 0, 0, 1, 4};
  const struct {
    const char *name;
    qsop_instance_t qsop;
    const char *refusal;
  } cases[] = {
      {"square with parallel edges",
       {.r = 8U, .nvars = 4U, .nedges = 6U, .edge_u = square_u, .edge_v = square_v},
       NULL},
      {"house with parallel edges",
       {.r = 8U, .nvars = 5U, .nedges = 9U, .edge_u = house_u, .edge_v = house_v},
       "5 vertices remain after pruning"},
      {"square and isolated vertex with loops",
       {.r = 8U, .nvars = 5U, .nedges = 7U, .edge_u = loop_u, .edge_v = loop_v},
       NULL},
  };
  bool passed = true;
  for (size_t i = 0; i < sizeof(cases) / sizeof(*cases); i++) {
    qsop_rankwidth_decomposition_t *tree = NULL;
    qsop_error_t error = {0};
    uint32_t width = UINT32_MAX;
    const bool ok = qsop_rankwidth_decomposition_generate(
        &cases[i].qsop, QSOP_RANKWIDTH_GENERATOR_DH, &tree, &error);
    const bool scored =
        ok && qsop_rankwidth_decomposition_width(&cases[i].qsop, tree, &width, &error);
    const bool match = cases[i].refusal != NULL
                           ? !ok && tree == NULL && strstr(error.message, cases[i].refusal) != NULL
                           : scored && width == 1U;
    qsop_rankwidth_decomposition_free(tree);
    if (!match) {
      fprintf(stderr, "unexpected DH result for %s (width %u): %s\n", cases[i].name, width,
              error.message);
      passed = false;
    }
  }
  return passed;
}

#ifdef TEST_WRAP_ALLOC
static unsigned reallocs_until_failure;
static bool fail_profile_allocation;
static bool fail_next_malloc;
static size_t validation_clears, prefix_copies;

void *__real_memset(void *ptr, int value, size_t size);
void *__wrap_memset(void *ptr, int value, size_t size);
void *__wrap_memset(void *ptr, int value, size_t size) {
  if (size == (2U * STRESS_VARS - 1U) * (STRESS_VARS / 64U) * sizeof(uint64_t)) {
    validation_clears++;
  }
  return __real_memset(ptr, value, size);
}

void __real_qsop_bitset_copy(uint64_t *dst, const uint64_t *src, size_t words);
void __wrap_qsop_bitset_copy(uint64_t *dst, const uint64_t *src, size_t words);
void __wrap_qsop_bitset_copy(uint64_t *dst, const uint64_t *src, size_t words) {
  if (words == 8U) {
    prefix_copies++;
  }
  __real_qsop_bitset_copy(dst, src, words);
}

void *__real_malloc(size_t size);
void *__wrap_malloc(size_t size);
void *__wrap_malloc(size_t size) {
  if (fail_next_malloc) {
    fail_next_malloc = false;
    errno = ENOMEM;
    return NULL;
  }
  return __real_malloc(size);
}

void *__real_realloc(void *ptr, size_t size);
void *__wrap_realloc(void *ptr, size_t size);
void *__wrap_realloc(void *ptr, size_t size) {
  /* The first malloc after sparse fill starts growing adjacency lists is in the scorer. */
  if (fail_profile_allocation) {
    fail_profile_allocation = false;
    fail_next_malloc = true;
  }
  if (reallocs_until_failure != 0U && --reallocs_until_failure == 0U) {
    errno = ENOMEM;
    return NULL;
  }
  return __real_realloc(ptr, size);
}

static bool test_best_preparation_budget(void) {
  const struct {
    uint32_t n;
    qsop_rankwidth_generator_t generator;
    uint64_t limit_ns;
  } cases[] = {{STRESS_VARS, QSOP_RANKWIDTH_GENERATOR_BALANCED, STRESS_VARS},
               {512U, QSOP_RANKWIDTH_GENERATOR_MIN_FILL_CUT, 792576U}};
  for (size_t i = 0; i < sizeof(cases) / sizeof(cases[0]); i++) {
    const qsop_instance_t qsop = {.r = 8, .nvars = cases[i].n};
    const rw_best_trial_t trial = {.generator = cases[i].generator,
                                   .estimate_ns = cases[i].limit_ns};
    rw_best_plan_t plan = {.left_ns = cases[i].limit_ns};
    rw_decomposition_score_t score = {0};
    qsop_error_t error = {0};
    validation_clears = prefix_copies = 0U;
    qsop_rankwidth_decomposition_t *tree =
        rw_decomposition_best_trial(&qsop, &trial, true, &plan, &score, &error);
    const bool passed = tree == NULL && plan.exhaustions == 1U && error.message[0] == '\0' &&
                        validation_clears == 0U && prefix_copies == 0U;
    qsop_rankwidth_decomposition_free(tree);
    if (!passed) {
      fprintf(stderr, "BEST performed graph preparation after exhausting its work budget\n");
      return false;
    }
  }
  return true;
}

static bool test_sparse_fill_allocation_failure(uint32_t shore, unsigned fail_at,
                                                qsop_rankwidth_generator_t generator) {
  uint32_t u[36], v[36];
  const qsop_instance_t qsop = make_biclique(shore, u, v);
  qsop_rankwidth_decomposition_t *tree = NULL;
  qsop_error_t error = {0};
  reallocs_until_failure = fail_at;
  const bool ok = qsop_rankwidth_decomposition_generate(&qsop, generator, &tree, &error);
  reallocs_until_failure = 0U;
  const bool passed = !ok && tree == NULL && strstr(error.message, "out of memory") != NULL;
  qsop_rankwidth_decomposition_free(tree);
  if (!passed) {
    fprintf(stderr, "expected min-fill allocation error on K%u,%u, got '%s'\n", shore, shore,
            error.message);
  }
  return passed;
}

static bool test_best_keeps_packed_order(void) {
  uint32_t u[16], v[16];
  const qsop_instance_t qsop = make_biclique(4, u, v);
  const qsop_rankwidth_decomposition_options_t options = {
      .kernel = QSOP_RANKWIDTH_SINGLE_KERNEL_TRIPARTITE,
      .best_search = QSOP_RANKWIDTH_BEST_PROGRESSIVE,
  };
  qsop_rankwidth_decomposition_t *tree = NULL;
  qsop_error_t error = {0};
  uint32_t width = UINT32_MAX;
  reallocs_until_failure = 9U;
  const bool ok = qsop_rankwidth_decomposition_generate_options(
      &qsop, QSOP_RANKWIDTH_GENERATOR_BEST, &options, &tree, &error);
  reallocs_until_failure = 0U;
  const bool passed = ok && error.message[0] == '\0' &&
                      qsop_rankwidth_decomposition_width(&qsop, tree, &width, &error) &&
                      width == 1U;
  qsop_rankwidth_decomposition_free(tree);
  if (!passed) {
    fprintf(stderr, "expected width-1 BEST tree on K4,4, got width %u (%s)\n", width,
            error.message);
  }
  return passed;
}

static bool test_best_keeps_incumbent_on_optional_failure(bool fail_profile) {
  /* Two interleaved 6x6 grids followed by 88 isolated vertices. */
  uint32_t u[120], v[120], nedges = 0;
  for (uint32_t vertex = 0; vertex < 36U; vertex++) {
    for (uint32_t copy = 0; copy < 2U; copy++) {
      if (vertex % 6U < 5U) {
        u[nedges] = 2U * vertex + copy;
        v[nedges++] = 2U * (vertex + 1U) + copy;
      }
      if (vertex < 30U) {
        u[nedges] = 2U * vertex + copy;
        v[nedges++] = 2U * (vertex + 6U) + copy;
      }
    }
  }
  const qsop_instance_t qsop = {.r = 8U, .nvars = 160U, .nedges = nedges, .edge_u = u, .edge_v = v};
  const qsop_rankwidth_decomposition_options_t options = {0};
  qsop_rankwidth_decomposition_t *incumbent = NULL, *tree = NULL;
  qsop_error_t error = {0};
  if (!qsop_rankwidth_decomposition_generate_options(&qsop, QSOP_RANKWIDTH_GENERATOR_LEFT_DEEP,
                                                     &options, &incumbent, &error)) {
    fprintf(stderr, "expected left-deep incumbent, got '%s'\n", error.message);
    return false;
  }

  fail_profile_allocation = fail_profile;
  reallocs_until_failure = fail_profile ? 0U : 1U;
  const bool ok = qsop_rankwidth_decomposition_generate_options(
      &qsop, QSOP_RANKWIDTH_GENERATOR_BEST, &options, &tree, &error);
  const bool injected =
      !fail_profile_allocation && !fail_next_malloc && reallocs_until_failure == 0U;
  fail_profile_allocation = fail_next_malloc = false;
  reallocs_until_failure = 0U;

  /* The sparse trial counts toward planning even when its allocation fails. */
  const bool passed = ok && injected && error.message[0] == '\0' &&
                      tree->planner_candidates == 4U && tree->planner_budget_exhaustions == 3U &&
                      same_tree(tree, incumbent);
  if (!passed) {
    fprintf(stderr, "BEST after %s failure: %s (%u %u, %llu candidates, %llu exhaustions)\n",
            fail_profile ? "profile allocation" : "sparse realloc", error.message, ok, injected,
            (unsigned long long)(tree ? tree->planner_candidates : 0),
            (unsigned long long)(tree ? tree->planner_budget_exhaustions : 0));
  }
  qsop_rankwidth_decomposition_free(tree);
  qsop_rankwidth_decomposition_free(incumbent);
  return passed;
}
#endif

static bool test_count_phase_wrap(void) {
  uint64_t unary[4] = {0};
  uint32_t u = 0, v = 1;
  qsop_instance_t graph = {.r = 6,
                           .nvars = 4,
                           .unary = unary,
                           .constant = UINT64_MAX,
                           .nedges = 1,
                           .edge_u = &u,
                           .edge_v = &v};
  const uint64_t expected[6] = {4, 0, 0, 12, 0, 0};
  const qsop_rankwidth_generator_t generators[] = {QSOP_RANKWIDTH_GENERATOR_LEFT_DEEP,
                                                   QSOP_RANKWIDTH_GENERATOR_BALANCED};
  for (size_t i = 0; i < sizeof(generators) / sizeof(*generators); i++) {
    qsop_rankwidth_decomposition_t *tree = NULL;
    qsop_error_t error = {0};
    uint64_t counts[18];
    bool ok =
        qsop_rankwidth_decomposition_generate(&graph, generators[i], &tree, &error) &&
        qsop_solve_rankwidth_count_table_mod_stats(&graph, tree, 101, counts, NULL, NULL, &error) &&
        memcmp(counts, expected, sizeof(expected)) == 0;
    if (generators[i] == QSOP_RANKWIDTH_GENERATOR_BALANCED) {
      const uint64_t hashed_expected[18] = {[6] = 4, [15] = 12};
      graph.r = 18;
      ok = ok &&
           qsop_solve_rankwidth_count_table_mod_stats(&graph, tree, 101, counts, NULL, NULL,
                                                      &error) &&
           memcmp(counts, hashed_expected, sizeof(counts)) == 0;
    }
    qsop_rankwidth_decomposition_free(tree);
    if (!ok) {
      fprintf(stderr, "expected the modular count table to wrap the phase shift: %s\n",
              error.message);
      return false;
    }
  }
  return true;
}

static bool test_count_score_graph(void) {
  uint64_t unary[4] = {0};
  uint32_t u[] = {0, 1}, v[] = {1, 3};
  qsop_instance_t graph = {
      .r = 8, .nvars = 4, .unary = unary, .nedges = 1, .edge_u = u, .edge_v = v};
  qsop_rankwidth_decomposition_t *tree = NULL;
  qsop_error_t error = {0};
  qsop_solve_stats_t stats;
  qsop_result_t *result = NULL;
  uint32_t width = 0;
  bool ok = qsop_rankwidth_decomposition_generate(&graph, QSOP_RANKWIDTH_GENERATOR_LEFT_DEEP, &tree,
                                                  &error) &&
            qsop_rankwidth_decomposition_width(&graph, tree, &width, &error) && width == 1;
  /* Reuse the decomposition and the instance storage with a different graph. */
  v[0] = 2;
  graph.nedges = 2;
  ok = ok && qsop_solve_rankwidth_mode_trace_stats(
                 &graph, tree, 4, QSOP_RANKWIDTH_SOLVE_COUNT_TABLE, &result, &stats, NULL, &error);
  const uint64_t expected[8] = {10, 0, 0, 0, 6, 0, 0, 0};
  ok = ok && stats.decomposition_width == 2 && stats.rankwidth_cutrank_width == 2 &&
       memcmp(result->counts, expected, sizeof(expected)) == 0;
  graph.r = 6;
  uint64_t entries = 0;
  ok = ok && qsop_rankwidth_decomposition_forecast(&graph, tree, &entries, NULL, &error) &&
       entries == 24;
  if (!ok) {
    fprintf(stderr, "expected the reused decomposition to report the new graph's width: %s\n",
            error.message);
  }
  qsop_result_free(result);
  qsop_rankwidth_decomposition_free(tree);
  return ok;
}

static bool test_count_score_collisions(void) {
  const uint32_t edges[][2][2] = {
      {{0, 4}, {2, 511}},
      {{1, 4}, {433, 511}},
      {{0, 510}, {0, 511}},
      {{1, 510}, {435, 511}},
  };
  const uint32_t widths[] = {2, 1, 1, 2};
  for (size_t pair = 0; pair < 4; pair += 2) {
    uint32_t u[2] = {0}, v[2] = {0};
    const qsop_instance_t graph = {.r = 8, .nvars = 512, .nedges = 2, .edge_u = u, .edge_v = v};
    qsop_rankwidth_decomposition_t *tree = NULL;
    qsop_error_t error = {0};
    bool ok = qsop_rankwidth_decomposition_generate(&graph, QSOP_RANKWIDTH_GENERATOR_LEFT_DEEP,
                                                    &tree, &error);
    for (size_t i = pair; ok && i < pair + 2; i++) {
      for (size_t e = 0; e < 2; e++) {
        u[e] = edges[i][e][0];
        v[e] = edges[i][e][1];
      }
      uint32_t width;
      uint64_t cells;
      ok = qsop_rankwidth_decomposition_forecast(&graph, tree, &cells, NULL, &error) &&
           cells == (UINT64_C(8) << widths[i]) &&
           qsop_rankwidth_decomposition_width(&graph, tree, &width, &error) && width == widths[i];
    }
    qsop_rankwidth_decomposition_free(tree);
    if (!ok) {
      fprintf(stderr, "expected reused tree to score the current edges: %s\n", error.message);
      return false;
    }
  }
  return true;
}

int main(void) {
  if (!test_count_phase_wrap() || !test_count_score_graph() || !test_count_score_collisions()) {
    return 1;
  }
  if (!test_sparse_fill_exhaustion() || !test_best_work_budget() || !test_dispatch_work_budget() ||
      !test_exact_work_budget() || !test_oum_separator_work_budget() ||
      !test_dh_simple_adjacency() || !test_best_strassen_retry_score() ||
      !test_certificate_norm()) {
    return 1;
  }
#ifdef TEST_WRAP_ALLOC
  if (!test_best_preparation_budget() ||
      !test_sparse_fill_allocation_failure(4, 9, QSOP_RANKWIDTH_GENERATOR_MIN_FILL) ||
      !test_sparse_fill_allocation_failure(6, 25, QSOP_RANKWIDTH_GENERATOR_FROM_TREEWIDTH) ||
      !test_best_keeps_packed_order() || !test_best_keeps_incumbent_on_optional_failure(true) ||
      !test_best_keeps_incumbent_on_optional_failure(false)) {
    return 1;
  }
#endif
  pthread_attr_t attr;
  int rc = pthread_attr_init(&attr);
  if (rc != 0) {
    fprintf(stderr, "pthread_attr_init failed: %s\n", strerror(rc));
    return 1;
  }
  rc = pthread_attr_setstacksize(&attr, STRESS_STACK_BYTES);
  if (rc != 0) {
    fprintf(stderr, "pthread_attr_setstacksize failed: %s\n", strerror(rc));
    pthread_attr_destroy(&attr);
    return 1;
  }

  validation_stress_result_t result = {0};
  pthread_t thread;
  rc = pthread_create(&thread, &attr, generate_left_deep, &result);
  pthread_attr_destroy(&attr);
  if (rc != 0) {
    fprintf(stderr, "pthread_create failed: %s\n", strerror(rc));
    return 1;
  }
  rc = pthread_join(thread, NULL);
  if (rc != 0) {
    fprintf(stderr, "pthread_join failed: %s\n", strerror(rc));
    return 1;
  }
  if (!result.ok) {
    fprintf(stderr, "left-deep decomposition generation failed: %s\n", result.error);
    return 1;
  }

  fprintf(stderr, "rankwidth decomposition validation stress passed\n");
  return 0;
}
