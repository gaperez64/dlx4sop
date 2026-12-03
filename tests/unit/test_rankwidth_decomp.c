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
#include <string.h>
#include <time.h>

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
  result->ok = qsop_rankwidth_decomposition_generate(
      &qsop, QSOP_RANKWIDTH_GENERATOR_LEFT_DEEP, &decomposition, &error);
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
  bool exhausted = false;
  qsop_error_t error = {0};
  /* The first elimination densifies one shore. The cap allows setup but stops during fill. */
  if (!qsop_min_fill_order_bounded(&qsop, 1030, 0U, order, &exhausted, &error) || !exhausted ||
      order[0] != 0U || order[11] != UINT32_MAX || error.message[0] != '\0') {
    fprintf(stderr, "expected sparse min-fill to exhaust its budget during elimination\n");
    return false;
  }
  return true;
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
static bool freeze_planner_clock;
static bool fail_profile_allocation;
static bool fail_next_malloc;

int __real_clock_gettime(clockid_t clock_id, struct timespec *ts);
int __wrap_clock_gettime(clockid_t clock_id, struct timespec *ts);
int __wrap_clock_gettime(clockid_t clock_id, struct timespec *ts) {
  if (freeze_planner_clock && clock_id == CLOCK_MONOTONIC) {
    *ts = (struct timespec){.tv_sec = 1};
    return 0;
  }
  return __real_clock_gettime(clock_id, ts);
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

  freeze_planner_clock = true;
  fail_profile_allocation = fail_profile;
  reallocs_until_failure = fail_profile ? 0U : 1U;
  const bool ok = qsop_rankwidth_decomposition_generate_options(
      &qsop, QSOP_RANKWIDTH_GENERATOR_BEST, &options, &tree, &error);
  const bool injected =
      !fail_profile_allocation && !fail_next_malloc && reallocs_until_failure == 0U;
  freeze_planner_clock = fail_profile_allocation = fail_next_malloc = false;
  reallocs_until_failure = 0U;

  /* The packed planner scores three candidates and skips three on this input. */
  bool passed = ok && injected && error.message[0] == '\0' && tree->planner_candidates == 3U &&
                tree->planner_budget_exhaustions == 3U && tree->nnodes == incumbent->nnodes &&
                tree->root == incumbent->root;
  for (uint32_t i = 0; passed && i < tree->nnodes; i++) {
    const rw_node_t actual = tree->nodes[i], expected = incumbent->nodes[i];
    passed = actual.kind == expected.kind && actual.var == expected.var &&
             actual.left == expected.left && actual.right == expected.right;
  }
  if (!passed) {
    fprintf(stderr, "expected BEST to retain its incumbent and budget count after %s failure\n",
            fail_profile ? "profile allocation" : "sparse realloc");
  }
  qsop_rankwidth_decomposition_free(tree);
  qsop_rankwidth_decomposition_free(incumbent);
  return passed;
}
#endif

int main(void) {
  if (!test_sparse_fill_exhaustion() || !test_dh_simple_adjacency()) {
    return 1;
  }
#ifdef TEST_WRAP_ALLOC
  if (!test_sparse_fill_allocation_failure(4, 9, QSOP_RANKWIDTH_GENERATOR_MIN_FILL) ||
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
