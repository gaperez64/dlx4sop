#include "../../src/solve/rankwidth_internal.h"
#include "../../src/solve/rankwidth_tripartite.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

enum { BASIS_NVARS = 73 };
enum failure { NONE, BASIS, REACHABILITY, PARENT, TRIPARTITE_PARENT };
static enum failure injection;
static unsigned failures;
static bool building_lookups;
static size_t lookup_bytes;
static size_t reach_bytes;
static size_t parent_capacity;
static size_t tripartite_parent_bytes;
static bool expanding_tripartite_child;
static unsigned partial_parents;

void *__real_calloc(size_t count, size_t size);
void *__wrap_calloc(size_t count, size_t size);
void *__wrap_calloc(size_t count, size_t size) {
  /* The prime vertex count singles out the twist basis coordinates. */
  if (injection == BASIS && count == BASIS_NVARS && size == sizeof(uint64_t)) {
    failures++;
    return NULL;
  }
  if (parent_capacity && count == parent_capacity && size == sizeof(uint32_t)) {
    partial_parents += parent_capacity > 8; /* The previous half of the table is populated. */
    parent_capacity = 0;
    failures++;
    return NULL;
  }
  if (expanding_tripartite_child && count == 4096 && size == sizeof(uint64_t)) {
    /* Node 42 grows the signature pool after reconstructing 122 child rows. */
    expanding_tripartite_child = false;
    failures++;
    return NULL;
  }
  return __real_calloc(count, size);
}

void *__real_malloc(size_t size);
void *__wrap_malloc(size_t size);
void *__wrap_malloc(size_t size) {
  if (building_lookups) {
    lookup_bytes += size;
  }
  if (reach_bytes && size == reach_bytes) {
    reach_bytes = 0;
    failures++;
    return NULL;
  }
  if (tripartite_parent_bytes && size == tripartite_parent_bytes) {
    tripartite_parent_bytes = 0;
    failures++;
    return NULL;
  }
  return __real_malloc(size);
}

typeof(rw_twist_plan_build) __real_rw_twist_plan_build;
typeof(rw_twist_plan_build) __wrap_rw_twist_plan_build;
rw_twist_feasibility_t
__wrap_rw_twist_plan_build(uint32_t nvars, const uint64_t *adj, const rw_signature_pool_t *pool,
                           const uint32_t *lsigs, size_t llen, const uint32_t *rsigs, size_t rlen,
                           const uint64_t *left, const uint64_t *right, const uint64_t *outside,
                           size_t words, bool want_twist, uint32_t max_dim, rw_twist_plan_t *plan,
                           qsop_error_t *error) {
  rw_twist_feasibility_t status =
      __real_rw_twist_plan_build(nvars, adj, pool, lsigs, llen, rsigs, rlen, left, right, outside,
                                 words, want_twist, max_dim, plan, error);
  if (injection == REACHABILITY && status == RW_TWIST_FEASIBLE) {
    /* Once the plan exists, fail the allocation for its three reachability planes. */
    reach_bytes = ((size_t)3 << plan->p) * sizeof(uint64_t);
  }
  if (injection == PARENT && status == RW_TWIST_FEASIBLE) {
    parent_capacity = plan->p > 3 ? (size_t)1 << plan->p : 8U;
  }
  return status;
}

typeof(rw_tripartite_compile) __real_rw_tripartite_compile;
typeof(rw_tripartite_compile) __wrap_rw_tripartite_compile;
bool __wrap_rw_tripartite_compile(uint32_t a, uint32_t b, uint32_t c, const uint64_t *p,
                                  const uint64_t *q, const uint64_t *brows, rw_tripartite_t *out,
                                  qsop_error_t *error) {
  bool ok = __real_rw_tripartite_compile(a, b, c, p, q, brows, out, error);
  if (injection == TRIPARTITE_PARENT && ok && a == 6 && b == 6 && c == 10 && out->ngates) {
    /* Fail the allocation for the zero witness and the ten one-word generators. */
    tripartite_parent_bytes = (c + 1U) * sizeof(uint64_t);
  }
  return ok;
}

bool __real_rw_join_plan_pair_arrays(rw_join_plan_t *plan, qsop_error_t *error);
bool __wrap_rw_join_plan_pair_arrays(rw_join_plan_t *plan, qsop_error_t *error);
bool __wrap_rw_join_plan_pair_arrays(rw_join_plan_t *plan, qsop_error_t *error) {
  building_lookups = true;
  bool ok = __real_rw_join_plan_pair_arrays(plan, error);
  building_lookups = false;
  return ok;
}

static void count_event(void *user, const qsop_solve_trace_event_t *event) {
  (void)event;
  (*(unsigned *)user)++;
}

static bool check_twist(enum failure failure, bool f64, qsop_error_t *error) {
  const uint32_t nvars = failure == BASIS ? BASIS_NVARS : 64;
  const uint32_t k = failure == REACHABILITY ? 10 : 6;
  uint64_t unary[BASIS_NVARS];
  uint32_t u[20], v[20];
  for (size_t i = 0; i < nvars; i++) {
    unary[i] = 1;
  }
  for (uint32_t i = 0; i < k; i++) {
    u[i] = i;
    u[i + k] = nvars / 4 + i;
    v[i] = v[i + k] = nvars / 2 + i;
  }
  qsop_instance_t q = {.r = 8,
                       .nvars = nvars,
                       .norm_h = nvars,
                       .unary = unary,
                       .nedges = 2 * k,
                       .edge_u = u,
                       .edge_v = v};
  qsop_rankwidth_decomposition_t *tree = NULL;
  qsop_amplitude_t expected, amp;
  qsop_solve_stats_t stats;
  qsop_rankwidth_single_mode_options_t options = {.kernel = QSOP_RANKWIDTH_SINGLE_KERNEL_PAIRWISE};
  typeof(qsop_solve_rankwidth_single_mode_options) *solve =
      f64 ? qsop_solve_rankwidth_single_mode_f64_options : qsop_solve_rankwidth_single_mode_options;
  bool ok =
      qsop_rankwidth_decomposition_generate(&q, QSOP_RANKWIDTH_GENERATOR_BALANCED, &tree, error) &&
      solve(&q, tree, nvars, 1, &options, &expected, &stats, NULL, error);
  injection = failure;
  options.kernel = QSOP_RANKWIDTH_SINGLE_KERNEL_AUTO;
  unsigned events = 0;
  qsop_solve_trace_t trace = {.emit = count_event, .user = &events};
  for (int traced = 0; ok && traced < 2; traced++) {
    failures = partial_parents = 0;
    ok = solve(&q, tree, nvars, 1, &options, &amp, &stats, traced ? &trace : NULL, error) &&
         failures > 0 && (failure != PARENT || partial_parents > 0) &&
         stats.rankwidth_twist_join_events == 0 && amp.scale_exp2 == expected.scale_exp2 &&
         amp.re == expected.re && amp.im == expected.im &&
         amp.numeric_error_bound == expected.numeric_error_bound && (events > 0) == traced;
  }
  options.kernel = QSOP_RANKWIDTH_SINGLE_KERNEL_TWIST;
  ok = ok && !solve(&q, tree, nvars, 1, &options, &amp, &stats, NULL, error) &&
       strstr(error->message, failure == BASIS
                                  ? "out of memory while allocating dense rankwidth basis"
                              : failure == REACHABILITY
                                  ? "out of memory while allocating rankwidth twist join workspace"
                                  : "out of memory while growing rankwidth");
  injection = NONE;
  qsop_rankwidth_decomposition_free(tree);
  return ok;
}

static bool check_pair_workspace(qsop_error_t *error) {
  uint64_t unary[2] = {0};
  uint32_t u = 0, v = 1;
  qsop_instance_t q = {.r = 4, .nvars = 2, .unary = unary, .nedges = 1, .edge_u = &u, .edge_v = &v};
  qsop_rankwidth_decomposition_t *tree = NULL;
  bool ok =
      qsop_rankwidth_decomposition_generate(&q, QSOP_RANKWIDTH_GENERATOR_BALANCED, &tree, error);
  for (int csr = 0; ok && csr <= 1; csr++) {
    /* CSR adds 64 item bytes, 12 offset bytes and 64 bytes of row scratch. */
    const uint64_t required = 360 + (csr ? 140U : 0U);
    const uint64_t budgets[] = {required - 1, required, required + 51, required + 52};
    for (size_t i = 0; ok && i < 4; i++) {
      qsop_rankwidth_single_mode_options_t options = {
          .kernel =
              csr ? QSOP_RANKWIDTH_SINGLE_KERNEL_MATERIALIZED : QSOP_RANKWIDTH_SINGLE_KERNEL_AUTO,
          .memory_budget_bytes = budgets[i]};
      qsop_amplitude_t amp;
      qsop_solve_stats_t stats;
      lookup_bytes = 0;
      bool solved = qsop_solve_rankwidth_single_mode_f64_options(&q, tree, 2, 1, &options, &amp,
                                                                 &stats, NULL, error);
      if (budgets[i] < required) {
        ok = !solved && !lookup_bytes;
      } else {
        ok = solved && lookup_bytes == (budgets[i] == required + 52 ? 52U : 0U) &&
             (csr ? stats.rankwidth_materialized_join_events
                  : stats.rankwidth_streaming_join_events) == 1 &&
             ldexpl(amp.re, amp.scale_exp2) == 2 && amp.im == 0;
      }
    }
  }
  qsop_rankwidth_decomposition_free(tree);
  return ok;
}

static bool check_tripartite_parent(bool f64, qsop_error_t *error) {
  enum { n = 23 };
  uint64_t unary[n] = {0};
  uint32_t u[3 * n], v[3 * n];
  const uint32_t offsets[] = {1, 2, 5};
  for (uint32_t i = 0; i < n; i++) {
    for (uint32_t j = 0; j < 3; j++) {
      uint32_t other = (i + offsets[j]) % n;
      u[3 * i + j] = i < other ? i : other;
      v[3 * i + j] = i < other ? other : i;
    }
  }
  qsop_instance_t q = {
      .r = 8, .nvars = n, .unary = unary, .nedges = 3 * n, .edge_u = u, .edge_v = v};
  qsop_rankwidth_decomposition_t *tree = NULL;
  bool ok =
      qsop_rankwidth_decomposition_generate(&q, QSOP_RANKWIDTH_GENERATOR_BALANCED, &tree, error);
  typeof(qsop_solve_rankwidth_single_mode_options) *solve =
      f64 ? qsop_solve_rankwidth_single_mode_f64_options : qsop_solve_rankwidth_single_mode_options;
  qsop_rankwidth_single_mode_options_t options = {.kernel = QSOP_RANKWIDTH_SINGLE_KERNEL_AUTO};
  qsop_amplitude_t amp;
  qsop_solve_stats_t stats;
  unsigned events = 0;
  qsop_solve_trace_t trace = {.emit = count_event, .user = &events};
  injection = TRIPARTITE_PARENT;
  for (int traced = 0; ok && traced < 2; traced++) {
    failures = 0;
    ok = solve(&q, tree, n, 1, &options, &amp, &stats, traced ? &trace : NULL, error) &&
         failures == 1 && stats.rankwidth_tripartite_join_events == 0 && amp.re == 0 &&
         amp.im == 0 && (events > 0) == traced;
  }
  options.kernel = QSOP_RANKWIDTH_SINGLE_KERNEL_TRIPARTITE;
  failures = 0;
  ok = ok && !solve(&q, tree, n, 1, &options, &amp, &stats, NULL, error) && failures == 1 &&
       strstr(error->message, "out of memory while allocating rankwidth tripartite table");
  injection = NONE;
  qsop_rankwidth_decomposition_free(tree);
  return ok;
}

static void arm_expansion_failure(void *user, const qsop_solve_trace_event_t *event) {
  if (event->depth == 42 && strcmp(event->phase, "rankwidth.single_join.g") == 0) {
    expanding_tripartite_child = true;
  } else if (event->depth == 42 &&
             strcmp(event->phase, "rankwidth.single_join.selected_kernel") == 0) {
    expanding_tripartite_child = false;
    *(bool *)user = true;
  }
}

static bool check_tripartite_expansion(const char *qsop_path, const char *tree_path,
                                       qsop_error_t *error) {
  qsop_instance_t *q = NULL;
  qsop_rankwidth_decomposition_t *tree = NULL;
  FILE *input = fopen(qsop_path, "r");
  FILE *decomposition = fopen(tree_path, "r");
  bool ok =
      input && decomposition && qsop_parse_file(input, qsop_path, &q, error) &&
      qsop_rankwidth_decomposition_parse_file(decomposition, tree_path, q->nvars, &tree, error);
  if (input) {
    fclose(input);
  }
  if (decomposition) {
    fclose(decomposition);
  }
  const qsop_rankwidth_single_mode_options_t options = {
      .kernel = QSOP_RANKWIDTH_SINGLE_KERNEL_AUTO,
  };
  for (int f64 = 0; ok && f64 <= 1; f64++) {
    typeof(qsop_solve_rankwidth_single_mode_options) *solve =
        f64 ? qsop_solve_rankwidth_single_mode_f64_options
            : qsop_solve_rankwidth_single_mode_options;
    qsop_amplitude_t amp;
    qsop_solve_stats_t stats;
    bool selected = false;
    qsop_solve_trace_t trace = {.emit = arm_expansion_failure, .user = &selected};
    failures = 0;
    ok = !solve(q, tree, q->nvars, 1, &options, &amp, &stats, &trace, error) && failures == 1 &&
         !selected &&
         strstr(error->message, "out of memory while growing rankwidth signature pool");
    expanding_tripartite_child = false;
  }
  qsop_rankwidth_decomposition_free(tree);
  qsop_free(q);
  return ok;
}

int main(int argc, char **argv) {
  qsop_error_t error = {0};
  if (argc != 3 || !check_tripartite_expansion(argv[1], argv[2], &error)) {
    fprintf(stderr, "tripartite expansion fault injection failed (%u failures): %s\n", failures,
            error.message);
    return 1;
  }
  if (!check_pair_workspace(&error)) {
    fprintf(stderr, "pair join allocated %zu lookup bytes: %s\n", lookup_bytes, error.message);
    return 1;
  }
  for (int f64 = 0; f64 <= 1; f64++) {
    if (!check_tripartite_parent(f64 != 0, &error)) {
      fprintf(stderr, "tripartite parent fallback failed (f64 %d): %s\n", f64, error.message);
      return 1;
    }
    for (enum failure failure = BASIS; failure <= PARENT; failure++) {
      if (!check_twist(failure, f64 != 0, &error)) {
        fprintf(stderr, "twist fallback failed (injection %d, f64 %d, %u failures): %s\n", failure,
                f64, failures, error.message);
        return 1;
      }
    }
  }
  return 0;
}
