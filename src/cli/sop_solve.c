#define _POSIX_C_SOURCE 200809L

#include "../core/qsop_internal.h"
#include "../solve/cost.h"
#include "../solve/trace.h"
#include "cli_common.h"
#include "dlx4sop/min_fill.h"
#include "dlx4sop/qpf.h"
#include "dlx4sop/qsop.h"
#include "dlx4sop/qsop_solve.h"
#include "dlx4sop/simd.h"

#include <errno.h>
#include <float.h>
#include <inttypes.h>
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef enum solve_backend {
  SOLVE_BACKEND_BRANCH,
  SOLVE_BACKEND_QPF,
  SOLVE_BACKEND_RANKWIDTH,
  SOLVE_BACKEND_TREEWIDTH,
} solve_backend_t;

typedef enum solve_output_format {
  SOLVE_FORMAT_AMPLITUDE,
  SOLVE_FORMAT_RESIDUE_VECTOR,
  SOLVE_FORMAT_STATS,
} solve_output_format_t;

typedef enum solve_trace_format {
  SOLVE_TRACE_NONE,
  SOLVE_TRACE_CSV,
} solve_trace_format_t;

typedef enum single_mode_precision_cli {
  SINGLE_MODE_PRECISION_AUTO = 0,
  SINGLE_MODE_PRECISION_DOUBLE,
  SINGLE_MODE_PRECISION_LONG_DOUBLE,
} single_mode_precision_cli_t;

typedef enum rankwidth_memory_policy {
  RW_MEMORY_POLICY_SKIP,
  RW_MEMORY_POLICY_FALLBACK,
  RW_MEMORY_POLICY_HARD_ERROR,
} rankwidth_memory_policy_t;

typedef struct csv_trace_writer {
  FILE *file;
  bool wrote_header;
} csv_trace_writer_t;

typedef struct exact_fallback_stats {
  const char *status;
  long double floating_radius;
  uint64_t floating_ns;
  uint64_t exact_ns;
  uint64_t work_budget;
  uint64_t work_charged;
  qsop_error_t error;
} exact_fallback_stats_t;

static uint64_t fallback_now_ns(void) {
  struct timespec ts;
  if (clock_gettime(CLOCK_MONOTONIC, &ts) != 0) {
    return 0;
  }
  return (uint64_t)ts.tv_sec * UINT64_C(1000000000) + (uint64_t)ts.tv_nsec;
}

static uint64_t fallback_elapsed_ns(uint64_t start) {
  const uint64_t end = fallback_now_ns();
  return start != 0 && end >= start ? end - start : 0;
}

static void print_usage_mode(FILE *file, bool advanced) {
  static const char *const core[] = {
      "--format amplitude|residue-vector|stats",
      "--backend branch|qpf|treewidth|rankwidth",
      "--solve-mode auto|count-table|fourier|single-fourier",
      "--no-exact-fallback\n"
      "    Keep the default floating answer when its error disk includes zero.\n"
      "    The solver normally tries exact counts if they fit its retry budget.",
      "--max-vars N",
      "--fourier-target-mode N",
      "--include-result",
      "--include-probability",
      "--version",
      "--help",
      "--help-advanced",
      "PATH|-",
  };
  static const char *const backend[] = {
      "--branch-heuristic delegation-depth|split|treewidth|cutrank-proxy",
      "--branch-rw-source none|native|from-treewidth|both|auto",
      "--rankwidth-decomposition PATH",
      "--rankwidth-generate "
      "left-deep|balanced|min-fill|min-fill-cut|from-treewidth|min-fill-search|best|dh|oum|exact\n"
      "    Forced rank-width single-Fourier checks BEST against the left-deep default.\n"
      "    dh builds a decomposition of width at most one for distance-hereditary graphs.",
      "--rankwidth-exact-max-vars N\n"
      "    Limit exact generation to N vertices per connected component (default 16, maximum 20).",
      "--rankwidth-oum-k K\n"
      "    Use a positive k for oum. By default, try k = 1, 2, ...\n"
      "    The number of terminal partitions grows quickly with k.",
      "--rankwidth-oum-max-k K\n"
      "    Cap the automatic oum search at K. If the search fails at K, report the lower bound.",
      "--rankwidth-dump PATH",
      "--rankwidth-dump-only PATH\n"
      "    Save the tree and exit before solving so you can reuse it with\n"
      "    --rankwidth-decomposition PATH. With --trace csv, single-Fourier\n"
      "    generation reports the width and join forecast. dh, oum and exact\n"
      "    also report the width in the other solve modes.",
      "--rankwidth-mode count-table|fourier",
      "--treewidth-order min-fill|min-degree|min-fill-max-degree",
      "--qpf-max-terms N",
  };
  static const char *const kernels[] = {
      "--single-mode-precision auto|double|long-double",
      "--branch-single-fourier-fallback auto|delegate-only|always|never|off",
      "--branch-single-propagate auto|off",
      "--branch-single-materialized-reduction",
      "--branch-single-diagnose-conditioning",
      "--branch-single-kernel auto|scalar",
      "--rankwidth-single-kernel auto|pairwise|streaming|materialized|dense|twist|tripartite",
      "--rankwidth-strassen-crossover N (0 for cubic, or a power of two from 2 to 4096)",
      "--rankwidth-fourier-kernel auto|streaming|hybrid-even-fwht|dense-reference",
      "--print-kernels",
  };
  static const char *const tuning[] = {
      "--branch-rw-min-speedup FLOAT",
      "--branch-rw-fixed-overhead-ns N",
      "--branch-tw-fixed-overhead-ns N",
      "--branch-rw-memory-penalty-ns N",
      "--branch-single-max-fallback-vars N",
      "--branch-single-delegate-max-dp-work N",
      "--branch-single-cutset-delegate-max-dp-work N",
      "--branch-single-delegate-max-width N",
      "--branch-single-delegate-max-memory-mib N",
      "--branch-single-max-search-nodes N",
      "--branch-single-cache-budget-mib N",
      "--branch-single-cache-min-vars N",
      "--branch-single-cutset-depth N",
      "--branch-single-lookahead-candidates N",
      "--branch-single-max-conditioning-nodes N",
      "--branch-single-delegate-reprobe-interval N",
      "--branch-single-max-stagnant-levels N",
      "--branch-shadow off|auto|on",
      "--rankwidth-memory-budget-mib N",
      "--rankwidth-memory-budget-bytes N",
      "--rankwidth-memory-policy skip|fallback|hard-error",
      "--rankwidth-join-strategy auto|materialized|streaming",
      "--rankwidth-materialize-join-max-pairs N",
      "--rankwidth-best-search progressive|exhaustive\n"
      "    Requires --rankwidth-generate best.",
      "--stats-jsonl PATH",
      "--branch-calibrate-backends",
      "--trace csv",
  };
  const dlx4sop_cli_usage_section_t short_sections[] = {
      {.title = "Core", .items = core, .nitems = sizeof(core) / sizeof(core[0])},
      {.title = "Backends", .items = backend, .nitems = 3U},
  };
  const dlx4sop_cli_usage_section_t advanced_sections[] = {
      {.title = "Core", .items = core, .nitems = sizeof(core) / sizeof(core[0])},
      {.title = "Backends", .items = backend, .nitems = sizeof(backend) / sizeof(backend[0])},
      {.title = "Kernels", .items = kernels, .nitems = sizeof(kernels) / sizeof(kernels[0])},
      {.title = "Tuning", .items = tuning, .nitems = sizeof(tuning) / sizeof(tuning[0])},
  };
  if (advanced) {
    dlx4sop_cli_print_usage(
        file,
        "usage: sop-solve [--format amplitude|residue-vector|stats] "
        "[--backend branch|qpf|treewidth|rankwidth] [--solve-mode MODE] [PATH|-]",
        advanced_sections, sizeof(advanced_sections) / sizeof(advanced_sections[0]));
  } else {
    dlx4sop_cli_print_usage(
        file,
        "usage: sop-solve [--format amplitude|residue-vector|stats] "
        "[--backend branch|qpf|treewidth|rankwidth] [--solve-mode MODE] [PATH|-]",
        short_sections, sizeof(short_sections) / sizeof(short_sections[0]));
  }
}

static void print_usage(FILE *file) {
  print_usage_mode(file, false);
}

static void print_error(const qsop_error_t *error, const char *fallback_path) {
  const char *path = error->path != NULL ? error->path : fallback_path;
  if (path == NULL) {
    path = "<input>";
  }
  if (error->line > 0) {
    fprintf(stderr, "error: %s:%zu:%zu: %s\n", path, error->line, error->column, error->message);
  } else {
    fprintf(stderr, "error: %s: %s\n", path, error->message);
  }
}

static bool dump_rankwidth_decomposition(const char *path,
                                         const qsop_rankwidth_decomposition_t *decomposition) {
  FILE *file = fopen(path, "w");
  if (file == NULL) {
    fprintf(stderr, "error: %s: %s\n", path, strerror(errno));
    return false;
  }
  qsop_error_t error = {0};
  bool ok = qsop_rankwidth_decomposition_write_file(file, decomposition, &error);
  if (fclose(file) != 0 && ok) {
    fprintf(stderr, "error: %s: %s\n", path, strerror(errno));
    return false;
  }
  if (!ok) {
    print_error(&error, path);
  }
  return ok;
}

static const char *backend_name(solve_backend_t backend) {
  switch (backend) {
  case SOLVE_BACKEND_BRANCH:
    return "branch";
  case SOLVE_BACKEND_QPF:
    return "qpf";
  case SOLVE_BACKEND_RANKWIDTH:
    return "rankwidth";
  case SOLVE_BACKEND_TREEWIDTH:
    return "treewidth";
  }
  return "unknown";
}

static const char *branch_heuristic_name(qsop_branch_heuristic_t heuristic) {
  switch (heuristic) {
  case QSOP_BRANCH_HEURISTIC_DELEGATION_DEPTH:
    return "delegation-depth";
  case QSOP_BRANCH_HEURISTIC_SPLIT:
    return "split";
  case QSOP_BRANCH_HEURISTIC_TREEWIDTH:
    return "treewidth";
  case QSOP_BRANCH_HEURISTIC_CUTRANK_PROXY:
    return "cutrank-proxy";
  }
  return "unknown";
}

static const char *rankwidth_generator_name(qsop_rankwidth_generator_t generator) {
  switch (generator) {
  case QSOP_RANKWIDTH_GENERATOR_LEFT_DEEP:
    return "left-deep";
  case QSOP_RANKWIDTH_GENERATOR_BALANCED:
    return "balanced";
  case QSOP_RANKWIDTH_GENERATOR_MIN_FILL:
    return "min-fill";
  case QSOP_RANKWIDTH_GENERATOR_MIN_FILL_CUT:
    return "min-fill-cut";
  case QSOP_RANKWIDTH_GENERATOR_FROM_TREEWIDTH:
    return "from-treewidth";
  case QSOP_RANKWIDTH_GENERATOR_BEST:
    return "best";
  case QSOP_RANKWIDTH_GENERATOR_MIN_FILL_SEARCH:
    return "min-fill-search";
  case QSOP_RANKWIDTH_GENERATOR_OUM:
    return "oum";
  case QSOP_RANKWIDTH_GENERATOR_DH:
    return "dh";
  case QSOP_RANKWIDTH_GENERATOR_EXACT:
    return "exact";
  }
  return "unknown";
}

static const char *rankwidth_mode_name(qsop_rankwidth_solve_mode_t mode) {
  switch (mode) {
  case QSOP_RANKWIDTH_SOLVE_COUNT_TABLE:
    return "count-table";
  case QSOP_RANKWIDTH_SOLVE_FOURIER:
    return "fourier";
  }
  return "unknown";
}

static const char *rankwidth_fourier_kernel_name(qsop_rankwidth_fourier_kernel_t kernel) {
  switch (kernel) {
  case QSOP_RANKWIDTH_FOURIER_KERNEL_AUTO:
    return "auto";
  case QSOP_RANKWIDTH_FOURIER_KERNEL_STREAMING:
    return "streaming";
  case QSOP_RANKWIDTH_FOURIER_KERNEL_HYBRID_EVEN_FWHT:
    return "hybrid-even-fwht";
  case QSOP_RANKWIDTH_FOURIER_KERNEL_DENSE_REFERENCE:
    return "dense-reference";
  }
  return "unknown";
}

static const char *simd_kernel_display_name(qsop_simd_kernel_t kernel) {
  switch (kernel) {
  case QSOP_SIMD_KERNEL_SCALAR:
    return "scalar";
  case QSOP_SIMD_KERNEL_AUTO:
    return "auto";
  case QSOP_SIMD_KERNEL_NEON:
    return "neon";
  case QSOP_SIMD_KERNEL_AVX512:
    return "avx512";
  case QSOP_SIMD_KERNEL_AVX2:
    return "avx2";
  }
  return "unknown";
}

static const char *single_mode_precision_name(single_mode_precision_cli_t precision) {
  switch (precision) {
  case SINGLE_MODE_PRECISION_AUTO:
    return "auto";
  case SINGLE_MODE_PRECISION_DOUBLE:
    return "double";
  case SINGLE_MODE_PRECISION_LONG_DOUBLE:
    return "long-double";
  }
  return "unknown";
}

static qsop_simd_kernel_t simd_kernel_from_vtable(const qsop_simd_vtable_t *simd) {
  const char *name = qsop_simd_kernel_name(simd);
  if (strcmp(name, "neon") == 0) {
    return QSOP_SIMD_KERNEL_NEON;
  }
  if (strcmp(name, "avx512") == 0) {
    return QSOP_SIMD_KERNEL_AVX512;
  }
  if (strcmp(name, "avx2") == 0) {
    return QSOP_SIMD_KERNEL_AVX2;
  }
  return QSOP_SIMD_KERNEL_SCALAR;
}

static const char *solve_mode_name(qsop_solve_mode_t mode) {
  switch (mode) {
  case QSOP_SOLVE_MODE_COUNT_TABLE:
    return "count-table";
  case QSOP_SOLVE_MODE_FOURIER:
    return "fourier";
  }
  return "unknown";
}

static const char *solve_mode_display_name(qsop_solve_mode_t mode, bool auto_mode) {
  return auto_mode ? "auto" : solve_mode_name(mode);
}

static const char *treewidth_order_name(qsop_treewidth_order_t order) {
  switch (order) {
  case QSOP_TREEWIDTH_ORDER_MIN_FILL:
    return "min-fill";
  case QSOP_TREEWIDTH_ORDER_MIN_DEGREE:
    return "min-degree";
  case QSOP_TREEWIDTH_ORDER_MIN_FILL_MAX_DEGREE:
    return "min-fill-max-degree";
  }
  return "unknown";
}

static qsop_rankwidth_solve_mode_t rankwidth_mode_from_solve_mode(qsop_solve_mode_t mode) {
  return mode == QSOP_SOLVE_MODE_FOURIER ? QSOP_RANKWIDTH_SOLVE_FOURIER
                                         : QSOP_RANKWIDTH_SOLVE_COUNT_TABLE;
}

static const char *solve_mode_kernel_name(solve_backend_t backend, qsop_solve_mode_t mode) {
  if (backend == SOLVE_BACKEND_QPF) {
    return "qpf";
  }
  if (mode == QSOP_SOLVE_MODE_COUNT_TABLE) {
    return "count-table";
  }
  return backend == SOLVE_BACKEND_RANKWIDTH || backend == SOLVE_BACKEND_TREEWIDTH
             ? "fourier"
             : "hybrid-fourier";
}

#define BRANCH_AUTO_SINGLE_FOURIER_MIN_VARS 16U
#define BRANCH_AUTO_SINGLE_FOURIER_MAX_WIDTH 25U
#define BRANCH_AUTO_COUNT_VECTOR_MAX_BYTES (UINT64_C(2) * 1024U * 1024U * 1024U)
/* What makes a single-Fourier solve affordable is the *width*, not the variable count: the DP table
 * is 2^(width+1) and the elimination is linear in nvars. This used to be 4096, which refused
 * qccq-gauntlet's qwalk-noancilla_8 -- 6715 variables, min-fill width 14, half a second of work --
 * purely for being big. It is now only a sanity bound against a pathological input; the width caps
 * and the delegate cost model are what decide solvability. */
#define BRANCH_AUTO_SINGLE_FOURIER_DEFAULT_MAX_VARS (1U << 24)

static bool branch_auto_count_vector_too_large(const qsop_instance_t *qsop) {
  /* Auto never exposes the residue vector, so avoid constructing a count table whose result
   * vector alone is already multi-gigabyte.  The branch count solver also needs working/cache
   * storage, so the measured peak is roughly twice this vector -- hence >= at the budget, not >:
   * a variable-free QFT at 27 qubits (r == 2^28, count vector == exactly 2 GiB, ~4 GiB resident)
   * collapses to a trivial constant-phase amplitude that single-Fourier returns in O(1) with
   * kilobytes, so there is never a reason to let the count table hit the budget on the nose. */
  return qsop != NULL && qsop->r >= BRANCH_AUTO_COUNT_VECTOR_MAX_BYTES / sizeof(uint64_t);
}

static bool branch_auto_should_start_single_fourier(const qsop_instance_t *qsop, uint32_t max_vars,
                                                    bool max_vars_set) {
  if (qsop == NULL || qsop->nedges == 0 || qsop->nvars < BRANCH_AUTO_SINGLE_FOURIER_MIN_VARS) {
    return false;
  }

  const uint32_t effective_max_vars =
      max_vars_set ? max_vars : BRANCH_AUTO_SINGLE_FOURIER_DEFAULT_MAX_VARS;
  if (effective_max_vars == 0 || qsop->nvars > effective_max_vars) {
    return false;
  }

  uint32_t *order = NULL;
  uint32_t width = 0;
  qsop_error_t probe_error = {0};
  const bool ok = qsop_treewidth_order_alloc(qsop, QSOP_TREEWIDTH_ORDER_MIN_FILL_MAX_DEGREE, &order,
                                             &width, NULL, &probe_error);
  free(order);
  return ok && width <= BRANCH_AUTO_SINGLE_FOURIER_MAX_WIDTH;
}

static bool branch_auto_prepare_treewidth_single(const qsop_instance_t *qsop, uint32_t max_vars,
                                                 bool max_vars_set,
                                                 qsop_branch_rw_source_t rw_source,
                                                 const qsop_branch_policy_t *policy,
                                                 uint32_t **order_out, uint32_t *width_out,
                                                 uint64_t *dp_work_out) {
  *order_out = NULL;
  *width_out = 0;
  if (qsop == NULL || qsop->nedges == 0 || qsop->nvars < BRANCH_AUTO_SINGLE_FOURIER_MIN_VARS) {
    return false;
  }

  const uint32_t effective_max_vars =
      max_vars_set ? max_vars : BRANCH_AUTO_SINGLE_FOURIER_DEFAULT_MAX_VARS;
  if (effective_max_vars == 0 || qsop->nvars > effective_max_vars) {
    return false;
  }

  uint32_t *order = NULL;
  uint32_t width = 0;
  uint64_t dp_work = 0;
  qsop_error_t probe_error = {0};
  if (!qsop_treewidth_order_alloc(qsop, QSOP_TREEWIDTH_ORDER_MIN_FILL, &order, &width, &dp_work,
                                  &probe_error)) {
    free(order);
    return false;
  }
  *dp_work_out = dp_work; /* The exact retry can use the estimate even if this order is declined. */
  if (width > BRANCH_AUTO_SINGLE_FOURIER_MAX_WIDTH) {
    free(order);
    return false;
  }
  /* The graph has an edge, so its prefix cut-rank is at least one. The cost check only
   * needs that lower bound. Let the dispatcher probe when rankwidth could pay for itself. */
  if (rw_source != QSOP_BRANCH_RW_SOURCE_NONE &&
      !qsop_branch_single_treewidth_clearly_preferred(1U, qsop->nvars, dp_work, policy)) {
    free(order);
    return false;
  }
  *order_out = order;
  *width_out = width;
  return true;
}

static void write_csv_trace_event(void *user, const qsop_solve_trace_event_t *event) {
  csv_trace_writer_t *writer = user;
  if (writer == NULL || writer->file == NULL || event == NULL) {
    return;
  }
  if (!writer->wrote_header) {
    fputs("phase,depth,items,elapsed_ns\n", writer->file);
    writer->wrote_header = true;
  }
  fprintf(writer->file, "%s,%" PRIu32 ",%" PRIu64 ",%" PRIu64 "\n", event->phase, event->depth,
          event->items, event->elapsed_ns);
}

static void write_exact_fallback_trace(qsop_solve_trace_t *trace,
                                       const exact_fallback_stats_t *fallback) {
  char phase[64];
  snprintf(phase, sizeof(phase), "auto.exact_fallback_%s", fallback->status);
  qsop_trace_emit(trace, "auto.floating_uncertified", 0, 0, fallback->floating_ns);
  qsop_trace_emit(trace, phase, 0, 0, fallback->exact_ns);
}

static const char *termination_reason_name(qsop_solve_termination_reason_t reason) {
  switch (reason) {
  case QSOP_SOLVE_TERMINATION_NONE:
    return "none";
  case QSOP_SOLVE_TERMINATION_MAX_FALLBACK_VARS:
    return "max_fallback_vars";
  case QSOP_SOLVE_TERMINATION_NO_DELEGATE:
    return "no_delegate";
  case QSOP_SOLVE_TERMINATION_CUTSET_BUDGET:
    return "cutset_budget";
  case QSOP_SOLVE_TERMINATION_MAX_SEARCH_NODES:
    return "max_search_nodes";
  case QSOP_SOLVE_TERMINATION_MAX_RECURSION_DEPTH:
    return "max_recursion_depth";
  case QSOP_SOLVE_TERMINATION_OTHER_ERROR:
    return "other_error";
  }
  return "other_error";
}

static const char *run_summary_reason_name(bool solved, const qsop_solve_stats_t *stats,
                                           const qsop_error_t *diagnostic) {
  const char *reason = termination_reason_name(stats->termination_reason);
  if (!solved &&
      (stats->termination_reason == QSOP_SOLVE_TERMINATION_NONE ||
       stats->termination_reason == QSOP_SOLVE_TERMINATION_OTHER_ERROR) &&
      diagnostic != NULL && (diagnostic->refusal & QSOP_REFUSAL_MAX_VARS)) {
    return "max_vars";
  }
  return reason;
}

static void jsonl_write_string(FILE *file, const char *text) {
  fputc('"', file);
  if (text != NULL) {
    for (const unsigned char *p = (const unsigned char *)text; *p != '\0'; p++) {
      switch (*p) {
      case '"':
        fputs("\\\"", file);
        break;
      case '\\':
        fputs("\\\\", file);
        break;
      case '\n':
        fputs("\\n", file);
        break;
      case '\r':
        fputs("\\r", file);
        break;
      case '\t':
        fputs("\\t", file);
        break;
      default:
        if (*p < 0x20U) {
          fprintf(file, "\\u%04x", (unsigned)*p);
        } else {
          fputc((int)*p, file);
        }
        break;
      }
    }
  }
  fputc('"', file);
}

static void write_run_summary_jsonl(FILE *file, const char *instance, bool solved,
                                    const qsop_solve_stats_t *stats, const qsop_error_t *diagnostic,
                                    const exact_fallback_stats_t *fallback) {
  if (file == NULL || stats == NULL) {
    return;
  }
  const char *reason = run_summary_reason_name(solved, stats, diagnostic);
  const bool refused = !solved && strcmp(reason, "none") != 0 && strcmp(reason, "other_error") != 0;
  fputs("{\"schema\":\"sop_solve_run_stats_v1\",\"instance\":", file);
  jsonl_write_string(file, instance);
  fputs(",\"status\":", file);
  jsonl_write_string(file, solved ? "solved" : (refused ? "refused" : "error"));
  fputs(",\"reason\":", file);
  jsonl_write_string(file, reason);
  fprintf(
      file,
      ",\"search_nodes\":%" PRIu64 ",\"leaf_assignments\":%" PRIu64
      ",\"active_vars_at_failure\":%" PRIu32 ",\"active_edges_at_failure\":%" PRIu32
      ",\"cache_hits\":%" PRIu64 ",\"cache_misses\":%" PRIu64 ",\"treewidth_delegations\":%" PRIu64
      ",\"rankwidth_delegations\":%" PRIu64 ",\"branch_fallthroughs\":%" PRIu64
      ",\"branch_propagations\":%" PRIu64 ",\"branch_zero_prunes\":%" PRIu64
      ",\"branch_materialized_calls\":%" PRIu64 ",\"branch_materialized_eliminations\":%" PRIu64
      ",\"branch_materialized_degree2_merges\":%" PRIu64
      ",\"branch_materialized_reduction_ns\":%" PRIu64 ",\"branch_conditioning_nodes\":%" PRIu64
      ",\"branch_conditioning_lookaheads\":%" PRIu64 ",\"branch_delegate_probes\":%" PRIu64
      ",\"branch_delegate_probe_skips\":%" PRIu64 ",\"branch_cutset_size\":%" PRIu64
      ",\"branch_max_cutset_depth\":%" PRIu32 ",\"branch_cutset_initial_vars\":%" PRIu32
      ",\"branch_cutset_initial_edges\":%" PRIu32 ",\"branch_cutset_final_vars\":%" PRIu32
      ",\"branch_cutset_final_edges\":%" PRIu32 ",\"branch_cutset_stagnant_levels\":%" PRIu32
      ",\"branch_last_delegate_miss\":%" PRIu32 ",\"branch_shadow_builds\":%" PRIu64
      ",\"branch_shadow_skips\":%" PRIu64 ",\"branch_shadow_selected\":%" PRIu64
      ",\"branch_shadow_max_source_vars\":%" PRIu32 ",\"branch_shadow_max_core_vars\":%" PRIu32
      ",\"branch_shadow_build_ns\":%" PRIu64 ",\"treewidth_factor_scope_tests\":%" PRIu64
      ",\"treewidth_factor_bucket_visits\":%" PRIu64
      ",\"treewidth_factor_multiplications\":%" PRIu64 ",\"treewidth_factor_allocations\":%" PRIu64
      ",\"treewidth_factor_discovery_ns\":%" PRIu64 ",\"treewidth_numeric_join_ns\":%" PRIu64
      ",\"treewidth_sum_out_ns\":%" PRIu64 ",\"treewidth_peak_live_bytes\":%" PRIu64
      ",\"treewidth_pool_retained_bytes\":%" PRIu64
      ",\"treewidth_largest_allocation_bytes\":%" PRIu64
      ",\"rankwidth_predicted_solve_ns\":%" PRIu64 ",\"rankwidth_predicted_peak_bytes\":%" PRIu64
      ",\"rankwidth_predicted_pairwise_join_events\":%" PRIu64
      ",\"rankwidth_predicted_twist_join_events\":%" PRIu64
      ",\"rankwidth_planner_candidates\":%" PRIu64 ",\"rankwidth_planner_estimated_ns\":%" PRIu64
      ",\"rankwidth_planner_budget_ns\":%" PRIu64
      ",\"rankwidth_planner_budget_exhaustions\":%" PRIu64,
      stats->search_nodes, stats->leaf_assignments, stats->failure_active_vars,
      stats->failure_active_edges, stats->cache_hits, stats->cache_misses,
      stats->treewidth_delegations, stats->rankwidth_delegations, stats->branch_fallthroughs,
      stats->branch_propagations, stats->branch_zero_prunes, stats->branch_materialized_calls,
      stats->branch_materialized_eliminations, stats->branch_materialized_degree2_merges,
      stats->branch_materialized_reduction_ns, stats->branch_conditioning_nodes,
      stats->branch_conditioning_lookaheads, stats->branch_delegate_probes,
      stats->branch_delegate_probe_skips, stats->branch_cutset_size, stats->branch_max_cutset_depth,
      stats->branch_cutset_initial_vars, stats->branch_cutset_initial_edges,
      stats->branch_cutset_final_vars, stats->branch_cutset_final_edges,
      stats->branch_cutset_stagnant_levels, stats->branch_last_delegate_miss,
      stats->branch_shadow_builds, stats->branch_shadow_skips, stats->branch_shadow_selected,
      stats->branch_shadow_max_source_vars, stats->branch_shadow_max_core_vars,
      stats->branch_shadow_build_ns, stats->treewidth_factor_scope_tests,
      stats->treewidth_factor_bucket_visits, stats->treewidth_factor_multiplications,
      stats->treewidth_factor_allocations, stats->treewidth_factor_discovery_ns,
      stats->treewidth_numeric_join_ns, stats->treewidth_sum_out_ns,
      stats->treewidth_peak_live_bytes, stats->treewidth_pool_retained_bytes,
      stats->treewidth_largest_allocation_bytes, stats->rankwidth_predicted_solve_ns,
      stats->rankwidth_predicted_peak_bytes, stats->rankwidth_predicted_pairwise_join_events,
      stats->rankwidth_predicted_twist_join_events, stats->rankwidth_planner_candidates,
      stats->rankwidth_planner_estimated_ns, stats->rankwidth_planner_budget_ns,
      stats->rankwidth_planner_budget_exhaustions);
  fprintf(file, ",\"rankwidth_predicted_tripartite_join_events\":%" PRIu64,
          stats->rankwidth_predicted_tripartite_join_events);
  fprintf(file, ",\"rankwidth_tripartite_join_events\":%" PRIu64,
          stats->rankwidth_tripartite_join_events);
  fprintf(file, ",\"rankwidth_tripartite_coordinate_ns\":%" PRIu64,
          stats->rankwidth_tripartite_coordinate_ns);
  fprintf(file, ",\"rankwidth_tripartite_compile_ns\":%" PRIu64,
          stats->rankwidth_tripartite_compile_ns);
  fprintf(file, ",\"rankwidth_tripartite_transform_ns\":%" PRIu64,
          stats->rankwidth_tripartite_transform_ns);
  fprintf(file, ",\"rankwidth_tripartite_product_ns\":%" PRIu64,
          stats->rankwidth_tripartite_product_ns);
  fprintf(file, ",\"rankwidth_strassen_crossover\":%" PRIu32, stats->rankwidth_strassen_crossover);
  fprintf(file, ",\"rankwidth_tripartite_simd_vectorized_ops\":%" PRIu64,
          stats->rankwidth_tripartite_simd_vectorized_ops);
  fprintf(file, ",\"rankwidth_tripartite_simd_scalar_fallback_ops\":%" PRIu64,
          stats->rankwidth_tripartite_simd_scalar_fallback_ops);
  fputs(",\"diagnostic\":", file);
  if (!solved && diagnostic != NULL && diagnostic->message[0] != '\0') {
    jsonl_write_string(file, diagnostic->message);
  } else {
    fputs("null", file);
  }
  if (fallback != NULL && fallback->status != NULL) {
    fprintf(file,
            ",\"exact_fallback\":\"%s\",\"exact_fallback_reason\":\"uncertified\""
            ",\"exact_fallback_floating_ns\":%" PRIu64 ",\"exact_fallback_exact_ns\":%" PRIu64
            ",\"exact_fallback_work_budget\":%" PRIu64 ",\"exact_fallback_work_charged\":%" PRIu64
            ",\"exact_fallback_floating_radius\":",
            fallback->status, fallback->floating_ns, fallback->exact_ns, fallback->work_budget,
            fallback->work_charged);
    if (isfinite(fallback->floating_radius)) {
      fprintf(file, "%.*Lg", LDBL_DECIMAL_DIG, fallback->floating_radius);
    } else {
      fputs("\"inf\"", file);
    }
    if (fallback->error.message[0] != '\0') {
      fputs(",\"exact_fallback_diagnostic\":", file);
      jsonl_write_string(file, fallback->error.message);
    }
  }
  fputs("}\n", file);
  (void)fflush(file);
}

static void write_exact_fallback_stats(FILE *file, const exact_fallback_stats_t *fallback) {
  fprintf(file,
          "exact_fallback: %s\nexact_fallback_reason: uncertified\n"
          "exact_fallback_floating_radius: %.*Lg\nexact_fallback_floating_ns: %" PRIu64
          "\nexact_fallback_exact_ns: %" PRIu64 "\nexact_fallback_work_budget: %" PRIu64
          "\nexact_fallback_work_charged: %" PRIu64 "\n",
          fallback->status, LDBL_DECIMAL_DIG, fallback->floating_radius, fallback->floating_ns,
          fallback->exact_ns, fallback->work_budget, fallback->work_charged);
  if (fallback->error.message[0] != '\0') {
    fprintf(file, "exact_fallback_diagnostic: %s\n", fallback->error.message);
  }
}

static void write_tripartite_stats(FILE *file, const qsop_solve_stats_t *stats) {
  fprintf(file, "rankwidth_predicted_tripartite_join_events: %" PRIu64 "\n",
          stats->rankwidth_predicted_tripartite_join_events);
  fprintf(file, "rankwidth_tripartite_join_events: %" PRIu64 "\n",
          stats->rankwidth_tripartite_join_events);
  fprintf(file, "rankwidth_tripartite_coordinate_ns: %" PRIu64 "\n",
          stats->rankwidth_tripartite_coordinate_ns);
  fprintf(file, "rankwidth_tripartite_compile_ns: %" PRIu64 "\n",
          stats->rankwidth_tripartite_compile_ns);
  fprintf(file, "rankwidth_tripartite_transform_ns: %" PRIu64 "\n",
          stats->rankwidth_tripartite_transform_ns);
  fprintf(file, "rankwidth_tripartite_product_ns: %" PRIu64 "\n",
          stats->rankwidth_tripartite_product_ns);
  fprintf(file, "rankwidth_strassen_crossover: %" PRIu32 "\n", stats->rankwidth_strassen_crossover);
  fprintf(file, "rankwidth_tripartite_simd_vectorized_ops: %" PRIu64 "\n",
          stats->rankwidth_tripartite_simd_vectorized_ops);
  fprintf(file, "rankwidth_tripartite_simd_scalar_fallback_ops: %" PRIu64 "\n",
          stats->rankwidth_tripartite_simd_scalar_fallback_ops);
}

static bool write_solver_stats(FILE *file, solve_backend_t backend, const qsop_solve_stats_t *stats,
                               qsop_solve_mode_t solve_mode, bool solve_mode_set,
                               bool solve_mode_auto, qsop_rankwidth_solve_mode_t rankwidth_mode,
                               const char *rankwidth_decomposition,
                               qsop_treewidth_order_t treewidth_order, qsop_error_t *error) {
  if (file == NULL || stats == NULL) {
    error->path = NULL;
    error->line = 0;
    error->column = 0;
    snprintf(error->message, sizeof(error->message),
             "internal error: null solver-stats write argument");
    return false;
  }

  fprintf(file, "backend: %s\n", backend_name(backend));
  if (solve_mode_auto || solve_mode_set || solve_mode != QSOP_SOLVE_MODE_COUNT_TABLE) {
    fprintf(file, "solve_mode: %s\n", solve_mode_display_name(solve_mode, solve_mode_auto));
    fprintf(file, "solve_mode_kernel: %s\n", solve_mode_kernel_name(backend, solve_mode));
  }
  if (stats->simd_kernel != 0) {
    fprintf(file, "simd_kernel: %s\n",
            simd_kernel_display_name((qsop_simd_kernel_t)stats->simd_kernel));
  }
  if (stats->single_mode_precision != 0) {
    fprintf(file, "single_mode_precision: %s\n",
            single_mode_precision_name((single_mode_precision_cli_t)stats->single_mode_precision));
  }
  if (stats->treewidth_single_complex_kernel != 0) {
    fprintf(file, "treewidth_single_complex_kernel: %" PRIu32 "\n",
            stats->treewidth_single_complex_kernel);
  }
  if (stats->rankwidth_single_complex_kernel != 0) {
    fprintf(file, "rankwidth_single_complex_kernel: %" PRIu32 "\n",
            stats->rankwidth_single_complex_kernel);
  }
  if (stats->bitset_kernel != 0) {
    fprintf(file, "bitset_kernel: %s\n",
            simd_kernel_display_name((qsop_simd_kernel_t)stats->bitset_kernel));
  }
  /* Printed whenever any complex op was counted, so a zero is visible: `simd_kernel: avx2` with no
   * vectorized ops means the active precision or backend has no kernels, not that they were fast.
   */
  if (stats->simd_vectorized_ops != 0 || stats->simd_scalar_fallback_ops != 0) {
    fprintf(file, "simd_vectorized_ops: %" PRIu64 "\n", stats->simd_vectorized_ops);
  }
  if (stats->simd_scalar_fallback_ops != 0 || stats->simd_vectorized_ops != 0) {
    fprintf(file, "simd_scalar_fallback_ops: %" PRIu64 "\n", stats->simd_scalar_fallback_ops);
  }
  if (stats->treewidth_factor_allocations != 0U) {
    fprintf(file, "treewidth_factor_scope_tests: %" PRIu64 "\n",
            stats->treewidth_factor_scope_tests);
    fprintf(file, "treewidth_factor_bucket_visits: %" PRIu64 "\n",
            stats->treewidth_factor_bucket_visits);
    fprintf(file, "treewidth_factor_multiplications: %" PRIu64 "\n",
            stats->treewidth_factor_multiplications);
    fprintf(file, "treewidth_factor_allocations: %" PRIu64 "\n",
            stats->treewidth_factor_allocations);
    fprintf(file, "treewidth_factor_discovery_ns: %" PRIu64 "\n",
            stats->treewidth_factor_discovery_ns);
    fprintf(file, "treewidth_numeric_join_ns: %" PRIu64 "\n", stats->treewidth_numeric_join_ns);
    fprintf(file, "treewidth_sum_out_ns: %" PRIu64 "\n", stats->treewidth_sum_out_ns);
    fprintf(file, "treewidth_peak_live_bytes: %" PRIu64 "\n", stats->treewidth_peak_live_bytes);
    fprintf(file, "treewidth_pool_retained_bytes: %" PRIu64 "\n",
            stats->treewidth_pool_retained_bytes);
    fprintf(file, "treewidth_largest_allocation_bytes: %" PRIu64 "\n",
            stats->treewidth_largest_allocation_bytes);
  }
  if (backend == SOLVE_BACKEND_BRANCH) {
    fprintf(file, "search_nodes: %" PRIu64 "\n", stats->search_nodes);
    fprintf(file, "cache_hits: %" PRIu64 "\n", stats->cache_hits);
    fprintf(file, "cache_misses: %" PRIu64 "\n", stats->cache_misses);
    if (stats->cache_avoided_nodes != 0) {
      fprintf(file, "cache_avoided_nodes: %" PRIu64 "\n", stats->cache_avoided_nodes);
    }
    if (stats->cache_canonical_hits != 0) {
      fprintf(file, "cache_canonical_hits: %" PRIu64 "\n", stats->cache_canonical_hits);
    }
    if (stats->cache_canonical_lookups != 0) {
      fprintf(file, "cache_canonical_lookups: %" PRIu64 "\n", stats->cache_canonical_lookups);
    }
    if (stats->cache_canonical_stores != 0) {
      fprintf(file, "cache_canonical_stores: %" PRIu64 "\n", stats->cache_canonical_stores);
    }
    fprintf(file, "cache_entries: %" PRIu64 "\n", stats->cache_entries);
    if (stats->cache_canonical_entries != 0) {
      fprintf(file, "cache_canonical_entries: %" PRIu64 "\n", stats->cache_canonical_entries);
    }
    fprintf(file, "cache_stored_residue_slots: %" PRIu64 "\n", stats->cache_stored_residue_slots);
    if (stats->cache_estimated_bytes != 0) {
      fprintf(file, "cache_key_bytes: %" PRIu64 "\n", stats->cache_key_bytes);
      fprintf(file, "cache_count_bytes: %" PRIu64 "\n", stats->cache_count_bytes);
      fprintf(file, "cache_estimated_bytes: %" PRIu64 "\n", stats->cache_estimated_bytes);
    }
    fprintf(file, "leaf_assignments: %" PRIu64 "\n", stats->leaf_assignments);
    if (stats->branch_materialized_calls != 0U || stats->branch_conditioning_nodes != 0U ||
        stats->branch_delegate_probe_skips != 0U) {
      fprintf(file, "branch_materialized_calls: %" PRIu64 "\n", stats->branch_materialized_calls);
      fprintf(file, "branch_materialized_eliminations: %" PRIu64 "\n",
              stats->branch_materialized_eliminations);
      fprintf(file, "branch_materialized_degree2_merges: %" PRIu64 "\n",
              stats->branch_materialized_degree2_merges);
      fprintf(file, "branch_materialized_reduction_ns: %" PRIu64 "\n",
              stats->branch_materialized_reduction_ns);
      fprintf(file, "branch_conditioning_nodes: %" PRIu64 "\n", stats->branch_conditioning_nodes);
      fprintf(file, "branch_conditioning_lookaheads: %" PRIu64 "\n",
              stats->branch_conditioning_lookaheads);
      fprintf(file, "branch_delegate_probes: %" PRIu64 "\n", stats->branch_delegate_probes);
      fprintf(file, "branch_delegate_probe_skips: %" PRIu64 "\n",
              stats->branch_delegate_probe_skips);
      fprintf(file, "branch_max_cutset_depth: %" PRIu32 "\n", stats->branch_max_cutset_depth);
      if (stats->branch_shadow_builds != 0 || stats->branch_shadow_skips != 0) {
        fprintf(file, "branch_shadow_builds: %" PRIu64 "\n", stats->branch_shadow_builds);
        fprintf(file, "branch_shadow_skips: %" PRIu64 "\n", stats->branch_shadow_skips);
        fprintf(file, "branch_shadow_selected: %" PRIu64 "\n", stats->branch_shadow_selected);
        fprintf(file, "branch_shadow_max_source_vars: %" PRIu32 "\n",
                stats->branch_shadow_max_source_vars);
        fprintf(file, "branch_shadow_max_core_vars: %" PRIu32 "\n",
                stats->branch_shadow_max_core_vars);
        fprintf(file, "branch_shadow_build_ns: %" PRIu64 "\n", stats->branch_shadow_build_ns);
      }
    }
    if (stats->treewidth_delegations != 0 || stats->rankwidth_delegations != 0 ||
        stats->branch_fallthroughs != 0 || stats->branch_treewidth_skips != 0 ||
        stats->branch_rankwidth_skips != 0) {
      fprintf(file, "treewidth_delegations: %" PRIu64 "\n", stats->treewidth_delegations);
      fprintf(file, "rankwidth_delegations: %" PRIu64 "\n", stats->rankwidth_delegations);
      fprintf(file, "branch_fallthroughs: %" PRIu64 "\n", stats->branch_fallthroughs);
      fprintf(file, "branch_treewidth_skips: %" PRIu64 "\n", stats->branch_treewidth_skips);
      fprintf(file, "branch_rankwidth_skips: %" PRIu64 "\n", stats->branch_rankwidth_skips);
      if (stats->branch_propagations != 0 || stats->branch_zero_prunes != 0) {
        fprintf(file, "branch_propagations: %" PRIu64 "\n", stats->branch_propagations);
        fprintf(file, "branch_zero_prunes: %" PRIu64 "\n", stats->branch_zero_prunes);
      }
      if (stats->branch_width_probes != 0 || stats->branch_probe_skips != 0) {
        fprintf(file, "branch_width_probes: %" PRIu64 "\n", stats->branch_width_probes);
        fprintf(file, "branch_probe_skips: %" PRIu64 "\n", stats->branch_probe_skips);
      }
      if (stats->branch_cutset_size != 0) {
        fprintf(file, "branch_cutset_size: %" PRIu64 "\n", stats->branch_cutset_size);
      }
      fprintf(file, "max_residual_vars: %" PRIu32 "\n", stats->max_residual_vars);
      fprintf(file, "max_residual_edges: %" PRIu32 "\n", stats->max_residual_edges);
      fprintf(file, "max_residual_components: %" PRIu32 "\n", stats->max_residual_components);
      fprintf(file, "max_residual_largest_component: %" PRIu32 "\n",
              stats->max_residual_largest_component);
      fprintf(file, "max_residual_min_fill_width: %" PRIu32 "\n",
              stats->max_residual_min_fill_width);
      fprintf(file, "max_residual_prefix_cut_rank: %" PRIu32 "\n",
              stats->max_residual_prefix_cut_rank);
      fprintf(file, "decomposition_width: %" PRIu32 "\n", stats->decomposition_width);
      if (stats->rankwidth_cutrank_width != 0) {
        fprintf(file, "rankwidth_cutrank_width: %" PRIu32 "\n", stats->rankwidth_cutrank_width);
        fprintf(file, "rankwidth_table_forecast: %" PRIu64 "\n", stats->rankwidth_table_forecast);
        fprintf(file, "rankwidth_join_pair_forecast: %" PRIu64 "\n",
                stats->rankwidth_join_pair_forecast);
      }
      if (stats->rankwidth_delegations != 0) {
        write_tripartite_stats(file, stats);
        fprintf(file, "rankwidth_dense_join_events: %" PRIu64 "\n",
                stats->rankwidth_dense_join_events);
        fprintf(file, "rankwidth_materialized_join_events: %" PRIu64 "\n",
                stats->rankwidth_materialized_join_events);
        fprintf(file, "rankwidth_streaming_join_events: %" PRIu64 "\n",
                stats->rankwidth_streaming_join_events);
        fprintf(file, "rankwidth_twist_join_events: %" PRIu64 "\n",
                stats->rankwidth_twist_join_events);
        fprintf(file, "rankwidth_predicted_solve_ns: %" PRIu64 "\n",
                stats->rankwidth_predicted_solve_ns);
        fprintf(file, "rankwidth_predicted_peak_bytes: %" PRIu64 "\n",
                stats->rankwidth_predicted_peak_bytes);
        fprintf(file, "rankwidth_predicted_pairwise_join_events: %" PRIu64 "\n",
                stats->rankwidth_predicted_pairwise_join_events);
        fprintf(file, "rankwidth_predicted_twist_join_events: %" PRIu64 "\n",
                stats->rankwidth_predicted_twist_join_events);
        if (stats->rankwidth_planner_candidates != 0) {
          fprintf(file, "rankwidth_planner_candidates: %" PRIu64 "\n",
                  stats->rankwidth_planner_candidates);
          fprintf(file, "rankwidth_planner_estimated_ns: %" PRIu64 "\n",
                  stats->rankwidth_planner_estimated_ns);
        }
      }
      fprintf(file, "table_entries: %" PRIu64 "\n", stats->table_entries);
      fprintf(file, "max_table_entries: %" PRIu64 "\n", stats->max_table_entries);
      fprintf(file, "join_pairs: %" PRIu64 "\n", stats->join_pairs);
    }
  } else if (backend == SOLVE_BACKEND_RANKWIDTH) {
    fprintf(file, "rankwidth_mode: %s\n", rankwidth_mode_name(rankwidth_mode));
    if (rankwidth_mode == QSOP_RANKWIDTH_SOLVE_FOURIER) {
      fprintf(file, "rankwidth_fourier_kernel: %s\n",
              rankwidth_fourier_kernel_name(
                  (qsop_rankwidth_fourier_kernel_t)stats->rankwidth_fourier_kernel));
    }
    fprintf(file, "rankwidth_decomposition: %s\n", rankwidth_decomposition);
    fprintf(file, "decomposition_width: %" PRIu32 "\n", stats->decomposition_width);
    fprintf(file, "rankwidth_cutrank_width: %" PRIu32 "\n", stats->rankwidth_cutrank_width);
    fprintf(file, "table_entries: %" PRIu64 "\n", stats->table_entries);
    fprintf(file, "max_table_entries: %" PRIu64 "\n", stats->max_table_entries);
    fprintf(file, "signature_entries: %" PRIu64 "\n", stats->signature_entries);
    fprintf(file, "max_signature_entries: %" PRIu64 "\n", stats->max_signature_entries);
    fprintf(file, "join_pairs: %" PRIu64 "\n", stats->join_pairs);
    fprintf(file, "join_signature_pairs: %" PRIu64 "\n", stats->join_signature_pairs);
    fprintf(file, "rankwidth_table_forecast: %" PRIu64 "\n", stats->rankwidth_table_forecast);
    fprintf(file, "rankwidth_join_pair_forecast: %" PRIu64 "\n",
            stats->rankwidth_join_pair_forecast);
    fprintf(file, "rankwidth_dense_table_forecast: %" PRIu64 "\n",
            stats->rankwidth_dense_table_forecast);
    fprintf(file, "rankwidth_dense_even_join_forecast: %" PRIu64 "\n",
            stats->rankwidth_dense_even_join_forecast);
    fprintf(file, "rankwidth_transition_bytes: %" PRIu64 "\n", stats->rankwidth_transition_bytes);
    fprintf(file, "rankwidth_transition_layout_u16_events: %" PRIu64 "\n",
            stats->rankwidth_transition_layout_u16_events);
    fprintf(file, "rankwidth_transition_layout_u32_events: %" PRIu64 "\n",
            stats->rankwidth_transition_layout_u32_events);
    write_tripartite_stats(file, stats);
    fprintf(file, "rankwidth_dense_join_events: %" PRIu64 "\n", stats->rankwidth_dense_join_events);
    fprintf(file, "rankwidth_materialized_join_events: %" PRIu64 "\n",
            stats->rankwidth_materialized_join_events);
    fprintf(file, "rankwidth_streaming_join_events: %" PRIu64 "\n",
            stats->rankwidth_streaming_join_events);
    fprintf(file, "rankwidth_twist_join_events: %" PRIu64 "\n", stats->rankwidth_twist_join_events);
    fprintf(file, "rankwidth_predicted_solve_ns: %" PRIu64 "\n",
            stats->rankwidth_predicted_solve_ns);
    fprintf(file, "rankwidth_predicted_peak_bytes: %" PRIu64 "\n",
            stats->rankwidth_predicted_peak_bytes);
    fprintf(file, "rankwidth_predicted_pairwise_join_events: %" PRIu64 "\n",
            stats->rankwidth_predicted_pairwise_join_events);
    fprintf(file, "rankwidth_predicted_twist_join_events: %" PRIu64 "\n",
            stats->rankwidth_predicted_twist_join_events);
    fprintf(file, "rankwidth_planner_candidates: %" PRIu64 "\n",
            stats->rankwidth_planner_candidates);
    fprintf(file, "rankwidth_planner_estimated_ns: %" PRIu64 "\n",
            stats->rankwidth_planner_estimated_ns);
    fprintf(file, "rankwidth_planner_budget_ns: %" PRIu64 "\n", stats->rankwidth_planner_budget_ns);
    fprintf(file, "rankwidth_planner_budget_exhaustions: %" PRIu64 "\n",
            stats->rankwidth_planner_budget_exhaustions);
    fprintf(file, "rankwidth_streaming_join_candidate_pairs: %" PRIu64 "\n",
            stats->rankwidth_streaming_join_candidate_pairs);
    fprintf(file, "rankwidth_streaming_join_emitted_pairs: %" PRIu64 "\n",
            stats->rankwidth_streaming_join_emitted_pairs);
    fprintf(file, "rankwidth_linear_transition_events: %" PRIu64 "\n",
            stats->rankwidth_linear_transition_events);
    fprintf(file, "rankwidth_table_assignment_bytes: %" PRIu64 "\n",
            stats->rankwidth_table_assignment_bytes);
  } else if (backend != SOLVE_BACKEND_QPF) {
    fprintf(file, "treewidth_order: %s\n", treewidth_order_name(treewidth_order));
    fprintf(file, "decomposition_width: %" PRIu32 "\n", stats->decomposition_width);
    fprintf(file, "table_entries: %" PRIu64 "\n", stats->table_entries);
    fprintf(file, "max_table_entries: %" PRIu64 "\n", stats->max_table_entries);
    fprintf(file, "join_pairs: %" PRIu64 "\n", stats->join_pairs);
  }

  if (backend == SOLVE_BACKEND_QPF || stats->qpf_decompositions != 0U || stats->qpf_terms != 0U ||
      stats->qpf_rebuilds != 0U || stats->qpf_joins != 0U || stats->qpf_collapses != 0U) {
    fprintf(file, "qpf_decompositions: %" PRIu64 "\n", stats->qpf_decompositions);
    fprintf(file, "qpf_terms: %" PRIu64 "\n", stats->qpf_terms);
    fprintf(file, "qpf_max_terms: %" PRIu64 "\n", stats->qpf_max_terms);
    fprintf(file, "qpf_magic_vertices: %" PRIu32 "\n", stats->qpf_magic_vertices);
    fprintf(file, "qpf_rebuilds: %" PRIu64 "\n", stats->qpf_rebuilds);
    fprintf(file, "qpf_joins: %" PRIu64 "\n", stats->qpf_joins);
    fprintf(file, "qpf_collapses: %" PRIu64 "\n", stats->qpf_collapses);
  }

  if (ferror(file)) {
    error->path = NULL;
    error->line = 0;
    error->column = 0;
    snprintf(error->message, sizeof(error->message), "write failed: %s", strerror(errno));
    return false;
  }
  return true;
}

static bool write_result_stats(FILE *file, const qsop_result_t *result, qsop_error_t *error) {
  if (file == NULL || result == NULL) {
    error->path = NULL;
    error->line = 0;
    error->column = 0;
    snprintf(error->message, sizeof(error->message),
             "internal error: null result-stats write argument");
    return false;
  }

  fprintf(file, "result_modulus: %" PRIu32 "\n", result->r);
  fprintf(file, "result_norm_h: %" PRIu64 "\n", result->norm_h);
  fputs("result_counts:", file);
  for (uint32_t residue = 0; residue < result->r; residue++) {
    if (result->count_strings != NULL) {
      fprintf(file, " %s", result->count_strings[residue]);
    } else {
      fprintf(file, " %" PRIu64, result->counts[residue]);
    }
  }
  fputc('\n', file);

  if (ferror(file)) {
    error->path = NULL;
    error->line = 0;
    error->column = 0;
    snprintf(error->message, sizeof(error->message), "write failed: %s", strerror(errno));
    return false;
  }
  return true;
}

static bool decimal_count(const char *digits, qsop_qpf_scalar_t *out, qsop_error_t *error) {
  while (*digits == '0') {
    digits++;
  }
  if (!*digits) {
    return true;
  }
  const size_t length = strlen(digits);
  if (length <= LDBL_MAX_10_EXP) {
    const long double value = strtold(digits, NULL);
    int exp;
    out->re = frexpl(value, &exp);
    out->scale_exp2 = exp;
    if (value >= ldexpl(1, LDBL_MANT_DIG)) {
      /* Beyond the consecutive integers, check whether this conversion was exact. */
      char integer[LDBL_MAX_10_EXP + 2];
      snprintf(integer, sizeof(integer), "%.0Lf", value);
      if (strcmp(digits, integer) != 0) {
        out->numeric_error_bound = nextafterl(out->re, INFINITY) - out->re;
      }
    }
    return true;
  }

  /* Larger counts use scaled arithmetic on exact nine-digit chunks. */
  const qsop_qpf_scalar_t base = {.backend = out->backend, .order = out->order, .re = 1000000000};
  size_t width = (length - 1U) % 9U + 1U;
  while (*digits) {
    uint32_t chunk = 0;
    for (size_t i = 0; i < width; i++) {
      chunk = 10U * chunk + (uint32_t)(*digits++ - '0');
    }
    const qsop_qpf_scalar_t term = {.backend = out->backend, .order = out->order, .re = chunk};
    if (!qsop_qpf_scalar_mul(out, &base, error) || !qsop_qpf_scalar_add(out, &term, error)) {
      return false;
    }
    width = 9U;
  }
  return true;
}

/* Sum the counts at this phase and subtract those at its opposite, if one exists. */
static bool result_count_difference(const qsop_result_t *result, uint32_t residue, uint32_t period,
                                    uint32_t stride, qsop_qpf_scalar_t *out, qsop_error_t *error) {
  if (result->count_strings == NULL) {
    qsop_qpf_i128_t diff = 0;
    for (uint64_t i = residue; i < result->r; i += stride) {
      const qsop_qpf_i128_t count = result->counts[i];
      diff += i % period == residue ? count : -count;
    }
    out->re = (long double)diff;
    if ((qsop_qpf_i128_t)out->re != diff) {
      const long double magnitude = fabsl(out->re);
      out->numeric_error_bound = nextafterl(magnitude, INFINITY) - magnitude;
    }
    return true;
  }

  size_t longest = 0;
  for (uint64_t i = residue; i < result->r; i += stride) {
    const char *count = result->count_strings[i];
    const size_t digits = strspn(count, "0123456789");
    if (!digits || count[digits]) {
      qsop_set_error(error, "invalid exact count string");
      return false;
    }
    if (digits > longest) {
      longest = digits;
    }
  }
  /* At most UINT32_MAX counts can contribute, so ten extra digits suffice. */
  if (longest > SIZE_MAX / 2U - 11U) {
    qsop_refuse(error, "exact count is too large");
    return false;
  }
  const size_t width = longest + 10U;
  char *totals = malloc(2U * (width + 1U));
  if (totals == NULL) {
    qsop_delegate_refuse(error, "out of memory while accumulating exact counts");
    return false;
  }
  char *a = totals, *b = a + width + 1U;
  memset(totals, '0', 2U * (width + 1U));
  a[width] = b[width] = '\0';
  for (uint64_t i = residue; i < result->r; i += stride) {
    const char *count = result->count_strings[i];
    char *end = (i % period == residue ? a : b) + width;
    size_t n = strlen(count);
    int carry = 0;
    while (n || carry) {
      int digit = *--end - '0' + carry;
      if (n) {
        digit += count[--n] - '0';
      }
      *end = (char)('0' + digit % 10);
      carry = digit / 10;
    }
  }
  const bool negative = strcmp(a, b) < 0;
  char *larger = negative ? b : a;
  const char *smaller = negative ? a : b;
  int borrow = 0;
  for (size_t i = width; i-- > 0;) {
    const int digit = larger[i] - smaller[i] - borrow;
    borrow = digit < 0;
    larger[i] = (char)('0' + digit + 10 * borrow);
  }
  const bool ok = decimal_count(larger, out, error);
  if (negative) {
    out->re = -out->re;
  }
  free(totals);
  return ok;
}

static uint32_t gcd_u32(uint32_t a, uint32_t b) {
  while (b != 0) {
    const uint32_t rem = a % b;
    a = b;
    b = rem;
  }
  return a;
}

static bool result_to_amplitude(const qsop_result_t *result, uint32_t target_mode,
                                qsop_amplitude_t *out, qsop_error_t *error) {
  if (result == NULL || out == NULL) {
    qsop_set_error(error, "internal error: null amplitude conversion argument");
    return false;
  }
  const uint32_t r = result->r;
  const uint32_t period = r / gcd_u32(r, target_mode);
  const uint32_t stride = period % 2U == 0 ? period / 2U : period;
  qsop_qpf_scalar_t sum = {.backend = QSOP_QPF_SCALAR_COMPLEX, .order = r};
  for (uint32_t residue = 0; residue < stride; residue++) {
    qsop_qpf_scalar_t term = {.backend = QSOP_QPF_SCALAR_COMPLEX, .order = r};
    if (!result_count_difference(result, residue, period, stride, &term, error)) {
      return false;
    }
    if (term.re && (!qsop_qpf_scalar_mul_root(&term, (uint64_t)target_mode * residue, error) ||
                    !qsop_qpf_scalar_add(&sum, &term, error))) {
      return false;
    }
  }
  *out = (qsop_amplitude_t){.re = sum.re,
                            .im = sum.im,
                            .scale_exp2 = sum.scale_exp2,
                            .numeric_error_bound =
                                qsop_scale_radius(sum.numeric_error_bound, sum.scale_exp2)};
  return true;
}

static bool amplitude_is_exact_zero(const qsop_amplitude_t *amplitude) {
  return amplitude->re == 0 && amplitude->im == 0 && amplitude->numeric_error_bound == 0;
}

static bool result_exact_difference(const qsop_result_t *result, uint32_t residue, uint32_t period,
                                    uint32_t stride, qsop_qpf_i128_t *diff) {
  *diff = 0;
  for (uint64_t i = residue; i < result->r; i += stride) {
    qsop_qpf_i128_t count = 0;
    if (result->count_strings == NULL) {
      count = result->counts[i];
    } else {
      for (const char *digit = result->count_strings[i]; *digit; digit++) {
        if (__builtin_mul_overflow(count, 10, &count) ||
            __builtin_add_overflow(count, *digit - '0', &count)) {
          return false;
        }
      }
    }
    if (__builtin_add_overflow(*diff, i % period == residue ? count : -count, diff)) {
      return false;
    }
  }
  return true;
}

/* Factor out a common phase and reduce the order using the occupied difference buckets. */
static bool result_cyclotomic_zero(const qsop_result_t *result, uint32_t target_mode,
                                   qsop_work_budget_t *budget, uint64_t scan_work) {
  const uint32_t gcd = gcd_u32(result->r, target_mode);
  const uint32_t period = result->r / gcd;
  const uint32_t stride = period % 2U == 0 ? period / 2U : period;
  if (!qsop_charge_work(budget, scan_work)) {
    return false;
  }
  uint32_t first = stride;
  uint32_t divisor = period;
  uint32_t occupied = 0;
  for (uint32_t i = 0; i < stride; i++) {
    qsop_qpf_i128_t diff;
    if (!result_exact_difference(result, i, period, stride, &diff)) {
      return false;
    }
    if (diff != 0) {
      if (first == stride) {
        first = i;
      }
      divisor = gcd_u32(divisor, i - first);
      occupied++;
    }
  }
  if (occupied == 0) {
    return true;
  }
  const uint32_t reduced = period / divisor;
  const uint64_t order = (uint64_t)reduced * (4U / gcd_u32(reduced, 4U));
  if (order > QSOP_QPF_CYCLOTOMIC_MAX_ORDER ||
      !qsop_charge_work(budget, qsop_cost_exact_retry_proof_work(occupied, order, scan_work))) {
    return false;
  }
  qsop_qpf_scalar_t sum;
  if (!qsop_qpf_scalar_cyclotomic(&sum, (uint32_t)order, 0, NULL)) {
    return false;
  }
  qsop_qpf_scalar_set_zero(&sum);
  const uint32_t step = ((uint32_t)order / reduced) * ((target_mode / gcd) % reduced);
  for (uint64_t i = first; i < stride; i += divisor) {
    qsop_qpf_i128_t diff;
    if (!result_exact_difference(result, (uint32_t)i, period, stride, &diff)) {
      return false;
    }
    if (diff == 0) {
      continue;
    }
    qsop_qpf_scalar_t term;
    if (!qsop_qpf_scalar_cyclotomic(&term, (uint32_t)order,
                                    (uint32_t)((i - first) / divisor) * step, NULL)) {
      return false;
    }
    for (uint32_t j = 0; j < term.cyclotomic_degree; j++) {
      if (__builtin_mul_overflow(term.coefficients[j], diff, &term.coefficients[j])) {
        return false;
      }
    }
    if (!qsop_qpf_scalar_add(&sum, &term, NULL)) {
      return false;
    }
  }
  return qsop_qpf_scalar_is_zero(&sum);
}

static long double amplitude_output_radius(const qsop_amplitude_t *amplitude, uint64_t norm_h,
                                           long double re, long double im, bool *exact) {
  long double radius = amplitude->numeric_error_bound;
  const bool zero = amplitude->re == 0 && amplitude->im == 0;
  const int undo_shift = zero ? 0 : (int)(norm_h / 2U) - amplitude->scale_exp2;
  *exact = radius == 0 && (zero || (!(norm_h & 1U) && ldexpl(re, undo_shift) == amplitude->re &&
                                    ldexpl(im, undo_shift) == amplitude->im));
  if (!*exact && !zero) {
    /* Include normalization and printing in raw sum units. A subnormal shift
     * followed by odd normalization can lose up to twice the original component. */
    const int exp = amplitude->scale_exp2;
    const long double dr =
        ldexpl(fabsl(amplitude->re), exp + (isnormal(re) ? 4 - LDBL_MANT_DIG : 1));
    const long double di =
        ldexpl(fabsl(amplitude->im), exp + (isnormal(im) ? 4 - LDBL_MANT_DIG : 1));
    return nextafterl(radius + (dr + di), INFINITY);
  }
  return radius > 0 ? nextafterl(radius, INFINITY) : radius;
}

/* amplitude_re/amplitude_im are the *normalized* amplitude, amp * 2^(-norm_h/2): the physical
 * <y|C|x>, whose modulus a QSOP's semantics bound by 1. The raw sum-over-paths value grows like
 * 2^nvars and is simply not representable on the larger instances (qccq-gauntlet's
 * qwalk-noancilla_11 has |amplitude| about 2^29670), which is why the solvers hand back a mantissa
 * and an exponent and the normalization happens here. norm_h is printed so the raw value stays
 * recoverable. */
static bool write_amplitude_output(FILE *file, const char *solve_mode,
                                   const char *solve_mode_kernel, uint32_t target_mode,
                                   const qsop_amplitude_t *amplitude, uint64_t norm_h,
                                   qsop_error_t *error) {
  if (file == NULL || solve_mode == NULL || solve_mode_kernel == NULL || amplitude == NULL) {
    error->path = NULL;
    error->line = 0;
    error->column = 0;
    snprintf(error->message, sizeof(error->message),
             "internal error: null amplitude-output argument");
    return false;
  }
  long double re = 0.0L;
  long double im = 0.0L;
  if (!qsop_amplitude_normalized(amplitude, norm_h, &re, &im)) {
    error->path = NULL;
    error->line = 0;
    error->column = 0;
    snprintf(error->message, sizeof(error->message),
             "normalized amplitude is not representable (scale 2^%" PRId32 ", norm_h %" PRIu64 ")",
             amplitude->scale_exp2, norm_h);
    return false;
  }
  fprintf(file, "mode: amplitude\n");
  fprintf(file, "solve_mode: %s\n", solve_mode);
  fprintf(file, "solve_mode_kernel: %s\n", solve_mode_kernel);
  fprintf(file, "fourier_target_mode: %" PRIu32 "\n", target_mode);
  fprintf(file, "norm_h: %" PRIu64 "\n", norm_h);
  /* Print exact dyadics in full when both the solver and normalization were exact.
   * For x = m * 2^e, its decimal numerator needs at most p + |ilogb(x)| + 2 digits. */
  bool exact;
  const long double radius = amplitude_output_radius(amplitude, norm_h, re, im, &exact);
  const int re_digits = exact && re ? LDBL_MANT_DIG + abs(ilogbl(re)) + 2 : LDBL_DECIMAL_DIG;
  const int im_digits = exact && im ? LDBL_MANT_DIG + abs(ilogbl(im)) + 2 : LDBL_DECIMAL_DIG;
  fprintf(file, "amplitude_re: %.*Lg\n", re_digits, re);
  fprintf(file, "amplitude_im: %.*Lg\n", im_digits, im);
  fprintf(file, "numeric_error_bound: %.*Lg\n", LDBL_DECIMAL_DIG, radius);
  if (ferror(file)) {
    error->path = NULL;
    error->line = 0;
    error->column = 0;
    snprintf(error->message, sizeof(error->message), "write failed: %s", strerror(errno));
    return false;
  }
  return true;
}

static bool write_amplitude_probability(FILE *file, const qsop_amplitude_t *amplitude,
                                        uint64_t norm_h, qsop_error_t *error) {
  long double norm_re = 0.0L;
  long double norm_im = 0.0L;
  if (!qsop_amplitude_normalized(amplitude, norm_h, &norm_re, &norm_im)) {
    error->path = NULL;
    error->line = 0;
    error->column = 0;
    snprintf(error->message, sizeof(error->message), "normalized amplitude is not representable");
    return false;
  }
  const long double probability = norm_re * norm_re + norm_im * norm_im;
  fprintf(file, "result_probability: %.17Lg\n", probability);

  if (ferror(file)) {
    error->path = NULL;
    error->line = 0;
    error->column = 0;
    snprintf(error->message, sizeof(error->message), "write failed: %s", strerror(errno));
    return false;
  }
  return true;
}

static bool write_probability_stats(FILE *file, const qsop_result_t *result, qsop_error_t *error) {
  qsop_amplitude_t amplitude = {0};
  return result_to_amplitude(result, 1U, &amplitude, error) &&
         write_amplitude_probability(file, &amplitude, result->norm_h, error);
}

static bool parse_max_vars(const char *text, uint32_t *out) {
  return dlx4sop_cli_parse_u32("--max-vars", text, out);
}

static bool parse_u32_arg(const char *flag, const char *text, uint32_t *out) {
  return dlx4sop_cli_parse_u32(flag, text, out);
}

static bool parse_u64_arg(const char *flag, const char *text, uint64_t *out) {
  return dlx4sop_cli_parse_u64(flag, text, out);
}

static bool parse_double_arg(const char *flag, const char *text, double *out) {
  return dlx4sop_cli_parse_double(flag, text, out);
}

int main(int argc, char **argv) {
  const char *input_path = NULL;
  const char *rankwidth_decomposition_path = NULL;
  const char *rankwidth_decomposition_label = "left-deep";
  const char *rankwidth_dump_path = NULL;
  bool rankwidth_dump_only = false;
  uint32_t rankwidth_oum_k = 0, rankwidth_oum_max_k = 0;
  uint32_t max_vars = 24;
  solve_backend_t backend = SOLVE_BACKEND_BRANCH;
  qsop_solve_mode_t solve_mode = QSOP_SOLVE_MODE_COUNT_TABLE;
  qsop_branch_heuristic_t branch_heuristic = QSOP_BRANCH_HEURISTIC_DELEGATION_DEPTH;
  qsop_branch_rw_source_t branch_rw_source = QSOP_BRANCH_RW_SOURCE_AUTO;
  qsop_branch_policy_t branch_policy = {0}; /* zeros → defaults applied in branch.c */
  qsop_branch_single_fallback_t branch_single_fallback = QSOP_BRANCH_SINGLE_FALLBACK_AUTO;
  qsop_branch_single_propagate_t branch_single_propagate = QSOP_BRANCH_SINGLE_PROPAGATE_AUTO;
  qsop_branch_shadow_mode_t branch_shadow_mode = QSOP_BRANCH_SHADOW_OFF;
  qsop_branch_single_precision_t branch_single_precision = QSOP_BRANCH_SINGLE_PRECISION_AUTO;
  qsop_branch_single_kernel_t branch_single_kernel = QSOP_BRANCH_SINGLE_KERNEL_AUTO;
  uint64_t branch_single_max_search_nodes = 0;
  uint32_t branch_single_max_fallback_vars = 0;
  uint64_t branch_single_max_dp_work = 0;
  uint64_t branch_single_cutset_max_dp_work = 0;
  uint32_t branch_single_delegate_max_width = 0;
  uint64_t branch_single_delegate_max_memory_mib = 0;
  uint64_t branch_single_cache_budget_mib = 0;
  uint32_t branch_single_cache_min_vars = 0;
  bool branch_single_materialized_reduction = false;
  bool branch_single_diagnose_conditioning = false;
  /* Cutset conditioning is on by default (the library API keeps 0 = off; the CLI enables it so
   * `sop-solve` tries harder before refusing a wide, non-delegable component). It only ever
   * engages on a component too wide to delegate and larger than the fallback cap -- exactly the
   * cases that would otherwise refuse -- so it cannot regress an instance that already solves. The
   * width-reducing conditioning tree hands its narrowed leaves to the (memory-safe, post-5a)
   * treewidth delegate; an intractable core exhausts the node/stagnant budget and refuses quickly
   * (measured: qnn_28 solves, qnn_36 refuses in ~5 s). Pass --branch-single-cutset-depth 0 to
   * disable. max_stagnant_levels is 30 (not the library's 1) because a clique core shrinks by one
   * variable per level -- progress the productivity heuristic scores as "stagnant". */
  uint32_t branch_single_cutset_depth = 16;
  uint32_t branch_single_lookahead_candidates = 0;
  uint64_t branch_single_max_conditioning_nodes = 0;
  uint32_t branch_single_delegate_reprobe_interval = 0;
  uint32_t branch_single_max_stagnant_levels = 30;
  bool branch_single_option_set = false;
  bool branch_single_fallback_set = false;
  bool branch_single_precision_set = false;
  qsop_rankwidth_generator_t rankwidth_generator = QSOP_RANKWIDTH_GENERATOR_LEFT_DEEP;
  uint32_t rw_exact_max_vars = 0U;
  qsop_rankwidth_solve_mode_t rankwidth_mode = QSOP_RANKWIDTH_SOLVE_COUNT_TABLE;
  qsop_treewidth_order_t treewidth_order = QSOP_TREEWIDTH_ORDER_MIN_FILL;
  bool branch_heuristic_set = false;
  bool branch_rw_source_set = false;
  bool rankwidth_generator_set = false;
  bool rankwidth_mode_set = false;
  bool solve_mode_set = false;
  bool solve_mode_auto = false;
  bool no_exact_fallback = false;
  bool max_vars_set = false;
  bool single_fourier_mode = false;
  uint32_t fourier_target_mode = 1;
  bool fourier_target_mode_set = false;
  single_mode_precision_cli_t single_mode_precision = SINGLE_MODE_PRECISION_AUTO;
  bool single_mode_precision_set = false;
  bool print_kernels = false;
  bool treewidth_order_set = false;
  bool include_result = false;
  bool include_probability = false;
  const char *stats_jsonl_path = NULL;
  bool calibrate_backends = false;
  uint64_t rw_memory_budget_bytes = 0; /* 0 = no limit */
  rankwidth_memory_policy_t rw_memory_policy = RW_MEMORY_POLICY_SKIP;
  qsop_rankwidth_join_strategy_t rw_join_strategy = QSOP_RANKWIDTH_JOIN_AUTO;
  qsop_rankwidth_single_kernel_t rw_single_kernel = QSOP_RANKWIDTH_SINGLE_KERNEL_AUTO;
  uint32_t rw_strassen_crossover = 0;
  bool rw_strassen_crossover_set = false;
  bool rw_single_kernel_set = false;
  qsop_rankwidth_best_search_t rw_best_search = QSOP_RANKWIDTH_BEST_PROGRESSIVE;
  bool rw_best_search_set = false;
  qsop_rankwidth_fourier_kernel_t rw_fourier_kernel = QSOP_RANKWIDTH_FOURIER_KERNEL_AUTO;
  bool rw_fourier_kernel_set = false;
  uint64_t rw_materialize_join_max_pairs = 0; /* 0 = use built-in default */
  uint64_t qpf_max_terms = 0;                 /* 0 = use built-in default */
  solve_output_format_t format = SOLVE_FORMAT_AMPLITUDE;
  solve_trace_format_t trace_format = SOLVE_TRACE_NONE;

  for (int i = 1; i < argc; i++) {
    if (strcmp(argv[i], "--help") == 0) {
      print_usage(stdout);
      return 0;
    }
    if (strcmp(argv[i], "--help-advanced") == 0) {
      print_usage_mode(stdout, true);
      return 0;
    }
    if (dlx4sop_cli_is_version_arg(argv[i])) {
      dlx4sop_cli_print_version(stdout, "sop-solve");
      return 0;
    }
    if (strcmp(argv[i], "--format") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --format requires a value\n", stderr);
        return 2;
      }
      const char *format_value = argv[++i];
      if (strcmp(format_value, "amplitude") == 0) {
        format = SOLVE_FORMAT_AMPLITUDE;
      } else if (strcmp(format_value, "residue-vector") == 0) {
        format = SOLVE_FORMAT_RESIDUE_VECTOR;
      } else if (strcmp(format_value, "stats") == 0) {
        format = SOLVE_FORMAT_STATS;
      } else {
        fprintf(stderr, "error: unsupported format '%s'\n", format_value);
        return 2;
      }
      continue;
    }
    if (strcmp(argv[i], "--include-result") == 0) {
      include_result = true;
      continue;
    }
    if (strcmp(argv[i], "--include-probability") == 0) {
      include_probability = true;
      continue;
    }
    if (strcmp(argv[i], "--max-vars") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --max-vars requires a non-negative uint32 value\n", stderr);
        return 2;
      }
      if (!parse_max_vars(argv[++i], &max_vars)) {
        return 2;
      }
      max_vars_set = true;
      continue;
    }
    if (strcmp(argv[i], "--qpf-max-terms") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --qpf-max-terms requires an integer value\n", stderr);
        return 2;
      }
      if (!parse_u64_arg("--qpf-max-terms", argv[++i], &qpf_max_terms)) {
        return 2;
      }
      continue;
    }
    if (strcmp(argv[i], "--trace") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --trace requires a value\n", stderr);
        return 2;
      }
      const char *trace_value = argv[++i];
      if (strcmp(trace_value, "csv") == 0) {
        trace_format = SOLVE_TRACE_CSV;
      } else {
        fprintf(stderr, "error: unsupported trace format '%s'\n", trace_value);
        return 2;
      }
      continue;
    }
    if (strcmp(argv[i], "--stats-jsonl") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --stats-jsonl requires a path\n", stderr);
        return 2;
      }
      stats_jsonl_path = argv[++i];
      continue;
    }
    if (strcmp(argv[i], "--branch-calibrate-backends") == 0) {
      calibrate_backends = true;
      continue;
    }
    if (strcmp(argv[i], "--rankwidth-memory-budget-mib") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --rankwidth-memory-budget-mib requires an integer value\n", stderr);
        return 2;
      }
      uint64_t mib;
      if (!parse_u64_arg("--rankwidth-memory-budget-mib", argv[++i], &mib)) {
        return 2;
      }
      rw_memory_budget_bytes = mib * 1024ULL * 1024ULL;
      continue;
    }
    if (strcmp(argv[i], "--rankwidth-memory-budget-bytes") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --rankwidth-memory-budget-bytes requires an integer value\n", stderr);
        return 2;
      }
      if (!parse_u64_arg("--rankwidth-memory-budget-bytes", argv[++i], &rw_memory_budget_bytes)) {
        return 2;
      }
      continue;
    }
    if (strcmp(argv[i], "--rankwidth-memory-policy") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --rankwidth-memory-policy requires skip|fallback|hard-error\n", stderr);
        return 2;
      }
      const char *pol = argv[++i];
      if (strcmp(pol, "skip") == 0) {
        rw_memory_policy = RW_MEMORY_POLICY_SKIP;
      } else if (strcmp(pol, "fallback") == 0) {
        rw_memory_policy = RW_MEMORY_POLICY_FALLBACK;
      } else if (strcmp(pol, "hard-error") == 0) {
        rw_memory_policy = RW_MEMORY_POLICY_HARD_ERROR;
      } else {
        fprintf(stderr, "error: unknown memory policy '%s' (expected skip|fallback|hard-error)\n",
                pol);
        return 2;
      }
      continue;
    }
    if (strcmp(argv[i], "--rankwidth-join-strategy") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --rankwidth-join-strategy requires auto|materialized|streaming\n", stderr);
        return 2;
      }
      const char *val = argv[++i];
      if (strcmp(val, "auto") == 0) {
        rw_join_strategy = QSOP_RANKWIDTH_JOIN_AUTO;
      } else if (strcmp(val, "materialized") == 0) {
        rw_join_strategy = QSOP_RANKWIDTH_JOIN_MATERIALIZED;
      } else if (strcmp(val, "streaming") == 0) {
        rw_join_strategy = QSOP_RANKWIDTH_JOIN_STREAMING;
      } else {
        fprintf(stderr,
                "error: unknown join strategy '%s' (expected auto|materialized|streaming)\n", val);
        return 2;
      }
      continue;
    }
    if (strcmp(argv[i], "--rankwidth-materialize-join-max-pairs") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --rankwidth-materialize-join-max-pairs requires an integer value\n", stderr);
        return 2;
      }
      if (!parse_u64_arg("--rankwidth-materialize-join-max-pairs", argv[++i],
                         &rw_materialize_join_max_pairs)) {
        return 2;
      }
      continue;
    }
    if (strcmp(argv[i], "--rankwidth-strassen-crossover") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --rankwidth-strassen-crossover requires an integer value\n", stderr);
        return 2;
      }
      if (!parse_u32_arg("--rankwidth-strassen-crossover", argv[++i], &rw_strassen_crossover)) {
        return 2;
      }
      if (!rw_strassen_crossover_valid(rw_strassen_crossover)) {
        fputs("error: --rankwidth-strassen-crossover requires 0 or a power of two from 2 to 4096\n",
              stderr);
        return 2;
      }
      rw_strassen_crossover_set = true;
      continue;
    }
    if (strcmp(argv[i], "--rankwidth-single-kernel") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --rankwidth-single-kernel requires "
              "auto|pairwise|streaming|materialized|dense|twist|tripartite\n",
              stderr);
        return 2;
      }
      const char *val = argv[++i];
      if (strcmp(val, "auto") == 0) {
        rw_single_kernel = QSOP_RANKWIDTH_SINGLE_KERNEL_AUTO;
      } else if (strcmp(val, "pairwise") == 0) {
        rw_single_kernel = QSOP_RANKWIDTH_SINGLE_KERNEL_PAIRWISE;
      } else if (strcmp(val, "streaming") == 0) {
        rw_single_kernel = QSOP_RANKWIDTH_SINGLE_KERNEL_STREAMING;
      } else if (strcmp(val, "materialized") == 0) {
        rw_single_kernel = QSOP_RANKWIDTH_SINGLE_KERNEL_MATERIALIZED;
      } else if (strcmp(val, "dense") == 0) {
        rw_single_kernel = QSOP_RANKWIDTH_SINGLE_KERNEL_DENSE;
      } else if (strcmp(val, "twist") == 0) {
        rw_single_kernel = QSOP_RANKWIDTH_SINGLE_KERNEL_TWIST;
      } else if (strcmp(val, "tripartite") == 0) {
        rw_single_kernel = QSOP_RANKWIDTH_SINGLE_KERNEL_TRIPARTITE;
      } else {
        fprintf(stderr,
                "error: unknown rankwidth single-mode kernel '%s' "
                "(expected auto|pairwise|streaming|materialized|dense|twist|tripartite)\n",
                val);
        return 2;
      }
      rw_single_kernel_set = true;
      continue;
    }
    if (strcmp(argv[i], "--rankwidth-best-search") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --rankwidth-best-search requires progressive|exhaustive\n", stderr);
        return 2;
      }
      const char *val = argv[++i];
      if (strcmp(val, "progressive") == 0) {
        rw_best_search = QSOP_RANKWIDTH_BEST_PROGRESSIVE;
      } else if (strcmp(val, "exhaustive") == 0) {
        rw_best_search = QSOP_RANKWIDTH_BEST_EXHAUSTIVE;
      } else {
        fprintf(stderr,
                "error: unknown rankwidth BEST search '%s' "
                "(expected progressive|exhaustive)\n",
                val);
        return 2;
      }
      rw_best_search_set = true;
      continue;
    }
    if (strcmp(argv[i], "--rankwidth-fourier-kernel") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --rankwidth-fourier-kernel requires "
              "auto|streaming|hybrid-even-fwht|dense-reference\n",
              stderr);
        return 2;
      }
      const char *val = argv[++i];
      if (strcmp(val, "auto") == 0) {
        rw_fourier_kernel = QSOP_RANKWIDTH_FOURIER_KERNEL_AUTO;
      } else if (strcmp(val, "streaming") == 0) {
        rw_fourier_kernel = QSOP_RANKWIDTH_FOURIER_KERNEL_STREAMING;
      } else if (strcmp(val, "hybrid-even-fwht") == 0) {
        rw_fourier_kernel = QSOP_RANKWIDTH_FOURIER_KERNEL_HYBRID_EVEN_FWHT;
      } else if (strcmp(val, "dense-reference") == 0) {
        rw_fourier_kernel = QSOP_RANKWIDTH_FOURIER_KERNEL_DENSE_REFERENCE;
      } else {
        fprintf(stderr,
                "error: unknown rankwidth Fourier kernel '%s' "
                "(expected auto|streaming|hybrid-even-fwht|dense-reference)\n",
                val);
        return 2;
      }
      rw_fourier_kernel_set = true;
      continue;
    }
    if (strcmp(argv[i], "--branch-heuristic") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --branch-heuristic requires a value\n", stderr);
        return 2;
      }
      const char *value = argv[++i];
      if (strcmp(value, "delegation-depth") == 0) {
        branch_heuristic = QSOP_BRANCH_HEURISTIC_DELEGATION_DEPTH;
      } else if (strcmp(value, "split") == 0) {
        branch_heuristic = QSOP_BRANCH_HEURISTIC_SPLIT;
      } else if (strcmp(value, "treewidth") == 0) {
        branch_heuristic = QSOP_BRANCH_HEURISTIC_TREEWIDTH;
      } else if (strcmp(value, "cutrank-proxy") == 0) {
        branch_heuristic = QSOP_BRANCH_HEURISTIC_CUTRANK_PROXY;
      } else {
        fprintf(stderr, "error: unsupported branch heuristic '%s'\n", value);
        return 2;
      }
      branch_heuristic_set = true;
      continue;
    }
    if (strcmp(argv[i], "--branch-rw-source") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --branch-rw-source requires a value\n", stderr);
        return 2;
      }
      const char *value = argv[++i];
      if (strcmp(value, "native") == 0) {
        branch_rw_source = QSOP_BRANCH_RW_SOURCE_NATIVE;
      } else if (strcmp(value, "from-treewidth") == 0) {
        branch_rw_source = QSOP_BRANCH_RW_SOURCE_FROM_TREEWIDTH;
      } else if (strcmp(value, "both") == 0) {
        branch_rw_source = QSOP_BRANCH_RW_SOURCE_BOTH;
      } else if (strcmp(value, "auto") == 0) {
        branch_rw_source = QSOP_BRANCH_RW_SOURCE_AUTO;
      } else if (strcmp(value, "none") == 0) {
        branch_rw_source = QSOP_BRANCH_RW_SOURCE_NONE;
      } else {
        fprintf(stderr, "error: unsupported --branch-rw-source '%s'\n", value);
        return 2;
      }
      branch_rw_source_set = true;
      continue;
    }
    if (strcmp(argv[i], "--branch-no-qpf") == 0) {
      branch_policy.qpf_disabled = true;
      continue;
    }
    if (strcmp(argv[i], "--branch-rw-min-speedup") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --branch-rw-min-speedup requires a value\n", stderr);
        return 2;
      }
      if (!parse_double_arg("--branch-rw-min-speedup", argv[++i], &branch_policy.rw_min_speedup)) {
        return 2;
      }
      continue;
    }
    if (strcmp(argv[i], "--branch-rw-fixed-overhead-ns") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --branch-rw-fixed-overhead-ns requires a value\n", stderr);
        return 2;
      }
      if (!parse_u64_arg("--branch-rw-fixed-overhead-ns", argv[++i],
                         &branch_policy.rw_fixed_overhead_ns)) {
        return 2;
      }
      continue;
    }
    if (strcmp(argv[i], "--branch-tw-fixed-overhead-ns") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --branch-tw-fixed-overhead-ns requires a value\n", stderr);
        return 2;
      }
      if (!parse_u64_arg("--branch-tw-fixed-overhead-ns", argv[++i],
                         &branch_policy.tw_fixed_overhead_ns)) {
        return 2;
      }
      continue;
    }
    if (strcmp(argv[i], "--branch-rw-memory-penalty-ns") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --branch-rw-memory-penalty-ns requires a value\n", stderr);
        return 2;
      }
      if (!parse_u64_arg("--branch-rw-memory-penalty-ns", argv[++i],
                         &branch_policy.rw_memory_penalty_ns)) {
        return 2;
      }
      continue;
    }
    if (strcmp(argv[i], "--branch-single-propagate") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --branch-single-propagate requires a value\n", stderr);
        return 2;
      }
      const char *value = argv[++i];
      if (strcmp(value, "auto") == 0) {
        branch_single_propagate = QSOP_BRANCH_SINGLE_PROPAGATE_AUTO;
      } else if (strcmp(value, "off") == 0) {
        branch_single_propagate = QSOP_BRANCH_SINGLE_PROPAGATE_OFF;
      } else {
        fprintf(stderr, "error: unsupported --branch-single-propagate '%s' (expected auto|off)\n",
                value);
        return 2;
      }
      branch_single_option_set = true;
      continue;
    }
    if (strcmp(argv[i], "--branch-shadow") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --branch-shadow requires a value\n", stderr);
        return 2;
      }
      const char *value = argv[++i];
      if (strcmp(value, "off") == 0) {
        branch_shadow_mode = QSOP_BRANCH_SHADOW_OFF;
      } else if (strcmp(value, "auto") == 0) {
        branch_shadow_mode = QSOP_BRANCH_SHADOW_AUTO;
      } else if (strcmp(value, "on") == 0) {
        branch_shadow_mode = QSOP_BRANCH_SHADOW_ON;
      } else {
        fprintf(stderr, "error: unsupported --branch-shadow '%s' (expected off|auto|on)\n", value);
        return 2;
      }
      branch_single_option_set = true;
      continue;
    }
    if (strcmp(argv[i], "--branch-single-materialized-reduction") == 0) {
      branch_single_materialized_reduction = true;
      branch_single_option_set = true;
      continue;
    }
    if (strcmp(argv[i], "--branch-single-diagnose-conditioning") == 0) {
      branch_single_diagnose_conditioning = true;
      branch_single_option_set = true;
      continue;
    }
    if (strcmp(argv[i], "--branch-single-cutset-depth") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --branch-single-cutset-depth requires a value\n", stderr);
        return 2;
      }
      if (!parse_u32_arg("--branch-single-cutset-depth", argv[++i], &branch_single_cutset_depth)) {
        return 2;
      }
      branch_single_option_set = true;
      continue;
    }
    if (strcmp(argv[i], "--branch-single-lookahead-candidates") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --branch-single-lookahead-candidates requires a value\n", stderr);
        return 2;
      }
      if (!parse_u32_arg("--branch-single-lookahead-candidates", argv[++i],
                         &branch_single_lookahead_candidates)) {
        return 2;
      }
      branch_single_option_set = true;
      continue;
    }
    if (strcmp(argv[i], "--branch-single-max-conditioning-nodes") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --branch-single-max-conditioning-nodes requires a value\n", stderr);
        return 2;
      }
      if (!parse_u64_arg("--branch-single-max-conditioning-nodes", argv[++i],
                         &branch_single_max_conditioning_nodes)) {
        return 2;
      }
      branch_single_option_set = true;
      continue;
    }
    if (strcmp(argv[i], "--branch-single-delegate-reprobe-interval") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --branch-single-delegate-reprobe-interval requires a value\n", stderr);
        return 2;
      }
      if (!parse_u32_arg("--branch-single-delegate-reprobe-interval", argv[++i],
                         &branch_single_delegate_reprobe_interval)) {
        return 2;
      }
      branch_single_option_set = true;
      continue;
    }
    if (strcmp(argv[i], "--branch-single-max-stagnant-levels") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --branch-single-max-stagnant-levels requires a value\n", stderr);
        return 2;
      }
      if (!parse_u32_arg("--branch-single-max-stagnant-levels", argv[++i],
                         &branch_single_max_stagnant_levels)) {
        return 2;
      }
      branch_single_option_set = true;
      continue;
    }
    if (strcmp(argv[i], "--branch-single-fourier-fallback") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --branch-single-fourier-fallback requires a value\n", stderr);
        return 2;
      }
      const char *value = argv[++i];
      if (strcmp(value, "auto") == 0) {
        branch_single_fallback = QSOP_BRANCH_SINGLE_FALLBACK_AUTO;
      } else if (strcmp(value, "delegate-only") == 0 || strcmp(value, "never") == 0 ||
                 strcmp(value, "off") == 0) {
        branch_single_fallback = QSOP_BRANCH_SINGLE_FALLBACK_DELEGATE_ONLY;
      } else if (strcmp(value, "always") == 0) {
        branch_single_fallback = QSOP_BRANCH_SINGLE_FALLBACK_ALWAYS;
      } else {
        fprintf(stderr,
                "error: unsupported --branch-single-fourier-fallback '%s' "
                "(expected auto|delegate-only|always)\n",
                value);
        return 2;
      }
      branch_single_option_set = true;
      branch_single_fallback_set = true;
      continue;
    }
    if (strcmp(argv[i], "--branch-single-max-fallback-vars") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --branch-single-max-fallback-vars requires a value\n", stderr);
        return 2;
      }
      if (!parse_u32_arg("--branch-single-max-fallback-vars", argv[++i],
                         &branch_single_max_fallback_vars)) {
        return 2;
      }
      branch_single_option_set = true;
      continue;
    }
    if (strcmp(argv[i], "--branch-single-delegate-max-dp-work") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --branch-single-delegate-max-dp-work requires a value\n", stderr);
        return 2;
      }
      if (!parse_u64_arg("--branch-single-delegate-max-dp-work", argv[++i],
                         &branch_single_max_dp_work)) {
        return 2;
      }
      branch_single_option_set = true;
      continue;
    }
    if (strcmp(argv[i], "--branch-single-cutset-delegate-max-dp-work") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --branch-single-cutset-delegate-max-dp-work requires a value\n", stderr);
        return 2;
      }
      if (!parse_u64_arg("--branch-single-cutset-delegate-max-dp-work", argv[++i],
                         &branch_single_cutset_max_dp_work)) {
        return 2;
      }
      branch_single_option_set = true;
      continue;
    }
    if (strcmp(argv[i], "--branch-single-delegate-max-width") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --branch-single-delegate-max-width requires a value\n", stderr);
        return 2;
      }
      if (!parse_u32_arg("--branch-single-delegate-max-width", argv[++i],
                         &branch_single_delegate_max_width)) {
        return 2;
      }
      branch_single_option_set = true;
      continue;
    }
    if (strcmp(argv[i], "--branch-single-delegate-max-memory-mib") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --branch-single-delegate-max-memory-mib requires a value\n", stderr);
        return 2;
      }
      if (!parse_u64_arg("--branch-single-delegate-max-memory-mib", argv[++i],
                         &branch_single_delegate_max_memory_mib)) {
        return 2;
      }
      branch_single_option_set = true;
      continue;
    }
    if (strcmp(argv[i], "--branch-single-max-search-nodes") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --branch-single-max-search-nodes requires a value\n", stderr);
        return 2;
      }
      if (!parse_u64_arg("--branch-single-max-search-nodes", argv[++i],
                         &branch_single_max_search_nodes)) {
        return 2;
      }
      branch_single_option_set = true;
      continue;
    }
    if (strcmp(argv[i], "--branch-single-cache-budget-mib") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --branch-single-cache-budget-mib requires a value\n", stderr);
        return 2;
      }
      if (!parse_u64_arg("--branch-single-cache-budget-mib", argv[++i],
                         &branch_single_cache_budget_mib)) {
        return 2;
      }
      branch_single_option_set = true;
      continue;
    }
    if (strcmp(argv[i], "--branch-single-cache-min-vars") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --branch-single-cache-min-vars requires a value\n", stderr);
        return 2;
      }
      if (!parse_u32_arg("--branch-single-cache-min-vars", argv[++i],
                         &branch_single_cache_min_vars)) {
        return 2;
      }
      branch_single_option_set = true;
      continue;
    }
    if (strcmp(argv[i], "--branch-single-kernel") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --branch-single-kernel requires a value\n", stderr);
        return 2;
      }
      const char *value = argv[++i];
      if (strcmp(value, "auto") == 0) {
        branch_single_kernel = QSOP_BRANCH_SINGLE_KERNEL_AUTO;
      } else if (strcmp(value, "scalar") == 0) {
        branch_single_kernel = QSOP_BRANCH_SINGLE_KERNEL_SCALAR;
      } else {
        fprintf(stderr,
                "error: unsupported --branch-single-kernel '%s' "
                "(expected auto|scalar)\n",
                value);
        return 2;
      }
      branch_single_option_set = true;
      continue;
    }
    if (strcmp(argv[i], "--branch-single-precision") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --branch-single-precision requires a value\n", stderr);
        return 2;
      }
      const char *value = argv[++i];
      if (strcmp(value, "auto") == 0) {
        branch_single_precision = QSOP_BRANCH_SINGLE_PRECISION_AUTO;
      } else if (strcmp(value, "double") == 0) {
        branch_single_precision = QSOP_BRANCH_SINGLE_PRECISION_DOUBLE;
      } else if (strcmp(value, "long-double") == 0) {
        branch_single_precision = QSOP_BRANCH_SINGLE_PRECISION_LONG_DOUBLE;
      } else {
        fprintf(stderr,
                "error: unsupported --branch-single-precision '%s' "
                "(expected auto|double|long-double)\n",
                value);
        return 2;
      }
      branch_single_option_set = true;
      branch_single_precision_set = true;
      continue;
    }
    if (strcmp(argv[i], "--backend") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --backend requires a value\n", stderr);
        return 2;
      }
      const char *value = argv[++i];
      if (strcmp(value, "branch") == 0) {
        backend = SOLVE_BACKEND_BRANCH;
      } else if (strcmp(value, "qpf") == 0) {
        backend = SOLVE_BACKEND_QPF;
      } else if (strcmp(value, "rankwidth") == 0) {
        backend = SOLVE_BACKEND_RANKWIDTH;
      } else if (strcmp(value, "treewidth") == 0) {
        backend = SOLVE_BACKEND_TREEWIDTH;
      } else {
        fprintf(stderr, "error: unsupported backend '%s'\n", value);
        return 2;
      }
      continue;
    }
    if (strcmp(argv[i], "--rankwidth-decomposition") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --rankwidth-decomposition requires a path\n", stderr);
        return 2;
      }
      rankwidth_decomposition_path = argv[++i];
      rankwidth_decomposition_label = "explicit";
      continue;
    }
    if (strcmp(argv[i], "--rankwidth-dump") == 0 || strcmp(argv[i], "--rankwidth-dump-only") == 0) {
      if (i + 1 >= argc) {
        fprintf(stderr, "error: %s requires a path\n", argv[i]);
        return 2;
      }
      rankwidth_dump_only = strcmp(argv[i], "--rankwidth-dump-only") == 0;
      rankwidth_dump_path = argv[++i];
      continue;
    }
    if (strcmp(argv[i], "--rankwidth-generate") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --rankwidth-generate requires a value\n", stderr);
        return 2;
      }
      const char *value = argv[++i];
      if (strcmp(value, "left-deep") == 0) {
        rankwidth_generator = QSOP_RANKWIDTH_GENERATOR_LEFT_DEEP;
      } else if (strcmp(value, "balanced") == 0) {
        rankwidth_generator = QSOP_RANKWIDTH_GENERATOR_BALANCED;
      } else if (strcmp(value, "min-fill") == 0) {
        rankwidth_generator = QSOP_RANKWIDTH_GENERATOR_MIN_FILL;
      } else if (strcmp(value, "min-fill-cut") == 0) {
        rankwidth_generator = QSOP_RANKWIDTH_GENERATOR_MIN_FILL_CUT;
      } else if (strcmp(value, "from-treewidth") == 0) {
        rankwidth_generator = QSOP_RANKWIDTH_GENERATOR_FROM_TREEWIDTH;
      } else if (strcmp(value, "best") == 0) {
        rankwidth_generator = QSOP_RANKWIDTH_GENERATOR_BEST;
      } else if (strcmp(value, "min-fill-search") == 0) {
        rankwidth_generator = QSOP_RANKWIDTH_GENERATOR_MIN_FILL_SEARCH;
      } else if (strcmp(value, "oum") == 0) {
        rankwidth_generator = QSOP_RANKWIDTH_GENERATOR_OUM;
      } else if (strcmp(value, "dh") == 0) {
        rankwidth_generator = QSOP_RANKWIDTH_GENERATOR_DH;
      } else if (strcmp(value, "exact") == 0) {
        rankwidth_generator = QSOP_RANKWIDTH_GENERATOR_EXACT;
      } else {
        fprintf(stderr, "error: unsupported rankwidth generator '%s'\n", value);
        return 2;
      }
      rankwidth_generator_set = true;
      rankwidth_decomposition_label = rankwidth_generator_name(rankwidth_generator);
      continue;
    }
    if (strcmp(argv[i], "--rankwidth-oum-k") == 0 ||
        strcmp(argv[i], "--rankwidth-oum-max-k") == 0) {
      const char *flag = argv[i];
      uint32_t *k =
          strcmp(flag, "--rankwidth-oum-k") == 0 ? &rankwidth_oum_k : &rankwidth_oum_max_k;
      if (i + 1 >= argc || !parse_u32_arg(flag, argv[i + 1], k) || *k == 0) {
        fprintf(stderr, "error: %s requires a positive integer\n", flag);
        return 2;
      }
      i++;
      continue;
    }
    if (strcmp(argv[i], "--rankwidth-exact-max-vars") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --rankwidth-exact-max-vars requires a value\n", stderr);
        return 2;
      }
      if (!parse_u32_arg("--rankwidth-exact-max-vars", argv[++i], &rw_exact_max_vars)) {
        return 2;
      }
      if (rw_exact_max_vars == 0U || rw_exact_max_vars > RW_EXACT_MAX_VARS) {
        fprintf(stderr, "error: --rankwidth-exact-max-vars must be between 1 and %u\n",
                RW_EXACT_MAX_VARS);
        return 2;
      }
      continue;
    }
    if (strcmp(argv[i], "--rankwidth-mode") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --rankwidth-mode requires a value\n", stderr);
        return 2;
      }
      const char *value = argv[++i];
      if (strcmp(value, "count-table") == 0) {
        rankwidth_mode = QSOP_RANKWIDTH_SOLVE_COUNT_TABLE;
      } else if (strcmp(value, "fourier") == 0) {
        rankwidth_mode = QSOP_RANKWIDTH_SOLVE_FOURIER;
      } else {
        fprintf(stderr, "error: unsupported rankwidth mode '%s'\n", value);
        return 2;
      }
      rankwidth_mode_set = true;
      continue;
    }
    if (strcmp(argv[i], "--solve-mode") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --solve-mode requires a value\n", stderr);
        return 2;
      }
      const char *value = argv[++i];
      if (strcmp(value, "auto") == 0) {
        solve_mode_auto = true;
        solve_mode_set = true;
      } else if (strcmp(value, "count-table") == 0) {
        solve_mode = QSOP_SOLVE_MODE_COUNT_TABLE;
        solve_mode_auto = false;
        solve_mode_set = true;
      } else if (strcmp(value, "fourier") == 0) {
        solve_mode = QSOP_SOLVE_MODE_FOURIER;
        solve_mode_auto = false;
        solve_mode_set = true;
      } else if (strcmp(value, "single-fourier") == 0) {
        single_fourier_mode = true;
        solve_mode_auto = false;
        solve_mode_set = true;
      } else {
        fprintf(stderr, "error: unsupported solve mode '%s'\n", value);
        return 2;
      }
      continue;
    }
    if (strcmp(argv[i], "--no-exact-fallback") == 0) {
      no_exact_fallback = true;
      continue;
    }
    if (strcmp(argv[i], "--fourier-target-mode") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --fourier-target-mode requires a value\n", stderr);
        return 2;
      }
      if (!parse_u32_arg("--fourier-target-mode", argv[++i], &fourier_target_mode)) {
        return 2;
      }
      fourier_target_mode_set = true;
      continue;
    }
    if (strcmp(argv[i], "--single-mode-precision") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --single-mode-precision requires a value\n", stderr);
        return 2;
      }
      const char *value = argv[++i];
      if (strcmp(value, "auto") == 0) {
        single_mode_precision = SINGLE_MODE_PRECISION_AUTO;
      } else if (strcmp(value, "double") == 0) {
        single_mode_precision = SINGLE_MODE_PRECISION_DOUBLE;
      } else if (strcmp(value, "long-double") == 0) {
        single_mode_precision = SINGLE_MODE_PRECISION_LONG_DOUBLE;
      } else {
        fprintf(stderr,
                "error: unsupported --single-mode-precision '%s' "
                "(expected auto|double|long-double)\n",
                value);
        return 2;
      }
      single_mode_precision_set = true;
      continue;
    }
    if (strcmp(argv[i], "--print-kernels") == 0) {
      print_kernels = true;
      continue;
    }
    if (strcmp(argv[i], "--treewidth-order") == 0) {
      if (i + 1 >= argc) {
        fputs("error: --treewidth-order requires a value\n", stderr);
        return 2;
      }
      const char *value = argv[++i];
      if (strcmp(value, "min-fill") == 0) {
        treewidth_order = QSOP_TREEWIDTH_ORDER_MIN_FILL;
      } else if (strcmp(value, "min-degree") == 0) {
        treewidth_order = QSOP_TREEWIDTH_ORDER_MIN_DEGREE;
      } else if (strcmp(value, "min-fill-max-degree") == 0) {
        treewidth_order = QSOP_TREEWIDTH_ORDER_MIN_FILL_MAX_DEGREE;
      } else {
        fprintf(stderr, "error: unsupported treewidth order '%s'\n", value);
        return 2;
      }
      treewidth_order_set = true;
      continue;
    }
    if (argv[i][0] == '-') {
      if (strcmp(argv[i], "-") == 0 && input_path == NULL) {
        input_path = argv[i];
        continue;
      }
      fprintf(stderr, "error: unknown option '%s'\n", argv[i]);
      print_usage(stderr);
      return 2;
    }
    if (input_path != NULL) {
      fputs("error: expected at most one input path\n", stderr);
      print_usage(stderr);
      return 2;
    }
    input_path = argv[i];
  }
  const bool default_auto =
      !solve_mode_set && backend == SOLVE_BACKEND_BRANCH && format != SOLVE_FORMAT_RESIDUE_VECTOR;
  if (default_auto) {
    solve_mode_auto = true;
    solve_mode_set = true;
  }
  const bool rankwidth_auto = solve_mode_auto && backend == SOLVE_BACKEND_RANKWIDTH;
  if (solve_mode_auto && backend != SOLVE_BACKEND_BRANCH && !rankwidth_auto) {
    fputs("error: --solve-mode auto requires --backend branch or rankwidth\n", stderr);
    return 2;
  }
  if (rankwidth_auto && rankwidth_mode_set) {
    fputs("error: --solve-mode auto conflicts with --rankwidth-mode\n", stderr);
    return 2;
  }
  if (rankwidth_auto && (include_result || include_probability)) {
    fputs("error: --backend rankwidth --solve-mode auto cannot report --include-result or "
          "--include-probability. Use --solve-mode count-table.\n",
          stderr);
    return 2;
  }
  if (branch_heuristic_set && backend != SOLVE_BACKEND_BRANCH) {
    fputs("error: --branch-heuristic requires --backend branch\n", stderr);
    return 2;
  }
  if (branch_rw_source_set && backend != SOLVE_BACKEND_BRANCH) {
    fputs("error: --branch-rw-source requires --backend branch\n", stderr);
    return 2;
  }
  if (branch_single_option_set && backend != SOLVE_BACKEND_BRANCH) {
    fputs("error: --branch-single-* options require --backend branch\n", stderr);
    return 2;
  }
  if (calibrate_backends && backend != SOLVE_BACKEND_BRANCH) {
    fputs("error: --branch-calibrate-backends requires --backend branch\n", stderr);
    return 2;
  }
  if (calibrate_backends && stats_jsonl_path == NULL) {
    fputs("error: --branch-calibrate-backends requires --stats-jsonl\n", stderr);
    return 2;
  }
  if (branch_single_diagnose_conditioning && stats_jsonl_path == NULL) {
    fputs("error: --branch-single-diagnose-conditioning requires --stats-jsonl\n", stderr);
    return 2;
  }
  if (backend != SOLVE_BACKEND_RANKWIDTH && rankwidth_decomposition_path != NULL) {
    fputs("error: --rankwidth-decomposition requires --backend rankwidth\n", stderr);
    return 2;
  }
  if (backend != SOLVE_BACKEND_RANKWIDTH && rankwidth_dump_path != NULL) {
    fprintf(stderr, "error: %s requires --backend rankwidth\n",
            rankwidth_dump_only ? "--rankwidth-dump-only" : "--rankwidth-dump");
    return 2;
  }
  if (backend != SOLVE_BACKEND_RANKWIDTH && rankwidth_generator_set) {
    fputs("error: --rankwidth-generate requires --backend rankwidth\n", stderr);
    return 2;
  }
  if (backend != SOLVE_BACKEND_RANKWIDTH && rankwidth_mode_set) {
    fputs("error: --rankwidth-mode requires --backend rankwidth\n", stderr);
    return 2;
  }
  if (backend != SOLVE_BACKEND_RANKWIDTH && rw_fourier_kernel_set) {
    fputs("error: --rankwidth-fourier-kernel requires --backend rankwidth\n", stderr);
    return 2;
  }
  if (backend != SOLVE_BACKEND_RANKWIDTH && rw_single_kernel_set) {
    fputs("error: --rankwidth-single-kernel requires --backend rankwidth\n", stderr);
    return 2;
  }
  if (backend != SOLVE_BACKEND_RANKWIDTH && rw_best_search_set) {
    fputs("error: --rankwidth-best-search requires --backend rankwidth\n", stderr);
    return 2;
  }
  if (rankwidth_mode_set && solve_mode_set && !solve_mode_auto &&
      rankwidth_mode != rankwidth_mode_from_solve_mode(solve_mode)) {
    fputs("error: --solve-mode conflicts with --rankwidth-mode\n", stderr);
    return 2;
  }
  if (backend == SOLVE_BACKEND_RANKWIDTH && solve_mode_set && !solve_mode_auto) {
    rankwidth_mode = rankwidth_mode_from_solve_mode(solve_mode);
  }
  if (rankwidth_mode_set && !solve_mode_set) {
    solve_mode = rankwidth_mode == QSOP_RANKWIDTH_SOLVE_FOURIER ? QSOP_SOLVE_MODE_FOURIER
                                                                : QSOP_SOLVE_MODE_COUNT_TABLE;
    solve_mode_set = true;
  }
  if (rw_fourier_kernel_set && rankwidth_mode != QSOP_RANKWIDTH_SOLVE_FOURIER) {
    fputs("error: --rankwidth-fourier-kernel requires --rankwidth-mode fourier\n", stderr);
    return 2;
  }
  if (rw_single_kernel_set && !single_fourier_mode && !rankwidth_auto) {
    fputs("error: --rankwidth-single-kernel requires --solve-mode single-fourier\n", stderr);
    return 2;
  }
  if (rw_best_search_set && !single_fourier_mode && !rankwidth_auto) {
    fputs("error: --rankwidth-best-search requires --solve-mode single-fourier\n", stderr);
    return 2;
  }
  if (backend != SOLVE_BACKEND_TREEWIDTH && treewidth_order_set) {
    fputs("error: --treewidth-order requires --backend treewidth\n", stderr);
    return 2;
  }
  if (rankwidth_decomposition_path != NULL && rankwidth_generator_set) {
    fputs("error: --rankwidth-generate cannot be combined with --rankwidth-decomposition\n",
          stderr);
    return 2;
  }
  if (rw_best_search_set &&
      (!rankwidth_generator_set || rankwidth_generator != QSOP_RANKWIDTH_GENERATOR_BEST)) {
    fputs("error: --rankwidth-best-search requires --rankwidth-generate best\n", stderr);
    return 2;
  }
  if (rankwidth_oum_k != 0 && rankwidth_generator != QSOP_RANKWIDTH_GENERATOR_OUM) {
    fputs("error: --rankwidth-oum-k requires --rankwidth-generate oum\n", stderr);
    return 2;
  }
  if (rankwidth_oum_max_k != 0 && rankwidth_generator != QSOP_RANKWIDTH_GENERATOR_OUM) {
    fputs("error: --rankwidth-oum-max-k requires --rankwidth-generate oum\n", stderr);
    return 2;
  }
  if (rankwidth_oum_k != 0 && rankwidth_oum_max_k != 0) {
    fputs("error: --rankwidth-oum-max-k cannot be combined with --rankwidth-oum-k\n", stderr);
    return 2;
  }
  if (rw_exact_max_vars != 0U && rankwidth_generator != QSOP_RANKWIDTH_GENERATOR_EXACT) {
    fputs("error: --rankwidth-exact-max-vars requires --rankwidth-generate exact\n", stderr);
    return 2;
  }
  if (include_result && format != SOLVE_FORMAT_STATS) {
    fputs("error: --include-result requires --format stats\n", stderr);
    return 2;
  }
  if (include_probability && format != SOLVE_FORMAT_STATS) {
    fputs("error: --include-probability requires --format stats\n", stderr);
    return 2;
  }
  if (single_fourier_mode && backend != SOLVE_BACKEND_TREEWIDTH &&
      backend != SOLVE_BACKEND_RANKWIDTH && backend != SOLVE_BACKEND_BRANCH &&
      backend != SOLVE_BACKEND_QPF) {
    fputs("error: --solve-mode single-fourier requires --backend treewidth, rankwidth, qpf, or "
          "branch\n",
          stderr);
    return 2;
  }
  if (branch_single_option_set && !single_fourier_mode && !solve_mode_auto) {
    fputs("error: --branch-single-* options require --solve-mode single-fourier or auto\n", stderr);
    return 2;
  }
  if (single_fourier_mode && calibrate_backends) {
    fputs("error: --branch-calibrate-backends is not yet supported with "
          "--solve-mode single-fourier\n",
          stderr);
    return 2;
  }
  if (fourier_target_mode_set && !single_fourier_mode && !rankwidth_auto &&
      format != SOLVE_FORMAT_AMPLITUDE) {
    fputs("error: --fourier-target-mode requires --format amplitude or --solve-mode "
          "single-fourier\n",
          stderr);
    return 2;
  }
  if (single_fourier_mode && format == SOLVE_FORMAT_RESIDUE_VECTOR) {
    fputs("error: --format residue-vector is incompatible with --solve-mode single-fourier\n",
          stderr);
    return 2;
  }
  if (single_fourier_mode && (include_result || include_probability)) {
    fputs("error: --solve-mode single-fourier is incompatible with --include-result/"
          "--include-probability (it already reports the amplitude directly)\n",
          stderr);
    return 2;
  }
  /* --max-vars's default (24) is a count-table safety valve, since nvars directly
   * drives exact residual search cost there. single-fourier mode has no such blowup -- table
   * size is O(2^bagwidth), independent of nvars -- so raise the default when it applies and the
   * caller hasn't overridden it. The former ceiling here was 4096, chosen only because the
   * width/cutrank diagnostic (min-fill) did not complete within 60s past a few thousand variables;
   * that diagnostic is now near-linear (incremental-fill min-fill, O(nvars*width^3)), so deep
   * low-width circuits like qwalk-noancilla_13 (~163k variables, treewidth 26) diagnose in seconds
   * and delegate to the treewidth DP. Align with the AUTO single-fourier ceiling so both entry
   * paths admit the same instances; a component the width-bounded delegate cannot take still gets
   * a clean no-delegate refusal. Callers can still pass --max-vars explicitly. */
  if ((single_fourier_mode || rankwidth_auto) && !max_vars_set) {
    max_vars = BRANCH_AUTO_SINGLE_FOURIER_DEFAULT_MAX_VARS;
  }

  if (single_mode_precision_set && !single_fourier_mode && !solve_mode_auto && !print_kernels) {
    fputs("error: --single-mode-precision requires --solve-mode single-fourier or auto\n", stderr);
    return 2;
  }
  if (rw_strassen_crossover_set &&
      (backend != SOLVE_BACKEND_RANKWIDTH || (!single_fourier_mode && !rankwidth_auto))) {
    fputs("error: --rankwidth-strassen-crossover requires --backend rankwidth "
          "and --solve-mode single-fourier\n",
          stderr);
    return 2;
  }
  if (single_mode_precision_set && !branch_single_precision_set) {
    switch (single_mode_precision) {
    case SINGLE_MODE_PRECISION_AUTO:
      branch_single_precision = QSOP_BRANCH_SINGLE_PRECISION_AUTO;
      break;
    case SINGLE_MODE_PRECISION_DOUBLE:
      branch_single_precision = QSOP_BRANCH_SINGLE_PRECISION_DOUBLE;
      break;
    case SINGLE_MODE_PRECISION_LONG_DOUBLE:
      branch_single_precision = QSOP_BRANCH_SINGLE_PRECISION_LONG_DOUBLE;
      break;
    }
  }

  /* AUTO always resolves -- scalar is the floor -- but keep the guard so a future kernel that
   * fails its own runtime probe surfaces here instead of dereferencing NULL. */
  const qsop_simd_vtable_t *simd = qsop_simd_resolve(QSOP_SIMD_KERNEL_AUTO);
  if (simd == NULL) {
    fprintf(stderr, "error: no usable SIMD kernel; compiled kernels are '%s'\n",
            qsop_simd_compiled_arch());
    return 2;
  }

  if (print_kernels) {
    printf("simd_compiled=%s\n", qsop_simd_compiled_arch());
    printf("simd_kernel=%s\n", qsop_simd_kernel_name(simd));
    printf("bitset_popcount_kernel=%s\n", qsop_simd_kernel_name(simd));
    printf("single_mode_precision=%s\n", single_mode_precision_name(single_mode_precision));
    return 0;
  }

  if ((single_fourier_mode || solve_mode_auto) &&
      single_mode_precision == SINGLE_MODE_PRECISION_LONG_DOUBLE &&
      backend == SOLVE_BACKEND_BRANCH &&
      branch_single_fallback != QSOP_BRANCH_SINGLE_FALLBACK_DELEGATE_ONLY) {
    fputs("error: --single-mode-precision long-double is not implemented for branch residual "
          "fallback yet; use --branch-single-fourier-fallback delegate-only\n",
          stderr);
    return 2;
  }

  FILE *input = stdin;
  const char *diagnostic_path = "<stdin>";
  if (input_path != NULL && strcmp(input_path, "-") != 0) {
    input = fopen(input_path, "r");
    diagnostic_path = input_path;
    if (input == NULL) {
      fprintf(stderr, "error: %s: %s\n", input_path, strerror(errno));
      return 1;
    }
  }

  FILE *jsonl_file = NULL;
  if (stats_jsonl_path != NULL) {
    jsonl_file = fopen(stats_jsonl_path, "w");
    if (jsonl_file == NULL) {
      fprintf(stderr, "error: %s: %s\n", stats_jsonl_path, strerror(errno));
      if (input != stdin) {
        fclose(input);
      }
      return 1;
    }
  }

  qsop_error_t error = {0};
  qsop_instance_t *qsop = NULL;
  bool ok = qsop_parse_file(input, diagnostic_path, &qsop, &error);
  if (input != stdin) {
    fclose(input);
  }
  if (!ok) {
    if (jsonl_file != NULL) {
      fclose(jsonl_file);
    }
    print_error(&error, diagnostic_path);
    return 1;
  }

  qsop_result_t *result = NULL;
  qsop_solve_stats_t solve_stats = {0};
  qsop_rankwidth_decomposition_t *rankwidth_decomposition = NULL;
  csv_trace_writer_t csv_trace = {
      .file = stderr,
  };
  qsop_solve_trace_t trace = {
      .emit = trace_format == SOLVE_TRACE_CSV ? write_csv_trace_event : NULL,
      .user = &csv_trace,
  };
  qsop_solve_trace_t *trace_ptr = trace_format == SOLVE_TRACE_NONE ? NULL : &trace;
  bool result_ready = false;
  bool auto_fallback_single_fourier = false;
  bool auto_direct_treewidth_single = false;
  uint32_t *auto_treewidth_order = NULL;
  uint32_t auto_treewidth_order_width = 0;
  uint64_t auto_treewidth_dp_work = 0;

  qsop_backend_stats_sink_t sink = {
      .file = jsonl_file,
      .instance = diagnostic_path,
      .next_id = 0,
      .calibrate_backends = calibrate_backends,
  };
  qsop_backend_stats_sink_t *sink_ptr = jsonl_file != NULL ? &sink : NULL;
  const uint32_t count_max_vars = max_vars;
  const qsop_branch_solve_options_t count_options = {
      .heuristic = branch_heuristic,
      .rw_source = branch_rw_source,
      .mode = QSOP_SOLVE_MODE_COUNT_TABLE,
      .policy = branch_policy,
      .qpf_max_terms = qpf_max_terms,
      .sink = sink_ptr,
      .trace = trace_ptr,
  };
  qsop_error_t count_error = {0};
  const bool exact_fallback_enabled =
      !no_exact_fallback &&
      ((default_auto && !single_mode_precision_set) ||
       (rankwidth_auto && single_mode_precision == SINGLE_MODE_PRECISION_AUTO));
  const bool measure_fallback =
      exact_fallback_enabled &&
      (jsonl_file != NULL || trace_ptr != NULL || format == SOLVE_FORMAT_STATS);

  if (solve_mode_auto) {
    if (format == SOLVE_FORMAT_RESIDUE_VECTOR) {
      fputs("error: --format residue-vector is incompatible with --solve-mode auto; use "
            "--format amplitude or an explicit exact solve mode\n",
            stderr);
      qsop_free(qsop);
      if (jsonl_file != NULL) {
        fclose(jsonl_file);
      }
      return 2;
    }
    if (rankwidth_auto) {
      auto_fallback_single_fourier = true;
    } else if (!calibrate_backends && !branch_single_option_set &&
               branch_auto_prepare_treewidth_single(
                   qsop, max_vars, max_vars_set, branch_rw_source, &branch_policy,
                   &auto_treewidth_order, &auto_treewidth_order_width, &auto_treewidth_dp_work)) {
      auto_fallback_single_fourier = true;
      auto_direct_treewidth_single = true;
    } else if (!calibrate_backends && branch_auto_count_vector_too_large(qsop)) {
      /* This is a memory preflight, not a delegation judgment.  Preserve the ordinary AUTO
       * residual fallback so opt-in cutset conditioning remains available on large-modulus hard
       * graphs.  The pre-existing width probe still selects delegate-only for instances that
       * AUTO would have routed directly to single-Fourier before the count attempt. */
      auto_fallback_single_fourier = true;
      if (!branch_single_fallback_set &&
          branch_auto_should_start_single_fourier(qsop, max_vars, max_vars_set)) {
        branch_single_fallback = QSOP_BRANCH_SINGLE_FALLBACK_DELEGATE_ONLY;
      }
    } else if (!calibrate_backends &&
               branch_auto_should_start_single_fourier(qsop, max_vars, max_vars_set)) {
      auto_fallback_single_fourier = true;
      if (!branch_single_fallback_set) {
        branch_single_fallback = QSOP_BRANCH_SINGLE_FALLBACK_DELEGATE_ONLY;
      }
    } else if (qsop->r <= UINT32_MAX) {
      ok = qsop_solve_branch(qsop, count_max_vars, &count_options, &result, &solve_stats,
                             &count_error);
      if (ok) {
        result_ready = true;
        solve_mode = QSOP_SOLVE_MODE_COUNT_TABLE;
      } else if (!(count_error.refusal & QSOP_REFUSAL_AUTO)) {
        if (solve_stats.termination_reason == QSOP_SOLVE_TERMINATION_NONE) {
          solve_stats.termination_reason = QSOP_SOLVE_TERMINATION_OTHER_ERROR;
        }
        write_run_summary_jsonl(jsonl_file, sink.instance, false, &solve_stats, &count_error, NULL);
        if (jsonl_file != NULL) {
          fclose(jsonl_file);
        }
        print_error(&count_error, diagnostic_path);
        qsop_free(qsop);
        return 1;
      } else {
        auto_fallback_single_fourier = true;
        error = (qsop_error_t){0};
      }
    } else {
      auto_fallback_single_fourier = true;
    }
    if (auto_fallback_single_fourier) {
      single_fourier_mode = true;
      if (!max_vars_set) {
        max_vars = BRANCH_AUTO_SINGLE_FOURIER_DEFAULT_MAX_VARS;
      }
    }
  }

  if (single_fourier_mode && !result_ready) {
    const uint64_t floating_start = measure_fallback ? fallback_now_ns() : 0;
    qsop_rankwidth_decomposition_t *single_mode_decomposition = NULL;
    qsop_amplitude_t amplitude = {0};
    qsop_solve_stats_t amp_stats = {0};
    if (backend == SOLVE_BACKEND_QPF) {
      ok = qsop_solve_qpf_single_mode(qsop, fourier_target_mode, qpf_max_terms, &amplitude,
                                      &amp_stats, &error);
    } else if (rankwidth_auto && !rankwidth_dump_only && qsop->nvars > max_vars) {
      qsop_set_refusal(&error, QSOP_REFUSAL_RANKWIDTH | QSOP_REFUSAL_MAX_VARS,
                       "rankwidth solver refuses %" PRIu32 " variables; pass a larger --max-vars",
                       qsop->nvars);
      ok = false;
    } else if (backend == SOLVE_BACKEND_RANKWIDTH) {
      const qsop_rankwidth_single_precision_t precision =
          single_mode_precision == SINGLE_MODE_PRECISION_LONG_DOUBLE
              ? QSOP_RANKWIDTH_SINGLE_PRECISION_LONG_DOUBLE
              : QSOP_RANKWIDTH_SINGLE_PRECISION_F64;
      const uint32_t crossover = rw_strassen_crossover_set
                                     ? rw_strassen_crossover
                                     : rw_strassen_default_crossover(precision);
      const uint64_t decomposition_start = qsop_trace_begin(trace_ptr);
      if (rankwidth_decomposition_path != NULL) {
        FILE *decomposition_file = fopen(rankwidth_decomposition_path, "r");
        if (decomposition_file == NULL) {
          fprintf(stderr, "error: %s: %s\n", rankwidth_decomposition_path, strerror(errno));
          qsop_free(qsop);
          if (jsonl_file != NULL) {
            fclose(jsonl_file);
          }
          return 1;
        }
        ok = qsop_rankwidth_decomposition_parse_file(decomposition_file,
                                                     rankwidth_decomposition_path, qsop->nvars,
                                                     &single_mode_decomposition, &error);
        fclose(decomposition_file);
      } else {
        const qsop_rankwidth_decomposition_options_t decomposition_options = {
            .kernel = rw_single_kernel,
            .precision = precision,
            .best_search = rw_best_search,
            .even_target_mode = (fourier_target_mode % 2U) == 0U,
            .memory_budget_bytes = rw_memory_budget_bytes,
            .oum_k = rankwidth_oum_k,
            .oum_max_k = rankwidth_oum_max_k,
            .oum_trace = trace_ptr,
            .exact_max_vars = rw_exact_max_vars,
            .strassen_crossover = crossover,
            .strassen_crossover_set = true,
        };
        if (rankwidth_generator_set) {
          ok = qsop_rankwidth_decomposition_generate_options(qsop, rankwidth_generator,
                                                             &decomposition_options,
                                                             &single_mode_decomposition, &error);
        } else {
          bool used_best;
          ok = rw_decomposition_generate_single_default(
              qsop, &decomposition_options, &single_mode_decomposition, &used_best, &error);
          rankwidth_decomposition_label = used_best ? "best" : "left-deep";
        }
      }
      qsop_trace_emit_elapsed(trace_ptr, "rankwidth.decomposition_generation", 0, qsop->nvars,
                              decomposition_start);
      if (!ok) {
        print_error(&error, rankwidth_decomposition_path != NULL ? rankwidth_decomposition_path
                                                                 : diagnostic_path);
        qsop_free(qsop);
        if (jsonl_file != NULL) {
          fclose(jsonl_file);
        }
        return 1;
      }
      if (rankwidth_dump_path != NULL) {
        ok = dump_rankwidth_decomposition(rankwidth_dump_path, single_mode_decomposition);
        if (!ok || rankwidth_dump_only) {
          if (ok && single_mode_decomposition->single_score_cached) {
            const qsop_rankwidth_decomposition_t *d = single_mode_decomposition;
            qsop_trace_emit(trace_ptr, "rankwidth.cutrank_width_probe", 0,
                            d->cached_score.cutrank_width, 0);
            qsop_trace_emit(trace_ptr, "rankwidth.single_predicted_join_ns", 0,
                            d->cached_single_predicted_join_ns, 0);
            qsop_trace_emit(trace_ptr, "rankwidth.single_predicted_peak_bytes", 0,
                            d->cached_score.single_peak_bytes, 0);
            qsop_trace_emit(trace_ptr, "rankwidth.planner_candidates", 0, d->planner_candidates, 0);
            qsop_trace_emit(trace_ptr, "rankwidth.planner_budget_ns", 0, d->planner_budget_ns, 0);
            qsop_trace_emit(trace_ptr, "rankwidth.planner_budget_exhaustions", 0,
                            d->planner_budget_exhaustions, 0);
          }
          qsop_rankwidth_decomposition_free(single_mode_decomposition);
          qsop_free(qsop);
          if (jsonl_file != NULL) {
            fclose(jsonl_file);
          }
          return ok ? 0 : 1;
        }
      }
      const qsop_rankwidth_single_mode_options_t rankwidth_single_options = {
          .kernel = rw_single_kernel,
          .materialize_join_max_pairs = rw_materialize_join_max_pairs,
          .memory_budget_bytes = rw_memory_budget_bytes,
          .qpf_max_terms = qpf_max_terms,
          .simd = simd,
          .strassen_crossover = crossover,
          .strassen_crossover_set = true,
      };
      if (single_mode_precision != SINGLE_MODE_PRECISION_LONG_DOUBLE) {
        ok = qsop_solve_rankwidth_single_mode_f64_options(
            qsop, single_mode_decomposition, max_vars, fourier_target_mode,
            &rankwidth_single_options, &amplitude, &amp_stats, trace_ptr, &error);
      } else {
        ok = qsop_solve_rankwidth_single_mode_options(
            qsop, single_mode_decomposition, max_vars, fourier_target_mode,
            &rankwidth_single_options, &amplitude, &amp_stats, trace_ptr, &error);
      }
    } else if (backend == SOLVE_BACKEND_BRANCH && auto_direct_treewidth_single) {
      /* AUTO takes the f64 tables. Long double used to be the safe default because the raw
       * amplitude overflowed a double past ~1024 variables; the DP now carries a binary exponent,
       * so double has all the range it needs -- and it is the only precision with SIMD kernels,
       * at half the table memory. */
      if (single_mode_precision != SINGLE_MODE_PRECISION_LONG_DOUBLE) {
        ok = qsop_solve_treewidth_precomputed_order_single_mode_f64(
            qsop, BRANCH_AUTO_SINGLE_FOURIER_MAX_WIDTH + 1U, auto_treewidth_order,
            auto_treewidth_order_width, fourier_target_mode, simd, &amplitude, &amp_stats,
            trace_ptr, &error);
      } else {
        ok = qsop_solve_treewidth_precomputed_order_single_mode(
            qsop, BRANCH_AUTO_SINGLE_FOURIER_MAX_WIDTH + 1U, auto_treewidth_order,
            auto_treewidth_order_width, fourier_target_mode, &amplitude, &amp_stats, trace_ptr,
            &error);
      }
      if (ok) {
        amp_stats.treewidth_delegations = 1;
      }
    } else if (backend == SOLVE_BACKEND_BRANCH) {
      const qsop_branch_single_mode_options_t branch_single_mode_options = {
          .rw_source = branch_rw_source,
          .policy = branch_policy,
          .heuristic = branch_heuristic,
          .fallback = branch_single_fallback,
          .precision = branch_single_precision,
          .kernel = branch_single_kernel,
          .propagate = branch_single_propagate,
          .shadow_mode = branch_shadow_mode,
          .simd = simd,
          .max_search_nodes = branch_single_max_search_nodes,
          .max_fallback_vars = branch_single_max_fallback_vars,
          .treewidth_delegate_max_dp_work = branch_single_max_dp_work,
          .cutset_treewidth_delegate_max_dp_work = branch_single_cutset_max_dp_work,
          .treewidth_delegate_max_width = branch_single_delegate_max_width,
          .treewidth_delegate_max_memory_mib = branch_single_delegate_max_memory_mib,
          .qpf_max_terms = qpf_max_terms,
          .cache_budget_mib = branch_single_cache_budget_mib,
          .cache_min_vars = branch_single_cache_min_vars,
          .materialized_reduction = branch_single_materialized_reduction,
          .diagnose_conditioning = branch_single_diagnose_conditioning,
          .max_cutset_depth = branch_single_cutset_depth,
          .lookahead_candidates = branch_single_lookahead_candidates,
          .max_conditioning_nodes = branch_single_max_conditioning_nodes,
          .delegate_reprobe_interval = branch_single_delegate_reprobe_interval,
          .max_stagnant_levels = branch_single_max_stagnant_levels,
          .sink = sink_ptr,
          .trace = trace_ptr,
      };
      ok = qsop_solve_branch_single_mode(qsop, max_vars, fourier_target_mode,
                                         &branch_single_mode_options, &amplitude, &amp_stats,
                                         &error);
    } else if (single_mode_precision != SINGLE_MODE_PRECISION_LONG_DOUBLE) {
      ok =
          qsop_solve_treewidth_single_mode_f64(qsop, max_vars, treewidth_order, fourier_target_mode,
                                               simd, &amplitude, &amp_stats, trace_ptr, &error);
    } else {
      ok = qsop_solve_treewidth_single_mode(qsop, max_vars, treewidth_order, fourier_target_mode,
                                            &amplitude, &amp_stats, trace_ptr, &error);
    }
    free(auto_treewidth_order);
    exact_fallback_stats_t fallback = {0};
    if (ok && exact_fallback_enabled && !amplitude_is_exact_zero(&amplitude) &&
        !qsop_amplitude_certificate_excludes_zero(&amplitude, qsop->norm_h)) {
      if (measure_fallback) {
        fallback.floating_ns = fallback_elapsed_ns(floating_start);
        long double re, im;
        bool exact;
        fallback.floating_radius =
            qsop_amplitude_normalized(&amplitude, qsop->norm_h, &re, &im)
                ? amplitude_output_radius(&amplitude, qsop->norm_h, re, im, &exact)
                : amplitude.numeric_error_bound;
      }
      const uint64_t exact_start =
          measure_fallback && count_error.message[0] == '\0' ? fallback_now_ns() : 0;
      fallback.status = "refused";
      if (count_error.message[0] != '\0') {
        fallback.error = count_error;
      } else if (branch_auto_count_vector_too_large(qsop)) {
        qsop_set_error(&fallback.error, "count vector exceeds the auto memory limit");
      } else if (!rankwidth_auto &&
                 (branch_single_delegate_max_memory_mib || rw_memory_budget_bytes ||
                  branch_single_cache_budget_mib || branch_single_delegate_max_width ||
                  branch_single_max_fallback_vars || branch_single_max_dp_work ||
                  branch_single_cutset_max_dp_work || branch_single_max_search_nodes ||
                  branch_single_max_conditioning_nodes)) {
        qsop_set_error(&fallback.error, "exact retry cannot enforce the requested solve budget");
      } else {
        fallback.work_budget = exact_retry_work_budget(qsop, &amp_stats);
        qsop_work_budget_t budget = {.left = fallback.work_budget};
        qsop_solve_stats_t exact_stats = {0};
        qsop_amplitude_t exact_amplitude = {0};
        const uint64_t scan_work = qsop_cost_exact_retry_scan_work(qsop);
        const bool counted =
            rankwidth_auto
                ? rw_solve_with_decomposition_score(
                      qsop, single_mode_decomposition, count_max_vars,
                      QSOP_RANKWIDTH_SOLVE_COUNT_TABLE,
                      &(qsop_rankwidth_solve_options_t){.join_strategy = rw_join_strategy,
                                                        .materialize_join_max_pairs =
                                                            rw_materialize_join_max_pairs},
                      NULL, &result, &exact_stats, trace_ptr, &budget, rw_memory_budget_bytes,
                      &fallback.error)
                : qsop_solve_branch_bounded(qsop, count_max_vars, &count_options, &result,
                                            &exact_stats, auto_treewidth_dp_work, &budget,
                                            &fallback.error);
        if (counted &&
            qsop_charge_work(&budget, qsop_cost_exact_retry_conversion_work(qsop->r, scan_work)) &&
            result_to_amplitude(result, fourier_target_mode, &exact_amplitude, &fallback.error)) {
          if (amplitude_is_exact_zero(&exact_amplitude) ||
              qsop_amplitude_certificate_excludes_zero(&exact_amplitude, result->norm_h)) {
            fallback.status = "solved";
          } else if (result_cyclotomic_zero(result, fourier_target_mode, &budget, scan_work)) {
            exact_amplitude = (qsop_amplitude_t){0};
            fallback.status = "solved";
          } else if (!budget.exhausted) {
            fallback.status = "uncertified";
            qsop_set_error(&fallback.error, "converted exact counts did not certify the amplitude");
          }
        } else if (!budget.exhausted && !(fallback.error.refusal & QSOP_REFUSAL_AUTO)) {
          fallback.status = "failed";
        }
        fallback.work_charged = fallback.work_budget - budget.left;
        if (budget.exhausted && fallback.error.message[0] == '\0') {
          qsop_set_error(&fallback.error, "exact retry exhausted its work budget");
        }
        if (strcmp(fallback.status, "solved") == 0) {
          amplitude = exact_amplitude;
          amp_stats = exact_stats;
        } else {
          qsop_result_free(result);
          result = NULL;
        }
      }
      if (exact_start != 0) {
        fallback.exact_ns = fallback_elapsed_ns(exact_start);
      }
      if (trace_ptr != NULL) {
        write_exact_fallback_trace(trace_ptr, &fallback);
      }
    }
    qsop_rankwidth_decomposition_free(single_mode_decomposition);
    amp_stats.simd_kernel = (uint32_t)simd_kernel_from_vtable(simd);
    amp_stats.bitset_kernel = (uint32_t)simd_kernel_from_vtable(simd);
    if (single_mode_precision_set) {
      amp_stats.single_mode_precision = (uint32_t)single_mode_precision;
    }
    if (!ok && amp_stats.termination_reason == QSOP_SOLVE_TERMINATION_NONE) {
      amp_stats.termination_reason = QSOP_SOLVE_TERMINATION_OTHER_ERROR;
    }
    write_run_summary_jsonl(jsonl_file, sink.instance, ok, &amp_stats, &error, &fallback);
    /* The amplitude is normalized against norm_h below, after the instance is gone. */
    const uint64_t amplitude_norm_h = qsop->norm_h;
    qsop_free(qsop);
    if (jsonl_file != NULL) {
      fclose(jsonl_file);
    }
    if (!ok) {
      print_error(&error, diagnostic_path);
      return 1;
    }
    ok = write_amplitude_output(stdout, solve_mode_auto ? "auto" : "single-fourier",
                                result != NULL ? "count-table" : "single-fourier",
                                fourier_target_mode, &amplitude, amplitude_norm_h, &error);
    if (ok && format == SOLVE_FORMAT_STATS) {
      if (fallback.status != NULL) {
        write_exact_fallback_stats(stdout, &fallback);
      }
      ok = write_solver_stats(stdout, backend, &amp_stats, solve_mode, false, false, rankwidth_mode,
                              rankwidth_decomposition_label, treewidth_order, &error);
      if (ok && result != NULL && include_result) {
        ok = write_result_stats(stdout, result, &error);
      }
      if (ok && result != NULL && include_probability) {
        ok = write_amplitude_probability(stdout, &amplitude, amplitude_norm_h, &error);
      }
    }
    qsop_result_free(result);
    if (!ok) {
      print_error(&error, "<stdout>");
      return 1;
    }
    return 0;
  }

  if (!result_ready) {
    if (backend == SOLVE_BACKEND_QPF) {
      ok = qsop_solve_qpf(qsop, qpf_max_terms, &result, &solve_stats, &error);
    } else if (backend == SOLVE_BACKEND_BRANCH) {
      ok = qsop_solve_branch(qsop, max_vars,
                             &(qsop_branch_solve_options_t){
                                 .heuristic = branch_heuristic,
                                 .rw_source = branch_rw_source,
                                 .mode = solve_mode,
                                 .policy = branch_policy,
                                 .qpf_max_terms = qpf_max_terms,
                                 .sink = sink_ptr,
                                 .trace = trace_ptr,
                             },
                             &result, &solve_stats, &error);
    } else if (backend == SOLVE_BACKEND_RANKWIDTH) {
      const uint64_t decomposition_start = qsop_trace_begin(trace_ptr);
      uint64_t forecast_bytes = 0U;
      rw_decomposition_score_t count_score = {0};
      const bool count_best =
          rankwidth_mode == QSOP_RANKWIDTH_SOLVE_COUNT_TABLE && qsop->nedges != 0 &&
          qsop->nvars <= max_vars && qsop->r <= UINT32_MAX &&
          rankwidth_decomposition_path == NULL &&
          (!rankwidth_generator_set || rankwidth_generator == QSOP_RANKWIDTH_GENERATOR_BEST);
      const qsop_rankwidth_solve_options_t rankwidth_options = {
          .join_strategy = rw_join_strategy,
          .materialize_join_max_pairs = rw_materialize_join_max_pairs,
          .fourier_kernel = rw_fourier_kernel,
          .qpf_max_terms = qpf_max_terms,
      };
      if (rankwidth_decomposition_path != NULL) {
        FILE *decomposition_file = fopen(rankwidth_decomposition_path, "r");
        if (decomposition_file == NULL) {
          fprintf(stderr, "error: %s: %s\n", rankwidth_decomposition_path, strerror(errno));
          qsop_free(qsop);
          if (jsonl_file != NULL) {
            fclose(jsonl_file);
          }
          return 1;
        }
        ok = qsop_rankwidth_decomposition_parse_file(decomposition_file,
                                                     rankwidth_decomposition_path, qsop->nvars,
                                                     &rankwidth_decomposition, &error);
        fclose(decomposition_file);
        if (!ok) {
          print_error(&error, rankwidth_decomposition_path);
          qsop_free(qsop);
          if (jsonl_file != NULL) {
            fclose(jsonl_file);
          }
          return 1;
        }
      } else if (count_best) {
        ok = rw_decomposition_generate_count_best(qsop, &rankwidth_options, trace_ptr,
                                                  &rankwidth_decomposition, &count_score, &error);
        rankwidth_decomposition_label = "best";
      } else if (rankwidth_generator == QSOP_RANKWIDTH_GENERATOR_OUM) {
        ok = qsop_rankwidth_decomposition_generate_options(
            qsop, rankwidth_generator,
            &(qsop_rankwidth_decomposition_options_t){.oum_k = rankwidth_oum_k,
                                                      .oum_max_k = rankwidth_oum_max_k,
                                                      .oum_trace = trace_ptr,
                                                      .oum_legacy_score = true},
            &rankwidth_decomposition, &error);
      } else if (rankwidth_generator == QSOP_RANKWIDTH_GENERATOR_EXACT) {
        const qsop_rankwidth_decomposition_options_t decomposition_options = {
            .memory_budget_bytes = rw_memory_budget_bytes,
            .exact_max_vars = rw_exact_max_vars,
        };
        ok = rw_decomposition_generate_exact(qsop, &decomposition_options, false, &forecast_bytes,
                                             &rankwidth_decomposition, &error);
      } else {
        ok = qsop_rankwidth_decomposition_generate(qsop, rankwidth_generator,
                                                   &rankwidth_decomposition, &error);
      }
      uint32_t width = 0;
      const bool trace_dh_width = rankwidth_dump_only && trace_ptr != NULL &&
                                  rankwidth_generator == QSOP_RANKWIDTH_GENERATOR_DH;
      if (ok && trace_dh_width) {
        width = rw_decomposition_width_only(qsop, rankwidth_decomposition, &error);
        ok = width != UINT32_MAX;
      }
      qsop_trace_emit_elapsed(trace_ptr, "rankwidth.decomposition_generation", 0, qsop->nvars,
                              decomposition_start);
      if (ok && trace_dh_width) {
        qsop_trace_emit(trace_ptr, "rankwidth.cutrank_width_probe", 0, width, 0);
      }
      if (ok && rankwidth_dump_path != NULL) {
        ok = dump_rankwidth_decomposition(rankwidth_dump_path, rankwidth_decomposition);
        if (!ok || rankwidth_dump_only) {
          if (ok && rankwidth_generator == QSOP_RANKWIDTH_GENERATOR_EXACT) {
            qsop_trace_emit(trace_ptr, "rankwidth.cutrank_width_probe", 0,
                            rankwidth_decomposition->cached_score.cutrank_width, 0);
          }
          qsop_rankwidth_decomposition_free(rankwidth_decomposition);
          qsop_free(qsop);
          if (jsonl_file != NULL) {
            fclose(jsonl_file);
          }
          return ok ? 0 : 1;
        }
      }
      /* Check the solve forecast after generation has passed its own budget check. */
      if (ok && rw_memory_budget_bytes > 0) {
        uint64_t fe = count_score.table_forecast;
        qsop_error_t fe_err = {0};
        if (fe != 0U || qsop_rankwidth_decomposition_forecast(qsop, rankwidth_decomposition, &fe,
                                                              NULL, &fe_err)) {
          forecast_bytes = qsop_cost_count_table_bytes(qsop, fe);
        }
      }
      if ((ok || rankwidth_dump_path == NULL) && forecast_bytes > rw_memory_budget_bytes) {
        if (rw_memory_policy == RW_MEMORY_POLICY_HARD_ERROR) {
          if (ok) {
            qsop_rankwidth_refuse(
                &error, "rankwidth memory forecast %" PRIu64 " MiB exceeds budget %" PRIu64 " MiB",
                (uint64_t)(forecast_bytes / (1024ULL * 1024ULL)),
                (uint64_t)(rw_memory_budget_bytes / (1024ULL * 1024ULL)));
            ok = false;
          }
        } else if (rw_memory_policy == RW_MEMORY_POLICY_SKIP) {
          if (format == SOLVE_FORMAT_STATS) {
            fprintf(stdout, "backend: %s\n", backend_name(backend));
            fprintf(stdout, "status: memory-skip\n");
            fprintf(stdout, "rankwidth_memory_forecast_bytes: %" PRIu64 "\n", forecast_bytes);
            fprintf(stdout, "rankwidth_memory_budget_bytes: %" PRIu64 "\n", rw_memory_budget_bytes);
          } else {
            fprintf(stderr,
                    "rankwidth: memory-skip (forecast %" PRIu64 " bytes > budget %" PRIu64
                    " bytes)\n",
                    forecast_bytes, rw_memory_budget_bytes);
          }
          qsop_rankwidth_decomposition_free(rankwidth_decomposition);
          qsop_free(qsop);
          if (jsonl_file != NULL) {
            fclose(jsonl_file);
          }
          return 0;
        } else {
          qsop_rankwidth_decomposition_free(rankwidth_decomposition);
          rankwidth_decomposition = NULL;
          error = (qsop_error_t){0};
          ok = qsop_solve_treewidth_order_mode_trace_stats(qsop, max_vars, treewidth_order,
                                                           solve_mode, &result, &solve_stats,
                                                           trace_ptr, &error);
          goto rankwidth_done;
        }
      }
      if (ok) {
        ok = rw_solve_with_decomposition_score(
            qsop, rankwidth_decomposition, max_vars, rankwidth_mode, &rankwidth_options,
            count_best ? &count_score : NULL, &result, &solve_stats, trace_ptr, NULL, 0, &error);
      }
    rankwidth_done:;
    } else {
      ok = qsop_solve_treewidth_order_mode_trace_stats(qsop, max_vars, treewidth_order, solve_mode,
                                                       &result, &solve_stats, trace_ptr, &error);
    }
  }

  if (!ok && solve_stats.termination_reason == QSOP_SOLVE_TERMINATION_NONE) {
    solve_stats.termination_reason = QSOP_SOLVE_TERMINATION_OTHER_ERROR;
  }
  write_run_summary_jsonl(jsonl_file, sink.instance, ok, &solve_stats, &error, NULL);
  qsop_rankwidth_decomposition_free(rankwidth_decomposition);
  qsop_free(qsop);
  if (jsonl_file != NULL) {
    fclose(jsonl_file);
  }
  if (!ok) {
    print_error(&error, diagnostic_path);
    return 1;
  }

  if (format == SOLVE_FORMAT_AMPLITUDE) {
    qsop_amplitude_t amplitude = {0};
    ok = result_to_amplitude(result, fourier_target_mode, &amplitude, &error);
    if (ok) {
      ok = write_amplitude_output(stdout, solve_mode_auto ? "auto" : solve_mode_name(solve_mode),
                                  solve_mode_kernel_name(backend, solve_mode), fourier_target_mode,
                                  &amplitude, result->norm_h, &error);
    }
  } else if (format == SOLVE_FORMAT_RESIDUE_VECTOR) {
    ok = qsop_result_write_residue_vector(stdout, result, &error);
  } else {
    ok = write_solver_stats(stdout, backend, &solve_stats, solve_mode, solve_mode_set,
                            solve_mode_auto, rankwidth_mode, rankwidth_decomposition_label,
                            treewidth_order, &error);
    if (ok && backend == SOLVE_BACKEND_BRANCH && branch_heuristic_set) {
      printf("branch_heuristic: %s\n", branch_heuristic_name(branch_heuristic));
    }
    if (ok && include_result) {
      ok = write_result_stats(stdout, result, &error);
    }
    if (ok && include_probability) {
      ok = write_probability_stats(stdout, result, &error);
    }
  }
  qsop_result_free(result);
  if (!ok) {
    print_error(&error, "<stdout>");
    return 1;
  }

  return 0;
}
