#include "../../src/core/qsop_internal.h"
#include "dlx4sop/qpf.h"
#include "dlx4sop/qsop_solve.h"
#include "fuzz_qsop.h"

#include <math.h>
#include <stdlib.h>

enum { MAX_VARS = 6, MAX_MODULUS = 64 };

/* Reconstruct mode 1 from exact counts. The scalar operations track the rounding error
 * in this sum too. Order 2r is divisible by four for every QSOP modulus. */
static qsop_amplitude_t reference_amplitude(const qsop_instance_t *qsop) {
  qsop_result_t *result = NULL;
  if (!qsop_solve_branch(qsop, MAX_VARS, NULL, &result, NULL, NULL)) {
    abort();
  }
  qsop_qpf_scalar_t sum = {.backend = QSOP_QPF_SCALAR_COMPLEX, .order = 2U * result->r};
  for (uint32_t k = 0; k < result->r; k++) {
    if (result->counts[k] == 0) {
      continue;
    }
    qsop_qpf_scalar_t term = {
        .backend = sum.backend, .order = sum.order, .re = (long double)result->counts[k]};
    if (!qsop_qpf_scalar_mul_root(&term, 2U * k, NULL) || !qsop_qpf_scalar_add(&sum, &term, NULL)) {
      abort();
    }
  }
  qsop_result_free(result);
  return (qsop_amplitude_t){.re = ldexpl(sum.re, sum.scale_exp2),
                            .im = ldexpl(sum.im, sum.scale_exp2),
                            .numeric_error_bound = ldexpl(sum.numeric_error_bound, sum.scale_exp2)};
}

static void check_amplitude(qsop_amplitude_t reference, qsop_amplitude_t actual) {
  const long double re = ldexpl(actual.re, actual.scale_exp2);
  const long double im = ldexpl(actual.im, actual.scale_exp2);
  const long double bound = reference.numeric_error_bound + actual.numeric_error_bound;
  if (!isfinite(bound) || !(hypotl(re - reference.re, im - reference.im) <= bound)) {
    abort();
  }
}

bool fuzz_qsop_file(FILE *file) {
  qsop_instance_t *qsop = NULL;
  if (!qsop_parse_file_bounded(file, "<fuzz>", MAX_VARS, &qsop, NULL)) {
    return false;
  }
  const bool check = qsop->r <= MAX_MODULUS;
  if (check) {
    const qsop_amplitude_t reference = reference_amplitude(qsop);
    qsop_amplitude_t actual = {0};
    if (!qsop_solve_treewidth_single_mode(qsop, MAX_VARS, QSOP_TREEWIDTH_ORDER_MIN_FILL, 1, &actual,
                                          NULL, NULL, NULL)) {
      abort();
    }
    check_amplitude(reference, actual);

    qsop_rankwidth_decomposition_t *decomposition = NULL;
    if (!qsop_rankwidth_decomposition_generate(qsop, QSOP_RANKWIDTH_GENERATOR_BALANCED,
                                               &decomposition, NULL) ||
        !qsop_solve_rankwidth_single_mode(qsop, decomposition, MAX_VARS, 1, &actual, NULL, NULL,
                                          NULL)) {
      abort();
    }
    check_amplitude(reference, actual);
    qsop_rankwidth_decomposition_free(decomposition);
  }
  qsop_free(qsop);
  return check;
}
