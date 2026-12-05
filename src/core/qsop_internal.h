#ifndef DLX4SOP_QSOP_INTERNAL_H
#define DLX4SOP_QSOP_INTERNAL_H

/* Shared internal helpers duplicated verbatim (or near-verbatim) across the solver backends and
 * core translation units. Inline helpers give each including TU its own copy
 * of the code, same as before, but from one source location instead of N hand-kept ones. */

#include "dlx4sop/qsop.h"
#include "dlx4sop/qsop_solve.h"
#include "dlx4sop/residue.h"

#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>

struct qsop_qpf_scalar;
void qsop_qpf_scalar_set_zero(struct qsop_qpf_scalar *scalar);

struct qsop_amplitude;
/* E is an upper bound on the Euclidean error in raw Fourier-sum units. */
bool qsop_amplitude_certificate_excludes_zero(const struct qsop_amplitude *amp, uint64_t norm_h);

static inline bool qsop_disk_excludes_zero(long double magnitude, long double radius) {
  return isnormal(magnitude) && radius < magnitude * (1 - 64 * LDBL_EPSILON);
}

/* Add the cyclic product of two count rows to dst. */
bool qsop_treewidth_convolve_counts(uint32_t r, uint64_t modulus, uint64_t *restrict dst,
                                    const uint64_t *restrict left, const uint64_t *restrict right,
                                    qsop_error_t *error);
/* Write a shifted and scaled count row into zeroed dst, with shift < r. */
bool qsop_treewidth_multiply_monomial(uint32_t r, uint64_t modulus, uint64_t *restrict dst,
                                      const uint64_t *restrict left, uint32_t shift, uint64_t scale,
                                      qsop_error_t *error);

/* Round a positive radius outward on underflow or overflow. */
static inline long double qsop_scale_radius(long double radius, int exp) {
  const long double scaled = ldexpl(radius, exp);
  if (exp > 0 && scaled == LDBL_MAX && radius > ldexpl(LDBL_MAX, -exp)) {
    return INFINITY; /* Overflow can round toward zero. */
  }
  if (exp < 0 && radius > 0 && scaled < LDBL_MIN &&
      (scaled == 0 || (exp != INT_MIN && ldexpl(scaled, -exp) < radius))) {
    return nextafterl(scaled, INFINITY);
  }
  return scaled;
}

static inline long double qsop_radius_add(long double a, long double b) {
  return a && b ? nextafterl(a + b, INFINITY) : a + b;
}

/* With the larger addend first, s-a is exact (FastTwoSum). One outward ulp
 * also covers rounding the residual in a directed rounding mode. */
static inline long double qsop_rounded_sum(long double a, long double b, long double *radius) {
  const long double s = a + b;
  const long double residual = fabsl(a) >= fabsl(b) ? b - (s - a) : a - (s - b);
  if (residual != 0) {
    *radius = qsop_radius_add(*radius, nextafterl(fabsl(residual), INFINITY));
  }
  return s;
}

static inline long double qsop_scale_component(long double x, int shift, long double *radius) {
  const long double y = ldexpl(x, shift);
  if (x && shift < 0 && fabsl(y) <= LDBL_MIN && (shift == INT_MIN || ldexpl(y, -shift) != x)) {
    *radius = qsop_radius_add(*radius, LDBL_TRUE_MIN);
  }
  return y;
}

/* Reject headers above max_vars before allocating the per-variable arrays. */
bool qsop_parse_file_bounded(FILE *file, const char *path, uint32_t max_vars, qsop_instance_t **out,
                             qsop_error_t *error);

typedef struct qsop_work_budget {
  uint64_t left;
  bool exhausted;
} qsop_work_budget_t;

enum { QSOP_WORK_PER_NS = 4U };

bool qsop_solve_branch_bounded(const qsop_instance_t *qsop, uint32_t max_vars,
                               const qsop_branch_solve_options_t *options, qsop_result_t **out,
                               qsop_solve_stats_t *stats, uint64_t root_min_fill_dp_work,
                               qsop_work_budget_t *budget, qsop_error_t *error);

bool qsop_treewidth_order_alloc_bounded(const qsop_instance_t *qsop,
                                        qsop_treewidth_order_t order_policy, uint32_t **order_out,
                                        uint32_t *width_out, uint64_t *dp_work_out,
                                        qsop_work_budget_t *budget, qsop_error_t *error);

bool qsop_solve_treewidth_precomputed_order_bounded(
    const qsop_instance_t *qsop, uint32_t max_bag_vars, const uint32_t *order, uint32_t order_width,
    qsop_solve_mode_t mode, qsop_result_t **out, qsop_solve_stats_t *stats,
    qsop_solve_trace_t *trace, qsop_work_budget_t *budget, qsop_error_t *error);

static inline size_t qsop_crt_count_primes_required(uint32_t nvars) {
  return (size_t)nvars / 63U + 1U;
}

bool qsop_crt_find_primes_bounded(uint32_t nvars, uint64_t **out_primes, size_t *out_len,
                                  qsop_work_budget_t *budget, qsop_error_t *error);

static inline bool qsop_charge_work(qsop_work_budget_t *budget, uint64_t work) {
  if (budget == NULL) {
    return true;
  }
  if (budget->exhausted || work > budget->left) {
    budget->exhausted = true;
    return false;
  }
  budget->left -= work;
  return true;
}

bool qsop_crt_reconstruct_counts(qsop_result_t *result, const uint64_t *all_counts,
                                 const uint64_t *primes, size_t nprimes, uint64_t *residues,
                                 qsop_work_budget_t *budget, qsop_error_t *error);

bool qsop_prefix_cut_rank_bounded(uint32_t nvars, const uint32_t *edge_u, const uint32_t *edge_v,
                                  uint32_t nedges, uint32_t *out_rank, qsop_work_budget_t *budget,
                                  qsop_error_t *error);

/* On work exhaustion, returns true with a partial order. */
bool qsop_min_fill_order_bounded(const qsop_instance_t *qsop, qsop_work_budget_t *budget,
                                 uint32_t *order, qsop_error_t *error);

bool qsop_min_fill_eliminate_bounded(uint32_t nvars, const uint32_t *edge_u, const uint32_t *edge_v,
                                     uint32_t nedges, qsop_treewidth_order_t tie_break,
                                     uint32_t width_abort_threshold, uint32_t *order_out,
                                     uint32_t *width_out, uint64_t *fill_edges_out,
                                     uint64_t *dp_work_out, bool *width_capped_out,
                                     qsop_work_budget_t *budget, qsop_error_t *error);

struct qsop_stats;
bool qsop_compute_stats_with_order_bounded(const qsop_instance_t *qsop, struct qsop_stats *stats,
                                           uint32_t *order, qsop_work_budget_t *budget,
                                           qsop_error_t *error);

struct qsop_simd_vtable;
uint32_t qsop_gf2_rank_bitsets_bounded(uint64_t *rows, uint32_t nrows, uint32_t ncols, size_t words,
                                       const struct qsop_simd_vtable *simd,
                                       qsop_work_budget_t *budget);

static inline void qsop_set_refusal(qsop_error_t *error, qsop_refusal_t refusal, const char *fmt,
                                    ...) {
  if (error == NULL) {
    return;
  }

  error->refusal = refusal;
  error->path = NULL;
  error->line = 0;
  error->column = 0;

  va_list args;
  va_start(args, fmt);
  vsnprintf(error->message, sizeof(error->message), fmt, args);
  va_end(args);
}

#define qsop_set_error(error, ...) qsop_set_refusal(error, QSOP_REFUSAL_NONE, __VA_ARGS__)

#define qsop_refuse(error, ...) qsop_set_refusal(error, QSOP_REFUSAL_AUTO, __VA_ARGS__)
#define qsop_delegate_refuse(error, ...) qsop_set_refusal(error, QSOP_REFUSAL_DELEGATE, __VA_ARGS__)
#define qsop_rankwidth_refuse(error, ...)                                                          \
  qsop_set_refusal(error, QSOP_REFUSAL_RANKWIDTH, __VA_ARGS__)

static inline void qsop_add_saturating_u64(uint64_t *dst, uint64_t value) {
  if (dst == NULL) {
    return;
  }
  if (UINT64_MAX - *dst < value) {
    *dst = UINT64_MAX;
  } else {
    *dst += value;
  }
}

static inline uint64_t qsop_saturating_add_u64(uint64_t left, uint64_t right) {
  return UINT64_MAX - left < right ? UINT64_MAX : left + right;
}

static inline uint64_t qsop_saturating_mul_u64(uint64_t left, uint64_t right) {
  if (left != 0 && right > UINT64_MAX / left) {
    return UINT64_MAX;
  }
  return left * right;
}

static const long double QSOP_TWO_PI_L =
    6.283185307179586476925286766559005768394338798750211641949889L;

/* omega_r^{target_mode * k}, computed directly from a scalar angle: r never sizes an array in
 * this path, only a divisor here, so table cost is fully independent of r. */
static inline void qsop_root_of_unity_l(uint64_t r, uint32_t target_mode, uint64_t k,
                                        long double *re, long double *im) {
  const long double angle =
      QSOP_TWO_PI_L * (long double)target_mode * (long double)k / (long double)r;
  *re = cosl(angle);
  *im = sinl(angle);
}

static inline void qsop_root_of_unity_f64(uint64_t r, uint32_t target_mode, uint64_t k, double *re,
                                          double *im) {
  const double angle = (double)QSOP_TWO_PI_L * (double)target_mode * (double)k / (double)r;
  *re = cos(angle);
  *im = sin(angle);
}

/* Certify the phase actually used by the DP. Exact modular reduction gives the
 * nearest quarter turn and a residual angle |x| <= pi/4, even at large modes. */
static inline long double qsop_phase_error(uint64_t r, uint32_t mode, uint64_t k, long double re,
                                           long double im, long double eps) {
  if ((!mode || !k) && re == 1 && im == 0) {
    return 0;
  }
  const __uint128_t quarters = (__uint128_t)4 * qsop_mod_mul_u64(mode, k, r);
  unsigned q = (unsigned)(quarters / r);
  uint64_t rem = (uint64_t)(quarters % r);
  const bool negative = rem > r / 2;
  if (negative) {
    q++;
    rem = r - rem;
  }
  if (q & 1U) {
    const long double tmp = re;
    re = im;
    im = -tmp;
  }
  if (q & 2U) {
    re = -re;
    im = -im;
  }
  long double c = 1, s = 0, truncation = 0;
  if (rem) {
    const long double x = (negative ? -0.25L : 0.25L) * QSOP_TWO_PI_L * (long double)rem / r;
    /* Taylor's remainder after degree 32 is <= 1/33! < 1e-36.
     * Each term sees <= 64 rounded products/divisions, then <= 32 adds.
     * Sum of absolute terms < e, and the reduced angle costs <= 5 unit
     * roundoffs. 256 eps bounds both components, including early exit. */
    long double term = 1;
    for (unsigned j = 1; j <= 32; j++) {
      term *= x / j;
      long double signed_term = j & 2U ? -term : term;
      if (j & 1U) {
        s += signed_term;
      } else {
        c += signed_term;
      }
      if (fabsl(term) <= LDBL_EPSILON) {
        break;
      }
    }
    truncation = 1e-36L + 256 * LDBL_EPSILON;
  }
  const long double delta = fabsl(re - c) + fabsl(im - s);
  if (!rem && !delta) {
    return 0; /* Exact quarter turns also make the leaf add and root product exact. */
  }
  const long double error = delta + truncation + 8 * eps * (1 + fabsl(re) + fabsl(im));
  return isfinite(error) ? error * (1 + 8 * LDBL_EPSILON) : INFINITY;
}

#endif
