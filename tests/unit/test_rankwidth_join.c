/* rankwidth's complex64 single-Fourier join batches wide CSR/streaming rows through
 * complex_scale_f64 (see rw_complex64_execute_row in rankwidth.c): each row is stably
 * partitioned by sign flag and each partition gathered, scaled, and scattered back as a unit
 * instead of one branch-per-item scalar multiply. Getting the front/back partition bookkeeping
 * or the gather/scatter indices wrong is a silent wrong answer, and it only engages once a row
 * reaches the kernel's lane count -- below that it falls back to the untouched scalar loop.
 *
 * So: random instances solved four ways -- f64 with the CPU's native kernel forced through the
 * materialized (CSR) single-mode kernel, f64 forced onto the scalar vtable, and the untouched
 * long-double DP -- all against an exhaustive sum over every assignment. The generator mixes
 * sizes/densities/moduli so some joins stay narrow (scalar fallback) and others widen enough to
 * vectorize; the tally at the end fails if either regime, or both sign partitions, went
 * unexercised. */
#include "dlx4sop/qsop.h"
#include "dlx4sop/qsop_solve.h"
#include "dlx4sop/simd.h"

#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

#define MAX_VARS 18U

static uint64_t xorshift(uint64_t *state) {
  uint64_t x = *state;
  x ^= x << 13;
  x ^= x >> 7;
  x ^= x << 17;
  *state = x;
  return x;
}

static void exhaustive_amplitude(const qsop_instance_t *q, uint32_t target_mode, double *re_out,
                                 double *im_out) {
  const uint32_t r = (uint32_t)q->r;
  double total_re = 0.0;
  double total_im = 0.0;
  for (uint32_t mask = 0; mask < (1U << q->nvars); mask++) {
    uint64_t phase = q->constant % r;
    for (uint32_t v = 0; v < q->nvars; v++) {
      if ((mask >> v) & 1U) {
        phase = (phase + q->unary[v]) % r;
      }
    }
    for (uint32_t e = 0; e < q->nedges; e++) {
      if (((mask >> q->edge_u[e]) & 1U) && ((mask >> q->edge_v[e]) & 1U)) {
        phase = (phase + (r / 2U)) % r;
      }
    }
    const double angle =
        2.0 * 3.14159265358979323846 * (double)((phase * target_mode) % r) / (double)r;
    total_re += cos(angle);
    total_im += sin(angle);
  }
  *re_out = total_re;
  *im_out = total_im;
}

static qsop_instance_t *random_instance(uint64_t *seed, uint64_t r, uint32_t n, uint32_t density) {
  qsop_instance_t *q = calloc(1, sizeof(*q));
  if (q == NULL) {
    return NULL;
  }
  uint32_t eu[MAX_VARS * MAX_VARS];
  uint32_t ev[MAX_VARS * MAX_VARS];
  uint32_t m = 0;
  for (uint32_t a = 0; a < n; a++) {
    for (uint32_t b = a + 1U; b < n; b++) {
      if (xorshift(seed) % 100U < density) {
        eu[m] = a;
        ev[m] = b;
        m++;
      }
    }
  }
  q->r = r;
  q->nvars = n;
  q->nedges = m;
  q->norm_h = 2U * n;
  q->constant = xorshift(seed) % r;
  q->unary = malloc((n == 0U ? 1U : n) * sizeof(*q->unary));
  q->edge_u = malloc((m == 0U ? 1U : m) * sizeof(*q->edge_u));
  q->edge_v = malloc((m == 0U ? 1U : m) * sizeof(*q->edge_v));
  if (q->unary == NULL || q->edge_u == NULL || q->edge_v == NULL) {
    qsop_free(q);
    return NULL;
  }
  for (uint32_t v = 0; v < n; v++) {
    q->unary[v] = xorshift(seed) % r;
  }
  for (uint32_t i = 0; i < m; i++) {
    q->edge_u[i] = eu[i];
    q->edge_v[i] = ev[i];
  }
  return q;
}

static double raw(long double mantissa, int32_t exp) {
  return (double)ldexpl(mantissa, exp);
}

static bool agrees(const qsop_amplitude_t *amp, double want_re, double want_im) {
  const double got_re = raw(amp->re, amp->scale_exp2);
  const double got_im = raw(amp->im, amp->scale_exp2);
  const double tol = 1e-6 * (1.0 + fabs(want_re) + fabs(want_im));
  return fabs(got_re - want_re) <= tol && fabs(got_im - want_im) <= tol;
}

static bool check_bound(const qsop_instance_t *q, qsop_rankwidth_single_kernel_t kernel,
                        uint32_t mode, long double exact_re, long double exact_im) {
  qsop_error_t error = {0};
  qsop_rankwidth_decomposition_t *tree = NULL;
  const qsop_rankwidth_single_mode_options_t options = {
      .kernel = kernel, .simd = qsop_simd_resolve(QSOP_SIMD_KERNEL_AUTO)};
  bool ok =
      qsop_rankwidth_decomposition_generate(q, QSOP_RANKWIDTH_GENERATOR_BALANCED, &tree, &error);
  for (int wide = 0; ok && wide < 2; wide++) {
    qsop_amplitude_t amp;
    qsop_solve_stats_t stats = {0};
    ok = wide ? qsop_solve_rankwidth_single_mode_options(q, tree, 32, mode, &options, &amp, &stats,
                                                         NULL, &error)
              : qsop_solve_rankwidth_single_mode_f64_options(q, tree, 32, mode, &options, &amp,
                                                             &stats, NULL, &error);
    const int shifts[] = {0, 20, 30, -10};
    for (size_t i = 0; ok && i < sizeof(shifts) / sizeof(*shifts); i++) {
      const int shift = shifts[i];
      qsop_amplitude_t scaled = amp;
      qsop_amplitude_scale_pow2(&scaled, shift);
      const long double distance =
          hypotl(ldexpl(scaled.re, scaled.scale_exp2) - ldexpl(exact_re, shift),
                 ldexpl(scaled.im, scaled.scale_exp2) - ldexpl(exact_im, shift));
      ok = (stats.rankwidth_tripartite_join_events > 0) == (q->nedges > 0) &&
           distance <= scaled.numeric_error_bound && amp.numeric_error_bound < 1 &&
           scaled.numeric_error_bound == ldexpl(amp.numeric_error_bound, shift);
      if (!ok) {
        fprintf(stderr, "rankwidth bound at shift %d: error %Lg, bound %Lg, joins %" PRIu64 "\n",
                shift, distance, scaled.numeric_error_bound,
                stats.rankwidth_tripartite_join_events);
      }
    }
  }
  qsop_rankwidth_decomposition_free(tree);
  return ok;
}

static bool tripartite_bounds(void) {
  uint64_t unary[32] = {0};
  qsop_instance_t q = {.r = 4, .unary = unary, .constant = 1};
  for (uint32_t n = 0; n <= 32; n += 16) {
    q.nvars = n;
    if (!check_bound(&q, QSOP_RANKWIDTH_SINGLE_KERNEL_TRIPARTITE, 1, 0, ldexpl(1, (int)n))) {
      return false;
    }
  }
  /* Complementing every bit of an odd cycle flips the summand's sign. The
   * 25 isolated variables amplify any uncancelled roundoff by 2^25. */
  uint32_t cycle[] = {16, 29, 21, 12, 3, 31, 8, 16};
  q = (qsop_instance_t){
      .r = 8, .nvars = 32, .unary = unary, .nedges = 7, .edge_u = cycle, .edge_v = cycle + 1};
  if (!check_bound(&q, QSOP_RANKWIDTH_SINGLE_KERNEL_TRIPARTITE, 1, 0, 0)) {
    return false;
  }
  /* On this circulant 2176 assignments have sign +1, 1920 have sign -1.
   * The isolated variables contribute 2^20 and the constant phase contributes i. */
  uint32_t u[36], v[36], offsets[] = {1, 2, 5};
  for (uint32_t i = 0; i < 12; i++) {
    for (size_t j = 0; j < 3; j++) {
      u[3 * i + j] = i;
      v[3 * i + j] = (i + offsets[j]) % 12;
    }
  }
  q.edge_u = u;
  q.edge_v = v;
  q.nedges = 36;
  if (!check_bound(&q, QSOP_RANKWIDTH_SINGLE_KERNEL_AUTO, 1, 0x1p28L, 0)) {
    return false;
  }
  q.constant = 2;
  if (!check_bound(&q, QSOP_RANKWIDTH_SINGLE_KERNEL_AUTO, 1, 0, 0x1p28L)) {
    return false;
  }
  /* Summing over vertex 1 kills the term with vertex 0 set, for any unary
   * phase on 0. The large mode makes the computed quarter turn visibly inexact. */
  q.r = UINT64_C(4000000000);
  q.nvars = 2;
  q.nedges = 1;
  q.constant = 3 * q.r / 4;
  unary[0] = q.r / 9;
  return check_bound(&q, QSOP_RANKWIDTH_SINGLE_KERNEL_TRIPARTITE, (uint32_t)q.r - 1, 0, 2);
}

int main(void) {
  if (!tripartite_bounds()) {
    return 1;
  }
  static const uint64_t moduli[] = {2, 4, 8, 16};
  static const uint32_t densities[] = {30, 55, 75, 95};
  static const qsop_rankwidth_generator_t generators[] = {
      QSOP_RANKWIDTH_GENERATOR_BALANCED,
      QSOP_RANKWIDTH_GENERATOR_MIN_FILL,
  };
  const qsop_simd_vtable_t *native = qsop_simd_resolve(QSOP_SIMD_KERNEL_AUTO);
  const qsop_simd_vtable_t *scalar = qsop_simd_scalar_vtable();
  uint64_t seed = UINT64_C(0x51A7E5C0FFEEBEEF);
  uint32_t trials = 0;
  uint64_t total_vectorized_ops = 0;
  uint64_t total_scalar_fallback_ops = 0;
  uint64_t twist_events_even = 0;
  uint64_t twist_events_odd = 0;
  uint64_t auto_twist_events = 0;

  for (uint32_t trial = 0; trial < 320U; trial++) {
    const uint64_t r = moduli[xorshift(&seed) % 4U];
    const uint32_t n = 6U + (uint32_t)(xorshift(&seed) % (MAX_VARS - 5U));
    const uint32_t density = densities[xorshift(&seed) % 4U];
    const qsop_rankwidth_generator_t generator = generators[xorshift(&seed) % 2U];
    const uint32_t target_mode = 1U + (uint32_t)(xorshift(&seed) % 2U);
    if (target_mode >= r) {
      continue;
    }

    qsop_instance_t *q = random_instance(&seed, r, n, density);
    if (q == NULL) {
      fprintf(stderr, "allocation failed\n");
      return 1;
    }

    qsop_rankwidth_decomposition_t *decomposition = NULL;
    qsop_error_t error = {0};
    if (!qsop_rankwidth_decomposition_generate(q, generator, &decomposition, &error)) {
      fprintf(stderr, "trial %" PRIu32 ": decomposition failed: %s\n", trial, error.message);
      qsop_free(q);
      return 1;
    }
    trials++;

    double want_re = 0.0;
    double want_im = 0.0;
    exhaustive_amplitude(q, target_mode, &want_re, &want_im);

    const qsop_rankwidth_single_mode_options_t native_options = {
        .kernel = QSOP_RANKWIDTH_SINGLE_KERNEL_MATERIALIZED, .simd = native};
    const qsop_rankwidth_single_mode_options_t scalar_options = {
        .kernel = QSOP_RANKWIDTH_SINGLE_KERNEL_MATERIALIZED, .simd = scalar};

    /* The twist kernel replaces the pairwise scan with Walsh-Hadamard transforms, so it is
     * checked on the same instances: even modes exercise the untwisted (c = 0) convolution and
     * odd modes the twisted kernel. */
    const qsop_rankwidth_single_mode_options_t twist_options = {
        .kernel = QSOP_RANKWIDTH_SINGLE_KERNEL_TWIST};
    const qsop_rankwidth_single_mode_options_t tripartite_options = {
        .kernel = QSOP_RANKWIDTH_SINGLE_KERNEL_TRIPARTITE};
    const qsop_rankwidth_single_mode_options_t pairwise_options = {
        .kernel = QSOP_RANKWIDTH_SINGLE_KERNEL_PAIRWISE, .simd = native};
    const qsop_rankwidth_single_mode_options_t auto_options = {
        .kernel = QSOP_RANKWIDTH_SINGLE_KERNEL_AUTO, .simd = native};

    qsop_amplitude_t native_amp = {0};
    qsop_amplitude_t scalar_amp = {0};
    qsop_amplitude_t wide_amp = {0};
    qsop_amplitude_t twist_amp = {0};
    qsop_amplitude_t tripartite_amp = {0}, tripartite64_amp = {0};
    qsop_amplitude_t pairwise_amp = {0};
    qsop_amplitude_t auto_amp = {0};
    qsop_solve_stats_t native_stats = {0};
    qsop_solve_stats_t scalar_stats = {0};
    qsop_solve_stats_t twist_stats = {0};
    qsop_solve_stats_t pairwise_stats = {0};
    qsop_solve_stats_t auto_stats = {0};
    const bool ok =
        qsop_solve_rankwidth_single_mode_f64_options(q, decomposition, MAX_VARS + 1U, target_mode,
                                                     &native_options, &native_amp, &native_stats,
                                                     NULL, &error) &&
        qsop_solve_rankwidth_single_mode_f64_options(q, decomposition, MAX_VARS + 1U, target_mode,
                                                     &scalar_options, &scalar_amp, &scalar_stats,
                                                     NULL, &error) &&
        qsop_solve_rankwidth_single_mode(q, decomposition, MAX_VARS + 1U, target_mode, &wide_amp,
                                         NULL, NULL, &error) &&
        qsop_solve_rankwidth_single_mode_options(q, decomposition, MAX_VARS + 1U, target_mode,
                                                 &twist_options, &twist_amp, &twist_stats, NULL,
                                                 &error) &&
        qsop_solve_rankwidth_single_mode_options(q, decomposition, MAX_VARS + 1U, target_mode,
                                                 &tripartite_options, &tripartite_amp, NULL, NULL,
                                                 &error) &&
        qsop_solve_rankwidth_single_mode_f64_options(q, decomposition, MAX_VARS + 1U, target_mode,
                                                     &tripartite_options, &tripartite64_amp, NULL,
                                                     NULL, &error) &&
        qsop_solve_rankwidth_single_mode_f64_options(q, decomposition, MAX_VARS + 1U, target_mode,
                                                     &pairwise_options, &pairwise_amp,
                                                     &pairwise_stats, NULL, &error) &&
        qsop_solve_rankwidth_single_mode_f64_options(q, decomposition, MAX_VARS + 1U, target_mode,
                                                     &auto_options, &auto_amp, &auto_stats, NULL,
                                                     &error);
    if (!ok) {
      fprintf(stderr, "trial %" PRIu32 ": solve failed: %s\n", trial, error.message);
      qsop_rankwidth_decomposition_free(decomposition);
      qsop_free(q);
      return 1;
    }

    total_vectorized_ops += native_stats.simd_vectorized_ops;
    total_scalar_fallback_ops += native_stats.simd_scalar_fallback_ops;
    if ((target_mode % 2U) == 0U) {
      twist_events_even += twist_stats.rankwidth_twist_join_events;
    } else {
      twist_events_odd += twist_stats.rankwidth_twist_join_events;
    }
    auto_twist_events += auto_stats.rankwidth_twist_join_events;
    if (pairwise_stats.rankwidth_twist_join_events != 0U) {
      fprintf(stderr, "trial %" PRIu32 ": pairwise policy selected a twist join\n", trial);
      qsop_rankwidth_decomposition_free(decomposition);
      qsop_free(q);
      return 1;
    }
    /* Forcing the scalar vtable must never take the vectorized branch. */
    if (scalar_stats.simd_vectorized_ops != 0) {
      fprintf(stderr, "trial %" PRIu32 ": scalar vtable reported %" PRIu64 " vectorized ops\n",
              trial, scalar_stats.simd_vectorized_ops);
      qsop_rankwidth_decomposition_free(decomposition);
      qsop_free(q);
      return 1;
    }

    const struct {
      const char *label;
      const qsop_amplitude_t *amp;
    } cases[] = {{"f64/native", &native_amp},
                 {"f64/scalar", &scalar_amp},
                 {"long-double", &wide_amp},
                 {"long-double/twist", &twist_amp},
                 {"f64/pairwise", &pairwise_amp},
                 {"f64/auto", &auto_amp},
                 {"long-double/tripartite", &tripartite_amp},
                 {"f64/tripartite", &tripartite64_amp}};
    for (size_t i = 0; i < sizeof(cases) / sizeof(*cases); i++) {
      if (!agrees(cases[i].amp, want_re, want_im)) {
        fprintf(stderr,
                "trial %" PRIu32 " (r=%" PRIu64 " n=%" PRIu32 " density=%" PRIu32 " mode=%" PRIu32
                ") [%s]: got (%.9g,%.9g), exhaustive says (%.9g,%.9g)\n",
                trial, r, n, density, target_mode, cases[i].label,
                raw(cases[i].amp->re, cases[i].amp->scale_exp2),
                raw(cases[i].amp->im, cases[i].amp->scale_exp2), want_re, want_im);
        qsop_rankwidth_decomposition_free(decomposition);
        qsop_free(q);
        return 1;
      }
    }
    qsop_rankwidth_decomposition_free(decomposition);
    qsop_free(q);
  }

  /* A row only vectorizes once it reaches the kernel's lane count, and the scalar fallback path
   * only exercises on narrow rows -- without this check the whole run could silently pass on
   * just one of the two regimes. The coverage build (-Dsimd=scalar) has no real SIMD kernel
   * compiled in at all, so native == scalar there and vectorized_ops is legitimately always 0;
   * only require it on a build that actually has something to vectorize with. */
  const bool native_is_scalar = native == scalar;
  if (trials < 100U || total_scalar_fallback_ops == 0 ||
      (!native_is_scalar && total_vectorized_ops == 0)) {
    fprintf(stderr,
            "generator too tame: %" PRIu32 " trials, %" PRIu64 " vectorized ops, %" PRIu64
            " scalar-fallback ops\n",
            trials, total_vectorized_ops, total_scalar_fallback_ops);
    return 1;
  }
  /* Both twist regimes must have run: odd modes carry the sign kernel and exercise the twist
   * axis, even modes reduce to a pure XOR convolution. A run that silently took neither would
   * still agree with the oracle, so require both explicitly. */
  if (twist_events_even == 0 || twist_events_odd == 0) {
    fprintf(stderr,
            "twist kernel underexercised: %" PRIu64 " even-mode joins, %" PRIu64
            " odd-mode joins\n",
            twist_events_even, twist_events_odd);
    return 1;
  }
  if (auto_twist_events == 0U) {
    fputs("AUTO never selected a twist join\n", stderr);
    return 1;
  }

  fprintf(stderr,
          "rankwidth join tests passed (%" PRIu32 " instances, %" PRIu64 " vectorized ops, %" PRIu64
          " scalar-fallback ops, %" PRIu64 "/%" PRIu64 " even/odd forced twist joins, %" PRIu64
          " AUTO twist joins, kernel %s)\n",
          trials, total_vectorized_ops, total_scalar_fallback_ops, twist_events_even,
          twist_events_odd, auto_twist_events, qsop_simd_kernel_name(native));
  return 0;
}
