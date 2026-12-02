#include "../../src/solve/rankwidth_internal.h"
#include "../../src/solve/rankwidth_tripartite.h"
#include "dlx4sop/bitset.h"
#include "dlx4sop/simd.h"

#include <complex.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* A phase gate on the first input gives |000> + i|111>. Its transpose is S. */
static int phase_test(void) {
  rw_tripartite_gate_t gate = {.party = 0, .kind = RW_TRI_S, .q = 0};
  rw_tripartite_t plan = {.dim = {1, 1, 1}, .g = 1, .gamma_re = 1, .gates = &gate, .ngates = 1};
  double ar[] = {1, 1}, ai[] = {0, 0}, br[] = {1, 1}, bi[] = {0, 0}, cr[2], ci[2];
  uint64_t vectorized_ops = 0;
  rw_tripartite_contract_f64(&plan, ar, ai, br, bi, cr, ci, NULL, NULL, NULL, &vectorized_ops);
  if (cr[0] != 1 || ci[0] != 0 || cr[1] != 0 || ci[1] != 1) {
    fputs("S on GHZ input should give (1,i)\n", stderr);
    return 1;
  }
  return 0;
}

static uint64_t project(const uint64_t *columns, uint32_t dim, unsigned x) {
  uint64_t sum = 0;
  for (uint32_t j = 0; j < dim; j++) {
    if (x & (1U << j)) {
      sum ^= columns[j];
    }
  }
  return sum;
}

static int check_join(uint32_t a, uint32_t b, uint32_t c, const uint64_t *p, const uint64_t *q,
                      const uint64_t *brows, const uint32_t *profile) {
  rw_tripartite_t plan = {0};
  qsop_error_t error = {0};
  if (!rw_tripartite_compile(a, b, c, p, q, brows, &plan, &error)) {
    fprintf(stderr, "tripartite compile failed: %s\n", error.message);
    return 1;
  }
  const rw_tripartite_profile_t forecast = rw_tripartite_profile(a, b, c, p, q, brows);
  if (forecast.p_ab != plan.p_ab || forecast.p_ac != plan.p_ac || forecast.p_bc != plan.p_bc ||
      forecast.g != plan.g || forecast.r_a != plan.p_ab + plan.p_ac + plan.g ||
      forecast.r_b != plan.p_ab + plan.p_bc + plan.g ||
      forecast.r_c != plan.p_ac + plan.p_bc + plan.g) {
    fputs("forecast disagrees with compiled EPR/GHZ counts\n", stderr);
    rw_tripartite_free(&plan);
    return 1;
  }
  if (profile && (plan.p_ab != profile[0] || plan.p_ac != profile[1] || plan.p_bc != profile[2] ||
                  plan.g != profile[3])) {
    fprintf(stderr, "unexpected profile (%u,%u,%u,%u)\n", plan.p_ab, plan.p_ac, plan.p_bc, plan.g);
    rw_tripartite_free(&plan);
    return 1;
  }
  enum { max_entries = 1U << 10 };
  double ar[max_entries], ai[max_entries], br[max_entries], bi[max_entries];
  double cr[max_entries], ci[max_entries];
  double complex expected[max_entries] = {0};
  for (unsigned u = 0; u < (1U << a); u++) {
    ar[u] = (rand() % 9) - 4;
    ai[u] = (rand() % 9) - 4;
  }
  for (unsigned v = 0; v < (1U << b); v++) {
    br[v] = (rand() % 9) - 4;
    bi[v] = (rand() % 9) - 4;
  }
  for (unsigned u = 0; u < (1U << a); u++) {
    const uint64_t pu = project(p, a, u);
    const uint64_t bu = project(brows, a, u);
    for (unsigned v = 0; v < (1U << b); v++) {
      const uint64_t w = pu ^ project(q, b, v);
      const int sign = (qsop_popcount_u64(bu & v) & 1U) ? -1 : 1;
      expected[w] += sign * CMPLX(ar[u], ai[u]) * CMPLX(br[v], bi[v]);
    }
  }
  const qsop_simd_vtable_t *simd = qsop_simd_resolve(QSOP_SIMD_KERNEL_AUTO);
  uint64_t vectorized_ops = 0;
  rw_tripartite_contract_f64(&plan, ar, ai, br, bi, cr, ci, NULL, NULL, simd, &vectorized_ops);
  uint64_t expected_vectorized = 0;
  if (FLT_EVAL_METHOD == 0 && simd != qsop_simd_scalar_vtable()) {
    if (((size_t)1 << plan.p_bc) >= simd->min_lanes) {
      expected_vectorized += UINT64_C(1) << (plan.p_ab + plan.p_ac + plan.p_bc + plan.g);
    }
    for (size_t i = 0; i < plan.ngates; i++) {
      const rw_tripartite_gate_t gate = plan.gates[i];
      if (gate.kind == RW_TRI_H && ((size_t)1 << gate.q) >= simd->min_lanes) {
        expected_vectorized += UINT64_C(1) << plan.dim[gate.party];
      }
    }
  }
  rw_tripartite_free(&plan);
  if (vectorized_ops != expected_vectorized) {
    fputs("unexpected tripartite vector operation count\n", stderr);
    return 1;
  }
  for (unsigned w = 0; w < (1U << c); w++) {
    if (!(cabs(CMPLX(cr[w], ci[w]) - expected[w]) < 1e-10)) {
      fprintf(stderr, "join (%u,%u,%u) row %u: got (%.12g,%.12g), expected (%.12g,%.12g)\n", a, b,
              c, w, cr[w], ci[w], creal(expected[w]), cimag(expected[w]));
      return 1;
    }
  }
  return 0;
}

int main(void) {
  srand(20261201U);
  const uint64_t zero[] = {0}, one[] = {1};
  const uint32_t product[] = {0, 0, 0, 0}, ghz[] = {0, 0, 0, 1};
  /* The parity tensor is GHZ in the Hadamard basis. With all maps zero the state is
   * |+,+,0> up to normalization. */
  if (phase_test() || check_join(0, 0, 0, zero, zero, zero, product) ||
      check_join(1, 1, 1, one, one, zero, ghz) || check_join(1, 1, 1, zero, zero, zero, product)) {
    return 1;
  }
  /* Five copies of the EPR triangle give 32 x 32 matrices, spanning multiple blocks
   * on all axes. Each copy pairs A and B by a sign and each shore with C by equality. */
  uint64_t triangle_p[10] = {0}, triangle_q[10] = {0}, triangle_b[10] = {0};
  for (unsigned i = 0; i < 5; i++) {
    triangle_b[i] = 1U << i;
    triangle_p[5 + i] = 1U << i;
    triangle_q[5 + i] = 1U << (5 + i);
  }
  if (check_join(10, 10, 10, triangle_p, triangle_q, triangle_b, (uint32_t[]){5, 5, 5, 0})) {
    return 1;
  }
  for (unsigned trial = 0; trial < 160; trial++) {
    const uint32_t a = (uint32_t)rand() % 5, b = (uint32_t)rand() % 5, c = (uint32_t)rand() % 5;
    uint64_t p[4], q[4], brows[4];
    for (unsigned j = 0; j < 4; j++) {
      p[j] = (unsigned)rand() % (1U << c);
      q[j] = (unsigned)rand() % (1U << c);
      brows[j] = (unsigned)rand() % (1U << b);
    }
    if (check_join(a, b, c, p, q, brows, NULL)) {
      fprintf(stderr, "failed on random join %u\n", trial);
      return 1;
    }
  }
  return 0;
}
