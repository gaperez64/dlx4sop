#include "../../src/solve/rankwidth_internal.h"
#include "../../src/solve/rankwidth_tripartite.h"
#include "dlx4sop/bitset.h"
#include "dlx4sop/simd.h"

#include <complex.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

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
                      const uint64_t *brows, const uint32_t *profile, size_t leaf) {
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
  enum { max_entries = 1U << 11 };
  double ar[max_entries], ai[max_entries], br[max_entries], bi[max_entries];
  double inputs[4][max_entries];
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
      expected[w] += sign * (ar[u] + ai[u] * I) * (br[v] + bi[v] * I);
    }
  }
  const qsop_simd_vtable_t *simd = qsop_simd_resolve(QSOP_SIMD_KERNEL_AUTO);
  uint64_t vectorized_ops = 0;
  const size_t na = (size_t)1 << a, nb = (size_t)1 << b, nc = (size_t)1 << c;
  if (leaf) {
    memcpy(inputs[0], ar, na * sizeof(*ar));
    memcpy(inputs[1], ai, na * sizeof(*ai));
    memcpy(inputs[2], br, nb * sizeof(*br));
    memcpy(inputs[3], bi, nb * sizeof(*bi));
  }
  plan.strassen_leaf = leaf;
  if (!rw_tripartite_contract_f64(&plan, ar, ai, br, bi, cr, ci, NULL, NULL,
                                  leaf ? qsop_simd_scalar_vtable() : simd, &vectorized_ops)) {
    fputs("tripartite product failed\n", stderr);
    rw_tripartite_free(&plan);
    return 1;
  }
  uint64_t expected_vectorized = 0;
  if (!leaf && FLT_EVAL_METHOD == 0 && simd != qsop_simd_scalar_vtable()) {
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
  if (vectorized_ops != expected_vectorized) {
    fputs("unexpected tripartite vector operation count\n", stderr);
    rw_tripartite_free(&plan);
    return 1;
  }
  for (size_t w = 0; w < nc; w++) {
    if (!(cabs(cr[w] + ci[w] * I - expected[w]) < 1e-10)) {
      fprintf(stderr, "join (%u,%u,%u) row %zu: got (%.12g,%.12g), expected (%.12g,%.12g)\n", a, b,
              c, w, cr[w], ci[w], creal(expected[w]), cimag(expected[w]));
      rw_tripartite_free(&plan);
      return 1;
    }
  }
  if (leaf) {
    const qsop_simd_kernel_t kernels[] = {QSOP_SIMD_KERNEL_AVX2, QSOP_SIMD_KERNEL_AVX512,
                                          QSOP_SIMD_KERNEL_NEON};
    double vr[max_entries], vi[max_entries];
    for (size_t k = 0; k < sizeof(kernels) / sizeof(*kernels); k++) {
      simd = qsop_simd_resolve(kernels[k]);
      if (!simd) {
        continue;
      }
      memcpy(ar, inputs[0], na * sizeof(*ar));
      memcpy(ai, inputs[1], na * sizeof(*ai));
      memcpy(br, inputs[2], nb * sizeof(*br));
      memcpy(bi, inputs[3], nb * sizeof(*bi));
      vectorized_ops = 0;
      uint64_t leaf_ops = UINT64_C(1) << (plan.p_ab + plan.p_ac + plan.p_bc + plan.g);
      for (size_t n = rw_strassen_side((size_t)1 << plan.p_ac, (size_t)1 << plan.p_ab,
                                       (size_t)1 << plan.p_bc);
           n > leaf; n /= 2) {
        leaf_ops = leaf_ops / 8 * 7;
      }
      if (!rw_tripartite_contract_f64(&plan, ar, ai, br, bi, vr, vi, NULL, NULL, simd,
                                      &vectorized_ops) ||
          (FLT_EVAL_METHOD == 0 && (leaf < simd->min_lanes || vectorized_ops < leaf_ops)) ||
          memcmp(cr, vr, nc * sizeof(*cr)) || memcmp(ci, vi, nc * sizeof(*ci))) {
        fprintf(stderr, "%s Strassen leaves disagree with scalar\n", qsop_simd_kernel_name(simd));
        rw_tripartite_free(&plan);
        return 1;
      }
    }
    long double planes[6][max_entries];
    for (size_t plane = 0; plane < 4; plane++) {
      for (size_t i = 0; i < (plane < 2 ? na : nb); i++) {
        planes[plane][i] = inputs[plane][i];
      }
    }
    if (!rw_tripartite_contract_l(&plan, planes[0], planes[1], planes[2], planes[3], planes[4],
                                  planes[5], NULL, NULL)) {
      rw_tripartite_free(&plan);
      return 1;
    }
    for (size_t w = 0; w < nc; w++) {
      if (!(fabsl(planes[4][w] - creal(expected[w])) + fabsl(planes[5][w] - cimag(expected[w])) <
            1e-10L)) {
        fputs("long-double Strassen leaves disagree with the exact join\n", stderr);
        rw_tripartite_free(&plan);
        return 1;
      }
    }
  }
  rw_tripartite_free(&plan);
  return 0;
}

int main(void) {
  srand(20261201U);
  const uint64_t zero[] = {0}, one[] = {1};
  const uint32_t product[] = {0, 0, 0, 0}, ghz[] = {0, 0, 0, 1};
  /* The parity tensor is GHZ in the Hadamard basis. With all maps zero the state is
   * |+,+,0> up to normalization. */
  if (phase_test() || check_join(0, 0, 0, zero, zero, zero, product, 0) ||
      check_join(1, 1, 1, one, one, zero, ghz, 0) ||
      check_join(1, 1, 1, zero, zero, zero, product, 0)) {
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
  const uint32_t triangle[] = {5, 5, 5, 0};
  if (check_join(10, 10, 10, triangle_p, triangle_q, triangle_b, triangle, 0) ||
      check_join(10, 10, 10, triangle_p, triangle_q, triangle_b, triangle, 8)) {
    return 1;
  }
  uint64_t tiled_p[11], tiled_q[11], tiled_b[11];
  memcpy(tiled_p, triangle_p, sizeof(triangle_p));
  memcpy(tiled_q, triangle_q, sizeof(triangle_q));
  memcpy(tiled_b, triangle_b, sizeof(triangle_b));
  tiled_p[10] = tiled_q[10] = 0;
  tiled_b[10] = 1U << 10;
  const uint32_t tiled[] = {6, 5, 5, 0};
  if (check_join(11, 11, 10, tiled_p, tiled_q, tiled_b, tiled, 8)) {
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
    if (check_join(a, b, c, p, q, brows, NULL, 0)) {
      fprintf(stderr, "failed on random join %u\n", trial);
      return 1;
    }
  }
  return 0;
}
