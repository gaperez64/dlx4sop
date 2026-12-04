#include "rankwidth_tripartite.h"
#include "rankwidth_internal.h"
#include "trace.h"

#include "dlx4sop/simd.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

uint32_t rw_strassen_default_crossover(qsop_rankwidth_single_precision_t precision) {
  return precision == QSOP_RANKWIDTH_SINGLE_PRECISION_F64 ? RW_STRASSEN_F64_CROSSOVER
                                                          : RW_STRASSEN_LONG_DOUBLE_CROSSOVER;
}

size_t rw_strassen_side(size_t rows, size_t inner, size_t cols) {
  const size_t side = rows < inner ? rows : inner;
  return side < cols ? side : cols;
}

size_t rw_strassen_workspace(size_t side, size_t inner, size_t leaf, size_t value_size) {
  if (!leaf || side <= leaf) {
    return 0;
  }
  size_t cells = inner > side ? side * side : 0;
  for (size_t n = side; n > leaf; n /= 2) {
    const size_t half = n / 2;
    cells += 3 * half * half;
  }
  return 2 * value_size * cells;
}

long double rw_strassen_error_factor(size_t side, size_t inner, size_t leaf, long double eps) {
  int levels = 0;
  for (size_t n = side; n > leaf; n /= 2) {
    levels++;
  }
  const size_t tiles = inner / side;
  const size_t depth = leaf + 2 + 6 * (size_t)levels + (tiles > 1 ? tiles : 0);
  return ldexpl(16 * eps * depth, 3 * levels);
}

/* Each product lists its two input quadrants (and optional signed second
 * terms) and the signed output quadrants to which it contributes. */
static const struct {
  int a, da, b, db, c, dc;
} strassen_terms[] = {
    {1, 4, 1, 4, 1, 4},  {3, 4, 1, 0, 3, -4}, {1, 0, 2, -4, 2, 4}, {4, 0, 3, -1, 1, 3},
    {1, 2, 4, 0, -1, 2}, {3, -1, 1, 2, 4, 0}, {2, -4, 3, 4, 1, 0},
};

/* The gate and product loops use the caller's precision throughout. */
#define REAL double
#define TYPED(name) name##_f64
#define TRIPARTITE_SIMD
#include "rankwidth_tripartite_contract.inc"
#undef TRIPARTITE_SIMD
#undef TYPED
#undef REAL

#define REAL long double
#define TYPED(name) name##_l
#include "../core/simd_tripartite.inc"
#include "rankwidth_tripartite_contract.inc"
#undef TYPED
#undef REAL
