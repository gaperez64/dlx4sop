#include "rankwidth_tripartite.h"
#include "rankwidth_internal.h"
#include "trace.h"

#include "dlx4sop/simd.h"

#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifdef HAVE_OPENBLAS
#include <cblas.h>
#include <pthread.h>
#ifdef HAVE_BLAS_OPENMP
#include <omp.h>
#endif

extern int openblas_get_parallel(void);
extern void openblas_set_num_threads(int num_threads);

#define TRIPARTITE_BLAS_MIN_SIDE 32
#ifndef OPENBLAS_OPENMP
#define OPENBLAS_OPENMP 2
#endif

size_t rw_tripartite_blas_workspace(size_t rows, size_t inner, size_t cols) {
  if (rw_strassen_side(rows, inner, cols) < TRIPARTITE_BLAS_MIN_SIDE) {
    return 0;
  }
#ifndef HAVE_BLAS_OPENMP
  if (openblas_get_parallel() == OPENBLAS_OPENMP) {
    return 0;
  }
#endif
  return 2 * sizeof(double) * (rows * inner + inner * cols + rows * cols);
}

static void pack_complex(size_t n, double *out, const double *re, const double *im) {
  for (size_t i = 0; i < n; i++) {
    out[2 * i] = re[i];
    out[2 * i + 1] = im[i];
  }
}

static void tripartite_zgemm(size_t rows, size_t inner, size_t cols, const double *ar,
                            const double *ai, const double *br, const double *bi, double *cr,
                            double *ci, double *buf) {
  double *a = buf, *b = a + 2 * rows * inner, *c = b + 2 * inner * cols;
  pack_complex(rows * inner, a, ar, ai);
  pack_complex(inner * cols, b, br, bi);
  const double one[] = {1, 0}, zero[] = {0, 0};
  static pthread_mutex_t lock = PTHREAD_MUTEX_INITIALIZER;
  static bool initialized;
  /* The serial OpenBLAS build may share its internal packing buffers. */
  pthread_mutex_lock(&lock);
  if (!initialized) {
    openblas_set_num_threads(1);
    initialized = true;
  }
#ifdef HAVE_BLAS_OPENMP
  /* OpenBLAS can take its thread count from the caller's OpenMP setting. */
  const bool uses_openmp = openblas_get_parallel() == OPENBLAS_OPENMP;
  const int threads = uses_openmp ? omp_get_max_threads() : 1;
  if (threads != 1) {
    omp_set_num_threads(1);
  }
#endif
  cblas_zgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, (int)rows, (int)cols, (int)inner,
              one, a, (int)inner, b, (int)cols, zero, c, (int)cols);
#ifdef HAVE_BLAS_OPENMP
  if (threads != 1) {
    omp_set_num_threads(threads);
  }
#endif
  pthread_mutex_unlock(&lock);
  for (size_t i = 0; i < rows * cols; i++) {
    cr[i] = c[2 * i];
    ci[i] = c[2 * i + 1];
  }
}
#endif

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
#ifdef HAVE_OPENBLAS
#define TRIPARTITE_BLAS
#endif
#include "rankwidth_tripartite_contract.inc"
#undef TRIPARTITE_BLAS
#undef TRIPARTITE_SIMD
#undef TYPED
#undef REAL

#define REAL long double
#define TYPED(name) name##_l
#include "../core/simd_tripartite.inc"
#include "rankwidth_tripartite_contract.inc"
#undef TYPED
#undef REAL
