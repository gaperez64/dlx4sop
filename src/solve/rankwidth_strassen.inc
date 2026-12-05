typedef struct {
  REAL *re, *im;
  size_t stride;
} TYPED(strassen_matrix);

static TYPED(strassen_matrix) TYPED(strassen_at)(TYPED(strassen_matrix) m, size_t row, size_t col) {
  const size_t offset = row * m.stride + col;
  return (TYPED(strassen_matrix)){m.re + offset, m.im + offset, m.stride};
}

static TYPED(strassen_matrix) TYPED(strassen_quad)(TYPED(strassen_matrix) m, size_t h, int q) {
  const unsigned index = (unsigned)(abs(q) - 1);
  return TYPED(strassen_at)(m, (index / 2) * h, (index % 2) * h);
}

static TYPED(strassen_matrix) TYPED(strassen_packed)(REAL *work, size_t n) {
  return (TYPED(strassen_matrix)){work, work + n * n, n};
}

static void TYPED(strassen_combine_row)(size_t n, REAL *dst, const REAL *a, const REAL *b,
                                        int sign) {
  if (sign > 0) {
    for (size_t j = 0; j < n; j++) {
      dst[j] = a[j] + b[j];
    }
  } else {
    for (size_t j = 0; j < n; j++) {
      dst[j] = a[j] - b[j];
    }
  }
}

static void TYPED(strassen_combine)(size_t n, TYPED(strassen_matrix) dst, TYPED(strassen_matrix) a,
                                    TYPED(strassen_matrix) b, int sign) {
  for (size_t i = 0; i < n; i++) {
    const size_t d = i * dst.stride, x = i * a.stride, y = i * b.stride;
    if (sign) {
      TYPED(strassen_combine_row)(n, dst.re + d, a.re + x, b.re + y, sign);
      TYPED(strassen_combine_row)(n, dst.im + d, a.im + x, b.im + y, sign);
    } else {
      memcpy(dst.re + d, a.re + x, n * sizeof(REAL));
      memcpy(dst.im + d, a.im + x, n * sizeof(REAL));
    }
  }
}

static void TYPED(strassen_split)(size_t n, size_t leaf, TYPED(strassen_matrix) a,
                                  TYPED(strassen_matrix) b, TYPED(strassen_matrix) c,
                                  REAL *work SIMD_PARAMS BLAS_PARAMS) {
  if (n <= leaf) {
#ifdef TRIPARTITE_BLAS
    if (blas && n >= TRIPARTITE_BLAS_MIN_SIDE) {
      tripartite_zgemm(n, n, n, a.re, a.im, b.re, b.im, c.re, c.im, blas);
      return;
    }
#endif
    memset(c.re, 0, 2 * n * n * sizeof(REAL));
#ifdef TRIPARTITE_SIMD
    simd->tripartite_product_f64(1, n, n, n, a.re, a.im, b.re, b.im, c.re, c.im);
    if (simd != qsop_simd_scalar_vtable() && n >= simd->min_lanes) {
      *vectorized_ops += (uint64_t)n * n * n;
    }
#else
    TYPED(tripartite_product)(1, n, n, n, a.re, a.im, b.re, b.im, c.re, c.im);
#endif
    return;
  }
  const size_t h = n / 2, cells = 2 * h * h;
  const TYPED(strassen_matrix) x = TYPED(strassen_packed)(work, h);
  const TYPED(strassen_matrix) y = TYPED(strassen_packed)(work + cells, h);
  const TYPED(strassen_matrix) p = TYPED(strassen_packed)(work + 2 * cells, h);
  for (size_t m = 0; m < sizeof(strassen_terms) / sizeof(*strassen_terms); m++) {
    const int da = strassen_terms[m].da, db = strassen_terms[m].db;
    TYPED(strassen_combine)(h, x, TYPED(strassen_quad)(a, h, strassen_terms[m].a),
                            TYPED(strassen_quad)(a, h, da ? da : 1), da);
    TYPED(strassen_combine)(h, y, TYPED(strassen_quad)(b, h, strassen_terms[m].b),
                            TYPED(strassen_quad)(b, h, db ? db : 1), db);
    if (h > leaf) {
      memset(p.re, 0, cells * sizeof(REAL));
    }
    TYPED(strassen_split)(h, leaf, x, y, p, work + 3 * cells SIMD_ARGS BLAS_ARGS);
    const int first = strassen_terms[m].c, second = strassen_terms[m].dc;
    TYPED(strassen_matrix) out = TYPED(strassen_quad)(c, h, first);
    TYPED(strassen_combine)(h, out, out, p, first);
    if (second) {
      out = TYPED(strassen_quad)(c, h, second);
      TYPED(strassen_combine)(h, out, out, p, second);
    }
  }
}

static void TYPED(strassen_tiles)(size_t rows, size_t inner, size_t cols, size_t n, size_t leaf,
                                  TYPED(strassen_matrix) a, TYPED(strassen_matrix) b,
                                  TYPED(strassen_matrix) c, REAL *work SIMD_PARAMS BLAS_PARAMS) {
  for (size_t i = 0; i < rows; i += n) {
    for (size_t j = 0; j < cols; j += n) {
      const TYPED(strassen_matrix) out = TYPED(strassen_at)(c, i, j);
      if (inner == n) {
        TYPED(strassen_split)(n, leaf, TYPED(strassen_at)(a, i, 0), TYPED(strassen_at)(b, 0, j),
                              out, work SIMD_ARGS BLAS_ARGS);
      } else {
        const TYPED(strassen_matrix) p = TYPED(strassen_packed)(work, n);
        for (size_t k = 0; k < inner; k += n) {
          memset(p.re, 0, 2 * n * n * sizeof(REAL));
          TYPED(strassen_split)(n, leaf, TYPED(strassen_at)(a, i, k), TYPED(strassen_at)(b, k, j),
                                p, work + 2 * n * n SIMD_ARGS BLAS_ARGS);
          TYPED(strassen_combine)(n, out, out, p, 1);
        }
      }
    }
  }
}
