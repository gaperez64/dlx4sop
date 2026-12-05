#ifdef TRIPARTITE_SIMD
#define SIMD_PARAMS , const qsop_simd_vtable_t *simd, uint64_t *vectorized_ops
#define SIMD_ARGS , simd, vectorized_ops
#else
#define SIMD_PARAMS
#define SIMD_ARGS
#endif

#ifdef TRIPARTITE_BLAS
#define BLAS_PARAMS , double *blas
#define BLAS_ARGS , blas
#else
#define BLAS_PARAMS
#define BLAS_ARGS
#endif

#include "rankwidth_strassen.inc"

static void TYPED(tripartite_gate)(rw_tripartite_gate_t gate, size_t n, REAL *restrict re,
                                   REAL *restrict im SIMD_PARAMS) {
  const size_t q = (size_t)1 << gate.q;
  if (gate.kind == RW_TRI_H) {
#ifdef TRIPARTITE_SIMD
    const qsop_simd_vtable_t *scalar = qsop_simd_scalar_vtable();
    const bool wide = simd != scalar && q >= simd->min_lanes;
    (wide ? simd : scalar)->tripartite_hadamard_f64(re, im, n, q);
    if (wide) {
      *vectorized_ops += n;
    }
#else
    TYPED(tripartite_hadamard)(re, im, n, q);
#endif
    return;
  }
  if (gate.kind == RW_TRI_CX || gate.kind == RW_TRI_SWAP || gate.kind == RW_TRI_X) {
    size_t lo = q, hi = q, offset = 0, delta = q;
    if (gate.kind != RW_TRI_X) {
      const size_t t = (size_t)1 << gate.t;
      if (q == t) {
        return;
      }
      lo = q < t ? q : t;
      hi = q < t ? t : q;
      offset = gate.kind == RW_TRI_CX ? q : lo;
      delta = gate.kind == RW_TRI_CX ? t : hi - lo;
    }
#ifdef TRIPARTITE_SIMD
    const qsop_simd_vtable_t *kernel = lo >= simd->min_lanes ? simd : qsop_simd_scalar_vtable();
    kernel->tripartite_exchange_f64(re, im, n, lo, hi, offset, delta);
#else
    TYPED(tripartite_exchange)(re, im, n, lo, hi, offset, delta);
#endif
    return;
  }
  for (size_t base = 0; base < n; base += 2U * q) {
    for (size_t x = base; x < base + q; x++) {
      const size_t y = x + q;
      const REAL yr = re[y], yi = im[y];
      switch (gate.kind) {
      case RW_TRI_S:
        re[y] = -yi;
        im[y] = yr;
        break;
      case RW_TRI_SDG:
        re[y] = yi;
        im[y] = -yr;
        break;
      case RW_TRI_Z:
        re[y] = -yr;
        im[y] = -yi;
        break;
      case RW_TRI_H:
      case RW_TRI_CX:
      case RW_TRI_SWAP:
      case RW_TRI_X:
        break;
      }
    }
  }
}

static uint64_t TYPED(tripartite_transform)(const rw_tripartite_t *plan, uint32_t party, REAL *re,
                                            REAL *im SIMD_PARAMS) {
  const size_t n = (size_t)1 << plan->dim[party];
  uint64_t ops = 0;
  for (size_t i = 0; i < plan->ngates; i++) {
    /* Each elementary gate is symmetric, including S. Transposition reverses only the list. */
    const rw_tripartite_gate_t gate = plan->gates[party == 2 ? i : plan->ngates - 1U - i];
    if (gate.party == party) {
      TYPED(tripartite_gate)(gate, n, re, im SIMD_ARGS);
      if (gate.kind == RW_TRI_H) {
        ops += n; /* two scaled complex sums per butterfly; the other gates are exact */
      }
    }
  }
  return ops;
}

static void TYPED(tripartite_product_column)(size_t batches, size_t rows, size_t inner,
                                             const REAL *ar, const REAL *ai, const REAL *br,
                                             const REAL *bi, REAL *cr, REAL *ci) {
  for (size_t h = 0; h < batches; h++) {
    const size_t b = h * inner;
    for (size_t j = 0; j < rows; j++) {
      const size_t c = h * rows + j;
      const size_t a = c * inner;
      REAL re = 0, im = 0;
      for (size_t k = 0; k < inner; k++) {
        re += ar[a + k] * br[b + k] - ai[a + k] * bi[b + k];
        im += ar[a + k] * bi[b + k] + ai[a + k] * br[b + k];
      }
      cr[c] = re;
      ci[c] = im;
    }
  }
}

uint64_t TYPED(rw_tripartite_contract)(rw_tripartite_t *plan, REAL *restrict ar, REAL *restrict ai,
                                       REAL *restrict br, REAL *restrict bi, REAL *restrict cr,
                                       REAL *restrict ci, uint64_t *transform_ns,
                                       uint64_t *product_ns SIMD_PARAMS) {
#ifdef TRIPARTITE_SIMD
  const qsop_simd_vtable_t *scalar = qsop_simd_scalar_vtable();
  if (FLT_EVAL_METHOD != 0 || !simd || !simd->tripartite_hadamard_f64 ||
      !simd->tripartite_exchange_f64 || !simd->tripartite_product_f64) {
    simd = scalar;
  }
#endif
  const size_t nc = (size_t)1 << plan->dim[2];
  const size_t rows = (size_t)1 << plan->p_ac;
  const size_t inner = (size_t)1 << plan->p_ab;
  const size_t cols = (size_t)1 << plan->p_bc;
  const size_t batches = (size_t)1 << plan->g;
  const size_t side = rw_strassen_side(rows, inner, cols);
  const size_t bytes = rw_strassen_workspace(side, inner, plan->strassen_leaf, sizeof(REAL));
  uint64_t start = product_ns ? qsop_trace_now_ns() : 0;
  REAL *work = bytes ? malloc(bytes) : NULL;
  if (bytes && !work) {
    return 0;
  }
#ifdef TRIPARTITE_BLAS
  const size_t blas_bytes = plan->use_blas ? rw_tripartite_blas_workspace(rows, inner, cols) : 0;
  double *blas = blas_bytes ? malloc(blas_bytes) : NULL;
  plan->blas_ops = 0;
#endif
  if (product_ns) {
    *product_ns = qsop_trace_elapsed_ns(start);
  }
  start = transform_ns ? qsop_trace_now_ns() : 0;
  uint64_t ops = TYPED(tripartite_transform)(plan, 0, ar, ai SIMD_ARGS);
  ops += TYPED(tripartite_transform)(plan, 1, br, bi SIMD_ARGS);
  if (transform_ns) {
    *transform_ns = qsop_trace_elapsed_ns(start);
  }

  /* Normal coordinates are row-major with local |0> bits high. Each GHZ assignment
   * gives one contiguous pair of matrices, even when a party has local factors. */
  for (;;) {
    start = product_ns ? qsop_trace_now_ns() : 0;
    const size_t filled = cols == 1 ? batches * rows : 0;
    memset(cr + filled, 0, (nc - filled) * sizeof(*cr));
    memset(ci + filled, 0, (nc - filled) * sizeof(*ci));
    uint64_t product_ops = (uint64_t)batches * rows * inner * cols;
    if (work) {
      for (size_t g = 0; g < batches; g++) {
        const size_t a = g * rows * inner, b = g * inner * cols, c = g * rows * cols;
        TYPED(strassen_tiles)(rows, inner, cols, side, plan->strassen_leaf,
                              (TYPED(strassen_matrix)){ar + a, ai + a, inner},
                              (TYPED(strassen_matrix)){br + b, bi + b, cols},
                              (TYPED(strassen_matrix)){cr + c, ci + c, cols}, work SIMD_ARGS
                                  BLAS_ARGS);
      }
      for (size_t n = side; n > plan->strassen_leaf; n /= 2) {
        product_ops = (product_ops / 8) * 7;
      }
#ifdef TRIPARTITE_BLAS
    } else if (blas) {
      for (size_t g = 0; g < batches; g++) {
        const size_t a = g * rows * inner, b = g * inner * cols, c = g * rows * cols;
        tripartite_zgemm(rows, inner, cols, ar + a, ai + a, br + b, bi + b, cr + c, ci + c,
                        blas);
      }
#endif
    } else if (cols == 1) {
      TYPED(tripartite_product_column)(batches, rows, inner, ar, ai, br, bi, cr, ci);
    } else {
#ifdef TRIPARTITE_SIMD
      const bool wide = simd != scalar && cols >= simd->min_lanes;
      (wide ? simd : scalar)
          ->tripartite_product_f64(batches, rows, inner, cols, ar, ai, br, bi, cr, ci);
      if (wide) {
        *vectorized_ops += product_ops;
      }
#else
      TYPED(tripartite_product)(batches, rows, inner, cols, ar, ai, br, bi, cr, ci);
#endif
    }
#ifdef TRIPARTITE_BLAS
    if (blas && (!work || plan->strassen_leaf >= TRIPARTITE_BLAS_MIN_SIDE)) {
      plan->blas_ops += product_ops;
    }
#endif
    free(work);
    work = NULL;
    ops += product_ops;
    if (product_ns) {
      *product_ns += qsop_trace_elapsed_ns(start);
    }

    start = transform_ns ? qsop_trace_now_ns() : 0;
    ops += TYPED(tripartite_transform)(plan, 2, cr, ci SIMD_ARGS);
    const REAL gr = (REAL)plan->gamma_re, gi = (REAL)plan->gamma_im;
    for (size_t w = 0; w < nc; w++) {
      const REAL re = cr[w], im = ci[w];
      cr[w] = gr * re - gi * im;
      ci[w] = gr * im + gi * re;
    }
    ops += nc;
    if (!plan->strassen_leaf || !plan->strassen_radius) {
      break;
    }
    long double norm = 0;
    for (size_t w = 0; w < nc; w++) {
      norm += fabsl(cr[w]) + fabsl(ci[w]);
    }
    /* Leave room for summation and the subsequent binary renormalization. */
    if (isfinite(norm) && plan->strassen_radius < norm / 2) {
      break;
    }
    if (transform_ns) {
      *transform_ns += qsop_trace_elapsed_ns(start);
    }
    plan->strassen_leaf = 0;
  }
#ifdef TRIPARTITE_BLAS
  free(blas);
#endif
  if (transform_ns) {
    *transform_ns += qsop_trace_elapsed_ns(start);
  }
  return ops;
}

#undef SIMD_ARGS
#undef SIMD_PARAMS
#undef BLAS_ARGS
#undef BLAS_PARAMS
