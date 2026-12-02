#ifdef TRIPARTITE_SIMD
#define SIMD_PARAMS , const qsop_simd_vtable_t *simd, uint64_t *vectorized_ops
#define SIMD_ARGS , simd, vectorized_ops
#else
#define SIMD_PARAMS
#define SIMD_ARGS
#endif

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

uint64_t TYPED(rw_tripartite_contract)(const rw_tripartite_t *plan, REAL *restrict ar,
                                       REAL *restrict ai, REAL *restrict br, REAL *restrict bi,
                                       REAL *restrict cr, REAL *restrict ci, uint64_t *transform_ns,
                                       uint64_t *product_ns SIMD_PARAMS) {
#ifdef TRIPARTITE_SIMD
  const qsop_simd_vtable_t *scalar = qsop_simd_scalar_vtable();
  if (FLT_EVAL_METHOD != 0 || !simd || !simd->tripartite_hadamard_f64 ||
      !simd->tripartite_exchange_f64 || !simd->tripartite_product_f64) {
    simd = scalar;
  }
#endif
  uint64_t start = transform_ns ? qsop_trace_now_ns() : 0;
  uint64_t ops = TYPED(tripartite_transform)(plan, 0, ar, ai SIMD_ARGS);
  ops += TYPED(tripartite_transform)(plan, 1, br, bi SIMD_ARGS);
  if (transform_ns) {
    *transform_ns = qsop_trace_elapsed_ns(start);
  }
  start = product_ns ? qsop_trace_now_ns() : 0;
  const size_t nc = (size_t)1 << plan->dim[2];
  const size_t rows = (size_t)1 << plan->p_ac;
  const size_t inner = (size_t)1 << plan->p_ab;
  const size_t cols = (size_t)1 << plan->p_bc;
  const size_t batches = (size_t)1 << plan->g;
  const size_t filled = cols == 1 ? batches * rows : 0;
  memset(cr + filled, 0, (nc - filled) * sizeof(*cr));
  memset(ci + filled, 0, (nc - filled) * sizeof(*ci));

  /* Normal coordinates are row-major with local |0> bits high. Each GHZ assignment
   * gives one contiguous pair of matrices, even when a party has local factors. */
  const uint64_t product_ops = (uint64_t)batches * rows * inner * cols;
  if (cols == 1) {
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
  ops += product_ops;
  if (product_ns) {
    *product_ns = qsop_trace_elapsed_ns(start);
  }
  start = transform_ns ? qsop_trace_now_ns() : 0;
  ops += TYPED(tripartite_transform)(plan, 2, cr, ci SIMD_ARGS);
  const REAL gr = (REAL)plan->gamma_re, gi = (REAL)plan->gamma_im;
  for (size_t w = 0; w < nc; w++) {
    const REAL re = cr[w], im = ci[w];
    cr[w] = gr * re - gi * im;
    ci[w] = gr * im + gi * re;
  }
  if (transform_ns) {
    *transform_ns += qsop_trace_elapsed_ns(start);
  }
  return ops + nc;
}

#undef SIMD_ARGS
#undef SIMD_PARAMS
