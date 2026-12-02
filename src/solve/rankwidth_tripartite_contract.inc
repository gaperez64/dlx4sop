static void TYPED(tripartite_gate)(rw_tripartite_gate_t gate, size_t n, REAL *restrict re,
                                   REAL *restrict im) {
  const size_t q = (size_t)1 << gate.q;
  if (gate.kind == RW_TRI_CX || gate.kind == RW_TRI_SWAP) {
    const size_t t = (size_t)1 << gate.t;
    if (q == t) {
      return;
    }
    const size_t lo = q < t ? q : t;
    const size_t hi = q < t ? t : q;
    const size_t offset = gate.kind == RW_TRI_CX ? q : lo;
    const size_t delta = gate.kind == RW_TRI_CX ? t : hi - lo;
    /* Select the control bits once per block. The low bits are contiguous. */
    for (size_t base = 0; base < n; base += 2U * hi) {
      for (size_t block = base; block < base + hi; block += 2U * lo) {
        for (size_t x = block + offset; x < block + offset + lo; x++) {
          const size_t y = x + delta;
          const REAL xr = re[x], xi = im[x];
          re[x] = re[y];
          im[x] = im[y];
          re[y] = xr;
          im[y] = xi;
        }
      }
    }
    return;
  }
  const REAL inv_sqrt2 = (REAL)sqrtl(0.5L);
  for (size_t base = 0; base < n; base += 2U * q) {
    for (size_t x = base; x < base + q; x++) {
      const size_t y = x + q;
      const REAL yr = re[y], yi = im[y];
      switch (gate.kind) {
      case RW_TRI_H: {
        const REAL xr = re[x], xi = im[x];
        re[x] = (xr + yr) * inv_sqrt2;
        im[x] = (xi + yi) * inv_sqrt2;
        re[y] = (xr - yr) * inv_sqrt2;
        im[y] = (xi - yi) * inv_sqrt2;
        break;
      }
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
      case RW_TRI_CX:
      case RW_TRI_SWAP:
        break;
      case RW_TRI_X: {
        const REAL xr = re[x], xi = im[x];
        re[x] = re[y];
        im[x] = im[y];
        re[y] = xr;
        im[y] = xi;
        break;
      }
      }
    }
  }
}

static uint64_t TYPED(tripartite_transform)(const rw_tripartite_t *plan, uint32_t party, REAL *re,
                                            REAL *im) {
  const size_t n = (size_t)1 << plan->dim[party];
  uint64_t ops = 0;
  for (size_t i = 0; i < plan->ngates; i++) {
    /* Each elementary gate is symmetric, including S. Transposition reverses only the list. */
    const rw_tripartite_gate_t gate = plan->gates[party == 2 ? i : plan->ngates - 1U - i];
    if (gate.party == party) {
      TYPED(tripartite_gate)(gate, n, re, im);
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
                                       uint64_t *product_ns) {
  uint64_t start = transform_ns ? qsop_trace_now_ns() : 0;
  uint64_t ops = TYPED(tripartite_transform)(plan, 0, ar, ai);
  ops += TYPED(tripartite_transform)(plan, 1, br, bi);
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
  const size_t bj = rows < 16 ? rows : 16;
  const size_t bk = inner < 16 ? inner : 16;
  const size_t bl = cols < 16 ? cols : 16;
  if (cols == 1) {
    TYPED(tripartite_product_column)(batches, rows, inner, ar, ai, br, bi, cr, ci);
  } else {
    for (size_t h = 0; h < batches; h++) {
      for (size_t j0 = 0; j0 < rows; j0 += bj) {
        for (size_t k0 = 0; k0 < inner; k0 += bk) {
          for (size_t l0 = 0; l0 < cols; l0 += bl) {
            for (size_t j = j0; j < j0 + bj; j++) {
              const size_t c = (h * rows + j) * cols;
              for (size_t k = k0; k < k0 + bk; k++) {
                const size_t a = (h * rows + j) * inner + k;
                const REAL re = ar[a], im = ai[a];
                const size_t b = (h * inner + k) * cols;
                for (size_t l = l0; l < l0 + bl; l++) {
                  cr[c + l] += re * br[b + l] - im * bi[b + l];
                  ci[c + l] += re * bi[b + l] + im * br[b + l];
                }
              }
            }
          }
        }
      }
    }
  }
  ops += (uint64_t)batches * rows * inner * cols;
  if (product_ns) {
    *product_ns = qsop_trace_elapsed_ns(start);
  }
  start = transform_ns ? qsop_trace_now_ns() : 0;
  ops += TYPED(tripartite_transform)(plan, 2, cr, ci);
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
