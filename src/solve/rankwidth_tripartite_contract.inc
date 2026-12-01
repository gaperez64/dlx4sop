static void TYPED(tripartite_gate)(rw_tripartite_gate_t gate, size_t n, REAL *re, REAL *im) {
  const size_t q = (size_t)1 << gate.q;
  const size_t t = (size_t)1 << gate.t;
  const size_t half = gate.kind == RW_TRI_CX ? t : q;
  const REAL inv_sqrt2 = (REAL)sqrtl(0.5L);
  for (size_t base = 0; base < n; base += 2U * half) {
    for (size_t x = base; x < base + half; x++) {
      size_t y = x + half;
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
      case RW_TRI_X: {
        if (gate.kind == RW_TRI_CX && !(x & q)) {
          break;
        }
        if (gate.kind == RW_TRI_SWAP) {
          if (!(x & t)) {
            break;
          }
          y ^= t;
        }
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

uint64_t TYPED(rw_tripartite_contract)(const rw_tripartite_t *plan, REAL *ar, REAL *ai, REAL *br,
                                       REAL *bi, REAL *cr, REAL *ci, uint64_t *transform_ns,
                                       uint64_t *product_ns) {
  uint64_t start = transform_ns ? qsop_trace_now_ns() : 0;
  uint64_t ops = TYPED(tripartite_transform)(plan, 0, ar, ai);
  ops += TYPED(tripartite_transform)(plan, 1, br, bi);
  if (transform_ns) {
    *transform_ns = qsop_trace_elapsed_ns(start);
  }
  start = product_ns ? qsop_trace_now_ns() : 0;
  const size_t nc = (size_t)1 << plan->dim[2];
  memset(cr, 0, nc * sizeof(*cr));
  memset(ci, 0, nc * sizeof(*ci));

  const size_t rows = (size_t)1 << plan->p_ac;
  const size_t inner = (size_t)1 << plan->p_ab;
  const size_t cols = (size_t)1 << plan->p_bc;
  const size_t batches = (size_t)1 << plan->g;
  /* Normal coordinates are row-major with local |0> bits high. Each GHZ assignment
   * gives one contiguous pair of matrices, even when a party has local factors. */
  const size_t bj = rows < 16 ? rows : 16;
  const size_t bk = inner < 16 ? inner : 16;
  const size_t bl = cols < 16 ? cols : 16;
  for (size_t h = 0; h < batches; h++) {
    for (size_t j0 = 0; j0 < rows; j0 += bj) {
      for (size_t k0 = 0; k0 < inner; k0 += bk) {
        for (size_t l0 = 0; l0 < cols; l0 += bl) {
          for (size_t j = j0; j < j0 + bj; j++) {
            const size_t c = (h * rows + j) * cols;
            for (size_t k = k0; k < k0 + bk; k++) {
              const size_t a = (h * rows + j) * inner + k;
              const size_t b = (h * inner + k) * cols;
              for (size_t l = l0; l < l0 + bl; l++) {
                cr[c + l] += ar[a] * br[b + l] - ai[a] * bi[b + l];
                ci[c + l] += ar[a] * bi[b + l] + ai[a] * br[b + l];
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
