#include <assert.h>
#include <float.h>

/* Packed arithmetic rounds at each operation. Keep scalar evaluation on x87. */
#if defined(TRIPARTITE_LANES) && FLT_EVAL_METHOD == 0
#define TRIPARTITE_VECTOR
typedef REAL TYPED(tripartite_vec) __attribute__((vector_size(TRIPARTITE_LANES * sizeof(REAL))));
#endif

static inline void TYPED(hadamard_span)(REAL *restrict x, REAL *restrict y, size_t n, REAL scale) {
  size_t i = 0;
#ifdef TRIPARTITE_VECTOR
  for (; n - i >= TRIPARTITE_LANES; i += TRIPARTITE_LANES) {
    TYPED(tripartite_vec) a, b;
    memcpy(&a, x + i, sizeof(a));
    memcpy(&b, y + i, sizeof(b));
    const TYPED(tripartite_vec) sum = (a + b) * scale, diff = (a - b) * scale;
    memcpy(x + i, &sum, sizeof(sum));
    memcpy(y + i, &diff, sizeof(diff));
  }
#endif
  for (; i < n; i++) {
    const REAL a = x[i], b = y[i];
    x[i] = (a + b) * scale;
    y[i] = (a - b) * scale;
  }
}

static void TYPED(tripartite_hadamard)(REAL *re, REAL *im, size_t n, size_t half) {
  assert(n == 0 || (re && im && re != im));
  assert(half > 0 && half <= SIZE_MAX / 2 && n % (2U * half) == 0);
  const REAL scale = (REAL)sqrtl(0.5L);
  for (size_t base = 0; base < n; base += 2U * half) {
    TYPED(hadamard_span)(re + base, re + base + half, half, scale);
    TYPED(hadamard_span)(im + base, im + base + half, half, scale);
  }
}

static inline void TYPED(exchange_span)(REAL *restrict x, REAL *restrict y, size_t n) {
  for (size_t i = 0; i < n; i++) {
    const REAL a = x[i];
    x[i] = y[i];
    y[i] = a;
  }
}

static void TYPED(tripartite_exchange)(REAL *re, REAL *im, size_t n, size_t span, size_t step,
                                       size_t offset, size_t delta) {
  assert(n == 0 || (re && im && re != im));
  assert(step > 0 && step <= SIZE_MAX / 2 && n % (2U * step) == 0);
  assert(span > 0 && span <= step && span <= delta);
  assert(offset <= 2U * step && delta <= 2U * step - offset);
  /* The last pair starts at the greatest multiple of 2*span below step. */
  assert((step - 1) / (2U * span) * (2U * span) + span <= 2U * step - offset - delta);
  for (size_t base = 0; base < n; base += 2U * step) {
    for (size_t i = 0; i < step; i += 2U * span) {
      const size_t x = base + offset + i;
      TYPED(exchange_span)(re + x, re + x + delta, span);
      TYPED(exchange_span)(im + x, im + x + delta, span);
    }
  }
}

/* Preserve the scalar multiply/subtract/add sequence, including on FMA targets. */
#if defined(__GNUC__) && !defined(__clang__)
__attribute__((optimize("fp-contract=off")))
#endif
static void TYPED(tripartite_product)(size_t batches, size_t rows, size_t inner, size_t cols,
                                      const REAL *restrict ar, const REAL *restrict ai,
                                      const REAL *restrict br, const REAL *restrict bi,
                                      REAL *restrict cr, REAL *restrict ci) {
#if defined(__clang__)
#pragma clang fp contract(off)
#endif
  const size_t bj = rows < 16 ? rows : 16;
  const size_t bk = inner < 16 ? inner : 16;
  const size_t bl = cols < 16 ? cols : 16;
  for (size_t h = 0; h < batches; h++) {
    for (size_t j0 = 0; j0 < rows; j0 += bj) {
      for (size_t k0 = 0; k0 < inner; k0 += bk) {
        for (size_t l0 = 0; l0 < cols; l0 += bl) {
          for (size_t j = j0; j < j0 + bj; j++) {
            const size_t c = (h * rows + j) * cols + l0;
#ifdef TRIPARTITE_VECTOR
            if (bl >= TRIPARTITE_LANES) {
              /* Keep one vector of output columns live across the inner tile. */
              for (size_t l = 0; l < bl; l += TRIPARTITE_LANES) {
                TYPED(tripartite_vec) re, im;
                memcpy(&re, cr + c + l, sizeof(re));
                memcpy(&im, ci + c + l, sizeof(im));
                for (size_t k = k0; k < k0 + bk; k++) {
                  const size_t a = (h * rows + j) * inner + k;
                  const size_t b = (h * inner + k) * cols + l0 + l;
                  TYPED(tripartite_vec) right_re, right_im;
                  memcpy(&right_re, br + b, sizeof(right_re));
                  memcpy(&right_im, bi + b, sizeof(right_im));
                  re += ar[a] * right_re - ai[a] * right_im;
                  im += ar[a] * right_im + ai[a] * right_re;
                }
                memcpy(cr + c + l, &re, sizeof(re));
                memcpy(ci + c + l, &im, sizeof(im));
              }
              continue;
            }
#endif
            for (size_t k = k0; k < k0 + bk; k++) {
              const size_t a = (h * rows + j) * inner + k;
              const REAL re = ar[a], im = ai[a];
              const size_t b = (h * inner + k) * cols + l0;
              for (size_t l = 0; l < bl; l++) {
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

#undef TRIPARTITE_VECTOR
