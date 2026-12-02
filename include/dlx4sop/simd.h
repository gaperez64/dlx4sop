#ifndef DLX4SOP_SIMD_H
#define DLX4SOP_SIMD_H

#include <stddef.h>
#include <stdint.h>

/* Numeric values are part of the --format stats output (simd_kernel / bitset_kernel), so new
 * kernels are appended rather than slotted in by capability order. */
typedef enum qsop_simd_kernel {
  QSOP_SIMD_KERNEL_AUTO = 0,
  QSOP_SIMD_KERNEL_SCALAR,
  QSOP_SIMD_KERNEL_NEON,
  QSOP_SIMD_KERNEL_AVX512,
  QSOP_SIMD_KERNEL_AVX2,
} qsop_simd_kernel_t;

typedef struct qsop_simd_vtable {
  const char *name;

  /* Doubles per vector. Call sites gate on this rather than a hard-coded 8: the guards were
   * written for AVX-512's 8-wide registers, so on a 4-wide AVX2 or 2-wide NEON kernel every run
   * of 4 to 7 elements fell to the scalar tail for no reason. */
  size_t min_lanes;

  uint32_t (*popcount_and_u64)(const uint64_t *a, const uint64_t *b, size_t words);
  uint32_t (*popcount_andnot_u64)(const uint64_t *a, const uint64_t *b, size_t words);

  void (*xor_u64)(uint64_t *dst, const uint64_t *src, size_t words);
  void (*or_u64)(uint64_t *dst, const uint64_t *src, size_t words);
  void (*and_u64)(uint64_t *dst, const uint64_t *src, size_t words);
  void (*andnot_u64)(uint64_t *dst, const uint64_t *src, size_t words);

  void (*complex_mul_assign_f64)(double *restrict out_re, double *restrict out_im,
                                 const double *restrict left_re, const double *restrict left_im,
                                 const double *restrict right_re, const double *restrict right_im,
                                 size_t n);

  /* out[i] = in[i] * (scale_re + i*scale_im). The DP's factor joins read one operand through a
   * bit-projection of the output assignment, and over the block of assignments that agree outside
   * that operand's variables it does not move at all -- so most of the join work is this, a
   * contiguous run scaled by one complex constant, rather than an elementwise multiply. */
  void (*complex_scale_f64)(double *restrict out_re, double *restrict out_im,
                            const double *restrict in_re, const double *restrict in_im,
                            double scale_re, double scale_im, size_t n);

  void (*complex_sum_out_pairs_f64)(double *restrict out_re, double *restrict out_im,
                                    const double *restrict in_re, const double *restrict in_im,
                                    size_t pairs);

  /* Both gates take separate writable re and im arrays of n elements.
   * Hadamard applies a butterfly to each 2*half block. half must be positive
   * and n must be a multiple of 2*half.
   * Exchange swaps span elements at offset+i and offset+i+delta in each
   * 2*step block, for i = 0, 2*span, ... below step. span and step must be
   * positive and n must be a multiple of 2*step. Each pair of spans must
   * be disjoint and fit within its block. */
  void (*tripartite_hadamard_f64)(double *re, double *im, size_t n, size_t half);
  void (*tripartite_exchange_f64)(double *re, double *im, size_t n, size_t span, size_t step,
                                  size_t offset, size_t delta);

  /* Accumulate batches of row-major complex matrix products. Dimensions are powers of two. */
  void (*tripartite_product_f64)(size_t batches, size_t rows, size_t inner, size_t cols,
                                 const double *restrict ar, const double *restrict ai,
                                 const double *restrict br, const double *restrict bi,
                                 double *restrict cr, double *restrict ci);
} qsop_simd_vtable_t;

/* Kernels are selected at *run time*, not compile time: a binary may carry several and picks the
 * best one this CPU actually supports. QSOP_SIMD_KERNEL_AUTO always resolves (scalar is the
 * floor); an explicitly named kernel resolves to NULL when it is not compiled in or the CPU
 * lacks it, so callers refuse rather than execute an illegal instruction. */
const qsop_simd_vtable_t *qsop_simd_resolve(qsop_simd_kernel_t requested);
const char *qsop_simd_kernel_name(const qsop_simd_vtable_t *vt);

/* The best kernel this CPU can run, among those compiled in. */
qsop_simd_kernel_t qsop_simd_runtime_kernel(void);
/* Comma-separated list of the kernels compiled into this binary, best first (e.g.
 * "avx512,avx2,scalar"). Independent of what the current CPU supports. */
const char *qsop_simd_compiled_arch(void);

const qsop_simd_vtable_t *qsop_simd_scalar_vtable(void);
const qsop_simd_vtable_t *qsop_simd_neon_vtable(void);
const qsop_simd_vtable_t *qsop_simd_avx2_vtable(void);
const qsop_simd_vtable_t *qsop_simd_avx512_vtable(void);

#endif
