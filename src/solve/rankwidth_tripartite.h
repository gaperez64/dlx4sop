#ifndef DLX4SOP_RANKWIDTH_TRIPARTITE_H
#define DLX4SOP_RANKWIDTH_TRIPARTITE_H

#include "dlx4sop/qsop_solve.h"

typedef struct qsop_simd_vtable qsop_simd_vtable_t;

typedef enum rw_tripartite_gate_kind {
  RW_TRI_H,
  RW_TRI_S,
  RW_TRI_SDG,
  RW_TRI_X,
  RW_TRI_Z,
  RW_TRI_CX,
  RW_TRI_SWAP
} rw_tripartite_gate_kind_t;
typedef struct rw_tripartite_gate {
  uint8_t party, kind, q, t;
} rw_tripartite_gate_t;

typedef struct rw_tripartite {
  uint32_t dim[3], p_ab, p_ac, p_bc, g;
  long double gamma_re, gamma_im;
  /* Chronological preparation gates: J = gamma * V * N. Normal coordinates from low to
   * high are A=(AB,AC,GHZ,local), B=(BC,AB,GHZ,local), C=(BC,AC,GHZ,local). */
  rw_tripartite_gate_t *gates;
  size_t ngates;
  size_t strassen_leaf; /* Zero selects cubic. Otherwise split while the tile exceeds this. */
  long double strassen_radius; /* Zero skips the check against the computed output norm. */
  bool use_blas;
  uint64_t blas_ops;
} rw_tripartite_t;

#ifdef HAVE_OPENBLAS
size_t rw_tripartite_blas_workspace(size_t rows, size_t inner, size_t cols);
#endif
size_t rw_strassen_side(size_t rows, size_t inner, size_t cols);
size_t rw_strassen_workspace(size_t side, size_t inner, size_t leaf, size_t value_size);
long double rw_strassen_error_factor(size_t side, size_t inner, size_t leaf, long double eps);

/* P and Q are columns, B is rows (NULL for an untwisted join). The caller owns
 * out->gates after success. Free the plan before compiling into it again. */
bool rw_tripartite_compile(uint32_t a, uint32_t b, uint32_t c, const uint64_t *p, const uint64_t *q,
                           const uint64_t *brows, rw_tripartite_t *out, qsop_error_t *error);
void rw_tripartite_free(rw_tripartite_t *plan);

/* All six planes must be disjoint. The four input planes are transformed in place,
 * and the two output planes are overwritten. Each plane has 2^dim[party] elements.
 * The return value counts scaled Hadamard outputs, complex multiply-adds and final
 * scalings. Non-NULL timing outputs receive elapsed nanoseconds for each phase.
 * Zero reports scratch allocation failure before any plane is modified. If the
 * Strassen radius includes zero, retry with cubic and clear strassen_leaf.
 * The f64 kernel adds the SIMD portion of the returned count to vectorized_ops,
 * which must point to a writable accumulator whenever a SIMD kernel can run. */
uint64_t rw_tripartite_contract_f64(rw_tripartite_t *plan, double *ar, double *ai, double *br,
                                    double *bi, double *cr, double *ci, uint64_t *transform_ns,
                                    uint64_t *product_ns, const qsop_simd_vtable_t *simd,
                                    uint64_t *vectorized_ops);
uint64_t rw_tripartite_contract_l(rw_tripartite_t *plan, long double *ar, long double *ai,
                                  long double *br, long double *bi, long double *cr,
                                  long double *ci, uint64_t *transform_ns, uint64_t *product_ns);

#endif
