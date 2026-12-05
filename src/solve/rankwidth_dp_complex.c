/* The single-Fourier-mode complex dynamic program (long-double and f64/complex64), including the
 * CSR/streaming/dense join machinery and the SIMD row-batching helper.
 *
 * Part of the rankwidth.c file split (pure movement, no logic changes) -- see
 * rankwidth_internal.h for the shared types and cross-TU declarations. */
#include "../core/qsop_internal.h"
#include "cost.h"
#include "dlx4sop/bitset.h"
#include "dlx4sop/qsop_solve.h"
#include "dlx4sop/simd.h"
#include "rankwidth_tripartite.h"
#include "trace.h"

#include <assert.h>
#include <complex.h>
#include <float.h>
#include <inttypes.h>
#include <limits.h>
#include <math.h>
#include <stdarg.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct rw_complex_transition32 {
  uint32_t right_index;
  uint32_t parent_index;
  uint32_t flags; /* bit 0 = sign flip */
  uint32_t reserved;
} rw_complex_transition32_t;
typedef struct rw_complex_transition_csr {
  uint32_t left_count;
  uint32_t *offsets;
  rw_complex_transition32_t *items;
  uint64_t transition_count;
} rw_complex_transition_csr_t;
typedef struct rw_complex_context {
  uint32_t target_mode;
  long double sign_re;
  int scale_exp2;
  uint64_t complex_ops;
  qsop_solve_stats_t *stats;
  qsop_solve_trace_t *trace;
} rw_complex_context_t;

/* Bound the sum of magnitudes by sum(|re| + |im|). Summing n nonnegative pairs
 * loses at most (n+1) unit roundoffs (table indices fit in uint32_t). */
static void scale_complex_bound(rw_complex_bound_t *bound, long double norm, size_t n, int exponent,
                                long double min_normal) {
  bound->norm = ldexpl(norm * (1.0L + (n + 2.0L) * LDBL_EPSILON), -exponent);
  bound->error = ldexpl(bound->error, -exponent);
  if (exponent > 0) {
    /* A component shifted below the normal range can lose an absolute ulp. */
    bound->error = nextafterl(bound->error + 2.0L * n * min_normal, INFINITY);
  }
}

static void complex_table_renormalize(rw_complex_table_t *table, rw_complex_context_t *ctx) {
  long double peak = 0.0L;
  long double norm = 0.0L;
  for (size_t i = 0; i < table->len; i++) {
    const long double re = fabsl(table->re[i]);
    const long double im = fabsl(table->im[i]);
    norm += re + im;
    if (re > peak) {
      peak = re;
    }
    if (im > peak) {
      peak = im;
    }
  }
  const int exponent = peak > 0 && isfinite(peak) ? ilogbl(peak) : 0;
  scale_complex_bound(&table->bound, norm, table->len, exponent, LDBL_MIN);
  if (exponent == 0) {
    return;
  }
  const long double scale = exponent > -LDBL_MAX_EXP ? ldexpl(1.0L, -exponent) : 0;
  for (size_t i = 0; i < table->len; i++) {
    table->re[i] = scale ? table->re[i] * scale : ldexpl(table->re[i], -exponent);
    table->im[i] = scale ? table->im[i] * scale : ldexpl(table->im[i], -exponent);
  }
  ctx->scale_exp2 += exponent;
}
typedef struct rw_complex64_context {
  uint32_t target_mode;
  double sign_re;
  int scale_exp2;
  const qsop_simd_vtable_t *simd;
  uint64_t complex_ops;
  qsop_solve_stats_t *stats;
  qsop_solve_trace_t *trace;
} rw_complex64_context_t;
static void complex64_table_renormalize(rw_complex64_table_t *table, rw_complex64_context_t *ctx) {
  double peak = 0.0;
  long double norm = 0.0L;
  for (size_t i = 0; i < table->len; i++) {
    const double re = fabs(table->re[i]);
    const double im = fabs(table->im[i]);
    norm += (long double)re + im;
    if (re > peak) {
      peak = re;
    }
    if (im > peak) {
      peak = im;
    }
  }
  const int exponent = peak > 0 && isfinite(peak) ? ilogb(peak) : 0;
  scale_complex_bound(&table->bound, norm, table->len, exponent, DBL_MIN);
  if (exponent == 0) {
    return;
  }
  const double scale = exponent > -DBL_MAX_EXP ? ldexp(1.0, -exponent) : 0;
  for (size_t i = 0; i < table->len; i++) {
    table->re[i] = scale ? table->re[i] * scale : ldexp(table->re[i], -exponent);
    table->im[i] = scale ? table->im[i] * scale : ldexp(table->im[i], -exponent);
  }
  ctx->scale_exp2 += exponent;
}
static void record_rankwidth_f64_simd_kernel(qsop_solve_stats_t *stats,
                                             const qsop_simd_vtable_t *simd) {
  if (stats == NULL || simd == NULL) {
    return;
  }
  const char *name = qsop_simd_kernel_name(simd);
  if (strcmp(name, "avx512") == 0) {
    stats->simd_kernel = QSOP_SIMD_KERNEL_AVX512;
  } else if (strcmp(name, "avx2") == 0) {
    stats->simd_kernel = QSOP_SIMD_KERNEL_AVX2;
  } else if (strcmp(name, "neon") == 0) {
    stats->simd_kernel = QSOP_SIMD_KERNEL_NEON;
  } else {
    stats->simd_kernel = QSOP_SIMD_KERNEL_SCALAR;
  }
}
static void note_rankwidth_f64_scalar_fallback(const rw_complex64_context_t *ctx, uint64_t ops) {
  if (ctx != NULL && ctx->stats != NULL) {
    qsop_add_saturating_u64(&ctx->stats->simd_scalar_fallback_ops, ops);
  }
}
static void rw_complex_transition_csr_free(rw_complex_transition_csr_t *csr) {
  if (csr == NULL) {
    return;
  }
  free(csr->offsets);
  free(csr->items);
  *csr = (rw_complex_transition_csr_t){0};
}
static uint64_t rw_complex_transition_csr_bytes(const rw_complex_transition_csr_t *csr) {
  if (csr == NULL || csr->left_count == 0) {
    return 0;
  }
  return (uint64_t)(csr->left_count + 1U) * sizeof(uint32_t) +
         csr->transition_count * sizeof(rw_complex_transition32_t);
}
static bool complex_table_store_row(rw_complex_table_t *table, uint32_t signature,
                                    const uint64_t *assignment, size_t words, size_t *out,
                                    qsop_error_t *error) {
  if (!rw_reserve_complex_table(table, table->len + 1U, words, error)) {
    return false;
  }
  const size_t index = table->len++;
  *out = index;
  if (table->signatures) {
    table->signatures[index] = signature;
  }
  qsop_bitset_copy(rw_complex_assignment(table, index, words), assignment, words);
  table->re[index] = 0.0L;
  table->im[index] = 0.0L;
  return true;
}
static bool complex_table_signature_index(rw_complex_table_t *table, uint32_t signature,
                                          const uint64_t *assignment, size_t words, size_t *out,
                                          qsop_error_t *error) {
  size_t slot = signature;
  if (!table->signature_bits) {
    if (table->signature_slots == NULL ||
        (table->len + 1U) * 2U > (table->signature_slots_mask + 1U)) {
      if (!rw_complex_slots_rehash(table, error)) {
        return false;
      }
    }

    const size_t mask = table->signature_slots_mask;
    slot = rw_rep_hash(signature) & mask;
    while (table->signature_slots[slot] != UINT32_MAX) {
      const uint32_t index = table->signature_slots[slot];
      if (table->signatures[index] == signature) {
        *out = index;
        return true;
      }
      slot = (slot + 1U) & mask;
    }
  }
  if (!complex_table_store_row(table, signature, assignment, words, out, error)) {
    return false;
  }
  table->signature_slots[slot] = (uint32_t)*out;
  return true;
}
static bool complex_table_find_signature(const rw_complex_table_t *table, uint32_t signature,
                                         size_t *out) {
  if (table->signature_bits) {
    if (table->signature_slots) {
      *out = table->signature_slots[signature];
      return *out != UINT32_MAX;
    }
    /* Only the zero signature can occur at the root. */
    *out = 0;
    return table->len != 0;
  }
  if (table->signature_slots != NULL && table->signature_slots_mask != 0) {
    const size_t mask = table->signature_slots_mask;
    size_t slot = rw_rep_hash(signature) & mask;
    while (table->signature_slots[slot] != UINT32_MAX) {
      const uint32_t index = table->signature_slots[slot];
      if (table->signatures[index] == signature) {
        *out = index;
        return true;
      }
      slot = (slot + 1U) & mask;
    }
    return false;
  }
  for (size_t i = 0; i < table->len; i++) {
    if (table->signatures[i] == signature) {
      *out = i;
      return true;
    }
  }
  return false;
}
static bool complex64_table_store_row(rw_complex64_table_t *table, uint32_t signature,
                                      const uint64_t *assignment, size_t words, size_t *out,
                                      qsop_error_t *error) {
  if (!rw_reserve_complex64_table(table, table->len + 1U, words, error)) {
    return false;
  }
  const size_t index = table->len++;
  *out = index;
  if (table->signatures) {
    table->signatures[index] = signature;
  }
  qsop_bitset_copy(rw_complex64_assignment(table, index, words), assignment, words);
  table->re[index] = 0.0;
  table->im[index] = 0.0;
  return true;
}
static bool complex64_table_signature_index(rw_complex64_table_t *table, uint32_t signature,
                                            const uint64_t *assignment, size_t words, size_t *out,
                                            qsop_error_t *error) {
  size_t slot = signature;
  if (!table->signature_bits) {
    if (table->signature_slots == NULL ||
        (table->len + 1U) * 2U > (table->signature_slots_mask + 1U)) {
      if (!rw_complex64_slots_rehash(table, error)) {
        return false;
      }
    }

    const size_t mask = table->signature_slots_mask;
    slot = rw_rep_hash(signature) & mask;
    while (table->signature_slots[slot] != UINT32_MAX) {
      const uint32_t index = table->signature_slots[slot];
      if (table->signatures[index] == signature) {
        *out = index;
        return true;
      }
      slot = (slot + 1U) & mask;
    }
  }
  if (!complex64_table_store_row(table, signature, assignment, words, out, error)) {
    return false;
  }
  table->signature_slots[slot] = (uint32_t)*out;
  return true;
}
static bool complex64_table_find_signature(const rw_complex64_table_t *table, uint32_t signature,
                                           size_t *out) {
  if (table->signature_bits) {
    if (table->signature_slots) {
      *out = table->signature_slots[signature];
      return *out != UINT32_MAX;
    }
    /* Only the zero signature can occur at the root. */
    *out = 0;
    return table->len != 0;
  }
  if (table->signature_slots != NULL && table->signature_slots_mask != 0) {
    const size_t mask = table->signature_slots_mask;
    size_t slot = rw_rep_hash(signature) & mask;
    while (table->signature_slots[slot] != UINT32_MAX) {
      const uint32_t index = table->signature_slots[slot];
      if (table->signatures[index] == signature) {
        *out = index;
        return true;
      }
      slot = (slot + 1U) & mask;
    }
    return false;
  }
  for (size_t i = 0; i < table->len; i++) {
    if (table->signatures[i] == signature) {
      *out = i;
      return true;
    }
  }
  return false;
}
static bool solve_leaf_complex(const qsop_instance_t *qsop, const uint64_t *adj,
                               const rw_node_t *node, uint32_t target_mode, size_t words,
                               rw_signature_pool_t *pool, rw_complex_table_t *table,
                               uint64_t *zero_bits, uint64_t *one_bits,
                               uint64_t *signature_bits_buffer, qsop_error_t *error) {
  const size_t w = words == 0 ? 1U : words;
  memset(zero_bits, 0, w * sizeof(*zero_bits));
  memset(one_bits, 0, w * sizeof(*one_bits));
  memset(signature_bits_buffer, 0, w * sizeof(*signature_bits_buffer));

  uint32_t zero_signature = 0;
  uint32_t one_signature = 0;
  qsop_bitset_copy(signature_bits_buffer, qsop_bitset_const_row(adj, words, node->var), words);
  qsop_bitset_clear(signature_bits_buffer, node->var);
  qsop_bitset_set(one_bits, node->var);
  size_t zero = 0;
  size_t one = 0;
  if (!rw_signature_pool_intern(pool, zero_bits, &zero_signature, error) ||
      !rw_signature_pool_intern(pool, signature_bits_buffer, &one_signature, error) ||
      !complex_table_signature_index(table, zero_signature, zero_bits, words, &zero, error) ||
      !complex_table_signature_index(table, one_signature, one_bits, words, &one, error)) {
    return false;
  }
  table->re[zero] += 1.0L;
  long double re = 0.0L;
  long double im = 0.0L;
  const uint64_t k = qsop->unary[node->var] % qsop->r;
  qsop_root_of_unity_l(qsop->r, target_mode, k, &re, &im);
  table->bound.error = qsop_phase_error(qsop->r, target_mode, k, re, im, LDBL_EPSILON);
  table->re[one] += re;
  table->im[one] += im;
  return true;
}
static bool solve_leaf_complex64(const qsop_instance_t *qsop, const uint64_t *adj,
                                 const rw_node_t *node, uint32_t target_mode, size_t words,
                                 rw_signature_pool_t *pool, rw_complex64_table_t *table,
                                 uint64_t *zero_bits, uint64_t *one_bits,
                                 uint64_t *signature_bits_buffer, qsop_error_t *error) {
  const size_t w = words == 0 ? 1U : words;
  memset(zero_bits, 0, w * sizeof(*zero_bits));
  memset(one_bits, 0, w * sizeof(*one_bits));
  memset(signature_bits_buffer, 0, w * sizeof(*signature_bits_buffer));

  uint32_t zero_signature = 0;
  uint32_t one_signature = 0;
  qsop_bitset_copy(signature_bits_buffer, qsop_bitset_const_row(adj, words, node->var), words);
  qsop_bitset_clear(signature_bits_buffer, node->var);
  qsop_bitset_set(one_bits, node->var);
  size_t zero = 0;
  size_t one = 0;
  if (!rw_signature_pool_intern(pool, zero_bits, &zero_signature, error) ||
      !rw_signature_pool_intern(pool, signature_bits_buffer, &one_signature, error) ||
      !complex64_table_signature_index(table, zero_signature, zero_bits, words, &zero, error) ||
      !complex64_table_signature_index(table, one_signature, one_bits, words, &one, error)) {
    return false;
  }
  table->re[zero] += 1.0;
  double re = 0.0;
  double im = 0.0;
  const uint64_t k = qsop->unary[node->var] % qsop->r;
  qsop_root_of_unity_f64(qsop->r, target_mode, k, &re, &im);
  table->bound.error = qsop_phase_error(qsop->r, target_mode, k, re, im, DBL_EPSILON);
  table->re[one] += re;
  table->im[one] += im;
  return true;
}
static uint64_t single_join_pow2(uint32_t dim) {
  return dim >= 64U ? UINT64_MAX : UINT64_C(1) << dim;
}

static uint32_t single_join_entry_dimension(uint64_t entries) {
  uint32_t dim = 0U;
  uint64_t bound = 1U;
  while (bound < entries && dim < 63U) {
    bound <<= 1U;
    dim++;
  }
  return dim;
}

/* Both complex precisions use the same signature coordinates and witnesses. */
typedef struct rw_single_shore {
  size_t len;
  /* The caller owns these arrays. A pairwise or twist join may expand them. */
  uint32_t **signatures;
  uint64_t **signature_bits;
  uint64_t **assignments;
  bool *compact_metadata;
  void *re;
  void *im;
  bool sparse;
} rw_single_shore_t;

typedef struct rw_dense_rows {
  uint32_t *right_indices;
  size_t right_count;
  bool skip_zero;
  uint64_t dense_budget;
  uint64_t workspace;
} rw_dense_rows_t;

typedef struct rw_tripartite_join {
  rw_join_plan_t coords;
  rw_tripartite_t form;
  uint64_t coordinate_ns, compile_ns;
} rw_tripartite_join_t;

/* Bound the error introduced on the stored inputs, then propagate both child
 * radii through the exact signed join: ||J(A,B)||_1 <= ||A||_1 ||B||_1.
 * The pair loop has at most left_len*right_len products in any dot product. */
static long double complex_join_error(rw_complex_bound_t a, rw_complex_bound_t b, size_t left_len,
                                      size_t right_len, rw_single_join_kind_t kind,
                                      const rw_twist_plan_t *twist, const rw_tripartite_t *form,
                                      long double eps) {
  long double depth = (long double)left_len * right_len + 3;
  long double gain = 1;
  long double product_error = 0;
  long double underflow = 0;
  long double norm_a = a.norm, norm_b = b.norm;
  long double rounding_margin = 8;
  if (kind == RW_SINGLE_JOIN_TRIPARTITE) {
    /* A rounded H perturbs its unitary 2-norm by at most 8 eps (one rounded
     * coefficient, add/subtract and multiply; ||abs(H)||_2 = sqrt(2)).
     * The permutations and quarter turns are exact. Each matrix dot product
     * has 2^p_AB terms and ||abs(A) abs(B)||_F <= ||A||_F ||B||_F.
     * Allow the coefficient and complex multiply for gamma as well. */
    const size_t inner = (size_t)1 << form->p_ab;
    depth = 6;
    /* Renormalized components have magnitude < 2, so ||A||_F^2 <= 2 ||A||_1. */
    norm_a = fminl(norm_a, sqrtl(2 * norm_a));
    norm_b = fminl(norm_b, sqrtl(2 * norm_b));
    rounding_margin = 32;
    if (form->strassen_leaf) {
      const size_t side = rw_strassen_side((size_t)1 << form->p_ac, inner, (size_t)1 << form->p_bc);
      product_error = rw_strassen_error_factor(side, inner, form->strassen_leaf, eps);
      const long double min_normal = eps == DBL_EPSILON ? (long double)DBL_MIN : LDBL_MIN;
      underflow = ldexpl(min_normal, 256) * ((long double)form->ngates + 1);
    } else {
      depth += inner;
    }
    for (size_t i = 0; i < form->ngates; i++) {
      depth += form->gates[i].kind == RW_TRI_H;
    }
    /* |gamma| times sqrt(output length) converts the Frobenius error to l1.
     * Round this power of sqrt(2) up to an exact power of two. */
    int power = (int)(form->dim[0] + form->dim[1] + form->dim[2]) -
                (int)(form->p_ab + form->p_ac + form->p_bc + form->g);
    gain = ldexpl(1.0L, (power + 1) / 2);
  } else if (kind == RW_SINGLE_JOIN_TWIST) {
    /* Binning, WHT layers and a dot of 2^c terms. In the unsigned expansion
     * each input pair reaches all 2^p outputs; the inverse's 2^-p cancels
     * its 2^p frequency paths to each output. */
    depth =
        (long double)left_len + right_len + 3 * twist->p + twist->c + ((size_t)1 << twist->c) + 3;
    gain = ldexpl(1.0L, (int)twist->p);
  }
  /* At most 8 eps per layer includes the real operations of complex products.
   * Without Strassen, nonzero input tables have norm >= 1, so one min-normal
   * error per scalar per dot term (at most 2^64 pairs) fits in this margin.
   * prod(1+d_i)-1 <= x/(1-x) <= 2x for x=sum(d_i) <= 1/2. */
  const long double x = 8 * eps * depth;
  const long double local =
      x <= 0.5L ? (2 * x + (1 + 2 * x) * product_error) * gain * norm_a * norm_b + underflow
                : INFINITY;
  const long double error = local + a.error * (b.norm + b.error) + a.norm * b.error;
  return isfinite(error) ? nextafterl(error * (1 + rounding_margin * LDBL_EPSILON), INFINITY)
                         : INFINITY;
}

static long double complex_root_error(rw_complex_bound_t root, long double phase_error,
                                      int exponent) {
  if (root.error == 0 && (root.norm == 0 || phase_error == 0)) {
    return 0;
  }
  const long double error = root.error + root.norm * phase_error;
  return nextafterl(ldexpl(error * (1 + 4 * LDBL_EPSILON), exponent), INFINITY);
}

static void trace_tripartite_profile(qsop_solve_trace_t *trace, uint32_t node_id,
                                     rw_tripartite_profile_t profile) {
  qsop_trace_emit(trace, "rankwidth.single_join.r_A", node_id, profile.r_a, 0);
  qsop_trace_emit(trace, "rankwidth.single_join.r_B", node_id, profile.r_b, 0);
  qsop_trace_emit(trace, "rankwidth.single_join.r_C", node_id, profile.r_c, 0);
  qsop_trace_emit(trace, "rankwidth.single_join.p_AB", node_id, profile.p_ab, 0);
  qsop_trace_emit(trace, "rankwidth.single_join.p_AC", node_id, profile.p_ac, 0);
  qsop_trace_emit(trace, "rankwidth.single_join.p_BC", node_id, profile.p_bc, 0);
  qsop_trace_emit(trace, "rankwidth.single_join.g", node_id, profile.g, 0);
}

/* Shared twist-join scaffolding: the dense bins, the occupancy/back-pointer bookkeeping and
 * the reachability scratch are identical for both precisions, only the value arrays differ. */
typedef struct rw_twist_workspace {
  size_t n_p;       /* 2^p parent coordinates */
  size_t n_pc;      /* 2^{p+c} table cells */
  size_t occ_words; /* bitset words covering n_p */
  uint32_t *first_left;
  uint32_t *first_right;
  uint32_t *pair_left;
  uint32_t *pair_right;
  uint64_t *occ_left;
  uint64_t *occ_right;
  uint32_t *left_coords;  /* occupied left coordinates, in first-seen order */
  uint32_t *right_coords; /* occupied right coordinates, in first-seen order */
  size_t left_coords_len;
  size_t right_coords_len;
  uint64_t *reach_work; /* 2 * n_p transform cells followed by n_p counts */
  void *planes;         /* Four n_pc input planes followed by two n_p output planes. */
  uint64_t *basis_scratch;
  uint64_t *masked;
} rw_twist_workspace_t;

static void rw_twist_workspace_free(rw_twist_workspace_t *ws) {
  if (ws == NULL) {
    return;
  }
  free(ws->first_left);
  free(ws->first_right);
  free(ws->pair_left);
  free(ws->pair_right);
  free(ws->occ_left);
  free(ws->occ_right);
  free(ws->left_coords);
  free(ws->right_coords);
  free(ws->reach_work);
  free(ws->planes);
  free(ws->basis_scratch);
  free(ws->masked);
  *ws = (rw_twist_workspace_t){0};
}

static bool rw_twist_workspace_init(rw_twist_workspace_t *ws, const rw_twist_plan_t *plan,
                                    size_t words, size_t value_size, qsop_error_t *error) {
  *ws = (rw_twist_workspace_t){0};
  const size_t w = words == 0 ? 1U : words;
  ws->n_p = (size_t)1 << plan->p;
  ws->n_pc = (size_t)1 << (plan->p + plan->c);
  ws->occ_words = qsop_bitset_words((uint32_t)ws->n_p);
  ws->first_left = malloc(ws->n_p * sizeof(*ws->first_left));
  ws->first_right = malloc(ws->n_p * sizeof(*ws->first_right));
  ws->pair_left = malloc(ws->n_p * sizeof(*ws->pair_left));
  ws->pair_right = malloc(ws->n_p * sizeof(*ws->pair_right));
  ws->occ_left = calloc(ws->occ_words, sizeof(*ws->occ_left));
  ws->occ_right = calloc(ws->occ_words, sizeof(*ws->occ_right));
  ws->left_coords = malloc(ws->n_p * sizeof(*ws->left_coords));
  ws->right_coords = malloc(ws->n_p * sizeof(*ws->right_coords));
  ws->basis_scratch = calloc(w, sizeof(*ws->basis_scratch));
  ws->masked = calloc(w, sizeof(*ws->masked));
  ws->planes = calloc(4U * ws->n_pc + 2U * ws->n_p, value_size);
  ws->reach_work = malloc(3U * ws->n_p * sizeof(*ws->reach_work));
  if (ws->first_left == NULL || ws->first_right == NULL || ws->pair_left == NULL ||
      ws->pair_right == NULL || ws->occ_left == NULL || ws->occ_right == NULL ||
      ws->left_coords == NULL || ws->right_coords == NULL || ws->basis_scratch == NULL ||
      ws->masked == NULL || ws->planes == NULL || ws->reach_work == NULL) {
    qsop_delegate_refuse(error, "out of memory while allocating rankwidth twist join workspace");
    rw_twist_workspace_free(ws);
    return false;
  }
  memset(ws->first_left, 0xFF, ws->n_p * sizeof(*ws->first_left));
  memset(ws->first_right, 0xFF, ws->n_p * sizeof(*ws->first_right));
  memset(ws->pair_left, 0xFF, ws->n_p * sizeof(*ws->pair_left));
  memset(ws->pair_right, 0xFF, ws->n_p * sizeof(*ws->pair_right));
  return true;
}

static size_t nonzero_rows(const rw_single_shore_t *shore, bool f64, uint32_t *indices) {
  size_t count = 0;
  if (f64) {
    const double *re = shore->re, *im = shore->im;
    for (size_t i = 0; i < shore->len; i++) {
      if (re[i] != 0 || im[i] != 0) {
        if (indices) {
          indices[count] = (uint32_t)i;
        }
        count++;
      }
    }
  } else {
    const long double *re = shore->re, *im = shore->im;
    for (size_t i = 0; i < shore->len; i++) {
      if (re[i] != 0 || im[i] != 0) {
        if (indices) {
          indices[count] = (uint32_t)i;
        }
        count++;
      }
    }
  }
  return count;
}

static rw_signature_view_t shore_signatures(const rw_single_shore_t *shore,
                                            const rw_signature_pool_t *pool) {
  return (rw_signature_view_t){pool, *shore->signatures, *shore->signature_bits};
}

/* The dense cap covers both value planes and full row metadata, including a
 * coordinate-to-row map while building a pairwise table. */
static uint64_t single_dense_bytes(size_t rows, size_t words, size_t value_size) {
  const size_t row_bytes = 2U * (words * sizeof(uint64_t) + value_size) + sizeof(uint32_t);
  return qsop_saturating_mul_u64(rows < 8U ? 8U : rows, row_bytes);
}

static bool reserve_single_dense(rw_complex_table_t *out, rw_complex64_table_t *out64, size_t rows,
                                 size_t words) {
  uint64_t *bits = malloc(rows * words * sizeof(*bits));
  if (!bits) {
    return false;
  }
  if (out64) {
    out64->signature_bits = bits;
    if (rw_reserve_complex64_table(out64, rows, words, NULL)) {
      return true;
    }
    out64->signature_bits = NULL;
  } else {
    out->signature_bits = bits;
    if (rw_reserve_complex_table(out, rows, words, NULL)) {
      return true;
    }
    out->signature_bits = NULL;
  }
  free(bits);
  return false;
}

static void prepare_pair_join(rw_single_join_forecast_t *forecast, rw_join_plan_t *coords,
                              const rw_dense_rows_t *rows, size_t words, rw_complex_table_t *out,
                              rw_complex64_table_t *out64) {
  if (forecast->selected == RW_SINGLE_JOIN_TWIST) {
    forecast->selected = forecast->pairwise;
    forecast->selected_ns = forecast->pairwise_ns;
    forecast->selected_workspace_bytes = forecast->pairwise_workspace_bytes;
  }
  if (coords->active && !(out64 ? out64->sparse : out->sparse)) {
    const uint64_t entries = single_join_pow2(coords->pdim);
    const size_t value_size = out64 ? sizeof(double) : sizeof(long double);
    const uint64_t lookups = (coords->llen + 2U * (uint64_t)coords->rlen) * sizeof(uint64_t);
    const uint64_t map_bytes = entries * sizeof(uint32_t);
    const bool wide = coords->pdim > RW_DENSE_REFERENCE_MAX_DIM ||
                      coords->ldim > RW_DENSE_REFERENCE_MAX_DIM ||
                      coords->rdim > RW_DENSE_REFERENCE_MAX_DIM;
    const bool workspace_fits =
        wide ? rows->workspace >= forecast->selected_workspace_bytes &&
                   lookups + map_bytes <= rows->workspace - forecast->selected_workspace_bytes
             : forecast->use_pair_lookups;
    const uint64_t bytes =
        entries <= SIZE_MAX ? single_dense_bytes((size_t)entries, words, value_size) : UINT64_MAX;
    if (workspace_fits && bytes <= rows->dense_budget && lookups <= rows->dense_budget - bytes) {
      if (!rw_join_plan_pair_arrays(coords, RW_SIGNATURE_INDEX_BITS, NULL)) {
        rw_join_plan_free(coords);
        return;
      }
      if (!reserve_single_dense(out, out64, (size_t)entries, words)) {
        if (wide) {
          rw_join_plan_free(coords);
        }
        return;
      }
      if (out64) {
        out64->signature_slots = coords->sig_memo;
      } else {
        out->signature_slots = coords->sig_memo;
      }
      coords->sig_memo = NULL;
      if (wide) {
        forecast->selected_workspace_bytes += lookups + map_bytes;
      }
      return;
    }
  }
  if (!forecast->use_pair_lookups ||
      !rw_join_plan_pair_arrays(coords, RW_DENSE_REFERENCE_MAX_DIM, NULL)) {
    rw_join_plan_free(coords); /* Fall back to the full signatures. */
  }
}

static bool register_single_parent(const rw_join_plan_t *coords, const rw_single_shore_t *left,
                                   const rw_single_shore_t *right, rw_complex_table_t *out,
                                   rw_complex64_table_t *out64, rw_signature_pool_t *pool,
                                   const uint64_t *outside, uint64_t *scratch_sig, size_t words,
                                   uint64_t dense_budget, qsop_error_t *error) {
  const size_t len = (size_t)1 << coords->pdim;
  const size_t generators = coords->pdim + 1U;
  const size_t value_size = out64 ? sizeof(double) : sizeof(long double);
  if (words && generators > SIZE_MAX / words / sizeof(uint64_t)) {
    qsop_rankwidth_refuse(error, "rankwidth tripartite assignment basis is too large");
    return false;
  }
  uint64_t *assignments = malloc(generators * words * sizeof(*assignments));
  uint64_t *bits = NULL;
  if (single_dense_bytes(len, words, value_size) <= dense_budget) {
    bits = malloc(generators * words * sizeof(*bits));
  }
  uint32_t *signatures = bits ? NULL : malloc(generators * sizeof(*signatures));
  void *re = malloc(len * value_size);
  void *im = malloc(len * value_size);
  bool ok = (bits || signatures) && assignments && re && im;
  if (ok) {
    const rw_signature_view_t ls = shore_signatures(left, pool);
    const rw_signature_view_t rs = shore_signatures(right, pool);
    for (size_t i = 0; ok && i < generators; i++) {
      const size_t coord = i ? (size_t)1 << (i - 1U) : 0U;
      uint64_t *sig = bits ? bits + i * words : scratch_sig;
      rw_join_plan_parent_witness(coords, coord, ls, *left->assignments, rs, *right->assignments,
                                  outside, words, sig, assignments + i * words);
      ok = bits || rw_signature_pool_intern(pool, sig, signatures + i, error);
    }
  } else {
    qsop_rankwidth_refuse(error, "out of memory while allocating rankwidth tripartite table");
  }
  if (!ok) {
    free(bits);
    free(signatures);
    free(assignments);
    free(re);
    free(im);
    return false;
  }
  if (out64) {
    *out64 = (rw_complex64_table_t){.signature_bits = bits,
                                    .signatures = signatures,
                                    .assignments = assignments,
                                    .re = re,
                                    .im = im,
                                    .len = len,
                                    .cap = len,
                                    .compact_metadata = true};
  } else {
    *out = (rw_complex_table_t){.signature_bits = bits,
                                .signatures = signatures,
                                .assignments = assignments,
                                .re = re,
                                .im = im,
                                .len = len,
                                .cap = len,
                                .compact_metadata = true};
  }
  return true;
}

static bool expand_single_shore(const rw_single_shore_t *shore, rw_signature_pool_t *pool,
                                size_t words, uint64_t *scratch_sig, qsop_error_t *error) {
  if (!*shore->compact_metadata) {
    return true;
  }
  if (words && shore->len > SIZE_MAX / words / sizeof(uint64_t)) {
    qsop_rankwidth_refuse(error, "rankwidth single-mode assignment table is too large");
    return false;
  }
  const rw_signature_view_t source = shore_signatures(shore, pool);
  uint64_t *assignments = malloc(shore->len * words * sizeof(*assignments));
  uint64_t *bits = source.bits ? malloc(shore->len * words * sizeof(*bits)) : NULL;
  uint32_t *signatures = bits ? NULL : malloc(shore->len * sizeof(*signatures));
  if ((!bits && !signatures) || !assignments) {
    qsop_rankwidth_refuse(error, "out of memory while expanding rankwidth tripartite table");
    goto failed;
  }
  if (bits) {
    qsop_bitset_zero(bits, words);
  } else if (source.ids) {
    signatures[0] = source.ids[0];
  } else if (!rw_signature_pool_intern(pool, source.bits, signatures, error)) {
    goto failed;
  }
  qsop_bitset_zero(assignments, words);
  const rw_signature_view_t expanded = {pool, signatures, bits};
  for (size_t half = 1U, gen = 1U; half < shore->len; half *= 2U, gen++) {
    const uint64_t *witness = *shore->assignments + gen * words;
    for (size_t i = 0; i < half; i++) {
      uint64_t *signature = bits ? bits + (half + i) * words : scratch_sig;
      qsop_bitset_copy(signature, rw_signature_view_bits(expanded, i), words);
      qsop_bitset_xor(signature, rw_signature_view_bits(source, gen), words);
      if (!bits && !rw_signature_pool_intern(pool, signature, signatures + half + i, error)) {
        goto failed;
      }
      uint64_t *assignment = assignments + (half + i) * words;
      qsop_bitset_copy(assignment, assignments + i * words, words);
      qsop_bitset_xor(assignment, witness, words);
    }
  }
  free(*shore->signature_bits);
  free(*shore->signatures);
  free(*shore->assignments);
  *shore->signature_bits = bits;
  *shore->signatures = signatures;
  *shore->assignments = assignments;
  *shore->compact_metadata = false;
  return true;

failed:
  free(bits);
  free(signatures);
  free(assignments);
  return false;
}

static bool select_single_join(
    const qsop_instance_t *qsop, const uint64_t *adj, rw_signature_pool_t *pool,
    const rw_single_shore_t *left, const rw_single_shore_t *right, rw_complex_table_t *out,
    rw_complex64_table_t *out64, uint64_t *scratch_sig, const uint64_t *left_vars,
    const uint64_t *right_vars, const uint64_t *outside, size_t words, bool want_twist,
    qsop_rankwidth_single_precision_t precision, qsop_rankwidth_single_kernel_t kernel,
    uint64_t materialize_max_pairs, uint64_t memory_budget_bytes, size_t crossover,
    uint64_t live_bytes, uint64_t live_dense_bytes, uint32_t node_id, bool measure,
    qsop_solve_trace_t *trace, rw_single_join_forecast_t *forecast, rw_twist_plan_t *twist_plan,
    rw_tripartite_join_t *tripartite, rw_twist_workspace_t *twist_workspace,
    rw_dense_rows_t *dense_rows, qsop_error_t *error) {
  const size_t value_size = rw_single_value_size(precision);
  dense_rows->dense_budget = live_dense_bytes < RW_COORDINATE_DENSE_BYTES
                                 ? RW_COORDINATE_DENSE_BYTES - live_dense_bytes
                                 : 0;
  const uint64_t start = measure ? qsop_trace_now_ns() : 0;
  const bool tracing = qsop_trace_enabled(trace);
  rw_join_plan_t *coords = &tripartite->coords;
  const bool sparse_children = left->sparse || right->sparse;
  if (!sparse_children) {
    rw_single_join_geometry(shore_signatures(left, pool), *left->assignments, left->len,
                            *left->compact_metadata, shore_signatures(right, pool), right->len,
                            *right->compact_metadata, outside, coords);
  }
  const uint32_t a = coords->active ? coords->ldim : single_join_entry_dimension(left->len);
  const uint32_t b = coords->active ? coords->rdim : single_join_entry_dimension(right->len);
  const uint32_t c = coords->active ? coords->pdim : a + b;
  const uint64_t pairs = qsop_saturating_mul_u64(left->len, right->len);
  const uint64_t parent_count = single_join_pow2(c);
  uint64_t parent_entries = pairs < parent_count ? pairs : parent_count;
  uint64_t realized_dense_pairs = UINT64_MAX;
  size_t right_nonzero = right->len;
  const bool skip_zero = kernel == QSOP_RANKWIDTH_SINGLE_KERNEL_DENSE;
  if (skip_zero) {
    right_nonzero = nonzero_rows(right, out64 != NULL, NULL);
    realized_dense_pairs =
        qsop_saturating_mul_u64(nonzero_rows(left, out64 != NULL, NULL), right_nonzero);
    if (realized_dense_pairs < parent_entries) {
      parent_entries = realized_dense_pairs;
    }
  }
  const bool sparse = sparse_children || (skip_zero && realized_dense_pairs < pairs);
  dense_rows->skip_zero = skip_zero;
  const bool index_right = skip_zero && realized_dense_pairs != 0 && right_nonzero < right->len;
  live_bytes = qsop_saturating_add_u64(
      live_bytes, rw_single_live_bytes(parent_entries, parent_entries, words, value_size));
  if (index_right) {
    live_bytes = qsop_saturating_add_u64(live_bytes, right_nonzero * sizeof(uint32_t));
  }
  uint64_t workspace;
  if (!rw_single_workspace_limit(memory_budget_bytes, live_bytes, &workspace)) {
    qsop_rankwidth_refuse(error, "rankwidth single-mode live tables exceed the memory budget");
    return false;
  }
  dense_rows->workspace = workspace;
  const uint64_t *brows = want_twist ? coords->brow : NULL;
  uint32_t crossing_rank = 0;
  if (coords->active && brows) {
    uint64_t cross[RW_SIGNATURE_INDEX_BITS];
    memcpy(cross, brows, a * sizeof(*cross));
    crossing_rank = qsop_gf2_rank_bitsets(cross, a, b, 1U);
  }
  /* Sparse tables use full signatures without coordinate lookups. */
  *forecast = rw_single_join_forecast(
      kernel, left->len, right->len, parent_entries, a, b, c, crossing_rank, qsop->nvars,
      want_twist, precision, materialize_max_pairs, sparse ? 0 : workspace, realized_dense_pairs);
  bool profile_needed = tracing || kernel == QSOP_RANKWIDTH_SINGLE_KERNEL_TRIPARTITE;
  if (coords->active && !profile_needed && kernel == QSOP_RANKWIDTH_SINGLE_KERNEL_AUTO) {
    rw_single_join_forecast_t trial = *forecast;
    rw_consider_tripartite(&trial, kernel, a, b, c, NULL, precision, crossover, workspace);
    profile_needed = trial.selected == RW_SINGLE_JOIN_TRIPARTITE;
  }
  if (coords->active && profile_needed) {
    const rw_tripartite_profile_t profile =
        rw_tripartite_profile(a, b, c, coords->pleft, coords->pright, brows);
    const rw_single_join_forecast_t incumbent = *forecast;
    rw_consider_tripartite(forecast, kernel, a, b, c, &profile, precision, crossover, workspace);
    if (forecast->selected == RW_SINGLE_JOIN_TRIPARTITE && forecast->feasible) {
      tripartite->coordinate_ns = measure ? qsop_trace_elapsed_ns(start) : 0;
      const uint64_t compile_start = measure ? qsop_trace_now_ns() : 0;
      qsop_error_t *plan_error = kernel == QSOP_RANKWIDTH_SINGLE_KERNEL_AUTO ? NULL : error;
      bool compiled = rw_tripartite_compile(a, b, c, coords->pleft, coords->pright, brows,
                                            &tripartite->form, plan_error);
      tripartite->form.strassen_leaf = forecast->strassen_leaf;
      tripartite->compile_ns = measure ? qsop_trace_elapsed_ns(compile_start) : 0;
      if (!compiled ||
          !register_single_parent(coords, left, right, out, out64, pool, outside, scratch_sig,
                                  words, dense_rows->dense_budget, plan_error)) {
        if (kernel != QSOP_RANKWIDTH_SINGLE_KERNEL_AUTO) {
          return false;
        }
        rw_tripartite_free(&tripartite->form);
        rw_complex_table_free(out);
        rw_complex64_table_free(out64);
        const uint64_t tripartite_ns = forecast->tripartite_ns;
        *forecast = incumbent;
        forecast->tripartite_ns = tripartite_ns;
      }
    }
    trace_tripartite_profile(trace, node_id, profile);
  } else if (!coords->active && tracing) {
    rw_tripartite_profile_t profile;
    const uint64_t *shores[] = {left_vars, right_vars, outside};
    if (sparse_children && rw_structural_tripartite_profile(adj, qsop->nvars, words, shores, NULL,
                                                            !want_twist, &profile, NULL)) {
      trace_tripartite_profile(trace, node_id, profile);
    } else {
      qsop_trace_emit(trace, "rankwidth.single_join.profile_unavailable", node_id, 1, 0);
    }
  }
  if (!forecast->feasible) {
    qsop_delegate_refuse(error, "rankwidth single-mode join policy is infeasible under its limits");
    return false;
  }
  if (forecast->selected != RW_SINGLE_JOIN_TRIPARTITE &&
      (!expand_single_shore(left, pool, words, scratch_sig, error) ||
       !expand_single_shore(right, pool, words, scratch_sig, error))) {
    return false;
  }
  if (sparse) {
    /* Each retained row gets a full signature and a witness from its contributing pair. */
    if (out64) {
      out64->sparse = true;
    } else {
      out->sparse = true;
    }
  }
  dense_rows->right_count = right->len;
  if (index_right) {
    dense_rows->right_indices = malloc(right_nonzero * sizeof(*dense_rows->right_indices));
    if (!dense_rows->right_indices) {
      qsop_delegate_refuse(error, "out of memory while indexing nonzero rankwidth rows");
      return false;
    }
    dense_rows->right_count = nonzero_rows(right, out64 != NULL, dense_rows->right_indices);
  }
  if (forecast->selected == RW_SINGLE_JOIN_TWIST) {
    qsop_error_t *twist_error = rw_single_kernel_is_auto(kernel) ? NULL : error;
    const rw_twist_feasibility_t status =
        rw_twist_plan_build(qsop->nvars, adj, shore_signatures(left, pool), left->len,
                            shore_signatures(right, pool), right->len, left_vars, right_vars,
                            outside, words, want_twist, RW_TWIST_MAX_DIM, twist_plan, twist_error);
    if (status == RW_TWIST_FEASIBLE &&
        rw_twist_workspace_init(twist_workspace, twist_plan, words, value_size, twist_error)) {
      if (single_dense_bytes(twist_workspace->n_p, words, value_size) <= dense_rows->dense_budget) {
        reserve_single_dense(out, out64, twist_workspace->n_p, words);
      }
      return true;
    }
    rw_twist_plan_free(twist_plan);
    if (!rw_single_kernel_is_auto(kernel)) {
      if (status == RW_TWIST_TOO_LARGE) {
        qsop_rankwidth_refuse(error, "rankwidth twist single-mode join exceeds its dimension cap");
      }
      return false;
    }
  }
  if (forecast->selected != RW_SINGLE_JOIN_TRIPARTITE) {
    prepare_pair_join(forecast, coords, dense_rows, words, out, out64);
  }
  return true;
}

static void trace_single_join_forecast(qsop_solve_trace_t *trace, uint32_t node_id,
                                       const rw_single_join_forecast_t *forecast) {
  qsop_trace_emit(trace, "rankwidth.single_join.selected_kernel", node_id,
                  (uint64_t)forecast->selected, 0);
  qsop_trace_emit(trace, "rankwidth.single_join.left_entries", node_id, forecast->left_entries, 0);
  qsop_trace_emit(trace, "rankwidth.single_join.right_entries", node_id, forecast->right_entries,
                  0);
  qsop_trace_emit(trace, "rankwidth.single_join.parent_entries_forecast", node_id,
                  forecast->parent_entries, 0);
  qsop_trace_emit(trace, "rankwidth.single_join.left_dim", node_id, forecast->left_dim, 0);
  qsop_trace_emit(trace, "rankwidth.single_join.right_dim", node_id, forecast->right_dim, 0);
  qsop_trace_emit(trace, "rankwidth.single_join.parent_dim", node_id, forecast->parent_dim, 0);
  qsop_trace_emit(trace, "rankwidth.single_join.crossing_rank", node_id, forecast->crossing_rank,
                  0);
  qsop_trace_emit(trace, "rankwidth.single_join.dense_pairs", node_id, forecast->dense_pairs, 0);
  qsop_trace_emit(trace, "rankwidth.single_join.twist_ops", node_id, forecast->twist_ops, 0);
  qsop_trace_emit(trace, "rankwidth.single_join.predicted_ns", node_id, forecast->selected_ns, 0);
  qsop_trace_emit(trace, "rankwidth.single_join.predicted_pairwise_ns", node_id,
                  forecast->pairwise_ns, 0);
  qsop_trace_emit(trace, "rankwidth.single_join.predicted_twist_ns", node_id, forecast->twist_ns,
                  0);
  qsop_trace_emit(trace, "rankwidth.single_join.predicted_tripartite_ns", node_id,
                  forecast->tripartite_ns, 0);
  qsop_trace_emit(trace, "rankwidth.single_join.predicted_workspace_bytes", node_id,
                  forecast->selected_workspace_bytes, 0);
}
static bool solve_tripartite_join(rw_tripartite_join_t *join, const rw_single_shore_t *left,
                                  const rw_single_shore_t *right, rw_complex_table_t *out,
                                  rw_complex64_table_t *out64, uint64_t *complex_ops,
                                  const qsop_simd_vtable_t *simd, qsop_solve_stats_t *stats,
                                  qsop_solve_trace_t *trace, uint32_t node_id,
                                  rw_complex_bound_t a_bound, rw_complex_bound_t b_bound,
                                  bool *used_strassen, qsop_error_t *error) {
  const rw_join_plan_t *coords = &join->coords;
  const size_t a = (size_t)1 << coords->ldim;
  const size_t b = (size_t)1 << coords->rdim;
  const size_t c = (size_t)1 << coords->pdim;
  rw_tripartite_t *form = &join->form;
  const size_t planned_leaf = form->strassen_leaf;
  const long double eps = out64 ? DBL_EPSILON : LDBL_EPSILON;
  form->strassen_leaf = 0;
  const long double cubic_radius =
      complex_join_error(a_bound, b_bound, a, b, RW_SINGLE_JOIN_TRIPARTITE, NULL, form, eps);
  form->strassen_leaf = planned_leaf;
  if (planned_leaf) {
    const size_t inner = (size_t)1 << form->p_ab;
    const size_t side = rw_strassen_side((size_t)1 << form->p_ac, inner, (size_t)1 << form->p_bc);
    const uint64_t products = UINT64_C(1) << (form->p_ab + form->p_ac + form->p_bc + form->g);
    const qsop_rankwidth_single_precision_t precision =
        out64 ? QSOP_RANKWIDTH_SINGLE_PRECISION_F64 : QSOP_RANKWIDTH_SINGLE_PRECISION_LONG_DOUBLE;
    const uint64_t cubic_ns = rw_tripartite_product_ns(side, inner, products, 0, precision);
    /* These radii include both child errors and the output basis and scale.
     * Try fewer splits if the extra rounding would increase the radius by over 1/16. */
    while (form->strassen_leaf < side) {
      form->strassen_radius = complex_join_error(
          a_bound, b_bound, a, b, RW_SINGLE_JOIN_TRIPARTITE, NULL, form, eps);
      if (isfinite(form->strassen_radius) && form->strassen_radius <= cubic_radius * 1.0625L &&
          rw_tripartite_product_ns(side, inner, products, form->strassen_leaf, precision) <
              cubic_ns) {
        break;
      }
      form->strassen_leaf *= 2;
    }
    if (form->strassen_leaf == side) {
      form->strassen_leaf = 0;
    }
  }
  uint64_t transform_ns = 0, product_ns = 0;
  bool timed = stats != NULL || qsop_trace_enabled(trace);
  uint64_t ops;
  if (out64) {
    uint64_t vectorized_ops = 0;
    ops = rw_tripartite_contract_f64(&join->form, left->re, left->im, right->re, right->im,
                                     out64->re, out64->im, timed ? &transform_ns : NULL,
                                     timed ? &product_ns : NULL, simd, &vectorized_ops);
    if (ops && stats) {
      qsop_add_saturating_u64(&stats->rankwidth_tripartite_simd_vectorized_ops, vectorized_ops);
      qsop_add_saturating_u64(&stats->rankwidth_tripartite_simd_scalar_fallback_ops,
                             ops - vectorized_ops);
    }
  } else {
    ops =
        rw_tripartite_contract_l(&join->form, left->re, left->im, right->re, right->im, out->re,
                                 out->im, timed ? &transform_ns : NULL, timed ? &product_ns : NULL);
  }
  if (!ops) {
    qsop_delegate_refuse(error, "out of memory while allocating rankwidth Strassen scratch");
    return false;
  }
  (out64 ? &out64->bound : &out->bound)->error =
      form->strassen_leaf ? form->strassen_radius : cubic_radius;
  qsop_add_saturating_u64(complex_ops, ops);
  if (stats) {
    stats->rankwidth_tripartite_join_events++;
    qsop_add_saturating_u64(&stats->rankwidth_tripartite_coordinate_ns, join->coordinate_ns);
    qsop_add_saturating_u64(&stats->rankwidth_tripartite_compile_ns, join->compile_ns);
    qsop_add_saturating_u64(&stats->rankwidth_tripartite_transform_ns, transform_ns);
    qsop_add_saturating_u64(&stats->rankwidth_tripartite_product_ns, product_ns);
  }
  qsop_trace_emit(trace, "rankwidth.single_join.coordinates", node_id, a + b, join->coordinate_ns);
  qsop_trace_emit(trace, "rankwidth.single_join.compile", node_id, join->form.ngates,
                  join->compile_ns);
  qsop_trace_emit(trace, "rankwidth.single_join.transforms", node_id, a + b + c, transform_ns);
  qsop_trace_emit(trace, "rankwidth.single_join.products", node_id, (uint64_t)1 << join->form.g,
                  product_ns);
  if (form->strassen_leaf) {
    *used_strassen = true;
    qsop_trace_emit(trace, "rankwidth.single_join.strassen_leaf", node_id, form->strassen_leaf, 0);
  }
  if (form->strassen_leaf != planned_leaf) {
    qsop_trace_emit(trace, "rankwidth.single_join.strassen_bound_limited", node_id, planned_leaf, 0);
  }
  return true;
}
typedef struct rw_single_pair {
  rw_signature_pool_t *pool;
  rw_signature_view_t left;
  rw_signature_view_t right;
  const uint64_t *outside;
  uint64_t *scratch;
  size_t words;
} rw_single_pair_t;

static void single_parent_bits(const rw_single_pair_t *pair, size_t i, size_t j, uint64_t *bits) {
  rw_join_parent_bits(pair->left, i, pair->right, j, pair->outside, pair->words, bits);
}

static inline bool single_pair_transition(const rw_single_pair_t *pair, rw_join_plan_t *plan,
                                          size_t i, size_t j, const uint64_t *left_rep,
                                          uint32_t *signature, bool *sign_flip,
                                          qsop_error_t *error) {
  uint32_t *memo = NULL;
  if (plan->active) {
    const uint64_t coord = rw_join_plan_parent_coord(plan, i, j);
    *sign_flip = rw_join_plan_parity(plan, i, j) != 0;
    if (!plan->sig_memo) {
      *signature = (uint32_t)coord;
      return true;
    }
    memo = &plan->sig_memo[coord];
  } else {
    *sign_flip =
        (qsop_bitset_popcount_intersection_simd(left_rep, rw_signature_view_bits(pair->right, j),
                                                pair->words, rankwidth_bitset_simd()) &
         1U) != 0;
  }
  return rw_join_parent_signature(pair->pool, memo, pair->left, i, pair->right, j, pair->outside,
                                  pair->words, pair->scratch, signature, error);
}

static bool solve_join_complex_pairwise(rw_signature_pool_t *pool, const rw_complex_table_t *left,
                                        const rw_complex_table_t *right, rw_complex_context_t *ctx,
                                        rw_complex_table_t *out, const uint64_t *outside,
                                        uint64_t *scratch_sig, uint64_t *parent_assignment,
                                        size_t words, rw_join_plan_t *plan, bool dense,
                                        const rw_dense_rows_t *rows, qsop_error_t *error) {
  const rw_single_pair_t pair = {
      pool,
      {pool, left->signatures, left->signature_bits},
      {pool, right->signatures, right->signature_bits},
      outside,
      scratch_sig,
      words,
  };
  const qsop_simd_vtable_t *simd = rankwidth_bitset_simd();
  for (size_t i = 0; i < left->len; i++) {
    const uint64_t *left_rep = rw_complex_assignment(left, i, words);
    const long double left_re = left->re[i];
    const long double left_im = left->im[i];
    const bool left_zero = left_re == 0 && left_im == 0;
    if (rows->skip_zero && left_zero) {
      continue;
    }
    for (size_t k = 0; k < rows->right_count; k++) {
      const size_t j = rows->right_indices ? rows->right_indices[k] : k;
      const long double right_re = right->re[j];
      const long double right_im = right->im[j];
      const bool right_zero = right_re == 0 && right_im == 0;
      const uint64_t *right_rep = rw_complex_assignment(right, j, words);
      uint32_t signature;
      bool sign_flip;
      if (!single_pair_transition(&pair, plan, i, j, left_rep, &signature, &sign_flip, error)) {
        return false;
      }

      size_t out_index = 0;
      if (!complex_table_find_signature(out, signature, &out_index)) {
        qsop_bitset_copy(parent_assignment, left_rep, words);
        qsop_bitset_or_simd(parent_assignment, right_rep, words, simd);
        if (!complex_table_signature_index(out, signature, parent_assignment, words, &out_index,
                                           error)) {
          return false;
        }
        if (out->signature_bits) {
          single_parent_bits(&pair, i, j, out->signature_bits + out_index * words);
        }
      }
      if (dense && (left_zero || right_zero)) {
        continue;
      }
      long double product_re = left_re * right_re - left_im * right_im;
      long double product_im = left_re * right_im + left_im * right_re;
      if (sign_flip) {
        product_re *= ctx->sign_re;
        product_im *= ctx->sign_re;
      }
      out->re[out_index] += product_re;
      out->im[out_index] += product_im;
      ctx->complex_ops++;
    }
  }
  return true;
}
static bool solve_join_complex64_pairwise(
    rw_signature_pool_t *pool, const rw_complex64_table_t *left, const rw_complex64_table_t *right,
    rw_complex64_context_t *ctx, rw_complex64_table_t *out, const uint64_t *outside,
    uint64_t *scratch_sig, uint64_t *parent_assignment, size_t words, rw_join_plan_t *plan,
    bool dense, const rw_dense_rows_t *rows, qsop_error_t *error) {
  const rw_single_pair_t pair = {
      pool,
      {pool, left->signatures, left->signature_bits},
      {pool, right->signatures, right->signature_bits},
      outside,
      scratch_sig,
      words,
  };
  const qsop_simd_vtable_t *simd = ctx->simd;
  uint64_t scalar_ops = 0;
  for (size_t i = 0; i < left->len; i++) {
    const uint64_t *left_rep = rw_complex64_assignment(left, i, words);
    const double left_re = left->re[i];
    const double left_im = left->im[i];
    const bool left_zero = left_re == 0 && left_im == 0;
    if (rows->skip_zero && left_zero) {
      continue;
    }
    for (size_t k = 0; k < rows->right_count; k++) {
      const size_t j = rows->right_indices ? rows->right_indices[k] : k;
      const double right_re = right->re[j];
      const double right_im = right->im[j];
      const bool right_zero = right_re == 0 && right_im == 0;
      const uint64_t *right_rep = rw_complex64_assignment(right, j, words);
      uint32_t signature;
      bool sign_flip;
      if (!single_pair_transition(&pair, plan, i, j, left_rep, &signature, &sign_flip, error)) {
        return false;
      }

      size_t out_index = 0;
      if (!complex64_table_find_signature(out, signature, &out_index)) {
        qsop_bitset_copy(parent_assignment, left_rep, words);
        qsop_bitset_or_simd(parent_assignment, right_rep, words, simd);
        if (!complex64_table_signature_index(out, signature, parent_assignment, words, &out_index,
                                             error)) {
          return false;
        }
        if (out->signature_bits) {
          single_parent_bits(&pair, i, j, out->signature_bits + out_index * words);
        }
      }
      if (dense && (left_zero || right_zero)) {
        continue;
      }
      double product_re = left_re * right_re - left_im * right_im;
      double product_im = left_re * right_im + left_im * right_re;
      if (sign_flip) {
        product_re *= ctx->sign_re;
        product_im *= ctx->sign_re;
      }
      out->re[out_index] += product_re;
      out->im[out_index] += product_im;
      ctx->complex_ops++;
      scalar_ops++;
    }
  }
  note_rankwidth_f64_scalar_fallback(ctx, scalar_ops);
  return true;
}
/* Record the first row landing on a coordinate, so the scatter-back has a witness pair from
 * which to rebuild the parent signature and its representative assignment. */
static void rw_twist_note_occupancy(rw_twist_workspace_t *ws, bool left, size_t coord, size_t row) {
  uint32_t *first = left ? ws->first_left : ws->first_right;
  if (first[coord] != UINT32_MAX) {
    return;
  }
  first[coord] = (uint32_t)row;
  qsop_bitset_set(left ? ws->occ_left : ws->occ_right, (uint32_t)coord);
  if (left) {
    ws->left_coords[ws->left_coords_len++] = (uint32_t)coord;
  } else {
    ws->right_coords[ws->right_coords_len++] = (uint32_t)coord;
  }
}

/* Mark which parent coordinates are actually realized by some occupied (w1, w2) pair, and
 * store one witness pair per coordinate. Reachability is decided exactly -- never by testing
 * the magnitude of a transformed value, which would be numerical garbage for unreachable
 * coordinates and would also leave no witness from which to build a parent signature. */
static bool rw_twist_mark_reachable(rw_twist_workspace_t *ws, uint32_t p, qsop_error_t *error) {
  if (ws->left_coords_len == 0 || ws->right_coords_len == 0) {
    return true;
  }

  /* How many parent coordinates are realized at all, counted exactly by an XOR convolution of
   * the two occupancy indicators over F_2^p modulo a Mersenne prime. This costs 2^p*p, which is
   * dominated by the join's own transforms, and it gives the witness scan below a termination
   * target: without one, that scan degenerates badly when one side is dense and the other
   * sparse (every coordinate would sweep most of the dense list before matching). */
  uint64_t *reach_counts = ws->reach_work + 2U * ws->n_p;
  if (!rw_twist_reach_counts(ws->occ_left, ws->occ_right, p, ws->reach_work, reach_counts, error)) {
    return false;
  }
  size_t reachable = 0;
  for (size_t w = 0; w < ws->n_p; w++) {
    if (reach_counts[w] != 0) {
      reachable++;
    }
  }
  if (reachable == 0) {
    return true;
  }

  /* One witness pair per realized coordinate. Every reachable coordinate is w1 ^ w2 for some
   * occupied pair, so walking the pairs finds them all; stopping as soon as the exact count is
   * met keeps this from running the full product once coverage is complete. */
  size_t witnessed = 0;
  for (size_t a = 0; a < ws->left_coords_len && witnessed < reachable; a++) {
    const uint32_t w1 = ws->left_coords[a];
    for (size_t b = 0; b < ws->right_coords_len; b++) {
      const uint32_t w = w1 ^ ws->right_coords[b];
      if (ws->pair_left[w] == UINT32_MAX) {
        ws->pair_left[w] = ws->first_left[w1];
        ws->pair_right[w] = ws->first_right[ws->right_coords[b]];
        if (++witnessed == reachable) {
          break;
        }
      }
    }
  }
  return true;
}

/* Work reported in join_pairs includes butterflies, products, scaling and binning. */
static uint64_t rw_twist_op_count(const rw_twist_plan_t *plan, size_t left_len, size_t right_len) {
  const size_t n_pc = (size_t)1 << (plan->p + plan->c);
  const size_t n_p = (size_t)1 << plan->p;
  uint64_t ops = 0;
  ops += (uint64_t)plan->c * (uint64_t)(n_pc >> 1U);      /* twist-axis WHT of Gamma */
  ops += 2U * (uint64_t)plan->p * (uint64_t)(n_pc >> 1U); /* parent-axis WHT of Phi, Gamma */
  ops += (uint64_t)n_pc;                                  /* pointwise multiply-accumulate */
  ops += (uint64_t)plan->p * (uint64_t)(n_p >> 1U);       /* inverse parent-axis WHT */
  ops += (uint64_t)n_p;                                   /* 2^-p scaling */
  ops = qsop_saturating_add_u64(ops, (uint64_t)left_len);
  return qsop_saturating_add_u64(ops, (uint64_t)right_len);
}

/* The twist-diagonalized join (thm:fast-join-wht): bin both child tables into dense
 * [2^p][2^c] arrays keyed by (parent coordinate, twist coordinate), Walsh-Hadamard the twist
 * axis of Gamma to diagonalize the sign kernel, Walsh-Hadamard the parent axis of both to
 * diagonalize the XOR convolution, contract, and invert -- O(2^{p+c}(p+c) + |U| + |V|)
 * instead of the |U|*|V| pairwise scan. */
static bool solve_join_complex_twist(rw_twist_workspace_t *ws, rw_signature_pool_t *pool,
                                     const rw_complex_table_t *left,
                                     const rw_complex_table_t *right, rw_complex_context_t *ctx,
                                     rw_complex_table_t *out, const uint64_t *outside,
                                     const uint64_t *right_vars, const rw_twist_plan_t *plan,
                                     uint64_t *scratch_sig, uint64_t *parent_assignment,
                                     size_t words, qsop_error_t *error) {
  if (left->len > UINT32_MAX || right->len > UINT32_MAX) {
    qsop_rankwidth_refuse(error, "rankwidth twist single-mode table is too large");
    return false;
  }
  const rw_single_pair_t pair = {
      pool,
      {pool, left->signatures, left->signature_bits},
      {pool, right->signatures, right->signature_bits},
      outside,
      scratch_sig,
      words,
  };
  const qsop_simd_vtable_t *simd = rankwidth_bitset_simd();
  const uint32_t p = plan->p;
  const uint32_t c = plan->c;

  long double *phi_re = ws->planes;
  long double *phi_im = phi_re + ws->n_pc;
  long double *gam_re = phi_im + ws->n_pc;
  long double *gam_im = gam_re + ws->n_pc;
  long double *acc_re = gam_im + ws->n_pc;
  long double *acc_im = acc_re + ws->n_p;

  for (size_t i = 0; i < left->len; i++) {
    const uint64_t *bits = rw_signature_view_bits(pair.left, i);
    qsop_bitset_copy(ws->masked, bits, words);
    qsop_bitset_and(ws->masked, outside, words);
    uint64_t w1 = 0;
    if (!rw_dense_basis_coord(&plan->parent_basis, ws->masked, ws->basis_scratch, &w1, error)) {
      return false;
    }
    uint64_t s = 0;
    if (c > 0) {
      qsop_bitset_copy(ws->masked, bits, words);
      qsop_bitset_and(ws->masked, right_vars, words);
      if (!rw_dense_basis_coord(&plan->cross_basis, ws->masked, ws->basis_scratch, &s, error)) {
        return false;
      }
    }
    const size_t index = ((size_t)w1 << c) | (size_t)s;
    phi_re[index] += left->re[i];
    phi_im[index] += left->im[i];
    rw_twist_note_occupancy(ws, true, (size_t)w1, i);
  }
  for (size_t j = 0; j < right->len; j++) {
    const uint64_t *bits = rw_signature_view_bits(pair.right, j);
    qsop_bitset_copy(ws->masked, bits, words);
    qsop_bitset_and(ws->masked, outside, words);
    uint64_t w2 = 0;
    if (!rw_dense_basis_coord(&plan->parent_basis, ws->masked, ws->basis_scratch, &w2, error)) {
      return false;
    }
    size_t t = 0;
    for (uint32_t jb = 0; jb < c; jb++) {
      if (qsop_bitset_get(bits, plan->gen_vertex[jb])) {
        t |= (size_t)1 << jb;
      }
    }
    const size_t index = ((size_t)w2 << c) | t;
    gam_re[index] += right->re[j];
    gam_im[index] += right->im[j];
    rw_twist_note_occupancy(ws, false, (size_t)w2, j);
  }

  if (c > 0) {
    rw_twist_wht_cols_l(gam_re, gam_im, p, c);
  }
  rw_twist_wht_rows_l(phi_re, phi_im, p, c);
  rw_twist_wht_rows_l(gam_re, gam_im, p, c);
  for (size_t wcoord = 0; wcoord < ws->n_p; wcoord++) {
    long double sum_re = 0.0L;
    long double sum_im = 0.0L;
    for (size_t t = 0; t < ((size_t)1 << c); t++) {
      const size_t index = (wcoord << c) | t;
      sum_re += phi_re[index] * gam_re[index] - phi_im[index] * gam_im[index];
      sum_im += phi_re[index] * gam_im[index] + phi_im[index] * gam_re[index];
    }
    acc_re[wcoord] = sum_re;
    acc_im[wcoord] = sum_im;
  }
  rw_twist_wht_rows_l(acc_re, acc_im, p, 0U);
  {
    const long double scale = ldexpl(1.0L, -(int)p);
    for (size_t wcoord = 0; wcoord < ws->n_p; wcoord++) {
      acc_re[wcoord] *= scale;
      acc_im[wcoord] *= scale;
    }
  }

  if (!rw_twist_mark_reachable(ws, p, error)) {
    return false;
  }
  for (size_t wcoord = 0; wcoord < ws->n_p; wcoord++) {
    if (ws->pair_left[wcoord] == UINT32_MAX) {
      continue;
    }
    const size_t i = ws->pair_left[wcoord];
    const size_t j = ws->pair_right[wcoord];
    size_t out_index = out->len;
    uint64_t *bits = out->signature_bits ? out->signature_bits + out_index * words : scratch_sig;
    single_parent_bits(&pair, i, j, bits);
    qsop_bitset_copy(parent_assignment, rw_complex_assignment(left, i, words), words);
    qsop_bitset_or_simd(parent_assignment, rw_complex_assignment(right, j, words), words, simd);
    uint32_t signature = 0;
    if (out->signature_bits) {
      if (!complex_table_store_row(out, signature, parent_assignment, words, &out_index, error)) {
        return false;
      }
    } else if (!rw_signature_pool_intern(pool, bits, &signature, error) ||
               !complex_table_signature_index(out, signature, parent_assignment, words, &out_index,
                                              error)) {
      return false;
    }
    out->re[out_index] += acc_re[wcoord];
    out->im[out_index] += acc_im[wcoord];
  }

  ctx->complex_ops =
      qsop_saturating_add_u64(ctx->complex_ops, rw_twist_op_count(plan, left->len, right->len));
  return true;
}
/* f64 twin of solve_join_complex_twist. The Walsh-Hadamard butterflies are scalar (the
 * contiguous f64 SIMD vtable has no transform entry), so the transform work is reported as a
 * scalar fallback. */
static bool solve_join_complex64_twist(
    rw_twist_workspace_t *ws, rw_signature_pool_t *pool, const rw_complex64_table_t *left,
    const rw_complex64_table_t *right, rw_complex64_context_t *ctx, rw_complex64_table_t *out,
    const uint64_t *outside, const uint64_t *right_vars, const rw_twist_plan_t *plan,
    uint64_t *scratch_sig, uint64_t *parent_assignment, size_t words, qsop_error_t *error) {
  if (left->len > UINT32_MAX || right->len > UINT32_MAX) {
    qsop_rankwidth_refuse(error, "rankwidth twist single-mode table is too large");
    return false;
  }
  const rw_single_pair_t pair = {
      pool,
      {pool, left->signatures, left->signature_bits},
      {pool, right->signatures, right->signature_bits},
      outside,
      scratch_sig,
      words,
  };
  const qsop_simd_vtable_t *simd = ctx->simd;
  const uint32_t p = plan->p;
  const uint32_t c = plan->c;

  double *phi_re = ws->planes;
  double *phi_im = phi_re + ws->n_pc;
  double *gam_re = phi_im + ws->n_pc;
  double *gam_im = gam_re + ws->n_pc;
  double *acc_re = gam_im + ws->n_pc;
  double *acc_im = acc_re + ws->n_p;

  for (size_t i = 0; i < left->len; i++) {
    const uint64_t *bits = rw_signature_view_bits(pair.left, i);
    qsop_bitset_copy(ws->masked, bits, words);
    qsop_bitset_and(ws->masked, outside, words);
    uint64_t w1 = 0;
    if (!rw_dense_basis_coord(&plan->parent_basis, ws->masked, ws->basis_scratch, &w1, error)) {
      return false;
    }
    uint64_t s = 0;
    if (c > 0) {
      qsop_bitset_copy(ws->masked, bits, words);
      qsop_bitset_and(ws->masked, right_vars, words);
      if (!rw_dense_basis_coord(&plan->cross_basis, ws->masked, ws->basis_scratch, &s, error)) {
        return false;
      }
    }
    const size_t index = ((size_t)w1 << c) | (size_t)s;
    phi_re[index] += left->re[i];
    phi_im[index] += left->im[i];
    rw_twist_note_occupancy(ws, true, (size_t)w1, i);
  }
  for (size_t j = 0; j < right->len; j++) {
    const uint64_t *bits = rw_signature_view_bits(pair.right, j);
    qsop_bitset_copy(ws->masked, bits, words);
    qsop_bitset_and(ws->masked, outside, words);
    uint64_t w2 = 0;
    if (!rw_dense_basis_coord(&plan->parent_basis, ws->masked, ws->basis_scratch, &w2, error)) {
      return false;
    }
    size_t t = 0;
    for (uint32_t jb = 0; jb < c; jb++) {
      if (qsop_bitset_get(bits, plan->gen_vertex[jb])) {
        t |= (size_t)1 << jb;
      }
    }
    const size_t index = ((size_t)w2 << c) | t;
    gam_re[index] += right->re[j];
    gam_im[index] += right->im[j];
    rw_twist_note_occupancy(ws, false, (size_t)w2, j);
  }

  if (c > 0) {
    rw_twist_wht_cols_f64(gam_re, gam_im, p, c);
  }
  rw_twist_wht_rows_f64(phi_re, phi_im, p, c);
  rw_twist_wht_rows_f64(gam_re, gam_im, p, c);
  for (size_t wcoord = 0; wcoord < ws->n_p; wcoord++) {
    double sum_re = 0.0;
    double sum_im = 0.0;
    for (size_t t = 0; t < ((size_t)1 << c); t++) {
      const size_t index = (wcoord << c) | t;
      sum_re += phi_re[index] * gam_re[index] - phi_im[index] * gam_im[index];
      sum_im += phi_re[index] * gam_im[index] + phi_im[index] * gam_re[index];
    }
    acc_re[wcoord] = sum_re;
    acc_im[wcoord] = sum_im;
  }
  rw_twist_wht_rows_f64(acc_re, acc_im, p, 0U);
  {
    const double scale = ldexpl(1.0L, -(int)p);
    for (size_t wcoord = 0; wcoord < ws->n_p; wcoord++) {
      acc_re[wcoord] *= scale;
      acc_im[wcoord] *= scale;
    }
  }

  if (!rw_twist_mark_reachable(ws, p, error)) {
    return false;
  }
  for (size_t wcoord = 0; wcoord < ws->n_p; wcoord++) {
    if (ws->pair_left[wcoord] == UINT32_MAX) {
      continue;
    }
    const size_t i = ws->pair_left[wcoord];
    const size_t j = ws->pair_right[wcoord];
    size_t out_index = out->len;
    uint64_t *bits = out->signature_bits ? out->signature_bits + out_index * words : scratch_sig;
    single_parent_bits(&pair, i, j, bits);
    qsop_bitset_copy(parent_assignment, rw_complex64_assignment(left, i, words), words);
    qsop_bitset_or_simd(parent_assignment, rw_complex64_assignment(right, j, words), words, simd);
    uint32_t signature = 0;
    if (out->signature_bits) {
      if (!complex64_table_store_row(out, signature, parent_assignment, words, &out_index, error)) {
        return false;
      }
    } else if (!rw_signature_pool_intern(pool, bits, &signature, error) ||
               !complex64_table_signature_index(out, signature, parent_assignment, words,
                                                &out_index, error)) {
      return false;
    }
    out->re[out_index] += acc_re[wcoord];
    out->im[out_index] += acc_im[wcoord];
  }

  {
    const uint64_t ops = rw_twist_op_count(plan, left->len, right->len);
    ctx->complex_ops = qsop_saturating_add_u64(ctx->complex_ops, ops);
    note_rankwidth_f64_scalar_fallback(ctx, ops);
  }
  return true;
}
static bool rw_complex_transition_csr_build(rw_signature_pool_t *pool,
                                            const rw_complex_table_t *left,
                                            const rw_complex_table_t *right,
                                            rw_complex_table_t *out, const uint64_t *outside,
                                            uint64_t *scratch_sig, uint64_t *parent_assignment,
                                            size_t words, rw_complex_transition_csr_t *csr,
                                            rw_join_plan_t *plan, qsop_error_t *error) {
  if (left->len > UINT32_MAX || right->len > UINT32_MAX) {
    qsop_rankwidth_refuse(error, "rankwidth single-mode materialized join table is too large");
    return false;
  }
  const rw_single_pair_t pair = {
      pool,
      {pool, left->signatures, left->signature_bits},
      {pool, right->signatures, right->signature_bits},
      outside,
      scratch_sig,
      words,
  };
  const qsop_simd_vtable_t *simd = rankwidth_bitset_simd();
  uint32_t *counts = calloc(left->len == 0 ? 1U : left->len, sizeof(*counts));
  if (counts == NULL) {
    qsop_delegate_refuse(error,
                         "out of memory while building rankwidth single-mode transition counts");
    return false;
  }

  uint64_t total = 0;
  for (uint32_t i = 0; i < (uint32_t)left->len; i++) {
    const uint64_t *left_rep = rw_complex_assignment(left, i, words);
    for (uint32_t j = 0; j < (uint32_t)right->len; j++) {
      uint32_t signature;
      bool sign_flip;
      if (!single_pair_transition(&pair, plan, i, j, left_rep, &signature, &sign_flip, error)) {
        free(counts);
        return false;
      }
      size_t out_index;
      if (!complex_table_find_signature(out, signature, &out_index)) {
        const uint64_t *right_rep = rw_complex_assignment(right, j, words);
        qsop_bitset_copy(parent_assignment, left_rep, words);
        qsop_bitset_or_simd(parent_assignment, right_rep, words, simd);
        if (!complex_table_signature_index(out, signature, parent_assignment, words, &out_index,
                                           error)) {
          free(counts);
          return false;
        }
        if (out->signature_bits) {
          single_parent_bits(&pair, i, j, out->signature_bits + out_index * words);
        }
      }
      counts[i]++;
      total++;
      if (total > UINT32_MAX) {
        free(counts);
        qsop_delegate_refuse(error,
                             "rankwidth single-mode materialized join has too many transitions");
        return false;
      }
    }
  }

  uint32_t *offsets = malloc((left->len + 1U) * sizeof(*offsets));
  rw_complex_transition32_t *items = total == 0 ? NULL : malloc((size_t)total * sizeof(*items));
  if (offsets == NULL || (total != 0 && items == NULL)) {
    free(counts);
    free(offsets);
    free(items);
    qsop_delegate_refuse(error, "out of memory while building rankwidth single-mode transitions");
    return false;
  }
  offsets[0] = 0;
  for (uint32_t i = 0; i < (uint32_t)left->len; i++) {
    offsets[i + 1U] = offsets[i] + counts[i];
  }
  memcpy(counts, offsets, left->len * sizeof(*counts));

  for (uint32_t i = 0; i < (uint32_t)left->len; i++) {
    const uint64_t *left_rep = rw_complex_assignment(left, i, words);
    for (uint32_t j = 0; j < (uint32_t)right->len; j++) {
      uint32_t signature;
      bool sign_flip;
      if (!single_pair_transition(&pair, plan, i, j, left_rep, &signature, &sign_flip, error)) {
        free(counts);
        free(offsets);
        free(items);
        return false;
      }
      size_t parent_index = 0;
      if (!complex_table_find_signature(out, signature, &parent_index)) {
        free(counts);
        free(offsets);
        free(items);
        qsop_set_error(error, "internal error: missing rankwidth single-mode parent signature");
        return false;
      }
      const uint32_t pos = counts[i]++;
      items[pos] = (rw_complex_transition32_t){
          .right_index = j,
          .parent_index = (uint32_t)parent_index,
          .flags = sign_flip ? 1U : 0U,
      };
    }
  }

  free(counts);
  *csr = (rw_complex_transition_csr_t){
      .left_count = (uint32_t)left->len,
      .offsets = offsets,
      .items = items,
      .transition_count = total,
  };
  return true;
}
static void rw_execute_complex_transition_csr(const rw_complex_transition_csr_t *csr,
                                              const rw_complex_table_t *left,
                                              const rw_complex_table_t *right,
                                              rw_complex_context_t *ctx, rw_complex_table_t *out) {
  for (uint32_t i = 0; i < csr->left_count; i++) {
    const long double left_re = left->re[i];
    const long double left_im = left->im[i];
    for (uint32_t p = csr->offsets[i]; p < csr->offsets[i + 1U]; p++) {
      const rw_complex_transition32_t *t = &csr->items[p];
      const uint32_t j = t->right_index;
      long double product_re = left_re * right->re[j] - left_im * right->im[j];
      long double product_im = left_re * right->im[j] + left_im * right->re[j];
      if ((t->flags & 1U) != 0) {
        product_re *= ctx->sign_re;
        product_im *= ctx->sign_re;
      }
      out->re[t->parent_index] += product_re;
      out->im[t->parent_index] += product_im;
      ctx->complex_ops++;
    }
  }
}
static bool rw_complex64_transition_csr_build(rw_signature_pool_t *pool,
                                              const rw_complex64_table_t *left,
                                              const rw_complex64_table_t *right,
                                              rw_complex64_table_t *out, const uint64_t *outside,
                                              uint64_t *scratch_sig, uint64_t *parent_assignment,
                                              size_t words, rw_complex_transition_csr_t *csr,
                                              rw_join_plan_t *plan, qsop_error_t *error) {
  if (left->len > UINT32_MAX || right->len > UINT32_MAX) {
    qsop_rankwidth_refuse(error,
                          "rankwidth double single-mode materialized join table is too large");
    return false;
  }
  const rw_single_pair_t pair = {
      pool,
      {pool, left->signatures, left->signature_bits},
      {pool, right->signatures, right->signature_bits},
      outside,
      scratch_sig,
      words,
  };
  const qsop_simd_vtable_t *simd = rankwidth_bitset_simd();
  uint32_t *counts = calloc(left->len == 0 ? 1U : left->len, sizeof(*counts));
  if (counts == NULL) {
    qsop_delegate_refuse(
        error, "out of memory while building rankwidth double single-mode transition counts");
    return false;
  }

  uint64_t total = 0;
  for (uint32_t i = 0; i < (uint32_t)left->len; i++) {
    const uint64_t *left_rep = rw_complex64_assignment(left, i, words);
    for (uint32_t j = 0; j < (uint32_t)right->len; j++) {
      uint32_t signature;
      bool sign_flip;
      if (!single_pair_transition(&pair, plan, i, j, left_rep, &signature, &sign_flip, error)) {
        free(counts);
        return false;
      }
      size_t out_index;
      if (!complex64_table_find_signature(out, signature, &out_index)) {
        const uint64_t *right_rep = rw_complex64_assignment(right, j, words);
        qsop_bitset_copy(parent_assignment, left_rep, words);
        qsop_bitset_or_simd(parent_assignment, right_rep, words, simd);
        if (!complex64_table_signature_index(out, signature, parent_assignment, words, &out_index,
                                             error)) {
          free(counts);
          return false;
        }
        if (out->signature_bits) {
          single_parent_bits(&pair, i, j, out->signature_bits + out_index * words);
        }
      }
      counts[i]++;
      total++;
      if (total > UINT32_MAX) {
        free(counts);
        qsop_delegate_refuse(
            error, "rankwidth double single-mode materialized join has too many transitions");
        return false;
      }
    }
  }

  uint32_t *offsets = malloc((left->len + 1U) * sizeof(*offsets));
  rw_complex_transition32_t *items = total == 0 ? NULL : malloc((size_t)total * sizeof(*items));
  if (offsets == NULL || (total != 0 && items == NULL)) {
    free(counts);
    free(offsets);
    free(items);
    qsop_delegate_refuse(error,
                         "out of memory while building rankwidth double single-mode transitions");
    return false;
  }
  offsets[0] = 0;
  for (uint32_t i = 0; i < (uint32_t)left->len; i++) {
    offsets[i + 1U] = offsets[i] + counts[i];
  }
  /* Two cursors per row, growing toward each other: flag=0 items fill from the front, flag=1
   * items fill from the back. Each row ends up stably partitioned (all flag=0 before all
   * flag=1, though the flag=1 sub-run lands in reverse right_index order) without needing to
   * know each row's flag=1 count ahead of time -- rw_complex64_execute_row below relies on this
   * partition to scale each sign class with one complex_scale_f64 call instead of a branch per
   * item. */
  uint32_t *back = malloc((left->len == 0 ? 1U : left->len) * sizeof(*back));
  if (back == NULL) {
    free(counts);
    free(offsets);
    free(items);
    qsop_delegate_refuse(error,
                         "out of memory while building rankwidth double single-mode transitions");
    return false;
  }
  memcpy(counts, offsets, left->len * sizeof(*counts));
  for (uint32_t i = 0; i < (uint32_t)left->len; i++) {
    back[i] = offsets[i + 1U] - 1U;
  }

  for (uint32_t i = 0; i < (uint32_t)left->len; i++) {
    const uint64_t *left_rep = rw_complex64_assignment(left, i, words);
    for (uint32_t j = 0; j < (uint32_t)right->len; j++) {
      uint32_t signature;
      bool sign_flip;
      if (!single_pair_transition(&pair, plan, i, j, left_rep, &signature, &sign_flip, error)) {
        free(counts);
        free(offsets);
        free(items);
        free(back);
        return false;
      }
      size_t parent_index = 0;
      if (!complex64_table_find_signature(out, signature, &parent_index)) {
        free(counts);
        free(offsets);
        free(items);
        free(back);
        qsop_set_error(error,
                       "internal error: missing rankwidth double single-mode parent signature");
        return false;
      }
      const uint32_t pos = sign_flip ? back[i]-- : counts[i]++;
      items[pos] = (rw_complex_transition32_t){
          .right_index = j,
          .parent_index = (uint32_t)parent_index,
          .flags = sign_flip ? 1U : 0U,
      };
    }
  }

  free(counts);
  free(back);
  *csr = (rw_complex_transition_csr_t){
      .left_count = (uint32_t)left->len,
      .offsets = offsets,
      .items = items,
      .transition_count = total,
  };
  return true;
}
static void rw_complex64_execute_row(const rw_complex_transition32_t *items, uint32_t start,
                                     uint32_t end, double left_re, double left_im,
                                     const rw_complex64_table_t *right, rw_complex64_context_t *ctx,
                                     rw_complex64_table_t *out, double *gather_re,
                                     double *gather_im, double *product_re, double *product_im) {
  const qsop_simd_vtable_t *simd = ctx->simd;
  const uint32_t len = end - start;
  const bool have_scratch =
      gather_re != NULL && gather_im != NULL && product_re != NULL && product_im != NULL;
  if (!have_scratch || simd == NULL || simd->complex_scale_f64 == NULL || len < simd->min_lanes) {
    for (uint32_t p = start; p < end; p++) {
      const rw_complex_transition32_t *t = &items[p];
      const uint32_t j = t->right_index;
      double item_re = left_re * right->re[j] - left_im * right->im[j];
      double item_im = left_re * right->im[j] + left_im * right->re[j];
      if ((t->flags & 1U) != 0) {
        item_re *= ctx->sign_re;
        item_im *= ctx->sign_re;
      }
      out->re[t->parent_index] += item_re;
      out->im[t->parent_index] += item_im;
      ctx->complex_ops++;
    }
    note_rankwidth_f64_scalar_fallback(ctx, len);
    return;
  }

  uint32_t mid = start;
  while (mid < end && (items[mid].flags & 1U) == 0) {
    mid++;
  }
  const uint32_t bounds[3] = {start, mid, end};
  for (uint32_t part = 0; part < 2; part++) {
    const uint32_t pstart = bounds[part];
    const uint32_t pend = bounds[part + 1U];
    const uint32_t plen = pend - pstart;
    if (plen == 0) {
      continue;
    }
    for (uint32_t k = 0; k < plen; k++) {
      const uint32_t j = items[pstart + k].right_index;
      gather_re[k] = right->re[j];
      gather_im[k] = right->im[j];
    }
    const double scale_re = part == 0 ? left_re : left_re * ctx->sign_re;
    const double scale_im = part == 0 ? left_im : left_im * ctx->sign_re;
    simd->complex_scale_f64(product_re, product_im, gather_re, gather_im, scale_re, scale_im, plen);
    for (uint32_t k = 0; k < plen; k++) {
      const uint32_t parent_index = items[pstart + k].parent_index;
      out->re[parent_index] += product_re[k];
      out->im[parent_index] += product_im[k];
    }
    ctx->complex_ops += plen;
    /* Matches note_rankwidth_bitset_ops's convention: the scalar vtable's own complex_scale_f64
     * is a plain loop, not actually vectorized, even though it takes this same batched path. */
    if (ctx->stats != NULL && simd != qsop_simd_scalar_vtable()) {
      qsop_add_saturating_u64(&ctx->stats->simd_vectorized_ops, plen);
    }
  }
}
static void rw_execute_complex64_transition_csr(const rw_complex_transition_csr_t *csr,
                                                const rw_complex64_table_t *left,
                                                const rw_complex64_table_t *right,
                                                rw_complex64_context_t *ctx,
                                                rw_complex64_table_t *out) {
  const size_t max_row = right->len == 0 ? 1U : right->len;
  double *gather_re = malloc(max_row * sizeof(*gather_re));
  double *gather_im = malloc(max_row * sizeof(*gather_im));
  double *product_re = malloc(max_row * sizeof(*product_re));
  double *product_im = malloc(max_row * sizeof(*product_im));
  /* A failed allocation just makes rw_complex64_execute_row take its scalar fallback below --
   * degrades performance, never correctness. */
  for (uint32_t i = 0; i < csr->left_count; i++) {
    rw_complex64_execute_row(csr->items, csr->offsets[i], csr->offsets[i + 1U], left->re[i],
                             left->im[i], right, ctx, out, gather_re, gather_im, product_re,
                             product_im);
  }
  free(gather_re);
  free(gather_im);
  free(product_re);
  free(product_im);
}
static void single_mode_no_edges(const qsop_instance_t *qsop, uint32_t mode, bool f64,
                                 int *scale_exp2, long double *out_re, long double *out_im,
                                 long double *out_error) {
  const long double eps = f64 ? DBL_EPSILON : LDBL_EPSILON;
  long double complex value = 1;
  rw_complex_bound_t bound = {.norm = 1};
  int exponent = 0;
  for (uint32_t v = 0;; v++) {
    const bool constant = v == qsop->nvars;
    const uint64_t k = constant ? qsop->constant : qsop->unary[v];
    const uint64_t phase_index = mode && k ? qsop_mod_mul_u64(mode, k, qsop->r) : 0;
    const bool half_turn = (qsop->r & 1U) == 0 && phase_index == qsop->r / 2U;
    if (!constant) {
      if (phase_index == 0) {
        exponent++;
        continue;
      }
      if (half_turn) {
        *out_re = *out_im = 0;
        *scale_exp2 = 0;
        if (out_error != NULL) {
          *out_error = 0;
        }
        return;
      }
    }
    long double re, im;
    if (phase_index == 0 || half_turn) {
      re = half_turn ? -1 : 1;
      im = 0;
    } else if (f64) {
      const uint64_t residue = k % qsop->r;
      double c, s;
      qsop_root_of_unity_f64(qsop->r, mode, residue, &c, &s);
      re = c;
      im = s;
    } else {
      qsop_root_of_unity_l(qsop->r, mode, k % qsop->r, &re, &im);
    }
    const long double complex phase = re + im * I;
    const long double error = qsop_phase_error(qsop->r, mode, k, re, im, eps);
    if (constant) {
      value *= phase;
      *out_re = creall(value);
      *out_im = cimagl(value);
      *scale_exp2 = exponent;
      if (out_error != NULL) {
        *out_error = complex_root_error(bound, error, exponent);
      }
      return;
    }
    const long double complex factor = f64 ? 1.0 + (double complex)phase : 1.0L + phase;
    const rw_complex_bound_t unary = {.norm = fabsl(creall(factor)) + fabsl(cimagl(factor)),
                                      .error = error};
    bound.error = complex_join_error(bound, unary, 1, 1, RW_SINGLE_JOIN_STREAMING, NULL, NULL, eps);
    value = f64 ? (double complex)value * (double complex)factor : value * factor;
    re = creall(value);
    im = cimagl(value);
    const long double peak = fmaxl(fabsl(re), fabsl(im));
    const int shift = peak ? ilogbl(peak) : 0;
    scale_complex_bound(&bound, fabsl(re) + fabsl(im), 1, shift, f64 ? DBL_MIN : LDBL_MIN);
    value = ldexpl(re, -shift) + ldexpl(im, -shift) * I;
    exponent += shift;
  }
}
bool rw_solve_single_mode_once(const qsop_instance_t *qsop,
                               const qsop_rankwidth_decomposition_t *decomposition,
                               const uint64_t *adj, uint32_t target_mode, int *out_scale_exp2,
                               long double *out_re, long double *out_im,
                               long double *out_numeric_error_bound,
                               qsop_rankwidth_single_kernel_t kernel,
                               uint64_t materialize_join_max_pairs, uint64_t memory_budget_bytes,
                               size_t strassen_crossover, bool *used_strassen,
                               qsop_solve_stats_t *stats, qsop_solve_trace_t *trace,
                               qsop_error_t *error) {
  rw_complex_context_t ctx = {
      .target_mode = target_mode,
      .sign_re = (target_mode % 2U == 0U) ? 1.0L : -1.0L,
      .stats = stats,
      .trace = trace,
  };
  if (stats != NULL) {
    stats->rankwidth_single_complex_kernel = 1U;
  }

  if (qsop->nedges == 0) {
    single_mode_no_edges(qsop, target_mode, false, out_scale_exp2, out_re, out_im,
                         out_numeric_error_bound);
    if (stats != NULL) {
      stats->join_pairs = qsop->nvars;
    }
    return true;
  }

  rw_complex_table_t *tables =
      calloc(decomposition->nnodes == 0 ? 1U : decomposition->nnodes, sizeof(*tables));
  if (tables == NULL) {
    qsop_delegate_refuse(error, "out of memory while allocating rankwidth single-mode solve state");
    return false;
  }

  rw_signature_pool_t pool = {0};
  if (!rw_signature_pool_init(&pool, decomposition->words, error)) {
    free(tables);
    return false;
  }

  const size_t w = decomposition->words == 0 ? 1U : decomposition->words;
  uint64_t *scratch = calloc(6U * w, sizeof(*scratch));
  if (scratch == NULL) {
    free(tables);
    rw_signature_pool_free(&pool);
    qsop_delegate_refuse(error, "out of memory while allocating rankwidth single-mode scratch");
    return false;
  }
  uint64_t *outside = scratch;
  uint64_t *scratch_sig = scratch + w;
  uint64_t *parent_assignment = scratch + 2U * w;
  uint64_t *leaf_zero = scratch + 3U * w;
  uint64_t *leaf_one = scratch + 4U * w;
  uint64_t *leaf_signature = scratch + 5U * w;

  uint64_t signature_entries = 0;
  uint64_t live_rows = 0;
  uint64_t live_dense_bytes = 0;
  uint64_t max_signature_entries = 0;
  uint64_t transition_bytes = 0;
  uint64_t dense_join_events = 0;
  uint64_t materialized_join_events = 0;
  uint64_t streaming_join_events = 0;
  uint64_t twist_join_events = 0;
  const uint64_t max_pairs = materialize_join_max_pairs > 0 ? materialize_join_max_pairs
                                                            : RW_MATERIALIZE_JOIN_MAX_PAIRS_DEFAULT;

  for (uint32_t i = 0; i < decomposition->postorder_len; i++) {
    const uint32_t node_id = decomposition->postorder[i];
    const rw_node_t *node = &decomposition->nodes[node_id];
    const uint64_t start = qsop_trace_begin(trace);
    bool ok = false;
    if (node->kind == RW_NODE_LEAF) {
      ok = solve_leaf_complex(qsop, adj, node, target_mode, decomposition->words, &pool,
                              &tables[node_id], leaf_zero, leaf_one, leaf_signature, error);
      qsop_trace_emit_elapsed(trace, "rankwidth.single_mode_leaf", 0, tables[node_id].len, start);
    } else {
      rw_fill_all_vars(outside, decomposition->nvars, decomposition->words);
      qsop_bitset_and_not(outside, node_vars_const(decomposition, node_id), decomposition->words);
      const uint64_t join_start = qsop_trace_begin(trace);
      const size_t left_len = tables[node->left].len;
      const size_t right_len = tables[node->right].len;
      if (left_len > 0 && right_len > UINT64_MAX / left_len) {
        qsop_rankwidth_refuse(error, "rankwidth single-mode join is too large");
        ok = false;
      } else {
        rw_twist_plan_t twist_plan = {0};
        rw_twist_workspace_t twist_workspace;
        rw_tripartite_join_t tripartite = {0};
        rw_dense_rows_t dense_rows = {0};
        rw_single_join_forecast_t forecast = {0};
        const rw_single_shore_t left = {left_len,
                                        &tables[node->left].signatures,
                                        &tables[node->left].signature_bits,
                                        &tables[node->left].assignments,
                                        &tables[node->left].compact_metadata,
                                        tables[node->left].re,
                                        tables[node->left].im,
                                        tables[node->left].sparse};
        const rw_single_shore_t right = {right_len,
                                         &tables[node->right].signatures,
                                         &tables[node->right].signature_bits,
                                         &tables[node->right].assignments,
                                         &tables[node->right].compact_metadata,
                                         tables[node->right].re,
                                         tables[node->right].im,
                                         tables[node->right].sparse};
        const bool selected_ok = select_single_join(
            qsop, adj, &pool, &left, &right, &tables[node_id], NULL, scratch_sig,
            node_vars_const(decomposition, node->left), node_vars_const(decomposition, node->right),
            outside, decomposition->words, (target_mode % 2U) != 0U,
            QSOP_RANKWIDTH_SINGLE_PRECISION_LONG_DOUBLE, kernel, max_pairs, memory_budget_bytes,
            strassen_crossover,
            rw_single_live_bytes(signature_entries, live_rows, decomposition->words,
                                 sizeof(long double)),
            live_dense_bytes, node_id, stats != NULL || qsop_trace_enabled(trace), trace, &forecast,
            &twist_plan, &tripartite, &twist_workspace, &dense_rows, error);
      dispatch_join:
        if (!selected_ok) {
          ok = false;
        } else if (forecast.selected == RW_SINGLE_JOIN_TRIPARTITE) {
          ok = solve_tripartite_join(&tripartite, &left, &right, &tables[node_id], NULL,
                                     &ctx.complex_ops, NULL, stats, trace, node_id,
                                     tables[node->left].bound, tables[node->right].bound,
                                     used_strassen, error);
          qsop_trace_emit_elapsed(trace, "rankwidth.single_mode_join_tripartite", node_id,
                                  tables[node_id].len, join_start);
        } else if (forecast.selected == RW_SINGLE_JOIN_TWIST) {
          ok = solve_join_complex_twist(&twist_workspace, &pool, &tables[node->left],
                                        &tables[node->right], &ctx, &tables[node_id], outside,
                                        node_vars_const(decomposition, node->right), &twist_plan,
                                        scratch_sig, parent_assignment, decomposition->words,
                                        rw_single_kernel_is_auto(kernel) ? NULL : error);
          rw_twist_workspace_free(&twist_workspace);
          if (ok) {
            twist_join_events++;
            qsop_trace_emit_elapsed(trace, "rankwidth.single_mode_join_twist", node_id,
                                    tables[node_id].len, join_start);
          } else if (rw_single_kernel_is_auto(kernel)) {
            /* The children are intact. Drop any parent rows written with twist scratch live. */
            rw_complex_table_free(&tables[node_id]);
            rw_twist_plan_free(&twist_plan);
            prepare_pair_join(&forecast, &tripartite.coords, &dense_rows, decomposition->words,
                              &tables[node_id], NULL);
            goto dispatch_join;
          }
        } else if (forecast.selected == RW_SINGLE_JOIN_MATERIALIZED) {
          rw_complex_transition_csr_t csr = {0};
          ok = rw_complex_transition_csr_build(&pool, &tables[node->left], &tables[node->right],
                                               &tables[node_id], outside, scratch_sig,
                                               parent_assignment, decomposition->words, &csr,
                                               &tripartite.coords, error);
          if (ok) {
            transition_bytes += rw_complex_transition_csr_bytes(&csr);
            materialized_join_events++;
            qsop_trace_emit_elapsed(trace, "rankwidth.single_mode_join_map", node_id,
                                    csr.transition_count, join_start);
            rw_execute_complex_transition_csr(&csr, &tables[node->left], &tables[node->right], &ctx,
                                              &tables[node_id]);
          }
          rw_complex_transition_csr_free(&csr);
        } else {
          const bool dense = forecast.selected == RW_SINGLE_JOIN_DENSE;
          ok = (dense && forecast.dense_pairs == 0) ||
               solve_join_complex_pairwise(&pool, &tables[node->left], &tables[node->right], &ctx,
                                           &tables[node_id], outside, scratch_sig,
                                           parent_assignment, decomposition->words,
                                           &tripartite.coords, dense, &dense_rows, error);
          if (ok && dense) {
            dense_join_events++;
            qsop_trace_emit_elapsed(trace, "rankwidth.single_mode_join_dense", node_id,
                                    tables[node_id].len, join_start);
          } else if (ok) {
            streaming_join_events++;
          }
        }
        if (selected_ok) {
          trace_single_join_forecast(trace, node_id, &forecast);
        }
        if (ok) {
          if (forecast.selected != RW_SINGLE_JOIN_TRIPARTITE) {
            tables[node_id].bound.error = complex_join_error(
                tables[node->left].bound, tables[node->right].bound, left_len, right_len,
                forecast.selected, &twist_plan, NULL, LDBL_EPSILON);
          }
          qsop_trace_emit(trace, "rankwidth.single_join.parent_entries_realized", node_id,
                          tables[node_id].len, 0);
        }
        rw_tripartite_free(&tripartite.form);
        rw_join_plan_free(&tripartite.coords);
        rw_twist_plan_free(&twist_plan);
        free(dense_rows.right_indices);
      }
      qsop_trace_emit_elapsed(trace, "rankwidth.single_mode_join", node_id, tables[node_id].len,
                              join_start);
      if (ok) {
        live_rows -= left_len + right_len;
        live_dense_bytes -=
            single_dense_bytes(left_len, decomposition->words, sizeof(long double)) +
            single_dense_bytes(right_len, decomposition->words, sizeof(long double));
        rw_complex_table_free(&tables[node->left]);
        if (node->right != node->left) {
          rw_complex_table_free(&tables[node->right]);
        }
      }
    }
    if (!ok) {
      for (uint32_t t = 0; t < decomposition->nnodes; t++) {
        rw_complex_table_free(&tables[t]);
      }
      free(scratch);
      free(tables);
      rw_signature_pool_free(&pool);
      return false;
    }
    /* Child tables are traversed by row and no longer need the lookup. */
    free(tables[node_id].signature_slots);
    tables[node_id].signature_slots = NULL;
    complex_table_renormalize(&tables[node_id], &ctx);
    signature_entries += tables[node_id].len;
    live_rows += tables[node_id].len;
    live_dense_bytes +=
        single_dense_bytes(tables[node_id].len, decomposition->words, sizeof(long double));
    if (tables[node_id].len > max_signature_entries) {
      max_signature_entries = tables[node_id].len;
    }
  }

  const rw_complex_table_t *root_table = &tables[decomposition->root];
  assert(!root_table->compact_metadata || root_table->len <= 1U);
  long double root_re = 0.0L;
  long double root_im = 0.0L;
  size_t root_index = 0;
  if (complex_table_find_signature(root_table, 0, &root_index)) {
    root_re = root_table->re[root_index];
    root_im = root_table->im[root_index];
  }

  long double c_re = 0.0L;
  long double c_im = 0.0L;
  qsop_root_of_unity_l(qsop->r, target_mode, qsop->constant % qsop->r, &c_re, &c_im);
  *out_re = root_re * c_re - root_im * c_im;
  *out_im = root_re * c_im + root_im * c_re;
  *out_scale_exp2 = ctx.scale_exp2;

  if (stats != NULL) {
    stats->signature_entries = signature_entries;
    stats->max_signature_entries = max_signature_entries;
    stats->join_pairs = ctx.complex_ops;
    stats->rankwidth_transition_bytes += transition_bytes;
    stats->rankwidth_dense_join_events += dense_join_events;
    stats->rankwidth_materialized_join_events += materialized_join_events;
    stats->rankwidth_streaming_join_events += streaming_join_events;
    stats->rankwidth_twist_join_events += twist_join_events;
    stats->decomposition_width = rw_decomposition_width(decomposition, adj, stats, error);
    if (stats->decomposition_width == UINT32_MAX) {
      for (uint32_t t = 0; t < decomposition->nnodes; t++) {
        rw_complex_table_free(&tables[t]);
      }
      free(scratch);
      free(tables);
      rw_signature_pool_free(&pool);
      return false;
    }
  }
  if (out_numeric_error_bound != NULL) {
    *out_numeric_error_bound = complex_root_error(
        root_table->bound,
        qsop_phase_error(qsop->r, target_mode, qsop->constant % qsop->r, c_re, c_im, LDBL_EPSILON),
        ctx.scale_exp2);
  }

  for (uint32_t t = 0; t < decomposition->nnodes; t++) {
    rw_complex_table_free(&tables[t]);
  }
  free(scratch);
  free(tables);
  rw_signature_pool_free(&pool);
  return true;
}
bool rw_solve_single_mode_once_f64(
    const qsop_instance_t *qsop, const qsop_rankwidth_decomposition_t *decomposition,
    const uint64_t *adj, uint32_t target_mode, int *out_scale_exp2, long double *out_re,
    long double *out_im, long double *out_numeric_error_bound,
    qsop_rankwidth_single_kernel_t kernel, uint64_t materialize_join_max_pairs,
    uint64_t memory_budget_bytes, size_t strassen_crossover, bool *used_strassen,
    const qsop_simd_vtable_t *simd,
    qsop_solve_stats_t *stats,
    qsop_solve_trace_t *trace, qsop_error_t *error) {
  rw_complex64_context_t ctx = {
      .target_mode = target_mode,
      .sign_re = (target_mode % 2U == 0U) ? 1.0 : -1.0,
      .simd = simd,
      .stats = stats,
      .trace = trace,
  };

  if (qsop->nedges == 0) {
    single_mode_no_edges(qsop, target_mode, true, out_scale_exp2, out_re, out_im,
                         out_numeric_error_bound);
    if (stats != NULL) {
      stats->rankwidth_single_complex_kernel = 2U;
      stats->join_pairs = qsop->nvars;
      record_rankwidth_f64_simd_kernel(stats, simd);
      qsop_add_saturating_u64(&stats->simd_scalar_fallback_ops, qsop->nvars);
    }
    return true;
  }

  rw_complex64_table_t *tables =
      calloc(decomposition->nnodes == 0 ? 1U : decomposition->nnodes, sizeof(*tables));
  if (tables == NULL) {
    qsop_delegate_refuse(error,
                         "out of memory while allocating rankwidth double single-mode solve state");
    return false;
  }

  rw_signature_pool_t pool = {0};
  if (!rw_signature_pool_init(&pool, decomposition->words, error)) {
    free(tables);
    return false;
  }

  const size_t w = decomposition->words == 0 ? 1U : decomposition->words;
  uint64_t *scratch = calloc(6U * w, sizeof(*scratch));
  if (scratch == NULL) {
    free(tables);
    rw_signature_pool_free(&pool);
    qsop_delegate_refuse(error,
                         "out of memory while allocating rankwidth double single-mode scratch");
    return false;
  }
  uint64_t *outside = scratch;
  uint64_t *scratch_sig = scratch + w;
  uint64_t *parent_assignment = scratch + 2U * w;
  uint64_t *leaf_zero = scratch + 3U * w;
  uint64_t *leaf_one = scratch + 4U * w;
  uint64_t *leaf_signature = scratch + 5U * w;

  uint64_t signature_entries = 0;
  uint64_t live_rows = 0;
  uint64_t live_dense_bytes = 0;
  uint64_t max_signature_entries = 0;
  uint64_t transition_bytes = 0;
  uint64_t dense_join_events = 0;
  uint64_t materialized_join_events = 0;
  uint64_t streaming_join_events = 0;
  uint64_t twist_join_events = 0;
  const uint64_t max_pairs = materialize_join_max_pairs > 0 ? materialize_join_max_pairs
                                                            : RW_MATERIALIZE_JOIN_MAX_PAIRS_DEFAULT;

  for (uint32_t i = 0; i < decomposition->postorder_len; i++) {
    const uint32_t node_id = decomposition->postorder[i];
    const rw_node_t *node = &decomposition->nodes[node_id];
    const uint64_t start = qsop_trace_begin(trace);
    bool ok = false;
    if (node->kind == RW_NODE_LEAF) {
      ok = solve_leaf_complex64(qsop, adj, node, target_mode, decomposition->words, &pool,
                                &tables[node_id], leaf_zero, leaf_one, leaf_signature, error);
      qsop_trace_emit_elapsed(trace, "rankwidth.single_mode_leaf_f64", 0, tables[node_id].len,
                              start);
    } else {
      rw_fill_all_vars(outside, decomposition->nvars, decomposition->words);
      qsop_bitset_and_not(outside, node_vars_const(decomposition, node_id), decomposition->words);
      const uint64_t join_start = qsop_trace_begin(trace);
      const size_t left_len = tables[node->left].len;
      const size_t right_len = tables[node->right].len;
      if (left_len > 0 && right_len > UINT64_MAX / left_len) {
        qsop_rankwidth_refuse(error, "rankwidth double single-mode join is too large");
        ok = false;
      } else {
        rw_twist_plan_t twist_plan = {0};
        rw_twist_workspace_t twist_workspace;
        rw_tripartite_join_t tripartite = {0};
        rw_dense_rows_t dense_rows = {0};
        rw_single_join_forecast_t forecast = {0};
        const rw_single_shore_t left = {left_len,
                                        &tables[node->left].signatures,
                                        &tables[node->left].signature_bits,
                                        &tables[node->left].assignments,
                                        &tables[node->left].compact_metadata,
                                        tables[node->left].re,
                                        tables[node->left].im,
                                        tables[node->left].sparse};
        const rw_single_shore_t right = {right_len,
                                         &tables[node->right].signatures,
                                         &tables[node->right].signature_bits,
                                         &tables[node->right].assignments,
                                         &tables[node->right].compact_metadata,
                                         tables[node->right].re,
                                         tables[node->right].im,
                                         tables[node->right].sparse};
        const bool selected_ok = select_single_join(
            qsop, adj, &pool, &left, &right, NULL, &tables[node_id], scratch_sig,
            node_vars_const(decomposition, node->left), node_vars_const(decomposition, node->right),
            outside, decomposition->words, (target_mode % 2U) != 0U,
            QSOP_RANKWIDTH_SINGLE_PRECISION_F64, kernel, max_pairs, memory_budget_bytes,
            strassen_crossover,
            rw_single_live_bytes(signature_entries, live_rows, decomposition->words,
                                 sizeof(double)),
            live_dense_bytes, node_id, stats != NULL || qsop_trace_enabled(trace), trace, &forecast,
            &twist_plan, &tripartite, &twist_workspace, &dense_rows, error);
      dispatch_join:
        if (!selected_ok) {
          ok = false;
        } else if (forecast.selected == RW_SINGLE_JOIN_TRIPARTITE) {
          ok = solve_tripartite_join(&tripartite, &left, &right, NULL, &tables[node_id],
                                     &ctx.complex_ops, ctx.simd, stats, trace, node_id,
                                     tables[node->left].bound, tables[node->right].bound,
                                     used_strassen, error);
          qsop_trace_emit_elapsed(trace, "rankwidth.single_mode_join_tripartite", node_id,
                                  tables[node_id].len, join_start);
        } else if (forecast.selected == RW_SINGLE_JOIN_TWIST) {
          ok = solve_join_complex64_twist(&twist_workspace, &pool, &tables[node->left],
                                          &tables[node->right], &ctx, &tables[node_id], outside,
                                          node_vars_const(decomposition, node->right), &twist_plan,
                                          scratch_sig, parent_assignment, decomposition->words,
                                          rw_single_kernel_is_auto(kernel) ? NULL : error);
          rw_twist_workspace_free(&twist_workspace);
          if (ok) {
            twist_join_events++;
            qsop_trace_emit_elapsed(trace, "rankwidth.single_mode_join_twist_f64", node_id,
                                    tables[node_id].len, join_start);
          } else if (rw_single_kernel_is_auto(kernel)) {
            /* The children are intact. Drop any parent rows written with twist scratch live. */
            rw_complex64_table_free(&tables[node_id]);
            rw_twist_plan_free(&twist_plan);
            prepare_pair_join(&forecast, &tripartite.coords, &dense_rows, decomposition->words,
                              NULL, &tables[node_id]);
            goto dispatch_join;
          }
        } else if (forecast.selected == RW_SINGLE_JOIN_MATERIALIZED) {
          rw_complex_transition_csr_t csr = {0};
          ok = rw_complex64_transition_csr_build(&pool, &tables[node->left], &tables[node->right],
                                                 &tables[node_id], outside, scratch_sig,
                                                 parent_assignment, decomposition->words, &csr,
                                                 &tripartite.coords, error);
          if (ok) {
            transition_bytes += rw_complex_transition_csr_bytes(&csr);
            materialized_join_events++;
            qsop_trace_emit_elapsed(trace, "rankwidth.single_mode_join_map_f64", node_id,
                                    csr.transition_count, join_start);
            rw_execute_complex64_transition_csr(&csr, &tables[node->left], &tables[node->right],
                                                &ctx, &tables[node_id]);
          }
          rw_complex_transition_csr_free(&csr);
        } else {
          const bool dense = forecast.selected == RW_SINGLE_JOIN_DENSE;
          ok = (dense && forecast.dense_pairs == 0) ||
               solve_join_complex64_pairwise(&pool, &tables[node->left], &tables[node->right], &ctx,
                                             &tables[node_id], outside, scratch_sig,
                                             parent_assignment, decomposition->words,
                                             &tripartite.coords, dense, &dense_rows, error);
          if (ok && dense) {
            dense_join_events++;
            qsop_trace_emit_elapsed(trace, "rankwidth.single_mode_join_dense_f64", node_id,
                                    tables[node_id].len, join_start);
          } else if (ok) {
            streaming_join_events++;
          }
        }
        if (selected_ok) {
          trace_single_join_forecast(trace, node_id, &forecast);
        }
        if (ok) {
          if (forecast.selected != RW_SINGLE_JOIN_TRIPARTITE) {
            tables[node_id].bound.error = complex_join_error(
                tables[node->left].bound, tables[node->right].bound, left_len, right_len,
                forecast.selected, &twist_plan, NULL, DBL_EPSILON);
          }
          qsop_trace_emit(trace, "rankwidth.single_join.parent_entries_realized", node_id,
                          tables[node_id].len, 0);
        }
        rw_tripartite_free(&tripartite.form);
        rw_join_plan_free(&tripartite.coords);
        rw_twist_plan_free(&twist_plan);
        free(dense_rows.right_indices);
      }
      qsop_trace_emit_elapsed(trace, "rankwidth.single_mode_join_f64", node_id, tables[node_id].len,
                              join_start);
      if (ok) {
        live_rows -= left_len + right_len;
        live_dense_bytes -= single_dense_bytes(left_len, decomposition->words, sizeof(double)) +
                            single_dense_bytes(right_len, decomposition->words, sizeof(double));
        rw_complex64_table_free(&tables[node->left]);
        if (node->right != node->left) {
          rw_complex64_table_free(&tables[node->right]);
        }
      }
    }
    if (!ok) {
      for (uint32_t t = 0; t < decomposition->nnodes; t++) {
        rw_complex64_table_free(&tables[t]);
      }
      free(scratch);
      free(tables);
      rw_signature_pool_free(&pool);
      return false;
    }
    free(tables[node_id].signature_slots);
    tables[node_id].signature_slots = NULL;
    /* Every table below the current node has a peak in [1,2), so a join can only reach 2^2 times
     * the number of pairs it accumulates before this pulls the exponent back out. */
    complex64_table_renormalize(&tables[node_id], &ctx);
    signature_entries += tables[node_id].len;
    live_rows += tables[node_id].len;
    live_dense_bytes +=
        single_dense_bytes(tables[node_id].len, decomposition->words, sizeof(double));
    if (tables[node_id].len > max_signature_entries) {
      max_signature_entries = tables[node_id].len;
    }
  }

  const rw_complex64_table_t *root_table = &tables[decomposition->root];
  assert(!root_table->compact_metadata || root_table->len <= 1U);
  double root_re = 0.0;
  double root_im = 0.0;
  size_t root_index = 0;
  if (complex64_table_find_signature(root_table, 0, &root_index)) {
    root_re = root_table->re[root_index];
    root_im = root_table->im[root_index];
  }

  double c_re = 0.0;
  double c_im = 0.0;
  qsop_root_of_unity_f64(qsop->r, target_mode, qsop->constant % qsop->r, &c_re, &c_im);
  *out_re = (long double)(root_re * c_re - root_im * c_im);
  *out_im = (long double)(root_re * c_im + root_im * c_re);
  *out_scale_exp2 = ctx.scale_exp2;

  if (stats != NULL) {
    stats->signature_entries = signature_entries;
    stats->max_signature_entries = max_signature_entries;
    stats->join_pairs = ctx.complex_ops;
    stats->rankwidth_single_complex_kernel = 2U;
    record_rankwidth_f64_simd_kernel(stats, ctx.simd);
    stats->rankwidth_transition_bytes += transition_bytes;
    stats->rankwidth_dense_join_events += dense_join_events;
    stats->rankwidth_materialized_join_events += materialized_join_events;
    stats->rankwidth_streaming_join_events += streaming_join_events;
    stats->rankwidth_twist_join_events += twist_join_events;
    stats->decomposition_width = rw_decomposition_width(decomposition, adj, stats, error);
    if (stats->decomposition_width == UINT32_MAX) {
      for (uint32_t t = 0; t < decomposition->nnodes; t++) {
        rw_complex64_table_free(&tables[t]);
      }
      free(scratch);
      free(tables);
      rw_signature_pool_free(&pool);
      return false;
    }
  }
  if (out_numeric_error_bound != NULL) {
    *out_numeric_error_bound = complex_root_error(
        root_table->bound,
        qsop_phase_error(qsop->r, target_mode, qsop->constant % qsop->r, c_re, c_im, DBL_EPSILON),
        ctx.scale_exp2);
  }

  for (uint32_t t = 0; t < decomposition->nnodes; t++) {
    rw_complex64_table_free(&tables[t]);
  }
  free(scratch);
  free(tables);
  rw_signature_pool_free(&pool);
  return true;
}
