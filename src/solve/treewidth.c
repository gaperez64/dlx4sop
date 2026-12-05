#include "dlx4sop/bitset.h"
#include "dlx4sop/min_fill.h"
#include "dlx4sop/qsop_solve.h"
#include "dlx4sop/residue.h"
#include "dlx4sop/simd.h"
#include "trace.h"
#include "../core/qsop_internal.h"

#include <assert.h>
#include <float.h>
#include <inttypes.h>
#include <limits.h>
#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct tw_factor {
  uint32_t arity;
  uint32_t *vars;
  size_t assignments;
  uint64_t *counts;
} tw_factor_t;

typedef struct tw_factor_list {
  tw_factor_t *items;
  size_t len;
  size_t cap;
} tw_factor_list_t;

typedef struct tw_context {
  uint32_t r;
  uint32_t max_bag_vars;
  uint64_t count_modulus;
  qsop_solve_stats_t *stats;
  qsop_solve_trace_t *trace;
} tw_context_t;

/* Uniform bounds on each complex entry, in the factor's mantissa units.
 * units means every real and imaginary component belongs to {-1, 0, 1}. */
typedef struct tw_bound {
  long double norm;
  long double error;
  bool units;
} tw_bound_t;

static tw_bound_t tw_phase_bound(uint64_t r, uint32_t mode, uint64_t k, long double re,
                                 long double im, long double eps) {
  const long double error = qsop_phase_error(r, mode, k, re, im, eps);
  return (tw_bound_t){fmaxl(1, fabsl(re) + fabsl(im)), error, error == 0};
}

/* The 1-norm is submultiplicative. Six rounded real operations cover a
 * complex product; multiplying by a signed unit is exact at any precision. */
static long double tw_product_error(tw_bound_t a, tw_bound_t b, long double eps, long double tiny) {
  if ((!a.norm && !a.error) || (!b.norm && !b.error)) {
    return 0;
  }
  const bool exact = (a.units && b.units) || (a.units && a.norm < 2) || (b.units && b.norm < 2);
  if (exact && !a.error && !b.error) {
    return 0;
  }
  const long double error =
      a.error * (b.norm + b.error) + a.norm * b.error + (exact ? 0 : 8 * eps * a.norm * b.norm);
  return isfinite(error) ? error * (1 + 16 * LDBL_EPSILON) + 8 * tiny : INFINITY;
}

static long double tw_sum_error(tw_bound_t a, long double eps, long double tiny) {
  if (a.units && !a.error) {
    return 0;
  }
  return (2 * a.error + (a.units ? 0 : 2 * eps * a.norm)) * (1 + 8 * LDBL_EPSILON) + 4 * tiny;
}

/* The existing peak scan also finds whether scaling can round a component
 * into the subnormal range and whether the next operation has integer inputs. */
static void tw_scale_bound(tw_bound_t *b, long double norm, long double peak, long double smallest,
                           int exponent, long double eps, long double min_normal,
                           long double tiny) {
  b->norm = ldexpl(norm, -exponent);
  b->error = qsop_scale_radius(b->error, -exponent);
  b->units = !peak || (smallest == peak && ldexpl(peak, -exponent) == 1);
  if (exponent > 0 && smallest < ldexpl(min_normal, exponent)) {
    b->error = nextafterl(b->error + 2 * tiny, INFINITY);
  }
  if (!b->units) {
    b->norm *= 1 + 2 * eps;
  }
}

/* Single Fourier-mode factor: one complex accumulator per bag assignment, with no
 * dependence on r in table size (unlike tw_factor_t, which holds r-many residue/mode
 * slots per assignment). This is what makes the single-amplitude evaluation r-independent
 * (Corollary 1), instead of the O(r) per-node cost of count-table/all-modes-Fourier mode. */
typedef struct tw_factor_complex {
  tw_bound_t bound;
  uint32_t arity;
  uint32_t *vars;
  size_t assignments;
  long double *re;
  long double *im;
} tw_factor_complex_t;

/* Every message the DP builds is a fresh pair of 2^arity double arrays, and an elimination
 * allocates and frees them at the same handful of sizes over and over. glibc hands anything this
 * big straight back to the kernel on free, so the next message faults every one of its pages back
 * in: on mqt2040/realamprandom_21 that was 4.3M minor faults, and 45% of the solve. Recycling by
 * arity fixes it exactly -- factor tables are always powers of two, so the bucket is the arity.
 *
 * Depth 2 -- one table's worth of re/im -- is the knee. It removes 93% of the faults, and holding
 * more only buys another 10% while raising peak RSS by a third, which is the wrong trade: memory,
 * not time, is what caps the widest bag this DP can take. At depth 2 the peak matches what the old
 * projection-map code used, so the maps' 16 bytes per output entry come back as headroom. */
#define TW_POOL_BUCKETS 64U
#define TW_POOL_DEPTH 2U
#define TW_POOL_BUDGET_BYTES (UINT64_C(512) * UINT64_C(1024) * UINT64_C(1024))

typedef struct tw_pool {
  double *slots[TW_POOL_BUCKETS][TW_POOL_DEPTH];
  uint32_t counts[TW_POOL_BUCKETS];
  uint64_t active_bytes;
  uint64_t retained_bytes;
  qsop_solve_stats_t *stats;
} tw_pool_t;

typedef struct tw_factor_complex64 {
  tw_bound_t bound;
  uint32_t arity;
  uint32_t allocation_arity;
  uint32_t *vars;
  size_t assignments;
  double *re;
  double *im;
  /* Where re/im go when this factor is freed; NULL means plain free(). Carried per factor rather
   * than passed to factor_complex64_free, which is called from a dozen cleanup paths. */
  tw_pool_t *pool;
} tw_factor_complex64_t;

typedef struct tw_factor_complex_list {
  tw_factor_complex_t *items;
  size_t len;
  size_t cap;
} tw_factor_complex_list_t;

typedef struct tw_factor_complex64_list {
  tw_factor_complex64_t *items;
  size_t len;
  size_t cap;
} tw_factor_complex64_list_t;

typedef struct tw_complex_context {
  uint64_t r;
  uint32_t target_mode;
  uint32_t max_bag_vars;
  /* See tw_complex64_context's scale_exp2: long double buys ~2^16384 of headroom instead of
   * ~2^1024, which an amplitude still runs out of past ~16k variables. */
  int scale_exp2;
  qsop_solve_stats_t *stats;
  qsop_solve_trace_t *trace;
} tw_complex_context_t;

/* scale_exp2 is the running binary exponent factored out of the f64 tables. The unnormalized
 * amplitude of an n-variable instance grows like 2^n, so a plain double table overflows to inf --
 * and then inf*0 to nan -- somewhere past n ~ 1024. Each message is renormalized to a max entry in
 * [1,2) and the discarded power of two is accumulated here, making the DP immune to the instance
 * size. Scaling by a power of two is exact in binary floating point, so the mantissas the DP
 * computes are bit-for-bit what the unscaled DP would have computed, when it did not overflow. */
typedef struct tw_complex64_context {
  uint64_t r;
  uint32_t target_mode;
  uint32_t max_bag_vars;
  int scale_exp2;
  const qsop_simd_vtable_t *simd;
  qsop_solve_stats_t *stats;
  qsop_solve_trace_t *trace;
  tw_pool_t pool;
} tw_complex64_context_t;


/* Count-table / all-modes-Fourier paths below allocate O(r) or O(r^2) structures per bag, so
 * their entry points refuse a modulus that would not fit uint32_t rather than silently
 * truncating it; the single-mode path (tw_complex_context_t below) has no such limit. */
static bool treewidth_refuse_large_modulus(const qsop_instance_t *qsop, qsop_error_t *error) {
  if (qsop != NULL && qsop->r > UINT32_MAX) {
    qsop_set_error(error, "treewidth count-table/all-modes-Fourier solve refuses modulus > 2^32-1; use "
                     "--solve-mode single-fourier");
    return false;
  }
  return true;
}

static const char *treewidth_order_trace_phase(qsop_treewidth_order_t order) {
  switch (order) {
  case QSOP_TREEWIDTH_ORDER_MIN_FILL:
    return "treewidth.min_fill_order";
  case QSOP_TREEWIDTH_ORDER_MIN_DEGREE:
    return "treewidth.min_degree_order";
  case QSOP_TREEWIDTH_ORDER_MIN_FILL_MAX_DEGREE:
    return "treewidth.min_fill_max_degree_order";
  }
  return "treewidth.order";
}

static bool tw_count_add(const tw_context_t *ctx, uint64_t *dst, uint64_t value,
                         qsop_error_t *error) {
  if (ctx->count_modulus != 0) {
    *dst = qsop_mod_add_u64(*dst, value % ctx->count_modulus, ctx->count_modulus);
    return true;
  }
  return qsop_count_add(dst, value, error);
}

static bool tw_count_mul(const tw_context_t *ctx, uint64_t left, uint64_t right, uint64_t *out,
                         qsop_error_t *error) {
  if (ctx->count_modulus != 0) {
    *out = qsop_mod_mul_u64(left, right, ctx->count_modulus);
    return true;
  }
  return qsop_count_mul(left, right, out, error);
}

static uint64_t *factor_counts(const tw_factor_t *factor, uint32_t r, size_t assignment) {
  return factor->counts + assignment * (size_t)r;
}

static void factor_free(tw_factor_t *factor) {
  if (factor == NULL) {
    return;
  }
  free(factor->vars);
  free(factor->counts);
  *factor = (tw_factor_t){0};
}

/* checked_assignment_count refuses anything wider, so a per-bit array of this size covers every
 * scope a dense factor can have. */
#define TW_MAX_SCOPE_BITS (sizeof(size_t) * CHAR_BIT)

static bool checked_assignment_count(uint32_t arity, size_t *out, qsop_error_t *error) {
  if (arity >= sizeof(size_t) * CHAR_BIT) {
    qsop_set_error(error, "treewidth bag has too many variables for dense factor storage");
    return false;
  }
  *out = (size_t)1U << arity;
  return true;
}

static bool factor_alloc_scope(const uint32_t *vars, uint32_t arity, uint32_t r, tw_factor_t *out,
                               qsop_error_t *error) {
  *out = (tw_factor_t){0};

  size_t assignments = 0;
  if (!checked_assignment_count(arity, &assignments, error)) {
    return false;
  }
  if (assignments > SIZE_MAX / (r == 0 ? 1U : (size_t)r) / sizeof(uint64_t)) {
    qsop_set_error(error, "treewidth factor table is too large");
    return false;
  }

  uint32_t *scope = malloc((arity == 0 ? 1U : (size_t)arity) * sizeof(*scope));
  uint64_t *counts = calloc(assignments * (size_t)r, sizeof(*counts));
  if (scope == NULL || counts == NULL) {
    free(scope);
    free(counts);
    qsop_set_error(error, "out of memory while allocating treewidth factor");
    return false;
  }
  if (arity != 0) {
    memcpy(scope, vars, (size_t)arity * sizeof(*scope));
  }

  *out = (tw_factor_t){
      .arity = arity,
      .vars = scope,
      .assignments = assignments,
      .counts = counts,
  };
  return true;
}

static bool factor_identity(uint32_t r, tw_factor_t *out, qsop_error_t *error) {
  if (!factor_alloc_scope(NULL, 0, r, out, error)) {
    return false;
  }
  out->counts[0] = 1;
  return true;
}

static bool factor_fourier_identity(uint32_t r, tw_factor_t *out, qsop_error_t *error) {
  if (!factor_alloc_scope(NULL, 0, r, out, error)) {
    return false;
  }
  for (uint32_t mode = 0; mode < r; mode++) {
    out->counts[mode] = 1;
  }
  return true;
}

static bool scope_contains_var(const uint32_t *vars, uint32_t arity, uint32_t var) {
  for (uint32_t i = 0; i < arity; i++) {
    if (vars[i] == var) {
      return true;
    }
  }
  return false;
}

static uint32_t scope_var_pos(const uint32_t *vars, uint32_t arity, uint32_t var) {
  for (uint32_t i = 0; i < arity; i++) {
    if (vars[i] == var) {
      return i;
    }
  }
  return UINT32_MAX;
}

static bool factor_contains_var(const tw_factor_t *factor, uint32_t var) {
  return scope_contains_var(factor->vars, factor->arity, var);
}

static uint32_t factor_var_pos(const tw_factor_t *factor, uint32_t var) {
  return scope_var_pos(factor->vars, factor->arity, var);
}

static bool make_scope_union(const uint32_t *left_vars, uint32_t left_arity,
                             const uint32_t *right_vars, uint32_t right_arity, uint32_t **vars_out,
                             uint32_t *arity_out, qsop_error_t *error) {
  uint32_t arity = 0;
  uint32_t *vars = malloc(((size_t)left_arity + right_arity + 1U) * sizeof(*vars));
  if (vars == NULL) {
    qsop_set_error(error, "out of memory while building treewidth factor scope");
    return false;
  }

  uint32_t i = 0;
  uint32_t j = 0;
  while (i < left_arity || j < right_arity) {
    if (j == right_arity || (i < left_arity && left_vars[i] < right_vars[j])) {
      vars[arity++] = left_vars[i++];
    } else if (i == left_arity || right_vars[j] < left_vars[i]) {
      vars[arity++] = right_vars[j++];
    } else {
      vars[arity++] = left_vars[i];
      i++;
      j++;
    }
  }

  *vars_out = vars;
  *arity_out = arity;
  return true;
}

static bool map_scope_positions(const uint32_t *superset, uint32_t superset_arity,
                                const uint32_t *subset, uint32_t subset_arity, uint32_t *positions,
                                qsop_error_t *error) {
  uint32_t cursor = 0;
  for (uint32_t i = 0; i < subset_arity; i++) {
    while (cursor < superset_arity && superset[cursor] < subset[i]) {
      cursor++;
    }
    if (cursor == superset_arity || superset[cursor] != subset[i]) {
      qsop_set_error(error, "internal error: treewidth factor scope is inconsistent");
      return false;
    }
    positions[i] = cursor;
  }
  return true;
}

static uint32_t trailing_zero_size(size_t value) {
  /* Callers pass a single set bit (a power of two), so value != 0. */
#if defined(__GNUC__) || defined(__clang__)
  return (uint32_t)__builtin_ctzll((unsigned long long)value);
#else
  uint32_t index = 0;
  while ((value & 1U) == 0) {
    value >>= 1U;
    index++;
  }
  return index;
#endif
}

static bool projection_map_alloc(size_t assignments, uint32_t superset_arity,
                                 const uint32_t *positions, uint32_t arity, size_t **out,
                                 qsop_error_t *error) {
  size_t *map = calloc(assignments == 0 ? 1U : assignments, sizeof(*map));
  if (map == NULL) {
    qsop_set_error(error, "out of memory while allocating treewidth projection map");
    return false;
  }

  size_t projection_bits[sizeof(size_t) * CHAR_BIT] = {0};
  for (uint32_t i = 0; i < arity; i++) {
    if (positions[i] >= superset_arity) {
      free(map);
      qsop_set_error(error, "internal error: treewidth projection position is out of range");
      return false;
    }
    projection_bits[positions[i]] = (size_t)1U << i;
  }

  for (size_t assignment = 1; assignment < assignments; assignment++) {
    const size_t bit = assignment & (~assignment + 1U);
    const uint32_t pos = trailing_zero_size(bit);
    map[assignment] = map[assignment ^ bit] | projection_bits[pos];
  }

  *out = map;
  return true;
}

bool qsop_treewidth_convolve_counts(uint32_t r, uint64_t modulus, uint64_t *restrict dst,
                                    const uint64_t *restrict left, const uint64_t *restrict right,
                                    qsop_error_t *error) {
  if (modulus != 0) {
    /* Modular counting: reduction is loop-invariant in `modulus`. */
    for (uint32_t a = 0; a < r; a++) {
      const uint64_t la = left[a];
      if (la == 0) {
        continue;
      }
      for (uint32_t b = 0; b < r; b++) {
        const uint64_t rb = right[b];
        if (rb == 0) {
          continue;
        }
        uint32_t residue = a + b;
        if (residue >= r) {
          residue -= r;
        }
        const uint64_t product = qsop_mod_mul_u64(la, rb % modulus, modulus);
        dst[residue] = qsop_mod_add_u64(dst[residue], product, modulus);
      }
    }
    return true;
  }
  /* Exact counting: use the hardware overflow flag instead of a per-element division;
     fall back to qsop_count_* only on the rare overflow to reuse its error message. */
  for (uint32_t a = 0; a < r; a++) {
    const uint64_t la = left[a];
    if (la == 0) {
      continue;
    }
    for (uint32_t b = 0; b < r; b++) {
      const uint64_t rb = right[b];
      if (rb == 0) {
        continue;
      }
      uint32_t residue = a + b;
      if (residue >= r) {
        residue -= r;
      }
      uint64_t product;
      uint64_t sum;
      if (__builtin_mul_overflow(la, rb, &product) ||
          __builtin_add_overflow(dst[residue], product, &sum)) {
        /* Genuine overflow: defer to the checked helpers for the canonical error. */
        uint64_t checked = 0;
        if (!qsop_count_mul(la, rb, &checked, error) ||
            !qsop_count_add(&dst[residue], checked, error)) {
          return false;
        }
      } else {
        dst[residue] = sum;
      }
    }
  }
  return true;
}

typedef struct tw_monomial {
  uint32_t shift;
  uint64_t scale;
} tw_monomial_t;

static bool find_monomial_rows(const tw_factor_t *factor, uint32_t r, tw_monomial_t *rows) {
  for (size_t assignment = 0; assignment < factor->assignments; assignment++) {
    const uint64_t *counts = factor_counts(factor, r, assignment);
    rows[assignment] = (tw_monomial_t){0};
    for (uint32_t residue = 0; residue < r; residue++) {
      if (counts[residue] != 0) {
        if (rows[assignment].scale != 0) {
          return false;
        }
        rows[assignment] = (tw_monomial_t){.shift = residue, .scale = counts[residue]};
      }
    }
  }
  return true;
}

/* Write the product to a fresh, zeroed destination row disjoint from the source. */
bool qsop_treewidth_multiply_monomial(uint32_t r, uint64_t modulus, uint64_t *restrict dst,
                                      const uint64_t *restrict left, uint32_t shift, uint64_t scale,
                                      qsop_error_t *error) {
  if (scale == 0 || modulus == 1) {
    return true;
  }

  const uint32_t split = r - shift;
  for (uint32_t a = 0; a < r; a++) {
    const uint64_t count = left[a];
    if (count == 0) {
      continue;
    }
    /* Modular rows are already reduced for moduli greater than one. */
    uint64_t product = count;
    if (scale != 1) {
      if (modulus != 0) {
        product = qsop_mod_mul_u64(count, scale, modulus);
      } else if (__builtin_mul_overflow(count, scale, &product)) {
        return qsop_count_mul(count, scale, &product, error);
      }
    }
    if (product != 0) {
      dst[a < split ? a + shift : a - split] = product;
    }
  }
  return true;
}

static void note_factor_table(const tw_context_t *ctx, const tw_factor_t *factor) {
  if (ctx->stats == NULL) {
    return;
  }
  const uint64_t entries = factor->assignments > UINT64_MAX / (ctx->r == 0 ? 1U : (uint64_t)ctx->r)
                               ? UINT64_MAX
                               : (uint64_t)factor->assignments * ctx->r;
  ctx->stats->table_entries = entries;
  if (entries > ctx->stats->max_table_entries) {
    ctx->stats->max_table_entries = entries;
  }
}

static bool factor_multiply(const tw_factor_t *left, const tw_factor_t *right,
                            const tw_context_t *ctx, tw_factor_t *out, qsop_error_t *error) {
  uint32_t *vars = NULL;
  uint32_t arity = 0;
  if (!make_scope_union(left->vars, left->arity, right->vars, right->arity, &vars, &arity, error)) {
    return false;
  }
  if (arity > ctx->max_bag_vars) {
    free(vars);
    qsop_set_error(error,
              "treewidth backend refuses a %" PRIu32
              "-variable bag; pass a larger --max-vars or use another backend",
              arity);
    return false;
  }

  uint32_t *left_positions =
      malloc((left->arity == 0 ? 1U : left->arity) * sizeof(*left_positions));
  uint32_t *right_positions =
      malloc((right->arity == 0 ? 1U : right->arity) * sizeof(*right_positions));
  if (left_positions == NULL || right_positions == NULL) {
    free(vars);
    free(left_positions);
    free(right_positions);
    qsop_set_error(error, "out of memory while multiplying treewidth factors");
    return false;
  }
  if (!map_scope_positions(vars, arity, left->vars, left->arity, left_positions, error) ||
      !map_scope_positions(vars, arity, right->vars, right->arity, right_positions, error)) {
    free(vars);
    free(left_positions);
    free(right_positions);
    return false;
  }

  const uint64_t start = qsop_trace_begin(ctx->trace);
  bool ok = factor_alloc_scope(vars, arity, ctx->r, out, error);
  free(vars);
  if (!ok) {
    free(left_positions);
    free(right_positions);
    return false;
  }

  size_t *left_map = NULL;
  size_t *right_map = NULL;
  if (!projection_map_alloc(out->assignments, arity, left_positions, left->arity, &left_map,
                            error) ||
      !projection_map_alloc(out->assignments, arity, right_positions, right->arity, &right_map,
                            error)) {
    factor_free(out);
    free(left_positions);
    free(right_positions);
    free(left_map);
    free(right_map);
    return false;
  }

  /* Scan small unary and edge factors once, before projection repeats their rows. */
  tw_monomial_t monomials[4];
  const bool rotate = ctx->r <= 8 && right->assignments <= sizeof(monomials) / sizeof(*monomials) &&
                      find_monomial_rows(right, ctx->r, monomials);
  for (size_t assignment = 0; assignment < out->assignments; assignment++) {
    const size_t left_assignment = left_map[assignment];
    const size_t right_assignment = right_map[assignment];
    uint64_t *dst = factor_counts(out, ctx->r, assignment);
    const uint64_t *left_counts = factor_counts(left, ctx->r, left_assignment);
    bool multiplied;
    if (rotate) {
      const tw_monomial_t row = monomials[right_assignment];
      multiplied = qsop_treewidth_multiply_monomial(ctx->r, ctx->count_modulus, dst, left_counts,
                                                    row.shift, row.scale, error);
    } else {
      multiplied =
          qsop_treewidth_convolve_counts(ctx->r, ctx->count_modulus, dst, left_counts,
                                         factor_counts(right, ctx->r, right_assignment), error);
    }
    if (!multiplied) {
      factor_free(out);
      free(left_positions);
      free(right_positions);
      free(left_map);
      free(right_map);
      return false;
    }
  }

  free(left_positions);
  free(right_positions);
  free(left_map);
  free(right_map);
  if (ctx->stats != NULL) {
    qsop_add_saturating_u64(&ctx->stats->join_pairs, (uint64_t)out->assignments);
  }
  note_factor_table(ctx, out);
  qsop_trace_emit_elapsed(ctx->trace, "treewidth.multiply", arity, out->assignments, start);
  return true;
}

static bool factor_multiply_fourier(const tw_factor_t *left, const tw_factor_t *right,
                                    const tw_context_t *ctx, tw_factor_t *out,
                                    qsop_error_t *error) {
  uint32_t *vars = NULL;
  uint32_t arity = 0;
  if (!make_scope_union(left->vars, left->arity, right->vars, right->arity, &vars, &arity, error)) {
    return false;
  }
  if (arity > ctx->max_bag_vars) {
    free(vars);
    qsop_set_error(error,
              "treewidth backend refuses a %" PRIu32
              "-variable bag; pass a larger --max-vars or use another backend",
              arity);
    return false;
  }

  uint32_t *left_positions =
      malloc((left->arity == 0 ? 1U : left->arity) * sizeof(*left_positions));
  uint32_t *right_positions =
      malloc((right->arity == 0 ? 1U : right->arity) * sizeof(*right_positions));
  if (left_positions == NULL || right_positions == NULL) {
    free(vars);
    free(left_positions);
    free(right_positions);
    qsop_set_error(error, "out of memory while multiplying treewidth Fourier factors");
    return false;
  }
  if (!map_scope_positions(vars, arity, left->vars, left->arity, left_positions, error) ||
      !map_scope_positions(vars, arity, right->vars, right->arity, right_positions, error)) {
    free(vars);
    free(left_positions);
    free(right_positions);
    return false;
  }

  const uint64_t start = qsop_trace_now_ns();
  bool ok = factor_alloc_scope(vars, arity, ctx->r, out, error);
  free(vars);
  if (!ok) {
    free(left_positions);
    free(right_positions);
    return false;
  }

  size_t *left_map = NULL;
  size_t *right_map = NULL;
  if (!projection_map_alloc(out->assignments, arity, left_positions, left->arity, &left_map,
                            error) ||
      !projection_map_alloc(out->assignments, arity, right_positions, right->arity, &right_map,
                            error)) {
    factor_free(out);
    free(left_positions);
    free(right_positions);
    free(left_map);
    free(right_map);
    return false;
  }

  for (size_t assignment = 0; assignment < out->assignments; assignment++) {
    const size_t left_assignment = left_map[assignment];
    const size_t right_assignment = right_map[assignment];
    uint64_t *dst = factor_counts(out, ctx->r, assignment);
    const uint64_t *left_values = factor_counts(left, ctx->r, left_assignment);
    const uint64_t *right_values = factor_counts(right, ctx->r, right_assignment);
    for (uint32_t mode = 0; mode < ctx->r; mode++) {
      uint64_t product = 0;
      if (!tw_count_mul(ctx, left_values[mode], right_values[mode], &product, error) ||
          !tw_count_add(ctx, &dst[mode], product, error)) {
        factor_free(out);
        free(left_positions);
        free(right_positions);
        free(left_map);
        free(right_map);
        return false;
      }
    }
  }

  free(left_positions);
  free(right_positions);
  free(left_map);
  free(right_map);
  if (ctx->stats != NULL) {
    qsop_add_saturating_u64(&ctx->stats->join_pairs, (uint64_t)out->assignments);
  }
  note_factor_table(ctx, out);
  qsop_trace_emit_elapsed(ctx->trace, "treewidth.fourier_multiply", arity, out->assignments, start);
  return true;
}

static bool add_counts_to(uint64_t *dst, const uint64_t *src, const tw_context_t *ctx,
                          qsop_error_t *error) {
  for (uint32_t residue = 0; residue < ctx->r; residue++) {
    if (src[residue] != 0 && !tw_count_add(ctx, &dst[residue], src[residue], error)) {
      return false;
    }
  }
  return true;
}

static bool add_fourier_values_to(uint64_t *dst, const uint64_t *src, const tw_context_t *ctx,
                                  qsop_error_t *error) {
  for (uint32_t mode = 0; mode < ctx->r; mode++) {
    if (src[mode] != 0 && !tw_count_add(ctx, &dst[mode], src[mode], error)) {
      return false;
    }
  }
  return true;
}

static size_t remove_assignment_bit(size_t assignment, uint32_t pos) {
  const size_t low_mask = ((size_t)1U << pos) - 1U;
  const size_t low = assignment & low_mask;
  const size_t high = assignment >> (pos + 1U);
  return low | (high << pos);
}

static bool factor_sum_out(const tw_factor_t *input, uint32_t var, const tw_context_t *ctx,
                           tw_factor_t *out, qsop_error_t *error) {
  const uint32_t pos = factor_var_pos(input, var);
  if (pos == UINT32_MAX) {
    qsop_set_error(error, "internal error: treewidth factor does not contain eliminated variable");
    return false;
  }

  uint32_t *vars = malloc((input->arity == 0 ? 1U : (size_t)input->arity) * sizeof(*vars));
  if (vars == NULL) {
    qsop_set_error(error, "out of memory while projecting treewidth factor");
    return false;
  }
  uint32_t arity = 0;
  for (uint32_t i = 0; i < input->arity; i++) {
    if (i != pos) {
      vars[arity++] = input->vars[i];
    }
  }

  const uint64_t start = qsop_trace_begin(ctx->trace);
  bool ok = factor_alloc_scope(vars, arity, ctx->r, out, error);
  free(vars);
  if (!ok) {
    return false;
  }

  for (size_t assignment = 0; assignment < input->assignments; assignment++) {
    const size_t projected = remove_assignment_bit(assignment, pos);
    if (!add_counts_to(factor_counts(out, ctx->r, projected),
                       factor_counts(input, ctx->r, assignment), ctx, error)) {
      factor_free(out);
      return false;
    }
  }

  note_factor_table(ctx, out);
  qsop_trace_emit_elapsed(ctx->trace, "treewidth.sum_out", arity, out->assignments, start);
  return true;
}

static bool factor_sum_out_fourier(const tw_factor_t *input, uint32_t var, const tw_context_t *ctx,
                                   tw_factor_t *out, qsop_error_t *error) {
  const uint32_t pos = factor_var_pos(input, var);
  if (pos == UINT32_MAX) {
    qsop_set_error(error, "internal error: treewidth factor does not contain eliminated variable");
    return false;
  }

  uint32_t *vars = malloc((input->arity == 0 ? 1U : (size_t)input->arity) * sizeof(*vars));
  if (vars == NULL) {
    qsop_set_error(error, "out of memory while projecting treewidth Fourier factor");
    return false;
  }
  uint32_t arity = 0;
  for (uint32_t i = 0; i < input->arity; i++) {
    if (i != pos) {
      vars[arity++] = input->vars[i];
    }
  }

  const uint64_t start = qsop_trace_begin(ctx->trace);
  bool ok = factor_alloc_scope(vars, arity, ctx->r, out, error);
  free(vars);
  if (!ok) {
    return false;
  }

  for (size_t assignment = 0; assignment < input->assignments; assignment++) {
    const size_t projected = remove_assignment_bit(assignment, pos);
    if (!add_fourier_values_to(factor_counts(out, ctx->r, projected),
                               factor_counts(input, ctx->r, assignment), ctx, error)) {
      factor_free(out);
      return false;
    }
  }

  note_factor_table(ctx, out);
  qsop_trace_emit_elapsed(ctx->trace, "treewidth.fourier_sum_out", arity, out->assignments, start);
  return true;
}

/* Long double twin of factor_complex64_renormalize. */
static void factor_complex_renormalize(tw_factor_complex_t *factor, tw_complex_context_t *ctx) {
  long double peak = 0.0L;
  long double norm = 0, smallest = INFINITY;
  for (size_t i = 0; i < factor->assignments; i++) {
    const long double re = fabsl(factor->re[i]);
    const long double im = fabsl(factor->im[i]);
    if (re + im > norm) {
      norm = re + im;
    }
    if (re && re < smallest) {
      smallest = re;
    }
    if (im && im < smallest) {
      smallest = im;
    }
    if (re > peak) {
      peak = re;
    }
    if (im > peak) {
      peak = im;
    }
  }
  const int exponent = peak && isfinite(peak) ? ilogbl(peak) : 0;
  tw_scale_bound(&factor->bound, norm, peak, smallest, exponent, LDBL_EPSILON, LDBL_MIN,
                 LDBL_TRUE_MIN);
  if (exponent == 0) {
    return;
  }
  const long double scale = exponent > -LDBL_MAX_EXP ? ldexpl(1, -exponent) : 0;
  for (size_t i = 0; i < factor->assignments; i++) {
    factor->re[i] = scale ? factor->re[i] * scale : ldexpl(factor->re[i], -exponent);
    factor->im[i] = scale ? factor->im[i] * scale : ldexpl(factor->im[i], -exponent);
  }
  ctx->scale_exp2 += exponent;
}

static void factor_complex_free(tw_factor_complex_t *factor) {
  if (factor == NULL) {
    return;
  }
  free(factor->vars);
  free(factor->re);
  free(factor->im);
  *factor = (tw_factor_complex_t){0};
}

static bool factor_complex_alloc_scope(const uint32_t *vars, uint32_t arity,
                                       tw_factor_complex_t *out, qsop_error_t *error) {
  *out = (tw_factor_complex_t){0};

  size_t assignments = 0;
  if (!checked_assignment_count(arity, &assignments, error)) {
    return false;
  }
  if (assignments > SIZE_MAX / sizeof(long double)) {
    qsop_set_error(error, "treewidth single-mode factor table is too large");
    return false;
  }

  /* malloc, not calloc: every caller either fully overwrites every element itself (the
   * factor_multiply_complex hot loop chief among them) or explicitly zeroes what it needs
   * (factor_sum_out_complex's output, which accumulates with +=) -- zero-initializing here
   * would just be redundant work on top of that. */
  uint32_t *scope = malloc((arity == 0 ? 1U : (size_t)arity) * sizeof(*scope));
  long double *re = malloc(assignments * sizeof(*re));
  long double *im = malloc(assignments * sizeof(*im));
  if (scope == NULL || re == NULL || im == NULL) {
    free(scope);
    free(re);
    free(im);
    qsop_set_error(error, "out of memory while allocating treewidth single-mode factor");
    return false;
  }
  if (arity != 0) {
    memcpy(scope, vars, (size_t)arity * sizeof(*scope));
  }

  *out = (tw_factor_complex_t){
      .arity = arity,
      .vars = scope,
      .assignments = assignments,
      .re = re,
      .im = im,
  };
  return true;
}

static bool factor_complex_identity(tw_factor_complex_t *out, qsop_error_t *error) {
  if (!factor_complex_alloc_scope(NULL, 0, out, error)) {
    return false;
  }
  out->re[0] = 1.0L;
  out->im[0] = 0.0L;
  out->bound = (tw_bound_t){.norm = 1, .units = true};
  return true;
}

static void note_complex_factor_table(const tw_complex_context_t *ctx,
                                      const tw_factor_complex_t *factor) {
  if (ctx->stats == NULL) {
    return;
  }
  const uint64_t entries = (uint64_t)factor->assignments;
  ctx->stats->table_entries = entries;
  if (entries > ctx->stats->max_table_entries) {
    ctx->stats->max_table_entries = entries;
  }
}

static bool factor_multiply_complex(const tw_factor_complex_t *left,
                                    const tw_factor_complex_t *right, tw_complex_context_t *ctx,
                                    tw_factor_complex_t *out, qsop_error_t *error) {
  uint32_t *vars = NULL;
  uint32_t arity = 0;
  if (!make_scope_union(left->vars, left->arity, right->vars, right->arity, &vars, &arity, error)) {
    return false;
  }
  if (arity > ctx->max_bag_vars) {
    free(vars);
    qsop_set_error(error,
              "treewidth backend refuses a %" PRIu32
              "-variable bag; pass a larger --max-vars or use another backend",
              arity);
    return false;
  }

  uint32_t *left_positions =
      malloc((left->arity == 0 ? 1U : left->arity) * sizeof(*left_positions));
  uint32_t *right_positions =
      malloc((right->arity == 0 ? 1U : right->arity) * sizeof(*right_positions));
  if (left_positions == NULL || right_positions == NULL) {
    free(vars);
    free(left_positions);
    free(right_positions);
    qsop_set_error(error, "out of memory while multiplying treewidth single-mode factors");
    return false;
  }
  if (!map_scope_positions(vars, arity, left->vars, left->arity, left_positions, error) ||
      !map_scope_positions(vars, arity, right->vars, right->arity, right_positions, error)) {
    free(vars);
    free(left_positions);
    free(right_positions);
    return false;
  }

  const uint64_t start = qsop_trace_begin(ctx->trace);
  bool ok = factor_complex_alloc_scope(vars, arity, out, error);
  free(vars);
  if (!ok) {
    free(left_positions);
    free(right_positions);
    return false;
  }

  size_t *left_map = NULL;
  size_t *right_map = NULL;
  if (!projection_map_alloc(out->assignments, arity, left_positions, left->arity, &left_map,
                            error) ||
      !projection_map_alloc(out->assignments, arity, right_positions, right->arity, &right_map,
                            error)) {
    factor_complex_free(out);
    free(left_positions);
    free(right_positions);
    free(left_map);
    free(right_map);
    return false;
  }

  for (size_t assignment = 0; assignment < out->assignments; assignment++) {
    const size_t left_assignment = left_map[assignment];
    const size_t right_assignment = right_map[assignment];
    const long double lre = left->re[left_assignment];
    const long double lim = left->im[left_assignment];
    const long double rre = right->re[right_assignment];
    const long double rim = right->im[right_assignment];
    out->re[assignment] = lre * rre - lim * rim;
    out->im[assignment] = lre * rim + lim * rre;
  }

  free(left_positions);
  free(right_positions);
  free(left_map);
  free(right_map);
  if (ctx->stats != NULL) {
    qsop_add_saturating_u64(&ctx->stats->join_pairs, (uint64_t)out->assignments);
  }
  out->bound.error = tw_product_error(left->bound, right->bound, LDBL_EPSILON, LDBL_TRUE_MIN);
  note_complex_factor_table(ctx, out);
  qsop_trace_emit_elapsed(ctx->trace, "treewidth.single_mode_multiply", arity, out->assignments,
                          start);
  return true;
}

static bool factor_sum_out_complex(const tw_factor_complex_t *input, uint32_t var,
                                   tw_complex_context_t *ctx, tw_factor_complex_t *out,
                                   qsop_error_t *error) {
  const uint32_t pos = scope_var_pos(input->vars, input->arity, var);
  if (pos == UINT32_MAX) {
    qsop_set_error(error, "internal error: treewidth factor does not contain eliminated variable");
    return false;
  }

  uint32_t *vars = malloc((input->arity == 0 ? 1U : (size_t)input->arity) * sizeof(*vars));
  if (vars == NULL) {
    qsop_set_error(error, "out of memory while projecting treewidth single-mode factor");
    return false;
  }
  uint32_t arity = 0;
  for (uint32_t i = 0; i < input->arity; i++) {
    if (i != pos) {
      vars[arity++] = input->vars[i];
    }
  }

  const uint64_t start = qsop_trace_begin(ctx->trace);
  bool ok = factor_complex_alloc_scope(vars, arity, out, error);
  free(vars);
  if (!ok) {
    return false;
  }
  const size_t stride = (size_t)1U << pos;
  const size_t block = stride << 1U;
  for (size_t base = 0; base < input->assignments; base += block) {
    const size_t out_base = base >> 1U;
    for (size_t off = 0; off < stride; off++) {
      const size_t lower = base + off;
      const size_t upper = lower + stride;
      const size_t projected = out_base + off;
      out->re[projected] = input->re[lower] + input->re[upper];
      out->im[projected] = input->im[lower] + input->im[upper];
    }
  }

  out->bound.error = tw_sum_error(input->bound, LDBL_EPSILON, LDBL_TRUE_MIN);
  note_complex_factor_table(ctx, out);
  qsop_trace_emit_elapsed(ctx->trace, "treewidth.single_mode_sum_out", arity, out->assignments,
                          start);
  return true;
}

static bool factor_list_reserve(tw_factor_list_t *list, size_t needed, qsop_error_t *error) {
  if (needed <= list->cap) {
    return true;
  }

  size_t new_cap = list->cap == 0 ? 16U : list->cap;
  while (new_cap < needed) {
    if (new_cap > SIZE_MAX / 2U) {
      qsop_set_error(error, "treewidth factor list is too large");
      return false;
    }
    new_cap *= 2U;
  }
  tw_factor_t *items = realloc(list->items, new_cap * sizeof(*items));
  if (items == NULL) {
    qsop_set_error(error, "out of memory while growing treewidth factor list");
    return false;
  }
  for (size_t i = list->cap; i < new_cap; i++) {
    items[i] = (tw_factor_t){0};
  }
  list->items = items;
  list->cap = new_cap;
  return true;
}

static bool factor_list_push_take(tw_factor_list_t *list, tw_factor_t *factor,
                                  qsop_error_t *error) {
  if (!factor_list_reserve(list, list->len + 1U, error)) {
    return false;
  }
  list->items[list->len++] = *factor;
  *factor = (tw_factor_t){0};
  return true;
}

static void factor_list_remove_at(tw_factor_list_t *list, size_t index) {
  factor_free(&list->items[index]);
  list->len--;
  if (index != list->len) {
    list->items[index] = list->items[list->len];
    list->items[list->len] = (tw_factor_t){0};
  }
}

static tw_factor_t factor_list_take_at(tw_factor_list_t *list, size_t index) {
  tw_factor_t taken = list->items[index];
  list->len--;
  if (index != list->len) {
    list->items[index] = list->items[list->len];
  }
  list->items[list->len] = (tw_factor_t){0};
  return taken;
}

static void factor_list_free(tw_factor_list_t *list) {
  if (list == NULL) {
    return;
  }
  for (size_t i = 0; i < list->len; i++) {
    factor_free(&list->items[i]);
  }
  free(list->items);
  *list = (tw_factor_list_t){0};
}

static bool factor_complex_list_reserve(tw_factor_complex_list_t *list, size_t needed,
                                        qsop_error_t *error) {
  if (needed <= list->cap) {
    return true;
  }

  size_t new_cap = list->cap == 0 ? 16U : list->cap;
  while (new_cap < needed) {
    if (new_cap > SIZE_MAX / 2U) {
      qsop_set_error(error, "treewidth single-mode factor list is too large");
      return false;
    }
    new_cap *= 2U;
  }
  tw_factor_complex_t *items = realloc(list->items, new_cap * sizeof(*items));
  if (items == NULL) {
    qsop_set_error(error, "out of memory while growing treewidth single-mode factor list");
    return false;
  }
  for (size_t i = list->cap; i < new_cap; i++) {
    items[i] = (tw_factor_complex_t){0};
  }
  list->items = items;
  list->cap = new_cap;
  return true;
}

static bool factor_complex_list_push_take(tw_factor_complex_list_t *list,
                                          tw_factor_complex_t *factor, qsop_error_t *error) {
  if (!factor_complex_list_reserve(list, list->len + 1U, error)) {
    return false;
  }
  list->items[list->len++] = *factor;
  *factor = (tw_factor_complex_t){0};
  return true;
}

static void factor_complex_list_remove_at(tw_factor_complex_list_t *list, size_t index) {
  factor_complex_free(&list->items[index]);
  list->len--;
  if (index != list->len) {
    list->items[index] = list->items[list->len];
    list->items[list->len] = (tw_factor_complex_t){0};
  }
}

static tw_factor_complex_t factor_complex_list_take_at(tw_factor_complex_list_t *list,
                                                       size_t index) {
  tw_factor_complex_t taken = list->items[index];
  list->len--;
  if (index != list->len) {
    list->items[index] = list->items[list->len];
  }
  list->items[list->len] = (tw_factor_complex_t){0};
  return taken;
}

static void factor_complex_list_free(tw_factor_complex_list_t *list) {
  if (list == NULL) {
    return;
  }
  for (size_t i = 0; i < list->len; i++) {
    factor_complex_free(&list->items[i]);
  }
  free(list->items);
  *list = (tw_factor_complex_list_t){0};
}

/* Gated by every public entry point above to qsop->r <= UINT32_MAX before reaching this
 * count-table path, which allocates O(r) structures below. */
static bool append_unary_factor(const qsop_instance_t *qsop, uint32_t var, tw_factor_list_t *list,
                                qsop_error_t *error) {
  const uint32_t r32 = (uint32_t)qsop->r;
  tw_factor_t factor = {0};
  if (!factor_alloc_scope(&var, 1, r32, &factor, error)) {
    return false;
  }
  factor_counts(&factor, r32, 0)[0] = 1;
  factor_counts(&factor, r32, 1)[qsop->unary[var] % r32] = 1;
  if (!factor_list_push_take(list, &factor, error)) {
    factor_free(&factor);
    return false;
  }
  return true;
}

/* Gated by every public entry point above to qsop->r <= UINT32_MAX before reaching this
 * all-modes-Fourier path, which allocates O(r^2) structures below. */
static bool append_unary_factor_fourier(const qsop_instance_t *qsop, uint32_t var,
                                        const uint64_t *powers, tw_factor_list_t *list,
                                        qsop_error_t *error) {
  const uint32_t r32 = (uint32_t)qsop->r;
  tw_factor_t factor = {0};
  if (!factor_alloc_scope(&var, 1, r32, &factor, error)) {
    return false;
  }
  for (uint32_t mode = 0; mode < r32; mode++) {
    factor_counts(&factor, r32, 0)[mode] = 1;
    factor_counts(&factor, r32, 1)[mode] = powers[(size_t)mode * r32 + (qsop->unary[var] % r32)];
  }
  if (!factor_list_push_take(list, &factor, error)) {
    factor_free(&factor);
    return false;
  }
  return true;
}

/* Gated by every public entry point above to qsop->r <= UINT32_MAX before reaching this
 * count-table path, which allocates O(r) structures below. */
static bool append_edge_factor(const qsop_instance_t *qsop, uint32_t edge, tw_factor_list_t *list,
                               qsop_error_t *error) {
  const uint32_t r32 = (uint32_t)qsop->r;
  uint32_t vars[2] = {qsop->edge_u[edge], qsop->edge_v[edge]};
  if (vars[0] > vars[1]) {
    const uint32_t tmp = vars[0];
    vars[0] = vars[1];
    vars[1] = tmp;
  }

  tw_factor_t factor = {0};
  if (!factor_alloc_scope(vars, 2, r32, &factor, error)) {
    return false;
  }
  for (size_t assignment = 0; assignment < factor.assignments; assignment++) {
    const bool left = (assignment & 1U) != 0;
    const bool right = (assignment & 2U) != 0;
    const uint32_t residue = left && right ? r32 / 2U : 0;
    factor_counts(&factor, r32, assignment)[residue] = 1;
  }
  if (!factor_list_push_take(list, &factor, error)) {
    factor_free(&factor);
    return false;
  }
  return true;
}

/* Gated by every public entry point above to qsop->r <= UINT32_MAX before reaching this
 * all-modes-Fourier path, which allocates O(r^2) structures below. */
static bool append_edge_factor_fourier(const qsop_instance_t *qsop, uint32_t edge,
                                       const uint64_t *powers, tw_factor_list_t *list,
                                       qsop_error_t *error) {
  const uint32_t r32 = (uint32_t)qsop->r;
  uint32_t vars[2] = {qsop->edge_u[edge], qsop->edge_v[edge]};
  if (vars[0] > vars[1]) {
    const uint32_t tmp = vars[0];
    vars[0] = vars[1];
    vars[1] = tmp;
  }

  tw_factor_t factor = {0};
  if (!factor_alloc_scope(vars, 2, r32, &factor, error)) {
    return false;
  }
  for (size_t assignment = 0; assignment < factor.assignments; assignment++) {
    const bool left = (assignment & 1U) != 0;
    const bool right = (assignment & 2U) != 0;
    const uint32_t residue = left && right ? r32 / 2U : 0;
    for (uint32_t mode = 0; mode < r32; mode++) {
      factor_counts(&factor, r32, assignment)[mode] = powers[(size_t)mode * r32 + residue];
    }
  }
  if (!factor_list_push_take(list, &factor, error)) {
    factor_free(&factor);
    return false;
  }
  return true;
}

static bool build_initial_factors(const qsop_instance_t *qsop, tw_factor_list_t *list,
                                  qsop_error_t *error) {
  for (uint32_t v = 0; v < qsop->nvars; v++) {
    if (!append_unary_factor(qsop, v, list, error)) {
      return false;
    }
  }
  for (uint32_t e = 0; e < qsop->nedges; e++) {
    if (!append_edge_factor(qsop, e, list, error)) {
      return false;
    }
  }
  return true;
}

static bool build_initial_factors_fourier(const qsop_instance_t *qsop, const uint64_t *powers,
                                          tw_factor_list_t *list, qsop_error_t *error) {
  for (uint32_t v = 0; v < qsop->nvars; v++) {
    if (!append_unary_factor_fourier(qsop, v, powers, list, error)) {
      return false;
    }
  }
  for (uint32_t e = 0; e < qsop->nedges; e++) {
    if (!append_edge_factor_fourier(qsop, e, powers, list, error)) {
      return false;
    }
  }
  return true;
}

static bool append_unary_factor_complex(const qsop_instance_t *qsop, uint32_t var,
                                        uint32_t target_mode, tw_factor_complex_list_t *list,
                                        qsop_error_t *error) {
  tw_factor_complex_t factor = {0};
  if (!factor_complex_alloc_scope(&var, 1, &factor, error)) {
    return false;
  }
  factor.re[0] = 1.0L;
  factor.im[0] = 0.0L;
  qsop_root_of_unity_l(qsop->r, target_mode, qsop->unary[var] % qsop->r, &factor.re[1], &factor.im[1]);
  factor.bound = tw_phase_bound(qsop->r, target_mode, qsop->unary[var] % qsop->r, factor.re[1],
                                factor.im[1], LDBL_EPSILON);
  if (!factor_complex_list_push_take(list, &factor, error)) {
    factor_complex_free(&factor);
    return false;
  }
  return true;
}

static bool append_edge_factor_complex(const qsop_instance_t *qsop, uint32_t edge,
                                       uint32_t target_mode, tw_factor_complex_list_t *list,
                                       qsop_error_t *error) {
  uint32_t vars[2] = {qsop->edge_u[edge], qsop->edge_v[edge]};
  if (vars[0] > vars[1]) {
    const uint32_t tmp = vars[0];
    vars[0] = vars[1];
    vars[1] = tmp;
  }

  tw_factor_complex_t factor = {0};
  if (!factor_complex_alloc_scope(vars, 2, &factor, error)) {
    return false;
  }
  /* omega_r^{target_mode * r/2} = (-1)^target_mode exactly (both are integers): compute the
   * sign directly instead of through cosl/sinl, so a mathematically exact +-1 does not pick
   * up avoidable floating-point rounding noise (every bit of it counts toward Delta_num). */
  const long double sign_re = (target_mode % 2U == 0U) ? 1.0L : -1.0L;
  for (size_t assignment = 0; assignment < factor.assignments; assignment++) {
    const bool left = (assignment & 1U) != 0;
    const bool right = (assignment & 2U) != 0;
    factor.re[assignment] = (left && right) ? sign_re : 1.0L;
    factor.im[assignment] = 0.0L;
  }
  factor.bound = (tw_bound_t){.norm = 1, .units = true};
  if (!factor_complex_list_push_take(list, &factor, error)) {
    factor_complex_free(&factor);
    return false;
  }
  return true;
}

static bool build_initial_factors_complex(const qsop_instance_t *qsop, uint32_t target_mode,
                                          tw_factor_complex_list_t *list, qsop_error_t *error) {
  for (uint32_t v = 0; v < qsop->nvars; v++) {
    if (!append_unary_factor_complex(qsop, v, target_mode, list, error)) {
      return false;
    }
  }
  for (uint32_t e = 0; e < qsop->nedges; e++) {
    if (!append_edge_factor_complex(qsop, e, target_mode, list, error)) {
      return false;
    }
  }
  return true;
}

static bool eliminate_variable(tw_factor_list_t *list, uint32_t var, const tw_context_t *ctx,
                               qsop_error_t *error) {
  tw_factor_t combined = {0};
  bool collected = false;
  for (size_t i = 0; i < list->len;) {
    if (!factor_contains_var(&list->items[i], var)) {
      i++;
      continue;
    }

    if (!collected) {
      combined = factor_list_take_at(list, i);
      collected = true;
      continue;
    }

    tw_factor_t next = {0};
    if (!factor_multiply(&combined, &list->items[i], ctx, &next, error)) {
      factor_free(&combined);
      return false;
    }
    factor_free(&combined);
    combined = next;
    factor_list_remove_at(list, i);
    collected = true;
  }

  if (!collected) {
    qsop_set_error(error, "internal error: treewidth elimination found no factor for variable");
    return false;
  }

  tw_factor_t reduced = {0};
  if (!factor_sum_out(&combined, var, ctx, &reduced, error)) {
    factor_free(&combined);
    return false;
  }
  factor_free(&combined);
  if (!factor_list_push_take(list, &reduced, error)) {
    factor_free(&reduced);
    return false;
  }
  return true;
}

static bool eliminate_variable_fourier(tw_factor_list_t *list, uint32_t var,
                                       const tw_context_t *ctx, qsop_error_t *error) {
  tw_factor_t combined = {0};
  bool collected = false;
  for (size_t i = 0; i < list->len;) {
    if (!factor_contains_var(&list->items[i], var)) {
      i++;
      continue;
    }

    if (!collected) {
      combined = factor_list_take_at(list, i);
      collected = true;
      continue;
    }

    tw_factor_t next = {0};
    if (!factor_multiply_fourier(&combined, &list->items[i], ctx, &next, error)) {
      factor_free(&combined);
      return false;
    }
    factor_free(&combined);
    combined = next;
    factor_list_remove_at(list, i);
    collected = true;
  }

  if (!collected) {
    qsop_set_error(error, "internal error: treewidth elimination found no factor for variable");
    return false;
  }

  tw_factor_t reduced = {0};
  if (!factor_sum_out_fourier(&combined, var, ctx, &reduced, error)) {
    factor_free(&combined);
    return false;
  }
  factor_free(&combined);
  if (!factor_list_push_take(list, &reduced, error)) {
    factor_free(&reduced);
    return false;
  }
  return true;
}

static bool multiply_remaining_factors(tw_factor_list_t *list, const tw_context_t *ctx,
                                       tw_factor_t *out, qsop_error_t *error) {
  if (list->len == 0) {
    return factor_identity(ctx->r, out, error);
  }

  *out = factor_list_take_at(list, 0);
  while (list->len != 0) {
    tw_factor_t next = {0};
    if (!factor_multiply(out, &list->items[0], ctx, &next, error)) {
      factor_free(out);
      return false;
    }
    factor_free(out);
    *out = next;
    factor_list_remove_at(list, 0);
  }
  return true;
}

static bool multiply_remaining_factors_fourier(tw_factor_list_t *list, const tw_context_t *ctx,
                                               tw_factor_t *out, qsop_error_t *error) {
  if (list->len == 0) {
    return factor_fourier_identity(ctx->r, out, error);
  }

  *out = factor_list_take_at(list, 0);
  while (list->len != 0) {
    tw_factor_t next = {0};
    if (!factor_multiply_fourier(out, &list->items[0], ctx, &next, error)) {
      factor_free(out);
      return false;
    }
    factor_free(out);
    *out = next;
    factor_list_remove_at(list, 0);
  }
  return true;
}

static bool eliminate_variable_complex(tw_factor_complex_list_t *list, uint32_t var,
                                       tw_complex_context_t *ctx, qsop_error_t *error) {
  tw_factor_complex_t combined = {0};
  bool collected = false;
  for (size_t i = 0; i < list->len;) {
    if (!scope_contains_var(list->items[i].vars, list->items[i].arity, var)) {
      i++;
      continue;
    }

    if (!collected) {
      combined = factor_complex_list_take_at(list, i);
      collected = true;
      continue;
    }

    tw_factor_complex_t next = {0};
    if (!factor_multiply_complex(&combined, &list->items[i], ctx, &next, error)) {
      factor_complex_free(&combined);
      return false;
    }
    factor_complex_free(&combined);
    combined = next;
    /* A variable can sit in arbitrarily many factors, so bound each partial product too. */
    factor_complex_renormalize(&combined, ctx);
    factor_complex_list_remove_at(list, i);
    collected = true;
  }

  if (!collected) {
    qsop_set_error(error, "internal error: treewidth elimination found no factor for variable");
    return false;
  }

  tw_factor_complex_t reduced = {0};
  if (!factor_sum_out_complex(&combined, var, ctx, &reduced, error)) {
    factor_complex_free(&combined);
    return false;
  }
  factor_complex_free(&combined);
  factor_complex_renormalize(&reduced, ctx);
  if (!factor_complex_list_push_take(list, &reduced, error)) {
    factor_complex_free(&reduced);
    return false;
  }
  return true;
}

static bool multiply_remaining_factors_complex(tw_factor_complex_list_t *list,
                                               tw_complex_context_t *ctx, tw_factor_complex_t *out,
                                               qsop_error_t *error) {
  if (list->len == 0) {
    return factor_complex_identity(out, error);
  }

  *out = factor_complex_list_take_at(list, 0);
  while (list->len != 0) {
    tw_factor_complex_t next = {0};
    if (!factor_multiply_complex(out, &list->items[0], ctx, &next, error)) {
      factor_complex_free(out);
      return false;
    }
    factor_complex_free(out);
    *out = next;
    /* One leftover factor per connected component; the product is as unbounded as the messages. */
    factor_complex_renormalize(out, ctx);
    factor_complex_list_remove_at(list, 0);
  }
  return true;
}

static double *tw_pool_take(tw_pool_t *pool, uint32_t arity, size_t assignments) {
  const uint64_t bytes = qsop_saturating_mul_u64((uint64_t)assignments, sizeof(double));
  if (pool != NULL && arity < TW_POOL_BUCKETS && pool->counts[arity] != 0) {
    double *buffer = pool->slots[arity][--pool->counts[arity]];
    pool->retained_bytes -= bytes;
    qsop_add_saturating_u64(&pool->active_bytes, bytes);
    return buffer;
  }
  double *buffer = malloc(assignments * sizeof(double));
  if (buffer != NULL && pool != NULL) {
    qsop_add_saturating_u64(&pool->active_bytes, bytes);
  }
  return buffer;
}

static void tw_pool_give(tw_pool_t *pool, uint32_t arity, double *buffer) {
  if (buffer == NULL) {
    return;
  }
  const uint64_t bytes = arity < 64U ? ((UINT64_C(1) << arity) * sizeof(double)) : UINT64_MAX;
  if (pool != NULL) {
    assert(pool->active_bytes >= bytes);
    pool->active_bytes -= bytes;
  }
  if (pool != NULL && arity < TW_POOL_BUCKETS && pool->counts[arity] < TW_POOL_DEPTH &&
      bytes <= TW_POOL_BUDGET_BYTES / 2U &&
      pool->retained_bytes <= TW_POOL_BUDGET_BYTES - bytes) {
    pool->slots[arity][pool->counts[arity]++] = buffer;
    qsop_add_saturating_u64(&pool->retained_bytes, bytes);
    if (pool->stats != NULL && pool->retained_bytes > pool->stats->treewidth_pool_retained_bytes) {
      pool->stats->treewidth_pool_retained_bytes = pool->retained_bytes;
    }
    return;
  }
  free(buffer);
}

static void tw_pool_drain(tw_pool_t *pool) {
  for (uint32_t bucket = 0; bucket < TW_POOL_BUCKETS; bucket++) {
    while (pool->counts[bucket] != 0) {
      free(pool->slots[bucket][--pool->counts[bucket]]);
      pool->retained_bytes -= (UINT64_C(1) << bucket) * sizeof(double);
    }
  }
  assert(pool->active_bytes == 0U);
  assert(pool->retained_bytes == 0U);
}

static void factor_complex64_free(tw_factor_complex64_t *factor) {
  if (factor == NULL) {
    return;
  }
  free(factor->vars);
  tw_pool_give(factor->pool, factor->allocation_arity, factor->re);
  tw_pool_give(factor->pool, factor->allocation_arity, factor->im);
  *factor = (tw_factor_complex64_t){0};
}

/* Divide `factor` by the largest power of two that leaves its biggest component in [1,2), and hand
 * that exponent to the context. A zero factor is left alone: the amplitude is then exactly zero and
 * no scaling can improve on that. Only the exponent moves, so no bit of the mantissas is lost. */
static void factor_complex64_renormalize(tw_factor_complex64_t *factor,
                                         tw_complex64_context_t *ctx) {
  double peak = 0.0;
  double norm = 0, smallest = INFINITY;
  for (size_t i = 0; i < factor->assignments; i++) {
    const double re = fabs(factor->re[i]);
    const double im = fabs(factor->im[i]);
    if (re + im > norm) {
      norm = re + im;
    }
    if (re && re < smallest) {
      smallest = re;
    }
    if (im && im < smallest) {
      smallest = im;
    }
    if (re > peak) {
      peak = re;
    }
    if (im > peak) {
      peak = im;
    }
  }
  const int exponent = peak && isfinite(peak) ? ilogb(peak) : 0;
  tw_scale_bound(&factor->bound, norm, peak, smallest, exponent, DBL_EPSILON, DBL_MIN,
                 DBL_TRUE_MIN);
  if (exponent == 0) {
    return;
  }
  const double scale = exponent > -DBL_MAX_EXP ? ldexp(1, -exponent) : 0;
  for (size_t i = 0; i < factor->assignments; i++) {
    factor->re[i] = scale ? factor->re[i] * scale : ldexp(factor->re[i], -exponent);
    factor->im[i] = scale ? factor->im[i] * scale : ldexp(factor->im[i], -exponent);
  }
  ctx->scale_exp2 += exponent;
}

static bool factor_complex64_alloc_scope(tw_pool_t *pool, const uint32_t *vars, uint32_t arity,
                                         tw_factor_complex64_t *out, qsop_error_t *error) {
  *out = (tw_factor_complex64_t){0};

  size_t assignments = 0;
  if (!checked_assignment_count(arity, &assignments, error)) {
    return false;
  }
  if (assignments > SIZE_MAX / sizeof(double)) {
    qsop_set_error(error, "treewidth double single-mode factor table is too large");
    return false;
  }

  const uint64_t buffer_bytes = qsop_saturating_mul_u64((uint64_t)assignments, sizeof(double));
  if (pool != NULL && pool->stats != NULL) {
    pool->stats->treewidth_factor_allocations++;
    if (buffer_bytes > pool->stats->treewidth_largest_allocation_bytes) {
      pool->stats->treewidth_largest_allocation_bytes = buffer_bytes;
    }
  }

  uint32_t *scope = malloc((arity == 0 ? 1U : (size_t)arity) * sizeof(*scope));
  double *re = tw_pool_take(pool, arity, assignments);
  double *im = tw_pool_take(pool, arity, assignments);
  if (scope == NULL || re == NULL || im == NULL) {
    free(scope);
    tw_pool_give(pool, arity, re);
    tw_pool_give(pool, arity, im);
    qsop_set_error(error, "out of memory while allocating treewidth double single-mode factor");
    return false;
  }
  if (arity != 0) {
    memcpy(scope, vars, (size_t)arity * sizeof(*scope));
  }

  *out = (tw_factor_complex64_t){
      .arity = arity,
      .allocation_arity = arity,
      .vars = scope,
      .assignments = assignments,
      .re = re,
      .im = im,
      .pool = pool,
  };
  if (pool != NULL && pool->stats != NULL) {
    const uint64_t live = pool->active_bytes + pool->retained_bytes;
    if (live > pool->stats->treewidth_peak_live_bytes) {
      pool->stats->treewidth_peak_live_bytes = live;
    }
  }
  return true;
}

static bool factor_complex64_identity(tw_pool_t *pool, tw_factor_complex64_t *out,
                                      qsop_error_t *error) {
  if (!factor_complex64_alloc_scope(pool, NULL, 0, out, error)) {
    return false;
  }
  out->re[0] = 1.0;
  out->im[0] = 0.0;
  out->bound = (tw_bound_t){.norm = 1, .units = true};
  return true;
}

static void note_complex64_factor_table(const tw_complex64_context_t *ctx,
                                        const tw_factor_complex64_t *factor) {
  if (ctx->stats == NULL) {
    return;
  }
  const uint64_t entries = (uint64_t)factor->assignments;
  ctx->stats->table_entries = entries;
  if (entries > ctx->stats->max_table_entries) {
    ctx->stats->max_table_entries = entries;
  }
}

/* --------------------------------------------------------------------------
 * Blocked factor join (double single-Fourier)
 *
 * A join reads each operand through a bit-projection of the output assignment: operand bit i is
 * output bit `positions[i]`, and positions increase with i, so operand_assignment is exactly
 * pext(assignment, mask). This used to be materialized as two size_t[2^arity] maps, then walked as
 * a scalar gather -- 16 bytes of index traffic per output entry on top of the 48 bytes of complex
 * data, and no vectorization unless *both* maps happened to be the identity. Measured on
 * mqt2040/realamprandom_20, that left 93% of the DP's complex operations on the scalar path.
 *
 * The maps are unnecessary. Classify the output's low bit positions by which operands own them and
 * take the longest run L of positions sharing a class. Across each aligned block of 2^L
 * assignments, an operand owning those positions is read contiguously from a base that is a
 * multiple of 2^L, and an operand owning none of them does not move at all. So each block is one
 * of three contiguous kernels -- broadcast-scale by the stationary operand, or, when both own the
 * run, an elementwise multiply. Only the 2^(arity-L) block bases remain, and each follows from its
 * predecessor in O(1).
 *
 * On that same instance L >= 4 for 88% of the work and L >= 9 for 62% of it, because the operand
 * being folded in is usually an edge factor over two high-numbered variables.
 * -------------------------------------------------------------------------- */

/* proj[p] is what output bit position p adds to an operand's assignment index (0 when the operand
 * does not contain that variable); pref[p] is the running sum below p. Both are indexed by output
 * bit position, so at most `arity` entries. */
/* One entry past the widest scope, because pref is indexed at `log_block`, which reaches `arity`
 * when the whole scope is one class. */
typedef struct tw_projection {
  size_t proj[TW_MAX_SCOPE_BITS + 1U];
  size_t pref[TW_MAX_SCOPE_BITS + 1U];
  uint64_t mask;
} tw_projection_t;

static void tw_projection_build(tw_projection_t *p, const uint32_t *positions, uint32_t arity,
                                uint32_t out_arity) {
  p->mask = 0;
  for (uint32_t i = 0; i < arity; i++) {
    p->mask |= UINT64_C(1) << positions[i];
  }
  size_t running = 0;
  size_t bit = 1;
  for (uint32_t pos = 0; pos <= out_arity; pos++) {
    p->pref[pos] = running;
    if (pos < out_arity && ((p->mask >> pos) & 1U) != 0) {
      p->proj[pos] = bit;
      bit <<= 1U;
    } else {
      p->proj[pos] = 0;
    }
    running += p->proj[pos];
  }
}

/* Advance a block base across the b-th block boundary: assignment bit `pos` = log_block + ctz(b)
 * turns on and every lower bit down to log_block turns off, exactly as in a binary counter. The
 * result is a signed delta held in a size_t, so a base that decreases relies on unsigned wraparound
 * -- which is well defined, and exact, since the true base never leaves range. */
static inline size_t tw_projection_step(const tw_projection_t *p, uint32_t pos, uint32_t log_block) {
  return p->proj[pos] - (p->pref[pos] - p->pref[log_block]);
}

static uint32_t tw_ctz_size(size_t value) {
  return trailing_zero_size(value & (~value + 1U));
}

static void factor_join_complex64(const tw_factor_complex64_t *left, const uint32_t *left_positions,
                                  const tw_factor_complex64_t *right,
                                  const uint32_t *right_positions, uint32_t arity,
                                  tw_factor_complex64_t *out, const qsop_simd_vtable_t *simd,
                                  uint64_t *vectorized, uint64_t *scalar) {
  const size_t assignments = out->assignments;
  tw_projection_t lp;
  tw_projection_t rp;
  tw_projection_build(&lp, left_positions, left->arity, arity);
  tw_projection_build(&rp, right_positions, right->arity, arity);

  /* out's scope is the union of the operands' scopes, so every output bit belongs to at least one
   * of them and the (0,0) class below cannot arise. */
  const bool low_left = arity != 0 && (lp.mask & 1U) != 0;
  const bool low_right = arity != 0 && (rp.mask & 1U) != 0;
  uint32_t log_block = 0;
  while (log_block < arity && (((lp.mask >> log_block) & 1U) != 0) == low_left &&
         (((rp.mask >> log_block) & 1U) != 0) == low_right) {
    log_block++;
  }
  const size_t block = (size_t)1U << log_block;

  const bool use_simd = simd != NULL && simd->complex_scale_f64 != NULL &&
                        simd->complex_mul_assign_f64 != NULL && block >= simd->min_lanes;
  if (!use_simd) {
    /* Too short a run to vectorize: still walk the projections by recurrence rather than
     * materializing them. This is the log_block == 0 case of the block loop below. */
    size_t li = 0;
    size_t ri = 0;
    for (size_t a = 0; a < assignments; a++) {
      if (a != 0) {
        const uint32_t pos = tw_ctz_size(a);
        li += tw_projection_step(&lp, pos, 0);
        ri += tw_projection_step(&rp, pos, 0);
      }
      const double lre = left->re[li];
      const double lim = left->im[li];
      const double rre = right->re[ri];
      const double rim = right->im[ri];
      out->re[a] = lre * rre - lim * rim;
      out->im[a] = lre * rim + lim * rre;
    }
    qsop_add_saturating_u64(scalar, (uint64_t)assignments);
    return;
  }

  const size_t blocks = assignments >> log_block;
  size_t lbase = 0;
  size_t rbase = 0;
  for (size_t b = 0; b < blocks; b++) {
    if (b != 0) {
      const uint32_t pos = log_block + tw_ctz_size(b);
      lbase += tw_projection_step(&lp, pos, log_block);
      rbase += tw_projection_step(&rp, pos, log_block);
    }
    double *out_re = out->re + (b << log_block);
    double *out_im = out->im + (b << log_block);
    if (low_left && !low_right) {
      simd->complex_scale_f64(out_re, out_im, left->re + lbase, left->im + lbase, right->re[rbase],
                              right->im[rbase], block);
    } else if (!low_left && low_right) {
      simd->complex_scale_f64(out_re, out_im, right->re + rbase, right->im + rbase, left->re[lbase],
                              left->im[lbase], block);
    } else {
      simd->complex_mul_assign_f64(out_re, out_im, left->re + lbase, left->im + lbase,
                                   right->re + rbase, right->im + rbase, block);
    }
  }
  if (strcmp(qsop_simd_kernel_name(simd), "scalar") != 0) {
    qsop_add_saturating_u64(vectorized, (uint64_t)assignments);
  } else {
    qsop_add_saturating_u64(scalar, (uint64_t)assignments);
  }
}

static bool factor_multiply_complex64(const tw_factor_complex64_t *left,
                                      const tw_factor_complex64_t *right,
                                      tw_complex64_context_t *ctx, tw_factor_complex64_t *out,
                                      qsop_error_t *error) {
  uint32_t *vars = NULL;
  uint32_t arity = 0;
  if (!make_scope_union(left->vars, left->arity, right->vars, right->arity, &vars, &arity, error)) {
    return false;
  }
  if (arity > ctx->max_bag_vars) {
    free(vars);
    qsop_set_error(error,
              "treewidth backend refuses a %" PRIu32
              "-variable bag; pass a larger --max-vars or use another backend",
              arity);
    return false;
  }

  uint32_t *left_positions =
      malloc((left->arity == 0 ? 1U : left->arity) * sizeof(*left_positions));
  uint32_t *right_positions =
      malloc((right->arity == 0 ? 1U : right->arity) * sizeof(*right_positions));
  if (left_positions == NULL || right_positions == NULL) {
    free(vars);
    free(left_positions);
    free(right_positions);
    qsop_set_error(error, "out of memory while multiplying treewidth double single-mode factors");
    return false;
  }
  if (!map_scope_positions(vars, arity, left->vars, left->arity, left_positions, error) ||
      !map_scope_positions(vars, arity, right->vars, right->arity, right_positions, error)) {
    free(vars);
    free(left_positions);
    free(right_positions);
    return false;
  }

  const uint64_t start = qsop_trace_now_ns();
  bool ok = factor_complex64_alloc_scope(&ctx->pool, vars, arity, out, error);
  free(vars);
  if (!ok) {
    free(left_positions);
    free(right_positions);
    return false;
  }

  uint64_t vectorized = 0;
  uint64_t scalar = 0;
  factor_join_complex64(left, left_positions, right, right_positions, arity, out, ctx->simd,
                        &vectorized, &scalar);

  free(left_positions);
  free(right_positions);
  if (ctx->stats != NULL) {
    ctx->stats->treewidth_factor_multiplications++;
    qsop_add_saturating_u64(&ctx->stats->treewidth_numeric_join_ns,
                            qsop_trace_elapsed_ns(start));
    qsop_add_saturating_u64(&ctx->stats->simd_vectorized_ops, vectorized);
    qsop_add_saturating_u64(&ctx->stats->simd_scalar_fallback_ops, scalar);
    qsop_add_saturating_u64(&ctx->stats->join_pairs, (uint64_t)out->assignments);
  }
  out->bound.error = tw_product_error(left->bound, right->bound, DBL_EPSILON, DBL_TRUE_MIN);
  note_complex64_factor_table(ctx, out);
  qsop_trace_emit_elapsed(ctx->trace, "treewidth.single_mode_multiply_f64", arity,
                          out->assignments, start);
  return true;
}

static bool factor_sum_out_complex64(tw_factor_complex64_t *factor, uint32_t var,
                                     tw_complex64_context_t *ctx, qsop_error_t *error) {
  const uint32_t pos = scope_var_pos(factor->vars, factor->arity, var);
  if (pos == UINT32_MAX) {
    qsop_set_error(error, "internal error: treewidth factor does not contain eliminated variable");
    return false;
  }
  if (pos + 1U != factor->arity || factor->assignments < 2U) {
    qsop_set_error(error,
                   "internal error: treewidth bucket eliminated variable is not the last scope "
                   "bit");
    return false;
  }

  const uint64_t start = qsop_trace_now_ns();
  const size_t half = factor->assignments / 2U;
  for (size_t i = 0; i < half; i++) {
    factor->re[i] += factor->re[i + half];
    factor->im[i] += factor->im[i + half];
  }
  if (ctx->stats != NULL) {
    qsop_add_saturating_u64(&ctx->stats->simd_scalar_fallback_ops, (uint64_t)half);
  }
  factor->arity--;
  factor->assignments = half;

  factor->bound.error = tw_sum_error(factor->bound, DBL_EPSILON, DBL_TRUE_MIN);
  note_complex64_factor_table(ctx, factor);
  if (ctx->stats != NULL) {
    qsop_add_saturating_u64(&ctx->stats->treewidth_sum_out_ns,
                            qsop_trace_elapsed_ns(start));
  }
  qsop_trace_emit_elapsed(ctx->trace, "treewidth.single_mode_sum_out_f64", factor->arity,
                          factor->assignments, start);
  return true;
}

static bool factor_complex64_list_reserve(tw_factor_complex64_list_t *list, size_t needed,
                                          qsop_error_t *error) {
  if (needed <= list->cap) {
    return true;
  }

  size_t new_cap = list->cap == 0 ? 16U : list->cap;
  while (new_cap < needed) {
    if (new_cap > SIZE_MAX / 2U) {
      qsop_set_error(error, "treewidth double single-mode factor list is too large");
      return false;
    }
    new_cap *= 2U;
  }
  tw_factor_complex64_t *items = realloc(list->items, new_cap * sizeof(*items));
  if (items == NULL) {
    qsop_set_error(error, "out of memory while growing treewidth double single-mode factor list");
    return false;
  }
  for (size_t i = list->cap; i < new_cap; i++) {
    items[i] = (tw_factor_complex64_t){0};
  }
  list->items = items;
  list->cap = new_cap;
  return true;
}

static bool factor_complex64_list_push_take(tw_factor_complex64_list_t *list,
                                            tw_factor_complex64_t *factor, qsop_error_t *error) {
  if (!factor_complex64_list_reserve(list, list->len + 1U, error)) {
    return false;
  }
  list->items[list->len++] = *factor;
  *factor = (tw_factor_complex64_t){0};
  return true;
}

static void factor_complex64_list_remove_at(tw_factor_complex64_list_t *list, size_t index) {
  factor_complex64_free(&list->items[index]);
  list->len--;
  if (index != list->len) {
    list->items[index] = list->items[list->len];
    list->items[list->len] = (tw_factor_complex64_t){0};
  }
}

static tw_factor_complex64_t factor_complex64_list_take_at(tw_factor_complex64_list_t *list,
                                                           size_t index) {
  tw_factor_complex64_t taken = list->items[index];
  list->len--;
  if (index != list->len) {
    list->items[index] = list->items[list->len];
  }
  list->items[list->len] = (tw_factor_complex64_t){0};
  return taken;
}

static void factor_complex64_list_free(tw_factor_complex64_list_t *list) {
  if (list == NULL) {
    return;
  }
  for (size_t i = 0; i < list->len; i++) {
    factor_complex64_free(&list->items[i]);
  }
  free(list->items);
  *list = (tw_factor_complex64_list_t){0};
}

static bool append_unary_factor_complex64(const qsop_instance_t *qsop, uint32_t var,
                                          const uint32_t *relabel, uint32_t target_mode,
                                          tw_pool_t *pool, tw_factor_complex64_list_t *list,
                                          qsop_error_t *error) {
  tw_factor_complex64_t factor = {0};
  const uint32_t scope_var = relabel[var];
  if (!factor_complex64_alloc_scope(pool, &scope_var, 1, &factor, error)) {
    return false;
  }
  factor.re[0] = 1.0;
  factor.im[0] = 0.0;
  qsop_root_of_unity_f64(qsop->r, target_mode, qsop->unary[var] % qsop->r, &factor.re[1],
                       &factor.im[1]);
  factor.bound = tw_phase_bound(qsop->r, target_mode, qsop->unary[var] % qsop->r, factor.re[1],
                                factor.im[1], DBL_EPSILON);
  if (!factor_complex64_list_push_take(list, &factor, error)) {
    factor_complex64_free(&factor);
    return false;
  }
  return true;
}

static bool append_edge_factor_complex64(const qsop_instance_t *qsop, uint32_t edge,
                                         const uint32_t *relabel, uint32_t target_mode,
                                         tw_pool_t *pool, tw_factor_complex64_list_t *list,
                                         qsop_error_t *error) {
  uint32_t vars[2] = {relabel[qsop->edge_u[edge]], relabel[qsop->edge_v[edge]]};
  if (vars[0] > vars[1]) {
    const uint32_t tmp = vars[0];
    vars[0] = vars[1];
    vars[1] = tmp;
  }

  tw_factor_complex64_t factor = {0};
  if (!factor_complex64_alloc_scope(pool, vars, 2, &factor, error)) {
    return false;
  }
  const double sign_re = (target_mode % 2U == 0U) ? 1.0 : -1.0;
  for (size_t assignment = 0; assignment < factor.assignments; assignment++) {
    const bool left = (assignment & 1U) != 0;
    const bool right = (assignment & 2U) != 0;
    factor.re[assignment] = (left && right) ? sign_re : 1.0;
    factor.im[assignment] = 0.0;
  }
  factor.bound = (tw_bound_t){.norm = 1, .units = true};
  if (!factor_complex64_list_push_take(list, &factor, error)) {
    factor_complex64_free(&factor);
    return false;
  }
  return true;
}

/* Scopes are kept sorted by variable id, and `relabel` maps each variable to the *reverse* of its
 * elimination rank. So the variable eliminated at any step is the largest id still present, which
 * puts it last in every scope it appears in -- and factor_sum_out then folds a single contiguous
 * half against the other, stride = assignments/2, instead of interleaving at whatever position the
 * variable's original id happened to give it. That position was effectively a lottery on variable
 * numbering, and it was deciding whether the SIMD kernel ran at all: measured 4-15% of complex ops
 * vectorized before this. */
static bool build_initial_factors_complex64(const qsop_instance_t *qsop, const uint32_t *relabel,
                                            uint32_t target_mode, tw_pool_t *pool,
                                            tw_factor_complex64_list_t *list,
                                            qsop_error_t *error) {
  for (uint32_t v = 0; v < qsop->nvars; v++) {
    if (!append_unary_factor_complex64(qsop, v, relabel, target_mode, pool, list, error)) {
      return false;
    }
  }
  for (uint32_t e = 0; e < qsop->nedges; e++) {
    if (!append_edge_factor_complex64(qsop, e, relabel, target_mode, pool, list, error)) {
      return false;
    }
  }
  return true;
}

static void factor_complex64_bucket_array_free(tw_factor_complex64_list_t *buckets,
                                               uint32_t nbuckets) {
  if (buckets == NULL) {
    return;
  }
  for (uint32_t v = 0; v < nbuckets; v++) {
    factor_complex64_list_free(&buckets[v]);
  }
  free(buckets);
}

static bool schedule_initial_factors_complex64(tw_factor_complex64_list_t *initial,
                                               tw_factor_complex64_list_t *buckets,
                                               uint32_t nbuckets, qsop_error_t *error) {
  /* Preserve the flat implementation's multiplication order: original factors are consumed in
   * insertion order and messages produced by earlier eliminations are appended after them.  The
   * order is numerically associative but materially changes intermediate table widths. */
  for (size_t i = 0; i < initial->len; i++) {
    tw_factor_complex64_t factor = initial->items[i];
    initial->items[i] = (tw_factor_complex64_t){0};
    if (factor.arity == 0U) {
      factor_complex64_free(&factor);
      qsop_set_error(error, "internal error: scalar treewidth factor in initial bucket schedule");
      return false;
    }
    const uint32_t bucket = factor.vars[factor.arity - 1U];
    if (bucket >= nbuckets || !factor_complex64_list_push_take(&buckets[bucket], &factor, error)) {
      factor_complex64_free(&factor);
      if (bucket >= nbuckets) {
        qsop_set_error(error, "internal error: treewidth factor bucket is out of range");
      }
      return false;
    }
  }
  initial->len = 0U;
  return true;
}

static bool eliminate_variable_bucket_complex64(tw_factor_complex64_list_t *buckets,
                                                tw_factor_complex64_list_t *scalars,
                                                uint32_t var, tw_complex64_context_t *ctx,
                                                qsop_error_t *error) {
  tw_factor_complex64_list_t *bucket = &buckets[var];
  const uint64_t elimination_start = ctx->stats != NULL ? qsop_trace_now_ns() : 0U;
  const uint64_t joins_before =
      ctx->stats != NULL ? ctx->stats->treewidth_numeric_join_ns : 0U;
  const uint64_t sum_out_before = ctx->stats != NULL ? ctx->stats->treewidth_sum_out_ns : 0U;
  if (ctx->stats != NULL) {
    qsop_add_saturating_u64(&ctx->stats->treewidth_factor_bucket_visits, (uint64_t)bucket->len);
  }
  tw_factor_complex64_t combined = {0};
  if (bucket->len != 0U) {
    combined = bucket->items[0];
    bucket->items[0] = (tw_factor_complex64_t){0};
  }
  for (size_t i = 1; i < bucket->len; i++) {
    tw_factor_complex64_t factor = bucket->items[i];
    bucket->items[i] = (tw_factor_complex64_t){0};
    tw_factor_complex64_t next = {0};
    if (!factor_multiply_complex64(&combined, &factor, ctx, &next, error)) {
      factor_complex64_free(&combined);
      factor_complex64_free(&factor);
      return false;
    }
    factor_complex64_free(&combined);
    factor_complex64_free(&factor);
    combined = next;
    /* Renormalize every pairwise product, not just the finished message: a variable can be in
     * arbitrarily many factors (a 2000-leaf star leaves 2000 messages on its centre), and each
     * factor being under 2 only bounds their product by 2^k. */
    factor_complex64_renormalize(&combined, ctx);
  }
  bucket->len = 0U;

  if (combined.re == NULL) {
    qsop_set_error(error, "internal error: treewidth elimination found no factor for variable");
    return false;
  }
#ifndef NDEBUG
  assert(combined.arity != 0U);
  assert(combined.vars[combined.arity - 1U] == var);
#endif

  if (!factor_sum_out_complex64(&combined, var, ctx, error)) {
    factor_complex64_free(&combined);
    return false;
  }
  /* Every message leaves this function with a peak in [1,2), so the product formed above can only
   * reach 2^(bag size) before the next renormalization -- comfortably inside double's range
   * whatever the instance size. */
  factor_complex64_renormalize(&combined, ctx);
  tw_factor_complex64_list_t *destination = scalars;
  if (combined.arity != 0U) {
    const uint32_t next_bucket = combined.vars[combined.arity - 1U];
    assert(next_bucket < var);
    destination = &buckets[next_bucket];
  }
  if (!factor_complex64_list_push_take(destination, &combined, error)) {
    factor_complex64_free(&combined);
    return false;
  }
  if (ctx->stats != NULL) {
    const uint64_t total = qsop_trace_elapsed_ns(elimination_start);
    const uint64_t joins = ctx->stats->treewidth_numeric_join_ns - joins_before;
    const uint64_t sum_out = ctx->stats->treewidth_sum_out_ns - sum_out_before;
    qsop_add_saturating_u64(&ctx->stats->treewidth_factor_discovery_ns,
                            total > joins + sum_out ? total - joins - sum_out : 0U);
  }
  return true;
}

static bool multiply_remaining_factors_complex64(tw_factor_complex64_list_t *list,
                                                 tw_complex64_context_t *ctx,
                                                 tw_factor_complex64_t *out, qsop_error_t *error) {
  if (list->len == 0) {
    return factor_complex64_identity(&ctx->pool, out, error);
  }

  *out = factor_complex64_list_take_at(list, 0);
  while (list->len != 0) {
    tw_factor_complex64_t next = {0};
    if (!factor_multiply_complex64(out, &list->items[0], ctx, &next, error)) {
      factor_complex64_free(out);
      return false;
    }
    factor_complex64_free(out);
    *out = next;
    /* One leftover factor per connected component, so this product is as unbounded as the
     * elimination messages were. */
    factor_complex64_renormalize(out, ctx);
    factor_complex64_list_remove_at(list, 0);
  }
  return true;
}

static bool shift_result_counts(uint32_t r, uint64_t *dst, const uint64_t *src, uint32_t shift,
                                const tw_context_t *ctx, qsop_error_t *error) {
  qsop_counts_clear(r, dst);
  const uint32_t delta = shift % r;
  for (uint32_t residue = 0; residue < r; residue++) {
    uint32_t target = residue + delta;
    if (target >= r) {
      target -= r;
    }
    if (!tw_count_add(ctx, &dst[target], src[residue], error)) {
      return false;
    }
  }
  return true;
}

static bool solve_treewidth_once(const qsop_instance_t *qsop, uint32_t max_bag_vars,
                                 const uint32_t *order, uint32_t order_width,
                                 uint64_t count_modulus, uint64_t *counts,
                                 qsop_solve_stats_t *stats, qsop_solve_trace_t *trace,
                                 qsop_error_t *error) {
  if (stats != NULL) {
    *stats = (qsop_solve_stats_t){0};
  }
  if (qsop == NULL || order == NULL || counts == NULL) {
    qsop_set_error(error, "internal error: null treewidth solve argument");
    return false;
  }
  if (max_bag_vars == 0 && qsop->nvars != 0) {
    qsop_set_error(error,
              "treewidth backend refuses non-constant instances with --max-vars 0; pass a larger "
              "--max-vars");
    return false;
  }

  /* Gated by every public entry point above to qsop->r <= UINT32_MAX before reaching this
   * count-table path, which allocates O(r) structures below. */
  const uint32_t r32 = (uint32_t)qsop->r;
  tw_context_t ctx = {
      .r = r32,
      .max_bag_vars = max_bag_vars,
      .count_modulus = count_modulus,
      .stats = stats,
      .trace = trace,
  };

  if (stats != NULL) {
    stats->decomposition_width = order_width;
    stats->treewidth_single_complex_kernel = 1U;
  }

  tw_factor_list_t factors = {0};
  const uint64_t factors_start = qsop_trace_begin(trace);
  if (!build_initial_factors(qsop, &factors, error)) {
    factor_list_free(&factors);
    return false;
  }
  qsop_trace_emit_elapsed(trace, "treewidth.initial_factors", 0, factors.len, factors_start);

  for (uint32_t pos = 0; pos < qsop->nvars; pos++) {
    if (!eliminate_variable(&factors, order[pos], &ctx, error)) {
      factor_list_free(&factors);
      return false;
    }
  }

  tw_factor_t final = {0};
  if (!multiply_remaining_factors(&factors, &ctx, &final, error)) {
    factor_list_free(&factors);
    return false;
  }
  if (final.arity != 0) {
    factor_list_free(&factors);
    factor_free(&final);
    qsop_set_error(error, "internal error: treewidth solve left an uneliminated factor");
    return false;
  }
  if (!shift_result_counts(r32, counts, final.counts, (uint32_t)qsop->constant, &ctx, error)) {
    factor_list_free(&factors);
    factor_free(&final);
    return false;
  }

  factor_list_free(&factors);
  factor_free(&final);
  return true;
}

static bool treewidth_fourier_prime_state(uint32_t r, uint64_t prime, uint64_t **powers_out,
                                          uint64_t **inv_powers_out, qsop_error_t *error) {
  uint64_t root = 0;
  uint64_t inv_root = 0;
  uint64_t *powers = NULL;
  uint64_t *inv_powers = NULL;
  if (!qsop_fourier_find_order_root(prime, r, &root, error)) {
    return false;
  }
  inv_root = qsop_mod_pow_u64(root, prime - 2U, prime);
  if (!qsop_fourier_make_root_powers(r, root, prime, &powers, error) ||
      !qsop_fourier_make_root_powers(r, inv_root, prime, &inv_powers, error)) {
    free(powers);
    free(inv_powers);
    return false;
  }
  *powers_out = powers;
  *inv_powers_out = inv_powers;
  return true;
}

static bool solve_treewidth_fourier_mod_once(const qsop_instance_t *qsop, uint32_t max_bag_vars,
                                             const uint32_t *order, uint32_t order_width,
                                             uint64_t prime, const uint64_t *powers,
                                             const uint64_t *inv_powers, uint64_t *counts,
                                             qsop_solve_stats_t *stats, qsop_solve_trace_t *trace,
                                             qsop_error_t *error) {
  if (stats != NULL) {
    *stats = (qsop_solve_stats_t){0};
  }
  if (qsop == NULL || order == NULL || counts == NULL) {
    qsop_set_error(error, "internal error: null treewidth Fourier solve argument");
    return false;
  }
  if (max_bag_vars == 0 && qsop->nvars != 0) {
    qsop_set_error(error,
              "treewidth backend refuses non-constant instances with --max-vars 0; pass a larger "
              "--max-vars");
    return false;
  }

  /* Gated by every public entry point above to qsop->r <= UINT32_MAX before reaching this
   * all-modes-Fourier path, which allocates O(r^2) structures below. */
  const uint32_t r32 = (uint32_t)qsop->r;
  tw_context_t ctx = {
      .r = r32,
      .max_bag_vars = max_bag_vars,
      .count_modulus = prime,
      .stats = stats,
      .trace = trace,
  };

  if (stats != NULL) {
    stats->decomposition_width = order_width;
  }

  tw_factor_list_t factors = {0};
  const uint64_t factors_start = qsop_trace_begin(trace);
  if (!build_initial_factors_fourier(qsop, powers, &factors, error)) {
    factor_list_free(&factors);
    return false;
  }
  qsop_trace_emit_elapsed(trace, "treewidth.fourier_initial_factors", 0, factors.len,
                          factors_start);

  for (uint32_t pos = 0; pos < qsop->nvars; pos++) {
    if (!eliminate_variable_fourier(&factors, order[pos], &ctx, error)) {
      factor_list_free(&factors);
      return false;
    }
  }

  tw_factor_t final = {0};
  if (!multiply_remaining_factors_fourier(&factors, &ctx, &final, error)) {
    factor_list_free(&factors);
    return false;
  }
  if (final.arity != 0) {
    factor_list_free(&factors);
    factor_free(&final);
    qsop_set_error(error, "internal error: treewidth Fourier solve left an uneliminated factor");
    return false;
  }
  const bool ok = qsop_fourier_inverse_counts(r32, final.counts, (uint32_t)qsop->constant, powers,
                                              inv_powers, prime, counts, error);

  factor_list_free(&factors);
  factor_free(&final);
  return ok;
}

static bool solve_treewidth_fourier_once(const qsop_instance_t *qsop, uint32_t max_bag_vars,
                                         const uint32_t *order, uint32_t order_width,
                                         qsop_result_t **out, qsop_solve_stats_t *stats,
                                         qsop_solve_trace_t *trace, qsop_error_t *error) {
  /* Gated by every public entry point above to qsop->r <= UINT32_MAX before reaching this
   * all-modes-Fourier path, which allocates O(r^2) structures below. */
  const uint32_t r32 = (uint32_t)qsop->r;
  uint64_t *primes = NULL;
  size_t nprimes = 0;
  if (!qsop_fourier_find_ntt_primes_for_nvars(r32, qsop->nvars, &primes, &nprimes, error)) {
    return false;
  }
  if (nprimes > SIZE_MAX / (r32 == 0 ? 1U : (size_t)r32) / sizeof(uint64_t)) {
    free(primes);
    qsop_set_error(error, "treewidth Fourier CRT count table is too large");
    return false;
  }

  qsop_result_t *result = calloc(1, sizeof(*result));
  uint64_t *all_counts = calloc(nprimes * (size_t)r32, sizeof(*all_counts));
  uint64_t *residues = calloc(nprimes == 0 ? 1U : nprimes, sizeof(*residues));
  if (result == NULL || all_counts == NULL || residues == NULL) {
    free(primes);
    free(all_counts);
    free(residues);
    qsop_result_free(result);
    qsop_set_error(error, "out of memory while allocating treewidth Fourier CRT solve state");
    return false;
  }
  result->r = r32;
  result->norm_h = qsop->norm_h;
  if (nprimes == 1U) {
    if (!qsop_counts_alloc(r32, &result->counts, error)) {
      free(primes);
      free(all_counts);
      free(residues);
      qsop_result_free(result);
      return false;
    }
  } else {
    result->count_strings = calloc(r32, sizeof(*result->count_strings));
    if (result->count_strings == NULL) {
      free(primes);
      free(all_counts);
      free(residues);
      qsop_result_free(result);
      qsop_set_error(error, "out of memory while allocating treewidth Fourier CRT result strings");
      return false;
    }
  }

  for (size_t p = 0; p < nprimes; p++) {
    uint64_t *powers = NULL;
    uint64_t *inv_powers = NULL;
    qsop_solve_stats_t *stats_for_prime = p == 0 ? stats : NULL;
    qsop_solve_trace_t *trace_for_prime = p == 0 ? trace : NULL;
    const bool ok = treewidth_fourier_prime_state(r32, primes[p], &powers, &inv_powers, error) &&
                    solve_treewidth_fourier_mod_once(
                        qsop, max_bag_vars, order, order_width, primes[p], powers, inv_powers,
                        &all_counts[p * (size_t)r32], stats_for_prime, trace_for_prime, error);
    free(powers);
    free(inv_powers);
    if (!ok) {
      free(primes);
      free(all_counts);
      free(residues);
      qsop_result_free(result);
      return false;
    }
  }

  if (nprimes == 1U) {
    memcpy(result->counts, all_counts, (size_t)r32 * sizeof(*result->counts));
  } else {
    for (uint32_t residue = 0; residue < r32; residue++) {
      for (size_t p = 0; p < nprimes; p++) {
        residues[p] = all_counts[p * (size_t)r32 + residue];
      }
      if (!qsop_crt_reconstruct_decimal(residues, primes, nprimes, &result->count_strings[residue],
                                        error)) {
        free(primes);
        free(all_counts);
        free(residues);
        qsop_result_free(result);
        return false;
      }
    }
  }

  free(primes);
  free(all_counts);
  free(residues);
  *out = result;
  return true;
}

static bool solve_treewidth_order_policy_once(const qsop_instance_t *qsop, uint32_t max_bag_vars,
                                              qsop_treewidth_order_t order_policy,
                                              uint64_t count_modulus, uint64_t *counts,
                                              qsop_solve_stats_t *stats, qsop_solve_trace_t *trace,
                                              qsop_error_t *error) {
  uint32_t *order = NULL;
  uint32_t width = 0;
  const uint64_t order_start = qsop_trace_begin(trace);
  if (!qsop_treewidth_order_alloc(qsop, order_policy, &order, &width, NULL, error)) {
    return false;
  }
  qsop_trace_emit_elapsed(trace, treewidth_order_trace_phase(order_policy), width, qsop->nvars,
                          order_start);
  const bool ok = solve_treewidth_once(qsop, max_bag_vars, order, width, count_modulus, counts,
                                       stats, trace, error);
  free(order);
  return ok;
}

static bool
solve_treewidth_fourier_order_policy_once(const qsop_instance_t *qsop, uint32_t max_bag_vars,
                                          qsop_treewidth_order_t order_policy, qsop_result_t **out,
                                          qsop_solve_stats_t *stats, qsop_solve_trace_t *trace,
                                          qsop_error_t *error) {
  uint32_t *order = NULL;
  uint32_t width = 0;
  const uint64_t order_start = qsop_trace_begin(trace);
  if (!qsop_treewidth_order_alloc(qsop, order_policy, &order, &width, NULL, error)) {
    return false;
  }
  qsop_trace_emit_elapsed(trace, treewidth_order_trace_phase(order_policy), width, qsop->nvars,
                          order_start);
  const bool ok =
      solve_treewidth_fourier_once(qsop, max_bag_vars, order, width, out, stats, trace, error);
  free(order);
  return ok;
}

static bool solve_treewidth_single_mode_once(const qsop_instance_t *qsop, uint32_t max_bag_vars,
                                             const uint32_t *order, uint32_t order_width,
                                             uint32_t target_mode, int *out_scale_exp2,
                                             long double *out_re, long double *out_im,
                                             long double *out_numeric_error_bound,
                                             qsop_solve_stats_t *stats, qsop_solve_trace_t *trace,
                                             qsop_error_t *error) {
  if (stats != NULL) {
    *stats = (qsop_solve_stats_t){0};
  }
  if (qsop == NULL || order == NULL || out_re == NULL || out_im == NULL) {
    qsop_set_error(error, "internal error: null treewidth single-mode solve argument");
    return false;
  }
  if (max_bag_vars == 0 && qsop->nvars != 0) {
    qsop_set_error(error,
              "treewidth backend refuses non-constant instances with --max-vars 0; pass a larger "
              "--max-vars");
    return false;
  }

  tw_complex_context_t ctx = {
      .r = qsop->r,
      .target_mode = target_mode,
      .max_bag_vars = max_bag_vars,
      .stats = stats,
      .trace = trace,
  };

  if (stats != NULL) {
    stats->decomposition_width = order_width;
  }

  tw_factor_complex_list_t factors = {0};
  const uint64_t factors_start = qsop_trace_begin(trace);
  if (!build_initial_factors_complex(qsop, target_mode, &factors, error)) {
    factor_complex_list_free(&factors);
    return false;
  }
  qsop_trace_emit_elapsed(trace, "treewidth.single_mode_initial_factors", 0, factors.len,
                          factors_start);

  for (uint32_t pos = 0; pos < qsop->nvars; pos++) {
    if (!eliminate_variable_complex(&factors, order[pos], &ctx, error)) {
      factor_complex_list_free(&factors);
      return false;
    }
  }

  tw_factor_complex_t final = {0};
  if (!multiply_remaining_factors_complex(&factors, &ctx, &final, error)) {
    factor_complex_list_free(&factors);
    return false;
  }
  if (final.arity != 0) {
    factor_complex_list_free(&factors);
    factor_complex_free(&final);
    qsop_set_error(error, "internal error: treewidth single-mode solve left an uneliminated factor");
    return false;
  }

  /* Fold in the constant term c: the DP so far has accumulated
     sum_x omega_r^{target_mode * (sum_v b_v x_v + edges(x))}; the true SOP value multiplies
     this by omega_r^{target_mode * c}. */
  long double c_re = 0.0L;
  long double c_im = 0.0L;
  qsop_root_of_unity_l(qsop->r, target_mode, qsop->constant % qsop->r, &c_re, &c_im);
  const long double result_re = final.re[0] * c_re - final.im[0] * c_im;
  const long double result_im = final.re[0] * c_im + final.im[0] * c_re;

  if (out_numeric_error_bound != NULL) {
    const tw_bound_t phase =
        tw_phase_bound(qsop->r, target_mode, qsop->constant % qsop->r, c_re, c_im, LDBL_EPSILON);
    *out_numeric_error_bound = qsop_scale_radius(
        tw_product_error(final.bound, phase, LDBL_EPSILON, LDBL_TRUE_MIN), ctx.scale_exp2);
  }
  factor_complex_list_free(&factors);
  factor_complex_free(&final);

  *out_re = result_re;
  *out_im = result_im;
  *out_scale_exp2 = ctx.scale_exp2;
  return true;
}

/* Emits a mantissa and a separate binary exponent rather than one number: the DP runs on f64 tables
 * (so the SIMD kernels apply) and never lets a table's magnitude drift, and the caller folds the
 * exponent into what it needs -- usually the normalized amplitude, which is bounded by 1. That
 * clears double's ~1.8e308 ceiling, which the raw amplitude of any instance past ~1024 variables
 * sails straight through, and long double's ~2^16384 ceiling past ~16k variables. */
static bool solve_treewidth_single_mode_once_f64(
    const qsop_instance_t *qsop, uint32_t max_bag_vars, const uint32_t *order, uint32_t order_width,
    uint32_t target_mode, const qsop_simd_vtable_t *simd, int *out_scale_exp2, long double *out_re,
    long double *out_im, long double *out_numeric_error_bound, qsop_solve_stats_t *stats,
    qsop_solve_trace_t *trace, qsop_error_t *error) {
  if (stats != NULL) {
    *stats = (qsop_solve_stats_t){0};
  }
  if (qsop == NULL || order == NULL || out_re == NULL || out_im == NULL) {
    qsop_set_error(error, "internal error: null treewidth double single-mode solve argument");
    return false;
  }
  if (max_bag_vars == 0 && qsop->nvars != 0) {
    qsop_set_error(error,
              "treewidth backend refuses non-constant instances with --max-vars 0; pass a larger "
              "--max-vars");
    return false;
  }

  tw_complex64_context_t ctx = {
      .r = qsop->r,
      .target_mode = target_mode,
      .max_bag_vars = max_bag_vars,
      .simd = simd,
      .stats = stats,
      .trace = trace,
      .pool = {.stats = stats},
  };

  if (stats != NULL) {
    stats->decomposition_width = order_width;
    stats->treewidth_single_complex_kernel = 2U;
  }

  /* relabel[order[t]] = nvars-1-t: the variable eliminated at step t becomes the largest id still
   * live, hence last in every scope. See build_initial_factors_complex64. */
  uint32_t *relabel = malloc((qsop->nvars == 0 ? 1U : qsop->nvars) * sizeof(*relabel));
  if (relabel == NULL) {
    qsop_set_error(error, "out of memory while relabelling treewidth single-mode variables");
    return false;
  }
  /* Everything below frees its factors before returning, so every exit path drains the recycler
   * that those frees fill. */
  for (uint32_t t = 0; t < qsop->nvars; t++) {
    relabel[order[t]] = qsop->nvars - 1U - t;
  }

  tw_factor_complex64_list_t initial = {0};
  tw_factor_complex64_list_t scalars = {0};
  tw_factor_complex64_list_t *buckets =
      calloc(qsop->nvars == 0U ? 1U : qsop->nvars, sizeof(*buckets));
  if (buckets == NULL) {
    free(relabel);
    qsop_set_error(error, "out of memory while allocating treewidth elimination buckets");
    return false;
  }
  const uint64_t factors_start = qsop_trace_begin(trace);
  if (!build_initial_factors_complex64(qsop, relabel, target_mode, &ctx.pool, &initial, error) ||
      !schedule_initial_factors_complex64(&initial, buckets, qsop->nvars, error)) {
    free(relabel);
    factor_complex64_list_free(&initial);
    factor_complex64_bucket_array_free(buckets, qsop->nvars);
    factor_complex64_list_free(&scalars);
    tw_pool_drain(&ctx.pool);
    return false;
  }
  free(relabel);
  factor_complex64_list_free(&initial);
  qsop_trace_emit_elapsed(trace, "treewidth.single_mode_initial_factors_f64", 0,
                          (uint64_t)qsop->nvars + qsop->nedges,
                          factors_start);

  for (uint32_t pos = 0; pos < qsop->nvars; pos++) {
    if (!eliminate_variable_bucket_complex64(buckets, &scalars, qsop->nvars - 1U - pos, &ctx,
                                             error)) {
      factor_complex64_bucket_array_free(buckets, qsop->nvars);
      factor_complex64_list_free(&scalars);
      tw_pool_drain(&ctx.pool);
      return false;
    }
  }

  tw_factor_complex64_t final = {0};
  if (!multiply_remaining_factors_complex64(&scalars, &ctx, &final, error)) {
    factor_complex64_bucket_array_free(buckets, qsop->nvars);
    factor_complex64_list_free(&scalars);
    tw_pool_drain(&ctx.pool);
    return false;
  }
  if (final.arity != 0) {
    factor_complex64_bucket_array_free(buckets, qsop->nvars);
    factor_complex64_list_free(&scalars);
    factor_complex64_free(&final);
    tw_pool_drain(&ctx.pool);
    qsop_set_error(error,
              "internal error: treewidth double single-mode solve left an uneliminated factor");
    return false;
  }

  double c_re = 0.0;
  double c_im = 0.0;
  qsop_root_of_unity_f64(qsop->r, target_mode, qsop->constant % qsop->r, &c_re, &c_im);
  const double mantissa_re = final.re[0] * c_re - final.im[0] * c_im;
  const double mantissa_im = final.re[0] * c_im + final.im[0] * c_re;
  const int scale_exp2 = ctx.scale_exp2;

  if (out_numeric_error_bound != NULL) {
    const tw_bound_t phase =
        tw_phase_bound(qsop->r, target_mode, qsop->constant % qsop->r, c_re, c_im, DBL_EPSILON);
    *out_numeric_error_bound = qsop_scale_radius(
        tw_product_error(final.bound, phase, DBL_EPSILON, DBL_TRUE_MIN), ctx.scale_exp2);
  }
  factor_complex64_bucket_array_free(buckets, qsop->nvars);
  factor_complex64_list_free(&scalars);
  factor_complex64_free(&final);
  tw_pool_drain(&ctx.pool);

  *out_re = (long double)mantissa_re;
  *out_im = (long double)mantissa_im;
  *out_scale_exp2 = scale_exp2;
  return true;
}

static bool solve_treewidth_single_mode_order_policy_once(
    const qsop_instance_t *qsop, uint32_t max_bag_vars, qsop_treewidth_order_t order_policy,
    uint32_t target_mode, int *out_scale_exp2, long double *out_re, long double *out_im,
    long double *out_numeric_error_bound, qsop_solve_stats_t *stats, qsop_solve_trace_t *trace,
    qsop_error_t *error) {
  uint32_t *order = NULL;
  uint32_t width = 0;
  const uint64_t order_start = qsop_trace_begin(trace);
  if (!qsop_treewidth_order_alloc(qsop, order_policy, &order, &width, NULL, error)) {
    return false;
  }
  qsop_trace_emit_elapsed(trace, treewidth_order_trace_phase(order_policy), width, qsop->nvars,
                          order_start);
  const bool ok = solve_treewidth_single_mode_once(qsop, max_bag_vars, order, width, target_mode,
                                                   out_scale_exp2, out_re, out_im,
                                                   out_numeric_error_bound, stats, trace, error);
  free(order);
  return ok;
}

static bool solve_treewidth_single_mode_order_policy_once_f64(
    const qsop_instance_t *qsop, uint32_t max_bag_vars, qsop_treewidth_order_t order_policy,
    uint32_t target_mode, const qsop_simd_vtable_t *simd, int *out_scale_exp2, long double *out_re,
    long double *out_im, long double *out_numeric_error_bound, qsop_solve_stats_t *stats,
    qsop_solve_trace_t *trace, qsop_error_t *error) {
  uint32_t *order = NULL;
  uint32_t width = 0;
  const uint64_t order_start = qsop_trace_begin(trace);
  if (!qsop_treewidth_order_alloc(qsop, order_policy, &order, &width, NULL, error)) {
    return false;
  }
  qsop_trace_emit_elapsed(trace, treewidth_order_trace_phase(order_policy), width, qsop->nvars,
                          order_start);
  const bool ok = solve_treewidth_single_mode_once_f64(
      qsop, max_bag_vars, order, width, target_mode, simd, out_scale_exp2, out_re, out_im,
      out_numeric_error_bound, stats, trace, error);
  free(order);
  return ok;
}

/* Gated by every public entry point above to qsop->r <= UINT32_MAX before reaching this
 * count-table path, which allocates O(r) structures below. */
static bool solve_treewidth_crt(const qsop_instance_t *qsop, uint32_t max_bag_vars,
                                qsop_treewidth_order_t order_policy, qsop_result_t **out,
                                qsop_solve_stats_t *stats, qsop_solve_trace_t *trace,
                                qsop_error_t *error) {
  const uint32_t r32 = (uint32_t)qsop->r;
  uint64_t *primes = NULL;
  size_t nprimes = 0;
  if (!qsop_crt_find_primes_for_nvars(qsop->nvars, &primes, &nprimes, error)) {
    return false;
  }
  if (nprimes > SIZE_MAX / (r32 == 0 ? 1U : (size_t)r32) / sizeof(uint64_t)) {
    free(primes);
    qsop_set_error(error, "treewidth CRT count table is too large");
    return false;
  }

  uint64_t *all_counts = calloc(nprimes * (size_t)r32, sizeof(*all_counts));
  uint64_t *residues = calloc(nprimes == 0 ? 1U : nprimes, sizeof(*residues));
  qsop_result_t *result = calloc(1, sizeof(*result));
  if (all_counts == NULL || residues == NULL || result == NULL) {
    free(primes);
    free(all_counts);
    free(residues);
    qsop_result_free(result);
    qsop_set_error(error, "out of memory while allocating treewidth CRT solve state");
    return false;
  }
  result->r = r32;
  result->norm_h = qsop->norm_h;
  result->count_strings = calloc(r32, sizeof(*result->count_strings));
  if (result->count_strings == NULL) {
    free(primes);
    free(all_counts);
    free(residues);
    qsop_result_free(result);
    qsop_set_error(error, "out of memory while allocating treewidth CRT result strings");
    return false;
  }

  for (size_t p = 0; p < nprimes; p++) {
    qsop_solve_stats_t *stats_for_prime = p == 0 ? stats : NULL;
    qsop_solve_trace_t *trace_for_prime = p == 0 ? trace : NULL;
    if (!solve_treewidth_order_policy_once(qsop, max_bag_vars, order_policy, primes[p],
                                           &all_counts[p * (size_t)r32], stats_for_prime,
                                           trace_for_prime, error)) {
      free(primes);
      free(all_counts);
      free(residues);
      qsop_result_free(result);
      return false;
    }
  }

  for (uint32_t residue = 0; residue < r32; residue++) {
    for (size_t p = 0; p < nprimes; p++) {
      residues[p] = all_counts[p * (size_t)r32 + residue];
    }
    if (!qsop_crt_reconstruct_decimal(residues, primes, nprimes, &result->count_strings[residue],
                                      error)) {
      free(primes);
      free(all_counts);
      free(residues);
      qsop_result_free(result);
      return false;
    }
  }

  free(primes);
  free(all_counts);
  free(residues);
  *out = result;
  return true;
}

/* Gated by every public entry point above to qsop->r <= UINT32_MAX before reaching this
 * count-table path, which allocates O(r) structures below. */
static bool solve_treewidth_precomputed_crt(const qsop_instance_t *qsop, uint32_t max_bag_vars,
                                            const uint32_t *order, uint32_t order_width,
                                            qsop_result_t **out, qsop_solve_stats_t *stats,
                                            qsop_solve_trace_t *trace, qsop_work_budget_t *budget,
                                            qsop_error_t *error) {
  const uint32_t r32 = (uint32_t)qsop->r;
  uint64_t *primes = NULL;
  size_t nprimes = 0;
  if (!qsop_crt_find_primes_bounded(qsop->nvars, &primes, &nprimes, budget, error)) {
    return false;
  }
  if (nprimes > SIZE_MAX / (r32 == 0 ? 1U : (size_t)r32) / sizeof(uint64_t)) {
    free(primes);
    qsop_set_error(error, "treewidth CRT count table is too large");
    return false;
  }

  uint64_t *all_counts = calloc(nprimes * (size_t)r32, sizeof(*all_counts));
  uint64_t *residues = calloc(nprimes == 0 ? 1U : nprimes, sizeof(*residues));
  qsop_result_t *result = calloc(1, sizeof(*result));
  if (all_counts == NULL || residues == NULL || result == NULL) {
    free(primes);
    free(all_counts);
    free(residues);
    qsop_result_free(result);
    qsop_set_error(error, "out of memory while allocating treewidth CRT solve state");
    return false;
  }
  result->r = r32;
  result->norm_h = qsop->norm_h;
  result->count_strings = calloc(r32, sizeof(*result->count_strings));
  if (result->count_strings == NULL) {
    free(primes);
    free(all_counts);
    free(residues);
    qsop_result_free(result);
    qsop_set_error(error, "out of memory while allocating treewidth CRT result strings");
    return false;
  }

  for (size_t p = 0; p < nprimes; p++) {
    qsop_solve_stats_t *stats_for_prime = p == 0 ? stats : NULL;
    qsop_solve_trace_t *trace_for_prime = p == 0 ? trace : NULL;
    if (!solve_treewidth_once(qsop, max_bag_vars, order, order_width, primes[p],
                              &all_counts[p * (size_t)r32], stats_for_prime, trace_for_prime,
                              error)) {
      free(primes);
      free(all_counts);
      free(residues);
      qsop_result_free(result);
      return false;
    }
  }

  if (!qsop_charge_crt_reconstruction(budget, r32, nprimes)) {
    free(primes);
    free(all_counts);
    free(residues);
    qsop_result_free(result);
    return false;
  }
  for (uint32_t residue = 0; residue < r32; residue++) {
    for (size_t p = 0; p < nprimes; p++) {
      residues[p] = all_counts[p * (size_t)r32 + residue];
    }
    if (!qsop_crt_reconstruct_decimal(residues, primes, nprimes, &result->count_strings[residue],
                                      error)) {
      free(primes);
      free(all_counts);
      free(residues);
      qsop_result_free(result);
      return false;
    }
  }

  free(primes);
  free(all_counts);
  free(residues);
  *out = result;
  return true;
}

bool qsop_solve_treewidth_stats(const qsop_instance_t *qsop, uint32_t max_bag_vars,
                                qsop_result_t **out, qsop_solve_stats_t *stats,
                                qsop_error_t *error) {
  return qsop_solve_treewidth_trace_stats(qsop, max_bag_vars, out, stats, NULL, error);
}

bool qsop_solve_treewidth_trace_stats(const qsop_instance_t *qsop, uint32_t max_bag_vars,
                                      qsop_result_t **out, qsop_solve_stats_t *stats,
                                      qsop_solve_trace_t *trace, qsop_error_t *error) {
  return qsop_solve_treewidth_mode_trace_stats(qsop, max_bag_vars, QSOP_SOLVE_MODE_COUNT_TABLE, out,
                                               stats, trace, error);
}

bool qsop_solve_treewidth_mode_trace_stats(const qsop_instance_t *qsop, uint32_t max_bag_vars,
                                           qsop_solve_mode_t mode, qsop_result_t **out,
                                           qsop_solve_stats_t *stats, qsop_solve_trace_t *trace,
                                           qsop_error_t *error) {
  return qsop_solve_treewidth_order_mode_trace_stats(
      qsop, max_bag_vars, QSOP_TREEWIDTH_ORDER_MIN_FILL, mode, out, stats, trace, error);
}

bool qsop_treewidth_order_alloc_bounded(const qsop_instance_t *qsop,
                                        qsop_treewidth_order_t order_policy, uint32_t **order_out,
                                        uint32_t *width_out, uint64_t *dp_work_out,
                                        qsop_work_budget_t *budget, qsop_error_t *error) {
  if (qsop == NULL || order_out == NULL || width_out == NULL) {
    qsop_set_error(error, "internal error: null treewidth order argument");
    return false;
  }
  *order_out = NULL;
  *width_out = 0;

  const uint32_t slots = qsop->nvars == 0 ? 1U : qsop->nvars;
  if (!qsop_charge_work(budget, slots)) {
    return false;
  }
  uint32_t *order = calloc(slots, sizeof(*order));
  if (order == NULL) {
    qsop_set_error(error, "out of memory while allocating treewidth order");
    return false;
  }

  uint32_t width = 0;
  if (!qsop_min_fill_eliminate_bounded(qsop->nvars, qsop->edge_u, qsop->edge_v, qsop->nedges,
                                       order_policy, UINT32_MAX, order, &width, NULL, dp_work_out,
                                       NULL, budget, error) ||
      (budget != NULL && budget->exhausted)) {
    free(order);
    return false;
  }

  *order_out = order;
  *width_out = width;
  return true;
}

bool qsop_treewidth_order_alloc(const qsop_instance_t *qsop, qsop_treewidth_order_t order_policy,
                                uint32_t **order_out, uint32_t *width_out, uint64_t *dp_work_out,
                                qsop_error_t *error) {
  return qsop_treewidth_order_alloc_bounded(qsop, order_policy, order_out, width_out, dp_work_out,
                                            NULL, error);
}

bool qsop_solve_treewidth_precomputed_order_trace_stats(
    const qsop_instance_t *qsop, uint32_t max_bag_vars, const uint32_t *order, uint32_t order_width,
    qsop_result_t **out, qsop_solve_stats_t *stats, qsop_solve_trace_t *trace,
    qsop_error_t *error) {
  return qsop_solve_treewidth_precomputed_order_mode_trace_stats(
      qsop, max_bag_vars, order, order_width, QSOP_SOLVE_MODE_COUNT_TABLE, out, stats, trace,
      error);
}

bool qsop_solve_treewidth_precomputed_order_mode_trace_stats(
    const qsop_instance_t *qsop, uint32_t max_bag_vars, const uint32_t *order, uint32_t order_width,
    qsop_solve_mode_t mode, qsop_result_t **out, qsop_solve_stats_t *stats,
    qsop_solve_trace_t *trace, qsop_error_t *error) {
  return qsop_solve_treewidth_precomputed_order_bounded(qsop, max_bag_vars, order, order_width,
                                                        mode, out, stats, trace, NULL, error);
}

bool qsop_solve_treewidth_precomputed_order_bounded(
    const qsop_instance_t *qsop, uint32_t max_bag_vars, const uint32_t *order, uint32_t order_width,
    qsop_solve_mode_t mode, qsop_result_t **out, qsop_solve_stats_t *stats,
    qsop_solve_trace_t *trace, qsop_work_budget_t *budget, qsop_error_t *error) {
  if (out == NULL) {
    qsop_set_error(error, "internal error: null result pointer");
    return false;
  }
  *out = NULL;
  if (qsop == NULL || order == NULL) {
    qsop_set_error(error, "internal error: null treewidth precomputed-order solve argument");
    return false;
  }
  if (mode != QSOP_SOLVE_MODE_COUNT_TABLE && mode != QSOP_SOLVE_MODE_FOURIER) {
    qsop_set_error(error, "internal error: unsupported treewidth solve mode");
    return false;
  }
  if (!treewidth_refuse_large_modulus(qsop, error)) {
    return false;
  }
  if (qsop->nvars >= 64U && mode == QSOP_SOLVE_MODE_COUNT_TABLE) {
    return solve_treewidth_precomputed_crt(qsop, max_bag_vars, order, order_width, out, stats,
                                           trace, budget, error);
  }
  if (mode == QSOP_SOLVE_MODE_FOURIER) {
    return solve_treewidth_fourier_once(qsop, max_bag_vars, order, order_width, out, stats, trace,
                                        error);
  }

  qsop_result_t *result = calloc(1, sizeof(*result));
  if (result == NULL) {
    qsop_set_error(error, "out of memory while allocating treewidth result");
    return false;
  }
  result->r = (uint32_t)qsop->r;
  result->norm_h = qsop->norm_h;
  if (!qsop_counts_alloc((uint32_t)qsop->r, &result->counts, error)) {
    qsop_result_free(result);
    return false;
  }
  const bool ok = solve_treewidth_once(qsop, max_bag_vars, order, order_width, 0, result->counts,
                                       stats, trace, error);
  if (!ok) {
    qsop_result_free(result);
    return false;
  }
  *out = result;
  return true;
}

bool qsop_solve_treewidth_order_trace_stats(const qsop_instance_t *qsop, uint32_t max_bag_vars,
                                            qsop_treewidth_order_t order_policy,
                                            qsop_result_t **out, qsop_solve_stats_t *stats,
                                            qsop_solve_trace_t *trace, qsop_error_t *error) {
  return qsop_solve_treewidth_order_mode_trace_stats(
      qsop, max_bag_vars, order_policy, QSOP_SOLVE_MODE_COUNT_TABLE, out, stats, trace, error);
}

bool qsop_solve_treewidth_order_mode_trace_stats(const qsop_instance_t *qsop, uint32_t max_bag_vars,
                                                 qsop_treewidth_order_t order_policy,
                                                 qsop_solve_mode_t mode, qsop_result_t **out,
                                                 qsop_solve_stats_t *stats,
                                                 qsop_solve_trace_t *trace, qsop_error_t *error) {
  if (out == NULL) {
    qsop_set_error(error, "internal error: null result pointer");
    return false;
  }
  *out = NULL;
  if (qsop == NULL) {
    qsop_set_error(error, "internal error: null QSOP instance");
    return false;
  }
  if (mode != QSOP_SOLVE_MODE_COUNT_TABLE && mode != QSOP_SOLVE_MODE_FOURIER) {
    qsop_set_error(error, "internal error: unsupported treewidth solve mode");
    return false;
  }
  if (!treewidth_refuse_large_modulus(qsop, error)) {
    return false;
  }
  if (qsop->nvars >= 64U && mode == QSOP_SOLVE_MODE_COUNT_TABLE) {
    return solve_treewidth_crt(qsop, max_bag_vars, order_policy, out, stats, trace, error);
  }
  if (mode == QSOP_SOLVE_MODE_FOURIER) {
    return solve_treewidth_fourier_order_policy_once(qsop, max_bag_vars, order_policy, out, stats,
                                                     trace, error);
  }

  qsop_result_t *result = calloc(1, sizeof(*result));
  if (result == NULL) {
    qsop_set_error(error, "out of memory while allocating treewidth result");
    return false;
  }
  result->r = (uint32_t)qsop->r;
  result->norm_h = qsop->norm_h;
  if (!qsop_counts_alloc((uint32_t)qsop->r, &result->counts, error)) {
    qsop_result_free(result);
    return false;
  }
  const bool ok = solve_treewidth_order_policy_once(qsop, max_bag_vars, order_policy, 0,
                                                    result->counts, stats, trace, error);
  if (!ok) {
    qsop_result_free(result);
    return false;
  }
  *out = result;
  return true;
}

bool qsop_solve_treewidth_single_mode(const qsop_instance_t *qsop, uint32_t max_bag_vars,
                                      qsop_treewidth_order_t order_policy, uint32_t target_mode,
                                      qsop_amplitude_t *out, qsop_solve_stats_t *stats,
                                      qsop_solve_trace_t *trace, qsop_error_t *error) {
  if (out == NULL) {
    qsop_set_error(error, "internal error: null amplitude result pointer");
    return false;
  }
  *out = (qsop_amplitude_t){0};
  if (qsop == NULL) {
    qsop_set_error(error, "internal error: null QSOP instance");
    return false;
  }
  if (qsop->r == 0) {
    qsop_set_error(error, "internal error: QSOP instance has a zero modulus");
    return false;
  }

  long double re = 0.0L;
  long double im = 0.0L;
  long double numeric_error_bound = 0.0L;
  int scale_exp2 = 0;
  if (!solve_treewidth_single_mode_order_policy_once(qsop, max_bag_vars, order_policy, target_mode,
                                                     &scale_exp2, &re, &im, &numeric_error_bound,
                                                     stats, trace, error)) {
    return false;
  }
  out->re = re;
  out->im = im;
  out->scale_exp2 = scale_exp2;
  out->numeric_error_bound = numeric_error_bound;
  return true;
}

bool qsop_solve_treewidth_single_mode_f64(const qsop_instance_t *qsop, uint32_t max_bag_vars,
                                          qsop_treewidth_order_t order_policy, uint32_t target_mode,
                                          const qsop_simd_vtable_t *simd, qsop_amplitude_t *out,
                                          qsop_solve_stats_t *stats, qsop_solve_trace_t *trace,
                                          qsop_error_t *error) {
  if (out == NULL) {
    qsop_set_error(error, "internal error: null amplitude result pointer");
    return false;
  }
  *out = (qsop_amplitude_t){0};
  if (qsop == NULL) {
    qsop_set_error(error, "internal error: null QSOP instance");
    return false;
  }
  if (qsop->r == 0) {
    qsop_set_error(error, "internal error: QSOP instance has a zero modulus");
    return false;
  }

  long double re = 0.0L;
  long double im = 0.0L;
  long double numeric_error_bound = 0.0L;
  int scale_exp2 = 0;
  if (!solve_treewidth_single_mode_order_policy_once_f64(
          qsop, max_bag_vars, order_policy, target_mode, simd, &scale_exp2, &re, &im,
          &numeric_error_bound, stats, trace, error)) {
    return false;
  }
  out->re = re;
  out->im = im;
  out->scale_exp2 = scale_exp2;
  out->numeric_error_bound = numeric_error_bound;
  return true;
}

bool qsop_solve_treewidth_precomputed_order_single_mode(
    const qsop_instance_t *qsop, uint32_t max_bag_vars, const uint32_t *order, uint32_t order_width,
    uint32_t target_mode, qsop_amplitude_t *out, qsop_solve_stats_t *stats,
    qsop_solve_trace_t *trace, qsop_error_t *error) {
  if (out == NULL) {
    qsop_set_error(error, "internal error: null amplitude result pointer");
    return false;
  }
  *out = (qsop_amplitude_t){0};
  if (qsop == NULL || order == NULL) {
    qsop_set_error(error, "internal error: null treewidth precomputed-order single-mode solve argument");
    return false;
  }
  if (qsop->r == 0) {
    qsop_set_error(error, "internal error: QSOP instance has a zero modulus");
    return false;
  }

  long double re = 0.0L;
  long double im = 0.0L;
  long double numeric_error_bound = 0.0L;
  int scale_exp2 = 0;
  if (!solve_treewidth_single_mode_once(qsop, max_bag_vars, order, order_width, target_mode,
                                        &scale_exp2, &re, &im, &numeric_error_bound, stats, trace,
                                        error)) {
    return false;
  }
  out->re = re;
  out->im = im;
  out->scale_exp2 = scale_exp2;
  out->numeric_error_bound = numeric_error_bound;
  return true;
}

bool qsop_solve_treewidth_precomputed_order_single_mode_f64(
    const qsop_instance_t *qsop, uint32_t max_bag_vars, const uint32_t *order, uint32_t order_width,
    uint32_t target_mode, const qsop_simd_vtable_t *simd, qsop_amplitude_t *out,
    qsop_solve_stats_t *stats, qsop_solve_trace_t *trace, qsop_error_t *error) {
  if (out == NULL) {
    qsop_set_error(error, "internal error: null amplitude result pointer");
    return false;
  }
  *out = (qsop_amplitude_t){0};
  if (qsop == NULL || order == NULL) {
    qsop_set_error(error,
              "internal error: null treewidth precomputed-order double single-mode solve argument");
    return false;
  }
  if (qsop->r == 0) {
    qsop_set_error(error, "internal error: QSOP instance has a zero modulus");
    return false;
  }

  long double re = 0.0L;
  long double im = 0.0L;
  long double numeric_error_bound = 0.0L;
  int scale_exp2 = 0;
  if (!solve_treewidth_single_mode_once_f64(qsop, max_bag_vars, order, order_width, target_mode,
                                            simd, &scale_exp2, &re, &im, &numeric_error_bound,
                                            stats, trace, error)) {
    return false;
  }
  out->re = re;
  out->im = im;
  out->scale_exp2 = scale_exp2;
  out->numeric_error_bound = numeric_error_bound;
  return true;
}

bool qsop_solve_treewidth_precomputed_order_count_mod_stats(
    const qsop_instance_t *qsop, uint32_t max_bag_vars, const uint32_t *order, uint32_t order_width,
    uint64_t count_modulus, uint64_t *counts, qsop_solve_stats_t *stats, qsop_solve_trace_t *trace,
    qsop_error_t *error) {
  if (qsop == NULL || order == NULL || counts == NULL) {
    qsop_set_error(error, "internal error: null treewidth precomputed-order modular solve argument");
    return false;
  }
  if (!treewidth_refuse_large_modulus(qsop, error)) {
    return false;
  }
  return solve_treewidth_once(qsop, max_bag_vars, order, order_width, count_modulus, counts, stats,
                              trace, error);
}
