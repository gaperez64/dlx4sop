/* Per-join coordinate plans for the rankwidth DP pair loops (docs/table-representation-audit.md,
 * refactor steps 2-3).
 *
 * A plan is built once per join from the two child tables' realized signatures and turns the
 * per-pair full-width bitset work (crossing parity, parent-signature XOR/AND and intern) into a
 * handful of 64-bit word operations; see rw_join_plan_t in rankwidth_internal.h for the
 * coordinate identities.  Plans are best-effort: any realized span whose dimension exceeds the
 * dense-basis cap leaves the plan inactive and the callers keep the extrinsic per-pair path. */
#include "../core/qsop_internal.h"
#include "dlx4sop/bitset.h"
#include "dlx4sop/qsop_solve.h"
#include "dlx4sop/simd.h"
#include "rankwidth_internal.h"

#include <assert.h>
#include <stdlib.h>
#include <string.h>

/* Callers hand the left/right signature ids over as bare uint32 arrays (&reps[0].signature for
 * rw_table_t); that is only sound while the rep struct carries nothing else. */
_Static_assert(sizeof(rw_signature_rep_t) == sizeof(uint32_t),
               "rw_signature_rep_t must stay a bare signature id");

static uint64_t fold_coord_columns(const uint64_t *columns, uint64_t coord) {
  uint64_t acc = 0;
  while (coord != 0) {
    acc ^= columns[rw_ctz_u64(coord)];
    coord &= coord - 1U;
  }
  return acc;
}

rw_tripartite_profile_t rw_tripartite_profile(uint32_t a, uint32_t b, uint32_t c, const uint64_t *p,
                                              const uint64_t *q, const uint64_t *brows) {
  assert(a <= RW_SIGNATURE_INDEX_BITS && b <= RW_SIGNATURE_INDEX_BITS &&
         c <= RW_SIGNATURE_INDEX_BITS);
  uint64_t left[RW_SIGNATURE_INDEX_BITS], right[RW_SIGNATURE_INDEX_BITS];
  rw_tripartite_profile_t profile = {0};
  for (uint32_t j = 0; j < b; j++) {
    right[j] = q[j];
  }
  for (uint32_t i = 0; i < a; i++) {
    const uint64_t cross = brows == NULL ? 0U : brows[i];
    left[i] = p[i] | (cross << c);
    for (uint32_t j = 0; j < b; j++) {
      right[j] |= ((cross >> j) & 1U) << (c + i);
    }
  }
  profile.r_a = qsop_gf2_rank_bitsets(left, a, b + c, 1U);
  profile.r_b = qsop_gf2_rank_bitsets(right, b, a + c, 1U);

  /* The graph-state stabilizers trivial on C have X labels (u,v,0) in ker[P Q].
   * On A their Pauli labels are (u,Bv). The symplectic rank of this restriction
   * is twice the number of AB EPR pairs: each such pair contributes X,Z and
   * the GHZ and local stabilizers commute on A. */
  uint64_t pivots[RW_SIGNATURE_INDEX_BITS] = {0}, lifts[RW_SIGNATURE_INDEX_BITS] = {0};
  uint64_t kernel[2U * RW_SIGNATURE_INDEX_BITS], z[2U * RW_SIGNATURE_INDEX_BITS] = {0};
  uint32_t dim = 0;
  for (uint32_t i = 0; i < a + b; i++) {
    uint64_t label = UINT64_C(1) << i;
    uint64_t col = i < a ? p[i] : q[i - a];
    while (col != 0U) {
      const uint32_t bit = rw_ctz_u64(col);
      if (pivots[bit] == 0U) {
        pivots[bit] = col;
        lifts[bit] = label;
        profile.r_c++;
        break;
      }
      col ^= pivots[bit];
      label ^= lifts[bit];
    }
    if (col == 0U) {
      kernel[dim] = label;
      for (uint32_t j = 0; brows != NULL && j < a; j++) {
        z[dim] |= (uint64_t)(qsop_popcount_u64(brows[j] & (label >> a)) & 1U) << j;
      }
      dim++;
    }
  }
  uint64_t gram[2U * RW_SIGNATURE_INDEX_BITS] = {0};
  for (uint32_t i = 0; i < dim; i++) {
    for (uint32_t j = 0; j < i; j++) {
      if (qsop_popcount_u64((kernel[i] & z[j]) ^ (kernel[j] & z[i])) & 1U) {
        gram[i] |= UINT64_C(1) << j;
        gram[j] |= UINT64_C(1) << i;
      }
    }
  }
  profile.p_ab = qsop_gf2_rank_bitsets(gram, dim, dim, 1U) / 2U;
  profile.g = profile.r_a + profile.r_b - profile.r_c - 2U * profile.p_ab;
  profile.p_ac = profile.r_a - profile.g - profile.p_ab;
  profile.p_bc = profile.r_b - profile.g - profile.p_ab;
  return profile;
}

void rw_join_plan_free(rw_join_plan_t *plan) {
  if (plan == NULL) {
    return;
  }
  free(plan->lcoord);
  free(plan->rcoord);
  free(plan->lproj);
  free(plan->rproj);
  free(plan->mfold);
  free(plan->sig_memo);
  *plan = (rw_join_plan_t){0};
}
static bool generator_geometry(const rw_signature_pool_t *pool, const uint32_t *lsigs,
                               const uint64_t *lassign, const uint32_t *rsigs,
                               const uint64_t *outside, uint32_t gen[2][RW_SIGNATURE_INDEX_BITS],
                               rw_join_plan_t *plan) {
  const uint32_t a = plan->ldim, b = plan->rdim;
  const uint64_t *rows[2 * RW_SIGNATURE_INDEX_BITS];
  for (uint32_t i = 0; i < a + b; i++) {
    rows[i] = rw_signature_bits(pool, i < a ? lsigs[gen[0][i]] : rsigs[gen[1][i - a]]);
  }

  /* Sample independent exterior columns. Restriction to those bits is injective
   * on the projected row space, so the second elimination needs only word XORs. */
  uint64_t pivots[2 * RW_SIGNATURE_INDEX_BITS] = {0}, projected[2 * RW_SIGNATURE_INDEX_BITS] = {0};
  uint32_t c = 0;
  for (size_t w = 0; w < pool->words; w++) {
    uint64_t bits = 0;
    for (uint32_t i = 0; i < a + b; i++) {
      bits |= rows[i][w];
    }
    for (bits &= outside[w]; bits; bits &= bits - 1) {
      const uint32_t v = rw_ctz_u64(bits);
      uint64_t column = 0;
      for (uint32_t i = 0; i < a + b; i++) {
        column |= ((rows[i][w] >> v) & 1U) << i;
      }
      uint64_t residual = column;
      while (residual && pivots[rw_ctz_u64(residual)]) {
        residual ^= pivots[rw_ctz_u64(residual)];
      }
      if (!residual) {
        continue;
      }
      if (c == RW_SIGNATURE_INDEX_BITS) {
        return false;
      }
      pivots[rw_ctz_u64(residual)] = residual;
      for (; column; column &= column - 1) {
        projected[rw_ctz_u64(column)] |= UINT64_C(1) << c;
      }
      c++;
    }
  }

  memset(pivots, 0, sizeof(pivots));
  uint64_t coords[RW_SIGNATURE_INDEX_BITS] = {0};
  for (uint32_t i = 0; i < a + b; i++) {
    uint64_t row = projected[i], coord = 0;
    while (row) {
      const uint32_t bit = rw_ctz_u64(row);
      if (!pivots[bit]) {
        const uint64_t unit = UINT64_C(1) << plan->pdim;
        pivots[bit] = row;
        coords[bit] = coord ^ unit;
        coord = unit;
        plan->parent_gen[plan->pdim++] = i < a ? gen[0][i] : plan->llen + gen[1][i - a];
        break;
      }
      row ^= pivots[bit];
      coord ^= coords[bit];
    }
    if (i < a) {
      plan->pleft[i] = coord;
      const uint64_t *witness = qsop_bitset_const_row(lassign, pool->words, gen[0][i]);
      for (uint32_t j = 0; j < b; j++) {
        plan->brow[i] |=
            (uint64_t)(qsop_bitset_popcount_intersection_simd(witness, rows[a + j], pool->words,
                                                              rankwidth_bitset_simd()) &
                       1U)
            << j;
      }
    } else {
      plan->pright[i - a] = coord;
    }
  }
  assert(c == plan->pdim);
  plan->active = true;
  return true;
}

/* A complete complex table enumerates a linear space in binary order. Leaves start
 * with 0 and one generator. In a pair loop, projection and XOR send the binary
 * sequence of pairs to a linear image: each new independent column appends a copy
 * of the previous image translated by that column. First-seen order is therefore
 * binary again. Twist and tripartite emit the values in binary order directly.
 * The independent signatures and witnesses are at rows 1 << i, or at i + 1
 * when a tripartite table stores only the generators after the zero row. */
bool rw_single_join_geometry(const rw_signature_pool_t *pool, const uint32_t *lsigs,
                             const uint64_t *lassign, size_t llen, bool left_compact,
                             const uint32_t *rsigs, size_t rlen, bool right_compact,
                             const uint64_t *outside, rw_join_plan_t *plan) {
  *plan = (rw_join_plan_t){.llen = llen, .rlen = rlen};
  if (!llen || !rlen || (llen & (llen - 1)) || (rlen & (rlen - 1))) {
    return false;
  }
  plan->ldim = rw_ctz_u64(llen);
  plan->rdim = rw_ctz_u64(rlen);
  if (plan->ldim > RW_SIGNATURE_INDEX_BITS || plan->rdim > RW_SIGNATURE_INDEX_BITS) {
    return false;
  }
  uint32_t gen[2][RW_SIGNATURE_INDEX_BITS];
  for (uint32_t i = 0; i < plan->ldim || i < plan->rdim; i++) {
    gen[0][i] = left_compact ? i + 1U : UINT32_C(1) << i;
    gen[1][i] = right_compact ? i + 1U : UINT32_C(1) << i;
  }
  return generator_geometry(pool, lsigs, lassign, rsigs, outside, gen, plan);
}

/* Materialize the pair-loop lookups only when that kernel is selected. */
bool rw_join_plan_pair_arrays(rw_join_plan_t *plan, qsop_error_t *error) {
  if (!plan->active || plan->sig_memo) {
    return true;
  }
  if (plan->ldim > RW_DENSE_REFERENCE_MAX_DIM || plan->rdim > RW_DENSE_REFERENCE_MAX_DIM ||
      plan->pdim > RW_DENSE_REFERENCE_MAX_DIM) {
    plan->active = false;
    return true;
  }
  plan->lproj = malloc(plan->llen * sizeof(*plan->lproj));
  plan->rproj = malloc(plan->rlen * sizeof(*plan->rproj));
  plan->mfold = malloc(plan->rlen * sizeof(*plan->mfold));
  const size_t memo_bytes = ((size_t)1 << plan->pdim) * sizeof(*plan->sig_memo);
  plan->sig_memo = malloc(memo_bytes);
  if (!plan->lproj || !plan->rproj || !plan->mfold || !plan->sig_memo) {
    qsop_set_error(error, "out of memory while building rankwidth join plan");
    return false;
  }
  memset(plan->sig_memo, 0xFF, memo_bytes);
  for (size_t i = 0; i < plan->llen; i++) {
    plan->lproj[i] = fold_coord_columns(plan->pleft, plan->lcoord ? plan->lcoord[i] : i);
  }
  for (size_t j = 0; j < plan->rlen; j++) {
    const uint64_t coord = plan->rcoord ? plan->rcoord[j] : j;
    plan->rproj[j] = fold_coord_columns(plan->pright, coord);
    uint64_t fold = 0;
    for (uint32_t i = 0; i < plan->ldim; i++) {
      fold |= (uint64_t)(qsop_popcount_u64(plan->brow[i] & coord) & 1U) << i;
    }
    plan->mfold[j] = fold;
  }
  return true;
}

bool rw_join_plan_build(uint32_t nvars, const rw_signature_pool_t *pool, const uint32_t *left_sigs,
                        const uint64_t *left_assignments, size_t llen, const uint32_t *right_sigs,
                        const uint64_t *right_assignments, size_t rlen, const uint64_t *outside,
                        size_t words, rw_join_plan_t *plan, qsop_error_t *error) {
  /* The crossing form is evaluated as |left witness AND right signature| mod 2, so only the
   * left side's witness assignments are read; the right-side array stays in the signature so
   * callers need not know which half-product the implementation picks. */
  (void)right_assignments;
  *plan = (rw_join_plan_t){0};
  if (llen == 0 || rlen == 0 || words == 0) {
    return true; /* nothing to join (or no bitset lanes); stay inactive */
  }
  if (llen - 1 > UINT32_MAX || rlen - 1 > UINT32_MAX) {
    qsop_set_error(error, "rankwidth join plan exceeds uint32 row indices");
    return false;
  }
  uint64_t *scratch = calloc(words, sizeof(*scratch));
  plan->lcoord = calloc(llen, sizeof(*plan->lcoord));
  plan->rcoord = calloc(rlen, sizeof(*plan->rcoord));
  bool ok = false;
  rw_dense_basis_t basis = {0};
  uint32_t gen[2][RW_SIGNATURE_INDEX_BITS];
  if (!scratch || !plan->lcoord || !plan->rcoord) {
    qsop_set_error(error, "out of memory while building rankwidth join plan");
    goto cleanup;
  }
  plan->llen = llen;
  plan->rlen = rlen;
  for (unsigned side = 0; side < 2; side++) {
    const size_t len = side ? rlen : llen;
    const uint32_t *signatures = side ? right_sigs : left_sigs;
    uint64_t *coords = side ? plan->rcoord : plan->lcoord;
    if (!rw_dense_basis_init(&basis, nvars, words, error)) {
      goto cleanup;
    }
    for (size_t i = 0; i < len; i++) {
      const uint64_t *bits = rw_signature_bits(pool, signatures[i]);
      if (!rw_dense_basis_reduce(&basis, bits, scratch, &coords[i])) {
        const uint32_t k = basis.dim;
        if (!rw_dense_basis_add(&basis, bits, scratch, NULL)) {
          ok = true; /* Too wide for the coordinate pair loop. */
          goto cleanup;
        }
        gen[side][k] = (uint32_t)i;
        coords[i] = UINT64_C(1) << k;
      }
    }
    if (side) {
      plan->rdim = basis.dim;
    } else {
      plan->ldim = basis.dim;
    }
    rw_dense_basis_free(&basis);
  }
  generator_geometry(pool, left_sigs, left_assignments, right_sigs, outside, gen, plan);
  ok = rw_join_plan_pair_arrays(plan, error);

cleanup:
  rw_dense_basis_free(&basis);
  free(scratch);
  if (!ok || !plan->active) {
    rw_join_plan_free(plan);
  }
  return ok;
}
bool rw_join_plan_parent_witness(const rw_join_plan_t *plan, rw_signature_pool_t *pool,
                                 uint64_t coord, const uint32_t *lsigs, const uint64_t *lassign,
                                 const uint32_t *rsigs, const uint64_t *rassign,
                                 const uint64_t *outside, size_t words, uint64_t *sig_bits,
                                 uint64_t *assignment, uint32_t *signature, qsop_error_t *error) {
  const qsop_simd_vtable_t *simd = rankwidth_bitset_simd();
  qsop_bitset_zero(sig_bits, words);
  qsop_bitset_zero(assignment, words);
  while (coord != 0U) {
    const size_t gen = plan->parent_gen[rw_ctz_u64(coord)];
    const bool left = gen < plan->llen;
    const uint32_t row = (uint32_t)(left ? gen : gen - plan->llen);
    const uint32_t sig = left ? lsigs[row] : rsigs[row];
    qsop_bitset_xor_simd(sig_bits, rw_signature_bits(pool, sig), words, simd);
    qsop_bitset_xor_simd(assignment, qsop_bitset_const_row(left ? lassign : rassign, words, row),
                         words, simd);
    coord &= coord - 1U;
  }
  qsop_bitset_and_simd(sig_bits, outside, words, simd);
  return rw_signature_pool_intern(pool, sig_bits, signature, error);
}

bool rw_join_plan_parent_signature(rw_join_plan_t *plan, rw_signature_pool_t *pool,
                                   uint64_t parent_coord, uint32_t left_signature,
                                   uint32_t right_signature, const uint64_t *outside,
                                   uint64_t *scratch_sig, size_t words, uint32_t *out,
                                   qsop_error_t *error) {
  uint32_t signature = plan->sig_memo[parent_coord];
  if (signature == UINT32_MAX) {
    /* First occurrence of this parent coordinate: intern the full-width bits exactly as the
     * extrinsic path would, so pool ids (and everything downstream) match it bit for bit. */
    const qsop_simd_vtable_t *simd = rankwidth_bitset_simd();
    qsop_bitset_copy(scratch_sig, rw_signature_bits(pool, left_signature), words);
    qsop_bitset_xor_simd(scratch_sig, rw_signature_bits(pool, right_signature), words, simd);
    qsop_bitset_and_simd(scratch_sig, outside, words, simd);
    if (!rw_signature_pool_intern(pool, scratch_sig, &signature, error)) {
      return false;
    }
    plan->sig_memo[parent_coord] = signature;
  }
#ifndef NDEBUG
  {
    /* Differential oracle: the memoized id must equal a fresh extrinsic computation. */
    const qsop_simd_vtable_t *simd = rankwidth_bitset_simd();
    uint32_t check = 0;
    qsop_bitset_copy(scratch_sig, rw_signature_bits(pool, left_signature), words);
    qsop_bitset_xor_simd(scratch_sig, rw_signature_bits(pool, right_signature), words, simd);
    qsop_bitset_and_simd(scratch_sig, outside, words, simd);
    if (!rw_signature_pool_intern(pool, scratch_sig, &check, error)) {
      return false;
    }
    assert(check == signature);
  }
#endif
  *out = signature;
  return true;
}
