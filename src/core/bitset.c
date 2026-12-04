#include "dlx4sop/bitset.h"

#include "dlx4sop/simd.h"
#include "qsop_internal.h"

#include <string.h>

size_t qsop_bitset_words(uint32_t nbits) {
  return ((size_t)nbits + 63U) / 64U;
}

uint64_t *qsop_bitset_row(uint64_t *matrix, size_t words, uint32_t row) {
  return matrix + (size_t)row * words;
}

const uint64_t *qsop_bitset_const_row(const uint64_t *matrix, size_t words, uint32_t row) {
  return matrix + (size_t)row * words;
}

uint32_t qsop_popcount_u64(uint64_t value) {
#if defined(__GNUC__) || defined(__clang__)
  return (uint32_t)__builtin_popcountll(value);
#else
  uint32_t count = 0;
  while (value != 0) {
    value &= value - 1U;
    count++;
  }
  return count;
#endif
}

uint32_t qsop_ctz_u64(uint64_t value) {
#if defined(__GNUC__) || defined(__clang__)
  return (uint32_t)__builtin_ctzll(value);
#else
  uint32_t count = 0;
  while ((value & 1U) == 0) {
    value >>= 1U;
    count++;
  }
  return count;
#endif
}

void qsop_bitset_set(uint64_t *bits, uint32_t bit) {
  bits[bit / 64U] |= UINT64_C(1) << (bit % 64U);
}

void qsop_bitset_clear(uint64_t *bits, uint32_t bit) {
  bits[bit / 64U] &= ~(UINT64_C(1) << (bit % 64U));
}

bool qsop_bitset_get(const uint64_t *bits, uint32_t bit) {
  return (bits[bit / 64U] & (UINT64_C(1) << (bit % 64U))) != 0;
}

void qsop_bitset_zero(uint64_t *bits, size_t words) {
  memset(bits, 0, words * sizeof(*bits));
}

void qsop_bitset_copy(uint64_t *dst, const uint64_t *src, size_t words) {
  memcpy(dst, src, words * sizeof(*dst));
}

void qsop_bitset_or(uint64_t *dst, const uint64_t *src, size_t words) {
  for (size_t w = 0; w < words; w++) {
    dst[w] |= src[w];
  }
}

bool qsop_bitset_simd_worthwhile(const qsop_simd_vtable_t *simd, size_t words) {
  return simd != NULL && words >= simd->min_lanes;
}

void qsop_bitset_or_simd(uint64_t *dst, const uint64_t *src, size_t words,
                         const qsop_simd_vtable_t *simd) {
  if (qsop_bitset_simd_worthwhile(simd, words) && simd->or_u64 != NULL) {
    simd->or_u64(dst, src, words);
    return;
  }
  qsop_bitset_or(dst, src, words);
}

void qsop_bitset_and(uint64_t *dst, const uint64_t *src, size_t words) {
  for (size_t w = 0; w < words; w++) {
    dst[w] &= src[w];
  }
}

void qsop_bitset_and_simd(uint64_t *dst, const uint64_t *src, size_t words,
                          const qsop_simd_vtable_t *simd) {
  if (qsop_bitset_simd_worthwhile(simd, words) && simd->and_u64 != NULL) {
    simd->and_u64(dst, src, words);
    return;
  }
  qsop_bitset_and(dst, src, words);
}

void qsop_bitset_and_not(uint64_t *dst, const uint64_t *src, size_t words) {
  for (size_t w = 0; w < words; w++) {
    dst[w] &= ~src[w];
  }
}

void qsop_bitset_and_not_simd(uint64_t *dst, const uint64_t *src, size_t words,
                              const qsop_simd_vtable_t *simd) {
  if (qsop_bitset_simd_worthwhile(simd, words) && simd->andnot_u64 != NULL) {
    simd->andnot_u64(dst, src, words);
    return;
  }
  qsop_bitset_and_not(dst, src, words);
}

void qsop_bitset_xor(uint64_t *dst, const uint64_t *src, size_t words) {
  for (size_t w = 0; w < words; w++) {
    dst[w] ^= src[w];
  }
}

void qsop_bitset_xor_simd(uint64_t *dst, const uint64_t *src, size_t words,
                          const qsop_simd_vtable_t *simd) {
  if (qsop_bitset_simd_worthwhile(simd, words) && simd->xor_u64 != NULL) {
    simd->xor_u64(dst, src, words);
    return;
  }
  qsop_bitset_xor(dst, src, words);
}

bool qsop_bitset_equal(const uint64_t *left, const uint64_t *right, size_t words) {
  return memcmp(left, right, words * sizeof(*left)) == 0;
}

bool qsop_bitset_empty(const uint64_t *bits, size_t words) {
  for (size_t w = 0; w < words; w++) {
    if (bits[w] != 0) {
      return false;
    }
  }
  return true;
}

uint32_t qsop_bitset_popcount(const uint64_t *bits, size_t words) {
  uint32_t count = 0;
  for (size_t w = 0; w < words; w++) {
    count += qsop_popcount_u64(bits[w]);
  }
  return count;
}

uint32_t qsop_bitset_popcount_intersection(const uint64_t *left, const uint64_t *right,
                                           size_t words) {
  uint32_t count = 0;
  for (size_t w = 0; w < words; w++) {
    count += qsop_popcount_u64(left[w] & right[w]);
  }
  return count;
}

uint32_t qsop_bitset_popcount_intersection_simd(const uint64_t *left, const uint64_t *right,
                                                size_t words,
                                                const qsop_simd_vtable_t *simd) {
  if (qsop_bitset_simd_worthwhile(simd, words) && simd->popcount_and_u64 != NULL) {
    return simd->popcount_and_u64(left, right, words);
  }
  return qsop_bitset_popcount_intersection(left, right, words);
}

uint32_t qsop_bitset_popcount_andnot_simd(const uint64_t *left, const uint64_t *right,
                                          size_t words, const qsop_simd_vtable_t *simd) {
  if (qsop_bitset_simd_worthwhile(simd, words) && simd->popcount_andnot_u64 != NULL) {
    return simd->popcount_andnot_u64(left, right, words);
  }
  uint32_t count = 0;
  for (size_t w = 0; w < words; w++) {
    count += qsop_popcount_u64(left[w] & ~right[w]);
  }
  return count;
}

uint64_t qsop_bitset_fingerprint(const uint64_t *bits, size_t words) {
  uint64_t fingerprint = UINT64_C(1469598103934665603);
  for (size_t w = 0; w < words; w++) {
    fingerprint ^= bits[w];
    fingerprint *= UINT64_C(1099511628211);
  }
  return fingerprint;
}

static inline uint32_t gf2_rank_bitsets(uint64_t *rows, uint32_t nrows, uint32_t ncols,
                                        size_t words, const qsop_simd_vtable_t *simd,
                                        qsop_work_budget_t *budget) {
  uint32_t rank = 0;
  for (uint32_t col = 0; col < ncols && rank < nrows; col++) {
    if (!qsop_charge_work(budget, 1U)) {
      return UINT32_MAX;
    }
    /* The column bit is fixed across all rows this iteration: hoist its word + mask out of
       the per-row loops and index rows directly (rows + r*words) instead of recomputing. */
    const size_t col_word = (size_t)(col / 64U);
    const uint64_t col_mask = UINT64_C(1) << (col % 64U);
    uint32_t pivot = rank;
    while (pivot < nrows) {
      uint32_t end = nrows;
      if (budget != NULL) {
        uint32_t batch = nrows - pivot < 64U ? nrows - pivot : 64U;
        if (budget->left < batch) {
          batch = budget->left == 0U ? 1U : (uint32_t)budget->left;
        }
        if (!qsop_charge_work(budget, batch)) {
          return UINT32_MAX;
        }
        end = pivot + batch;
      }
      while (pivot < end && (rows[(size_t)pivot * words + col_word] & col_mask) == 0U) {
        pivot++;
      }
      if (pivot < end) {
        if (budget != NULL) {
          budget->left += end - pivot - 1U;
        }
        break;
      }
    }
    if (pivot == nrows) {
      continue;
    }
    if (!qsop_charge_work(budget, nrows + (pivot != rank ? words : 0U))) {
      return UINT32_MAX;
    }
    uint64_t *rank_row = rows + (size_t)rank * words;
    if (pivot != rank) {
      uint64_t *pivot_row = rows + (size_t)pivot * words;
      for (size_t w = 0; w < words; w++) {
        const uint64_t tmp = rank_row[w];
        rank_row[w] = pivot_row[w];
        pivot_row[w] = tmp;
      }
    }
    for (uint32_t row = 0; row < nrows; row++) {
      uint64_t *target = rows + (size_t)row * words;
      if (row == rank || (target[col_word] & col_mask) == 0) {
        continue;
      }
      if (!qsop_charge_work(budget, words)) {
        return UINT32_MAX;
      }
      qsop_bitset_xor_simd(target, rank_row, words, simd);
    }
    rank++;
  }
  return rank;
}

uint32_t qsop_gf2_rank_bitsets_bounded(uint64_t *rows, uint32_t nrows, uint32_t ncols, size_t words,
                                       const qsop_simd_vtable_t *simd, qsop_work_budget_t *budget) {
  return gf2_rank_bitsets(rows, nrows, ncols, words, simd, budget);
}

uint32_t qsop_gf2_rank_bitsets_simd(uint64_t *rows, uint32_t nrows, uint32_t ncols, size_t words,
                                    const qsop_simd_vtable_t *simd) {
  return gf2_rank_bitsets(rows, nrows, ncols, words, simd, NULL);
}

uint32_t qsop_gf2_rank_bitsets(uint64_t *rows, uint32_t nrows, uint32_t ncols, size_t words) {
  return qsop_gf2_rank_bitsets_simd(rows, nrows, ncols, words, NULL);
}
