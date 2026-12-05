/* Compile the signed stabilizers of (-1)^(u B v) [w = Pu + Qv]. */
#include "../core/qsop_internal.h"
#include "rankwidth_internal.h"
#include "rankwidth_tripartite.h"

#include <assert.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define MAX_ROWS (3U * RW_DENSE_REFERENCE_MAX_DIM)
static_assert(RW_DENSE_REFERENCE_MAX_DIM < 32U, "Pauli registers must fit one word");
enum { A = 1, B = 2, C = 4, ABC = 7 };

/* i^phase X^x Z^z, with a word for each register. */
typedef struct pauli {
  uint32_t x[3], z[3], phase;
} pauli_t;

typedef struct compiler {
  rw_tripartite_t *plan;
  pauli_t rows[MAX_ROWS], factor[3]; /* Z, X, and the second GHZ Z */
  uint32_t n, used[3], axis[3][RW_DENSE_REFERENCE_MAX_DIM];
  uint32_t witness[3], phase8;
  size_t capacity;
  bool failed;
} compiler_t;

static uint32_t bit(uint32_t q) {
  return UINT32_C(1) << q;
}

static void multiply(pauli_t *a, const pauli_t *b) {
  uint32_t sign = 0;
  for (uint32_t k = 0; k < 3; k++) {
    sign ^= a->z[k] & b->x[k];
    a->x[k] ^= b->x[k];
    a->z[k] ^= b->z[k];
  }
  a->phase = (a->phase + b->phase + 2U * qsop_popcount_u64(sign)) & 3U;
}

static bool anticommutes(const pauli_t *a, const pauli_t *b, uint32_t k) {
  return qsop_popcount_u64((a->x[k] & b->z[k]) ^ (a->z[k] & b->x[k])) & 1U;
}

/* Echelonize the selected columns. The suffix spans their kernel. If requested, also
 * solve for a product of rows matching want on these columns. */
static uint32_t eliminate(pauli_t *rows, uint32_t n, const pauli_t *mask, const pauli_t *want,
                          pauli_t *found) {
  uint32_t rank = 0;
  for (uint32_t k = 0; k < 3; k++) {
    for (uint32_t z = 0; z < 2; z++) {
      uint32_t columns = (z ? mask->z : mask->x)[k];
      while (columns && rank < n) {
        const uint32_t col = columns & -columns;
        columns ^= col;
        uint32_t pivot = rank;
        while (pivot < n && !((z ? rows[pivot].z : rows[pivot].x)[k] & col)) {
          pivot++;
        }
        if (pivot == n) {
          continue;
        }
        const pauli_t tmp = rows[pivot];
        rows[pivot] = rows[rank];
        rows[rank] = tmp;
        for (uint32_t j = rank + 1U; j < n; j++) {
          if ((z ? rows[j].z : rows[j].x)[k] & col) {
            multiply(&rows[j], &rows[rank]);
          }
        }
        if (want && (((z ? found->z : found->x)[k] ^ (z ? want->z : want->x)[k]) & col)) {
          multiply(found, &rows[rank]);
        }
        rank++;
      }
    }
  }
  return rank;
}

static pauli_t columns(const compiler_t *s, uint32_t parties) {
  pauli_t mask = {0};
  for (uint32_t k = 0; k < 3; k++) {
    if (parties & bit(k)) {
      mask.x[k] = mask.z[k] = bit(s->plan->dim[k]) - 1U;
    }
  }
  return mask;
}

static uint32_t supported(const compiler_t *s, uint32_t parties, pauli_t *rows) {
  const pauli_t mask = columns(s, ABC ^ parties);
  memcpy(rows, s->rows, s->n * sizeof(*rows));
  const uint32_t rank = eliminate(rows, s->n, &mask, NULL, NULL);
  memmove(rows, rows + rank, (s->n - rank) * sizeof(*rows));
  return s->n - rank;
}

static uint32_t find_factor(compiler_t *s) {
  pauli_t sub[MAX_ROWS];
  for (uint32_t k = 0; k < 3; k++) {
    if (supported(s, bit(k), sub)) {
      s->factor[0] = sub[0];
      return bit(k);
    }
  }
  const uint32_t pairs[] = {A | B, A | C, B | C};
  for (uint32_t i = 0; i < 3; i++) {
    const uint32_t n = supported(s, pairs[i], sub);
    const uint32_t k = qsop_ctz_u64(pairs[i]);
    for (uint32_t j = 0; j < n; j++) {
      for (uint32_t l = j + 1U; l < n; l++) {
        if (anticommutes(&sub[j], &sub[l], k)) {
          s->factor[0] = sub[j];
          s->factor[1] = sub[l];
          return pairs[i];
        }
      }
    }
  }

  /* Only GHZ factors remain. The AB and AC subgroups have the same projection on A. */
  if (!supported(s, A | B, sub)) {
    return 0;
  }
  s->factor[0] = sub[0];
  const uint32_t n = supported(s, A | C, sub);
  const pauli_t mask = columns(s, A);
  s->factor[2] = (pauli_t){0};
  eliminate(sub, n, &mask, &s->factor[0], &s->factor[2]);
  assert(s->factor[2].x[0] == s->factor[0].x[0] && s->factor[2].z[0] == s->factor[0].z[0]);
  for (uint32_t j = 0; j < s->n; j++) {
    if (anticommutes(&s->factor[0], &s->rows[j], 0)) {
      s->factor[1] = s->rows[j];
      return ABC;
    }
  }
  return 0;
}

static void swap_bits(uint32_t *v, uint32_t q, uint32_t t) {
  if (((*v >> q) ^ (*v >> t)) & 1U) {
    *v ^= bit(q) | bit(t);
  }
}

/* Keep one nonzero entry through the reduction. Before H, a stabilizer with X part e_q
 * gives the relative phase of the adjacent entry; without one, that entry is zero. */
static void hadamard_witness(compiler_t *s, uint32_t k, uint32_t q) {
  pauli_t sub[MAX_ROWS], want = {0}, neighbor = {0}, mask = columns(s, ABC);
  memset(mask.z, 0, sizeof(mask.z));
  memcpy(sub, s->rows, s->n * sizeof(*sub));
  want.x[k] = bit(q);
  eliminate(sub, s->n, &mask, &want, &neighbor);
  bool high = false;
  if (memcmp(want.x, neighbor.x, sizeof(want.x)) == 0) {
    uint32_t sign = 0;
    for (uint32_t i = 0; i < 3; i++) {
      sign ^= neighbor.z[i] & s->witness[i];
    }
    const uint32_t relative = (neighbor.phase + 2U * qsop_popcount_u64(sign)) & 3U;
    high = relative == 2U; /* the sum vanishes, use the difference */
    if (high && (s->witness[k] & bit(q))) {
      s->phase8 += 4U;
    } else if (relative & 1U) {
      s->phase8 += relative == 1U ? 1U : 7U;
    }
  }
  s->witness[k] = (s->witness[k] & ~bit(q)) | ((uint32_t)high << q);
}

static void conjugate(pauli_t *r, uint32_t k, rw_tripartite_gate_kind_t gate, uint32_t q,
                      uint32_t t) {
  const uint32_t x = (r->x[k] >> q) & 1U, z = (r->z[k] >> q) & 1U;
  switch (gate) {
  case RW_TRI_H:
    r->phase += 2U * x * z;
    r->x[k] ^= (x ^ z) << q;
    r->z[k] ^= (x ^ z) << q;
    break;
  case RW_TRI_S:
  case RW_TRI_SDG:
    r->phase += gate == RW_TRI_S ? x : 3U * x;
    r->z[k] ^= x << q;
    break;
  case RW_TRI_X:
    r->phase += 2U * z;
    break;
  case RW_TRI_Z:
    r->phase += 2U * x;
    break;
  case RW_TRI_CX:
    r->x[k] ^= x << t;
    r->z[k] ^= ((r->z[k] >> t) & 1U) << q;
    break;
  case RW_TRI_SWAP:
    swap_bits(&r->x[k], q, t);
    swap_bits(&r->z[k], q, t);
    break;
  }
  r->phase &= 3U;
}

static void apply(compiler_t *s, uint32_t k, rw_tripartite_gate_kind_t gate, uint32_t q,
                  uint32_t t) {
  rw_tripartite_t *p = s->plan;
  if (s->failed) {
    return;
  }
  if (p->ngates == s->capacity) {
    s->capacity = s->capacity ? 2U * s->capacity : 16U;
    rw_tripartite_gate_t *grown = realloc(p->gates, s->capacity * sizeof(*p->gates));
    if (!grown) {
      s->failed = true;
      return;
    }
    p->gates = grown;
  }
  /* Store inverse gates here. Reversing the list at the end yields V. */
  const uint32_t inverse = gate == RW_TRI_S ? RW_TRI_SDG : gate == RW_TRI_SDG ? RW_TRI_S : gate;
  p->gates[p->ngates++] =
      (rw_tripartite_gate_t){(uint8_t)k, (uint8_t)inverse, (uint8_t)q, (uint8_t)t};
  const uint32_t x = (s->witness[k] >> q) & 1U;
  switch (gate) {
  case RW_TRI_H:
    hadamard_witness(s, k, q);
    break;
  case RW_TRI_S:
    s->phase8 += 2U * x;
    break;
  case RW_TRI_SDG:
    s->phase8 += 6U * x;
    break;
  case RW_TRI_Z:
    s->phase8 += 4U * x;
    break;
  case RW_TRI_X:
    s->witness[k] ^= bit(q);
    break;
  case RW_TRI_CX:
    s->witness[k] ^= x << t;
    break;
  case RW_TRI_SWAP:
    swap_bits(&s->witness[k], q, t);
    break;
  }
  for (uint32_t i = 0; i < s->n; i++) {
    conjugate(&s->rows[i], k, gate, q, t);
  }
  for (uint32_t i = 0; i < 3; i++) {
    conjugate(&s->factor[i], k, gate, q, t);
  }
}

/* CNOTs collect the X support on one bit and the remaining Z support on another. Thus
 * each factor needs only a constant number of phase-sensitive Hadamard updates. */
static void uniform_pauli(compiler_t *s, pauli_t *r, uint32_t k, uint32_t mask, bool want_x) {
  uint32_t x = r->x[k] & mask;
  if (x) {
    const uint32_t pivot = qsop_ctz_u64(x);
    for (x &= x - 1U; x; x &= x - 1U) {
      apply(s, k, RW_TRI_CX, pivot, qsop_ctz_u64(x));
    }
  }
  uint32_t z = r->z[k] & ~r->x[k] & mask;
  if (z) {
    const uint32_t pivot = qsop_ctz_u64(z);
    for (z &= z - 1U; z; z &= z - 1U) {
      apply(s, k, RW_TRI_CX, qsop_ctz_u64(z), pivot);
    }
  }
  uint32_t support = (r->x[k] | r->z[k]) & mask;
  while (support) {
    const uint32_t i = qsop_ctz_u64(support);
    const bool has_x = (r->x[k] & bit(i)) != 0;
    if (has_x && (r->z[k] & bit(i))) {
      apply(s, k, RW_TRI_SDG, i, 0);
    }
    if (want_x != has_x) {
      apply(s, k, RW_TRI_H, i, 0);
    }
    support &= support - 1U;
  }
}

static void isolate(compiler_t *s, uint32_t parties, uint32_t k) {
  const uint32_t first = s->used[k];
  const uint32_t mask = (bit(s->plan->dim[k]) - 1U) & ~(bit(first) - 1U);
  pauli_t *z = &s->factor[parties == ABC && k == 2 ? 2 : 0];
  uniform_pauli(s, z, k, mask, false);
  if (s->failed) {
    return;
  }
  if (!(z->z[k] & bit(first))) {
    apply(s, k, RW_TRI_SWAP, first, qsop_ctz_u64(z->z[k]));
  }
  for (uint32_t m = z->z[k] & ~bit(first); m; m &= m - 1U) {
    apply(s, k, RW_TRI_CX, qsop_ctz_u64(m), first);
  }
  if (parties != bit(k)) {
    pauli_t *x = &s->factor[1];
    uniform_pauli(s, x, k, mask & ~bit(first), true);
    if (x->z[k] & bit(first)) {
      apply(s, k, RW_TRI_SDG, first, 0);
    }
    for (uint32_t m = x->x[k] & ~bit(first); m; m &= m - 1U) {
      apply(s, k, RW_TRI_CX, first, qsop_ctz_u64(m));
    }
  }
}

static void extract(compiler_t *s, uint32_t parties) {
  rw_tripartite_t *p = s->plan;
  pauli_t removed = {0};
  for (uint32_t k = 0; k < 3; k++) {
    if (parties & bit(k)) {
      isolate(s, parties, k);
      removed.x[k] = removed.z[k] = bit(s->used[k]);
    }
  }
  if (s->failed) {
    return;
  }
  const uint32_t first = qsop_ctz_u64(parties);
  if (s->factor[0].phase) {
    const uint32_t k = parties == ABC ? 1U : first;
    apply(s, k, RW_TRI_X, s->used[k], 0);
  }
  if (parties == ABC && s->factor[2].phase) {
    apply(s, 2, RW_TRI_X, s->used[2], 0);
  }
  if (parties != bit(first) && s->factor[1].phase) {
    apply(s, first, RW_TRI_Z, s->used[first], 0);
  }

  p->p_ab += parties == (A | B);
  p->p_ac += parties == (A | C);
  p->p_bc += parties == (B | C);
  p->g += parties == ABC;
  for (uint32_t k = 0; k < 3; k++) {
    if (parties & bit(k)) {
      const uint32_t low_axis[3] = {A | B, B | C, B | C};
      const uint32_t axis = parties == bit(k) ? 3U : parties == ABC ? 2U : parties != low_axis[k];
      const uint32_t slot = s->used[k]++;
      s->axis[k][slot] = axis * MAX_ROWS + slot;
    }
  }

  const uint32_t rank = eliminate(s->rows, s->n, &removed, NULL, NULL);
  assert(rank == qsop_popcount_u64(parties));
  s->n -= rank;
  memmove(s->rows, s->rows + rank, s->n * sizeof(*s->rows));
}

void rw_tripartite_free(rw_tripartite_t *plan) {
  free(plan->gates);
  *plan = (rw_tripartite_t){0};
}

bool rw_tripartite_compile(uint32_t a, uint32_t b, uint32_t c, const uint64_t *p, const uint64_t *q,
                           const uint64_t *brows, rw_tripartite_t *out, qsop_error_t *error) {
  *out = (rw_tripartite_t){.dim = {a, b, c}};
  if (a > RW_DENSE_REFERENCE_MAX_DIM || b > RW_DENSE_REFERENCE_MAX_DIM ||
      c > RW_DENSE_REFERENCE_MAX_DIM) {
    qsop_delegate_refuse(error, "rankwidth tripartite register exceeds dense dimension limit");
    return false;
  }
  compiler_t s = {.plan = out, .n = a + b + c};
  /* Flipping a child coordinate flips its parent column and picks up a sign on the
   * opposite shore. The remaining generators enforce the parent parity equations. */
  for (uint32_t i = 0; i < a; i++) {
    s.rows[i].x[0] = bit(i);
    s.rows[i].x[2] = p ? (uint32_t)p[i] : 0;
    s.rows[i].z[1] = brows ? (uint32_t)brows[i] : 0;
  }
  for (uint32_t j = 0; j < b; j++) {
    s.rows[a + j].x[1] = bit(j);
    s.rows[a + j].x[2] = q ? (uint32_t)q[j] : 0;
    for (uint32_t i = 0; i < a; i++) {
      if (s.rows[i].z[1] & bit(j)) {
        s.rows[a + j].z[0] |= bit(i);
      }
    }
  }
  for (uint32_t k = 0; k < c; k++) {
    pauli_t *row = &s.rows[a + b + k];
    row->z[2] = bit(k);
    for (uint32_t i = 0; i < a; i++) {
      if (s.rows[i].x[2] & bit(k)) {
        row->z[0] |= bit(i);
      }
    }
    for (uint32_t j = 0; j < b; j++) {
      if (s.rows[a + j].x[2] & bit(k)) {
        row->z[1] |= bit(j);
      }
    }
  }
  while (s.n && !s.failed) {
    const uint32_t parties = find_factor(&s);
    if (!parties) {
      qsop_set_error(error, "rankwidth tripartite factorization failed");
      rw_tripartite_free(out);
      return false;
    }
    extract(&s, parties);
  }
  for (uint32_t k = 0; k < 3; k++) {
    for (uint32_t i = 0; i < out->dim[k]; i++) {
      uint32_t j = i;
      for (uint32_t t = i + 1U; t < out->dim[k]; t++) {
        if (s.axis[k][t] < s.axis[k][j]) {
          j = t;
        }
      }
      if (j != i) {
        apply(&s, k, RW_TRI_SWAP, i, j);
        const uint32_t tmp = s.axis[k][i];
        s.axis[k][i] = s.axis[k][j];
        s.axis[k][j] = tmp;
      }
    }
  }
  if (s.failed) {
    qsop_delegate_refuse(error, "out of memory while compiling rankwidth tripartite gates");
    rw_tripartite_free(out);
    return false;
  }
  for (size_t i = 0; i < out->ngates / 2U; i++) {
    const size_t j = out->ngates - 1U - i;
    const rw_tripartite_gate_t tmp = out->gates[i];
    out->gates[i] = out->gates[j];
    out->gates[j] = tmp;
  }
  /* U J has equal nonzero entries. Its norm comes from the child registers, and
   * the tracked entry fixes the eighth-root phase of gamma. */
  const uint32_t phase = s.phase8 & 7U;
  const int power = (int)(a + b) - (int)(out->p_ab + out->p_ac + out->p_bc + out->g + (phase & 1U));
  const long double unit =
      power % 2 ? ldexpl(sqrtl(0.5L), (power + 1) / 2) : ldexpl(1.0L, power / 2);
  static const int re[] = {1, 1, 0, -1, -1, -1, 0, 1};
  static const int im[] = {0, 1, 1, 1, 0, -1, -1, -1};
  out->gamma_re = re[phase] * unit;
  out->gamma_im = im[phase] * unit;
  return true;
}
