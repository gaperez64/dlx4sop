/* Oum (2008), Approximating rank-width and clique-width quickly, Sections 2–3. */
#include "../core/qsop_internal.h"
#include "rankwidth_internal.h"
#include "trace.h"

#include <inttypes.h>
#include <stdlib.h>
#include <string.h>

typedef struct oum_graph {
  uint32_t n;
  size_t words;
  qsop_work_budget_t *budget;
  uint64_t *adj, *pivoted, *rows;
  uint64_t *all, *shore, *unseen, *row;
  uint32_t *witness, *pivots, *a, *b, *indices, *queue, *parent, *order;
} oum_graph_t;

typedef struct oum_part {
  uint32_t begin, end, node;
} oum_part_t;

typedef struct oum_leaf {
  uint32_t vertex, local;
} oum_leaf_t;

static void swap_vertices(uint32_t *a, uint32_t *b) {
  const uint32_t v = *a;
  *a = *b;
  *b = v;
}

/* Definition 2.3 and Proposition 2.4: pivoting preserves every full cut-rank.
 * The row of v stays fixed while we toggle the edges among its neighbors. */
static bool local_complement(const oum_graph_t *g, uint32_t v) {
  const uint64_t *neighbors = qsop_bitset_const_row(g->pivoted, g->words, v);
  for (size_t w = 0; w < g->words; w++) {
    if (!qsop_charge_work(g->budget, g->words * (1U + qsop_popcount_u64(neighbors[w])))) {
      return false;
    }
    for (uint64_t bits = neighbors[w]; bits != 0; bits &= bits - 1U) {
      const uint32_t u = (uint32_t)(64U * w + rw_ctz_u64(bits));
      uint64_t *row = qsop_bitset_row(g->pivoted, g->words, u);
      qsop_bitset_xor(row, neighbors, g->words);
      qsop_bitset_clear(row, u);
    }
  }
  return true;
}

/* Reduce A[ A, B ] by row operations on the entire rows. The first rank rows
 * of a[] and pivots[] identify the pivot block used in Algorithm 3.2. */
static uint32_t reduce_terminals(const oum_graph_t *g, const uint64_t *adj, uint32_t na,
                                 uint32_t nb, uint32_t k) {
  if (!qsop_charge_work(g->budget, na * g->words)) {
    return UINT32_MAX;
  }
  for (uint32_t i = 0; i < na; i++) {
    const uint32_t v = g->a[i];
    qsop_bitset_copy(qsop_bitset_row(g->rows, g->words, v), qsop_bitset_const_row(adj, g->words, v),
                     g->words);
  }
  uint32_t rank = 0;
  for (uint32_t j = 0; j < nb && rank < na; j++) {
    if (!qsop_charge_work(g->budget, na * (1U + g->words))) {
      return UINT32_MAX;
    }
    const uint32_t col = g->b[j];
    uint32_t i = rank;
    while (i < na && !qsop_bitset_get(qsop_bitset_const_row(g->rows, g->words, g->a[i]), col)) {
      i++;
    }
    if (i == na) {
      continue;
    }
    swap_vertices(&g->a[rank], &g->a[i]);
    g->pivots[rank] = col;
    const uint64_t *pivot = qsop_bitset_const_row(g->rows, g->words, g->a[rank++]);
    if (rank > k) {
      break;
    }
    for (i = rank; i < na; i++) {
      uint64_t *row = qsop_bitset_row(g->rows, g->words, g->a[i]);
      if (qsop_bitset_get(row, col)) {
        qsop_bitset_xor(row, pivot, g->words);
      }
    }
  }
  return rank;
}

static bool enqueue_neighbors(const oum_graph_t *g, uint32_t from, uint32_t *tail) {
  for (size_t w = 0; w < g->words; w++) {
    if (!qsop_charge_work(g->budget, 1U)) {
      return false;
    }
    uint64_t bits = g->unseen[w] & g->row[w];
    if (!qsop_charge_work(g->budget, 2U * qsop_popcount_u64(bits))) {
      return false;
    }
    g->unseen[w] ^= bits;
    for (; bits != 0; bits &= bits - 1U) {
      const uint32_t v = (uint32_t)(64U * w + rw_ctz_u64(bits));
      g->parent[v] = from;
      g->queue[(*tail)++] = v;
    }
  }
  return true;
}

/* Proposition 3.1 and Algorithm 3.2: BFS in the auxiliary digraph. Reduce an
 * added row against the pivot block. A nonzero residual on B reaches the sink.
 * Otherwise an arc to an unseen y is given by the residual entry at y, since
 * every column that raises the rank of A[ A, B ] is already in the queue. */
static uint32_t blocking_sequence(const oum_graph_t *g, const uint64_t *adj, uint32_t na,
                                  uint32_t nb, uint32_t rank) {
  if (!qsop_charge_work(g->budget, g->words * (na - rank + 2ULL) + na + nb)) {
    return UINT32_MAX;
  }
  qsop_bitset_copy(g->unseen, g->all, g->words);
  qsop_bitset_zero(g->row, g->words);
  for (uint32_t i = 0; i < na; i++) {
    qsop_bitset_clear(g->unseen, g->a[i]);
    if (i >= rank) {
      qsop_bitset_or(g->row, qsop_bitset_const_row(g->rows, g->words, g->a[i]), g->words);
    }
  }
  for (uint32_t i = 0; i < nb; i++) {
    qsop_bitset_clear(g->unseen, g->b[i]);
  }

  uint32_t tail = 0;
  if (!enqueue_neighbors(g, UINT32_MAX, &tail)) {
    return UINT32_MAX;
  }
  for (uint32_t head = 0; head < tail; head++) {
    if (!qsop_charge_work(g->budget, g->words * (rank + 1U) + rank + nb)) {
      return UINT32_MAX;
    }
    const uint32_t v = g->queue[head];
    qsop_bitset_copy(g->row, qsop_bitset_const_row(adj, g->words, v), g->words);
    for (uint32_t i = 0; i < rank; i++) {
      if (qsop_bitset_get(g->row, g->pivots[i])) {
        qsop_bitset_xor(g->row, qsop_bitset_const_row(g->rows, g->words, g->a[i]), g->words);
      }
    }
    for (uint32_t i = 0; i < nb; i++) {
      if (qsop_bitset_get(g->row, g->b[i])) {
        return v;
      }
    }
    if (!enqueue_neighbors(g, v, &tail)) {
      return UINT32_MAX;
    }
  }
  if (!qsop_charge_work(g->budget, g->words + na + tail)) {
    return UINT32_MAX;
  }
  qsop_bitset_zero(g->shore, g->words);
  for (uint32_t i = 0; i < na; i++) {
    qsop_bitset_set(g->shore, g->a[i]);
  }
  for (uint32_t i = 0; i < tail; i++) {
    qsop_bitset_set(g->shore, g->queue[i]);
  }
  return UINT32_MAX;
}

/* Algorithm 3.4, bounded at k. Proposition 3.3 (using Lemma 2.5) lets us
 * consume the shortest blocking sequence backwards. Each whole sequence
 * increases the terminal rank by one (Proposition 3.5). */
static bool separate_terminals(const oum_graph_t *g, uint32_t na, uint32_t nb, uint32_t k,
                               bool *pivoted) {
  const uint64_t *adj = *pivoted ? g->pivoted : g->adj;
  for (;;) {
    const uint32_t rank = reduce_terminals(g, adj, na, nb, k);
    if (rank > k) {
      return false;
    }
    uint32_t v = blocking_sequence(g, adj, na, nb, rank);
    if (v == UINT32_MAX) {
      return g->budget == NULL || !g->budget->exhausted;
    }
    if (rank == k) {
      return false; /* Proposition 3.1 already proves the minimum exceeds k. */
    }
    if (!*pivoted) {
      for (uint32_t i = 0; i < g->n; i++) {
        if (i % 64U == 0U && !qsop_charge_work(g->budget, min_u64(64U, g->n - i) * g->words)) {
          return false;
        }
        qsop_bitset_copy(qsop_bitset_row(g->pivoted, g->words, i),
                         qsop_bitset_const_row(g->adj, g->words, i), g->words);
      }
      adj = g->pivoted;
      *pivoted = true;
    }
    for (; v != UINT32_MAX; v = g->parent[v]) {
      if (!qsop_charge_work(g->budget, nb)) {
        return false;
      }
      const uint64_t *row = qsop_bitset_const_row(adj, g->words, v);
      uint32_t i = 0;
      while (!qsop_bitset_get(row, g->b[i])) {
        i++;
      }
      const uint32_t w = g->b[i];
      if (!local_complement(g, w) || !local_complement(g, v) || !local_complement(g, w)) {
        return false;
      }
    }
  }
}

/* The independent exterior rows of this cut give the witnesses for refinement.
 * Stop at limit when only a bound on the rank is needed. */
static uint32_t outside_basis(const oum_graph_t *g, uint32_t limit) {
  uint32_t rank = 0;
  for (uint32_t v = 0; v < g->n && rank < limit; v++) {
    if (!qsop_charge_work(g->budget, 1ULL + rank + g->words * (rank + 3U))) {
      return UINT32_MAX;
    }
    if (qsop_bitset_get(g->shore, v)) {
      continue;
    }
    uint64_t *row = qsop_bitset_row(g->rows, g->words, rank);
    qsop_bitset_copy(row, qsop_bitset_const_row(g->adj, g->words, v), g->words);
    qsop_bitset_and(row, g->shore, g->words);
    for (uint32_t i = 0; i < rank; i++) {
      if (qsop_bitset_get(row, g->pivots[i])) {
        qsop_bitset_xor(row, qsop_bitset_const_row(g->rows, g->words, i), g->words);
      }
    }
    if (rw_bitset_first_set_limited(row, g->words, g->n, &g->pivots[rank])) {
      g->witness[rank++] = v;
    }
  }
  return rank;
}

static uint32_t range_rank(const oum_graph_t *g, uint32_t begin, uint32_t end, uint32_t limit) {
  if (!qsop_charge_work(g->budget, g->words + end - begin)) {
    return UINT32_MAX;
  }
  qsop_bitset_zero(g->shore, g->words);
  for (uint32_t i = begin; i < end; i++) {
    qsop_bitset_set(g->shore, g->order[i]);
  }
  return outside_basis(g, limit);
}

static int compare_leaves(const void *a, const void *b) {
  const uint32_t u = ((const oum_leaf_t *)a)->vertex, v = ((const oum_leaf_t *)b)->vertex;
  return (u > v) - (u < v);
}

/* The non-leaf cuts of the left-deep tree are prefixes of the input order. */
static uint32_t left_deep_width(const oum_graph_t *g, const oum_leaf_t *leaves, uint32_t limit) {
  if (!qsop_charge_work(g->budget, g->words + g->n)) {
    return UINT32_MAX;
  }
  uint32_t width = 1U;
  qsop_bitset_zero(g->shore, g->words);
  for (uint32_t i = 0; i < g->n - 1U && width < limit; i++) {
    qsop_bitset_set(g->shore, leaves[i].local);
    if (i + 1U > width && g->n - i - 1U > width) {
      const uint32_t rank = outside_basis(g, limit);
      if (rank > width) {
        width = rank;
      }
    }
  }
  return width;
}

/* Theorem 3.7 uses the Oum–Seymour refinement. Let S be the part and W an
 * exterior basis of size 3k+1. If a cut Z separates W into two parts larger
 * than k and has rank at most k, then rank(S union Z) >= |W minus Z|.
 * Proposition 2.1 gives rank(S intersect Z) < rank(S), and likewise on
 * the other shore. Both intersections must be nonempty by independence of W.
 * If no such Z exists, W certifies rw > k: every subcubic decomposition has
 * an edge with at least k+1 vertices of W on each shore (at a W-centroid).
 * For fixed k there are constantly many terminal partitions, and each
 * query takes O(n^3) by Proposition 3.6. */
static bool split_witness(const oum_graph_t *g, uint32_t size, uint32_t k) {
  /* The pivoted graph has the same cut-rank function for the next partition. */
  bool pivoted = false;
  for (uint32_t na = k + 1U; na <= size / 2U; na++) {
    if (!qsop_charge_work(g->budget, na)) {
      return false;
    }
    for (uint32_t i = 0; i < na; i++) {
      g->indices[i] = i;
    }
    for (;;) {
      if (!qsop_charge_work(g->budget, size)) {
        return false;
      }
      uint32_t a = 0, b = 0;
      for (uint32_t i = 0; i < size; i++) {
        if (a < na && i == g->indices[a]) {
          g->a[a++] = g->witness[i];
        } else {
          g->b[b++] = g->witness[i];
        }
      }
      if (separate_terminals(g, a, b, k, &pivoted)) {
        return true;
      }
      /* Enumerate combinations, keeping index 0 on the first shore for ties. */
      if (!qsop_charge_work(g->budget, na)) {
        return false;
      }
      uint32_t i = na;
      while (i != 0 && g->indices[i - 1U] == size - na + i - 1U) {
        i--;
      }
      if (i == 0 || (i == 1U && na == size - na)) {
        break;
      }
      g->indices[i - 1U]++;
      for (; i < na; i++) {
        g->indices[i] = g->indices[i - 1U] + 1U;
      }
    }
  }
  return false;
}

static bool within_width(const oum_graph_t *g, uint32_t begin, uint32_t end, uint32_t width) {
  return end - begin <= width || g->n - (end - begin) <= width ||
         range_rank(g, begin, end, width + 1U) <= width;
}

static bool build_component(const oum_graph_t *g, const uint32_t *vertices, uint32_t width,
                            uint32_t k, rw_node_t *nodes, oum_part_t *stack, uint32_t *next_node) {
  if (!qsop_charge_work(g->budget, g->n)) {
    return false;
  }
  for (uint32_t i = 0; i < g->n; i++) {
    g->order[i] = i;
  }
  uint32_t pending = 0;
  stack[pending++] = (oum_part_t){0, g->n, (*next_node)++};
  while (pending != 0) {
    if (!qsop_charge_work(g->budget, 1U)) {
      return false;
    }
    const oum_part_t part = stack[--pending];
    uint32_t mid = part.begin + (part.end - part.begin) / 2U;
    if (!within_width(g, part.begin, mid, width) || !within_width(g, mid, part.end, width)) {
      /* Adding a singleton to the exterior increases rank by at most one. */
      if (range_rank(g, part.begin, part.end, width) < width) {
        mid = part.begin + 1U;
      } else {
        if (!split_witness(g, width, k) || !qsop_charge_work(g->budget, part.end - part.begin)) {
          return false;
        }
        mid = part.begin;
        for (uint32_t i = part.begin; i < part.end; i++) {
          if (qsop_bitset_get(g->shore, g->order[i])) {
            swap_vertices(&g->order[mid++], &g->order[i]);
          }
        }
      }
    }
    uint32_t left = vertices[g->order[part.begin]];
    uint32_t right = vertices[g->order[mid]];
    if (mid - part.begin > 1U) {
      left = (*next_node)++;
      stack[pending++] = (oum_part_t){part.begin, mid, left};
    }
    if (part.end - mid > 1U) {
      right = (*next_node)++;
      stack[pending++] = (oum_part_t){mid, part.end, right};
    }
    nodes[part.node] = (rw_node_t){.kind = RW_NODE_JOIN, .left = left, .right = right};
  }
  return true;
}

static bool generate_component(const uint64_t *adj, size_t words, const uint32_t *vertices,
                               const uint32_t *input_var_ids, uint32_t n, rw_node_t *nodes,
                               uint32_t *next_node, uint32_t *component_root, uint32_t *k,
                               bool search, uint32_t max_k, qsop_work_budget_t *budget,
                               qsop_solve_trace_t *trace, qsop_error_t *error) {
  oum_graph_t g = {.n = n, .words = qsop_bitset_words(n), .budget = budget};
  if (!qsop_charge_work(budget, (uint64_t)n * (n + 3ULL * g.words + 10U))) {
    return false;
  }
  g.adj = calloc(n, g.words * sizeof(*g.adj));
  g.pivoted = calloc(n, g.words * sizeof(*g.pivoted));
  g.rows = calloc(n, g.words * sizeof(*g.rows));
  uint64_t *bits = calloc(4U * g.words, sizeof(*bits));
  uint32_t *lists = calloc(n, 8U * sizeof(*lists));
  oum_part_t *stack = calloc(n, sizeof(*stack));
  const bool try_left_deep = search && 3ULL * *k + 1U < n / 2U;
  oum_leaf_t *leaves = try_left_deep ? calloc(n, sizeof(*leaves)) : NULL;
  bool ok = false;
  if (g.adj == NULL || g.pivoted == NULL || g.rows == NULL || bits == NULL || lists == NULL ||
      stack == NULL || (try_left_deep && leaves == NULL)) {
    qsop_delegate_refuse(error, "out of memory while building Oum rankwidth decomposition");
    goto done;
  }
  g.all = bits;
  g.shore = g.all + g.words;
  g.unseen = g.shore + g.words;
  g.row = g.unseen + g.words;
  g.witness = lists;
  g.pivots = g.witness + n;
  g.a = g.pivots + n;
  g.b = g.a + n;
  g.indices = g.b + n;
  g.queue = g.indices + n;
  g.parent = g.queue + n;
  g.order = g.parent + n;
  for (uint32_t u = 0; u < n; u++) {
    qsop_bitset_set(g.all, u);
    const uint64_t *source = qsop_bitset_const_row(adj, words, vertices[u]);
    uint64_t *target = qsop_bitset_row(g.adj, g.words, u);
    for (uint32_t v = 0; v < n; v++) {
      if (qsop_bitset_get(source, vertices[v])) {
        qsop_bitset_set(target, v);
      }
    }
  }

  uint32_t cheap_width = UINT32_MAX;
  if (try_left_deep) {
    uint64_t sort_work = n;
    for (uint32_t remaining = n - 1U; remaining != 0U; remaining /= 2U) {
      sort_work += 2ULL * n;
    }
    if (!qsop_charge_work(budget, sort_work)) {
      goto done;
    }
    for (uint32_t i = 0; i < n; i++) {
      leaves[i] = (oum_leaf_t){vertices[i], i};
    }
    qsort(leaves, n, sizeof(*leaves), compare_leaves);
    const uint32_t limit = (uint32_t)min_u64(n / 2U, max_k == 0U ? UINT64_MAX : 3ULL * max_k + 2U);
    cheap_width = left_deep_width(&g, leaves, limit);
  }

  const uint32_t root = *next_node;
  for (;;) {
    if (!qsop_charge_work(budget, 1U)) {
      break;
    }
    const uint32_t width = (uint32_t)min_u64(3ULL * *k + 1U, n / 2U);
    *next_node = root;
    if (cheap_width <= width) {
      if (!qsop_charge_work(budget, n)) {
        break;
      }
      for (uint32_t i = 0; i < n; i++) {
        g.order[i] = leaves[i].vertex;
      }
      *component_root = rw_build_left_deep_nodes(nodes, g.order, n, next_node);
      ok = true;
      break;
    }
    if (build_component(&g, vertices, width, *k, nodes, stack, next_node)) {
      *component_root = root;
      ok = true;
      break;
    }
    if (!qsop_charge_work(budget, 1U)) {
      break;
    }
    qsop_trace_emit(trace, "rankwidth.oum_certificate", *k, width, 0);
    for (uint32_t i = 0; i < width; i++) {
      const uint32_t v = vertices[g.witness[i]];
      qsop_trace_emit(trace, "rankwidth.oum_certificate_vertex", *k,
                      input_var_ids != NULL ? input_var_ids[v] : v, 0);
    }
    if (!search || *k == max_k) {
      qsop_set_error(error,
                     "%srank-width > %" PRIu32 ". Use --trace csv to see the %" PRIu32
                     "-vertex Oum certificate",
                     search ? "Oum search limit reached. " : "", *k, width);
      break;
    }
    (*k)++;
  }

done:
  free(g.adj);
  free(g.pivoted);
  free(g.rows);
  free(bits);
  free(lists);
  free(stack);
  free(leaves);
  return ok;
}

bool rw_oum_build(const qsop_instance_t *qsop, qsop_rankwidth_decomposition_t *d, uint32_t *k,
                  uint32_t max_k, qsop_work_budget_t *budget, qsop_solve_trace_t *trace,
                  qsop_error_t *error) {
  const uint32_t n = d->nvars;
  const bool search = *k == 0;
  if (search) {
    *k = 1U;
  }
  if (!qsop_charge_work(budget, (uint64_t)n * (2U * d->words + 5U) + 4ULL * qsop->nedges)) {
    return false;
  }
  uint64_t *adj = rw_adjacency_bitsets(qsop, d->words, error);
  uint8_t *seen = calloc(n, sizeof(*seen));
  uint32_t *vertices = calloc(n, sizeof(*vertices));
  uint32_t *roots = calloc(n, sizeof(*roots));
  bool ok = false;
  if (adj == NULL || seen == NULL || vertices == NULL || roots == NULL) {
    qsop_delegate_refuse(error, "out of memory while finding rankwidth components");
    goto done;
  }
  uint32_t next_node = n, nroots = 0;
  for (uint32_t start = 0; start < n; start++) {
    if (seen[start]) {
      continue;
    }
    uint32_t count = 1;
    seen[start] = 1;
    vertices[0] = start;
    for (uint32_t i = 0; i < count; i++) {
      const uint64_t *row = qsop_bitset_const_row(adj, d->words, vertices[i]);
      for (size_t w = 0; w < d->words; w++) {
        for (uint64_t bits = row[w]; bits != 0; bits &= bits - 1U) {
          const uint32_t v = (uint32_t)(64U * w + rw_ctz_u64(bits));
          if (!seen[v]) {
            seen[v] = 1;
            vertices[count++] = v;
          }
        }
      }
    }
    roots[nroots] = start;
    if (count > 1U &&
        !generate_component(adj, d->words, vertices, qsop->input_var_ids, count, d->nodes,
                            &next_node, &roots[nroots], k, search, max_k, budget, trace, error)) {
      goto done;
    }
    nroots++;
  }
  /* Reuse components built at smaller k. Each component join has cut-rank zero. */
  d->root = rw_join_component_roots(d->nodes, roots, nroots, &next_node);
  ok = true;

done:
  free(adj);
  free(seen);
  free(vertices);
  free(roots);
  return ok;
}
