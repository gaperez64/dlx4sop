#include "../core/qsop_internal.h"
#include "rankwidth_internal.h"

#include <inttypes.h>
#include <stdlib.h>

static uint32_t insert_row(uint32_t *basis, uint32_t row) {
  while (row != 0U) {
    const uint32_t pivot = rw_ctz_u64(row);
    if (basis[pivot] == 0U) {
      basis[pivot] = row;
      return pivot;
    }
    row ^= basis[pivot];
  }
  return RW_EXACT_MAX_VARS;
}

/* Adding the unit rows on X to the adjacency rows of X lets us eliminate the
 * columns in X. The resulting span has rank |X| + rho(X). */
static void compute_cut_ranks(const uint32_t *adj, uint32_t *basis, uint32_t subset,
                              uint32_t remaining, uint32_t rank, uint8_t *width) {
  width[subset] = (uint8_t)(rank - qsop_popcount_u64(subset));
  while (remaining != 0U) {
    const uint32_t v = rw_ctz_u64(remaining);
    const uint32_t bit = UINT32_C(1) << v;
    remaining ^= bit;
    const uint32_t unit = insert_row(basis, bit);
    const uint32_t row = insert_row(basis, adj[v]);
    const uint32_t added =
        (uint32_t)(unit != RW_EXACT_MAX_VARS) + (uint32_t)(row != RW_EXACT_MAX_VARS);
    compute_cut_ranks(adj, basis, subset | bit, remaining, rank + added, width);
    /* Each insertion writes only its new pivot. The extra slot is for dependent rows. */
    basis[unit] = 0U;
    basis[row] = 0U;
  }
}

static uint32_t join_nodes(rw_node_t *nodes, uint32_t *next, uint32_t left, uint32_t right) {
  const uint32_t node = (*next)++;
  nodes[node] = (rw_node_t){.kind = RW_NODE_JOIN, .left = left, .right = right};
  return node;
}

static uint32_t build_subtree(rw_node_t *nodes, uint32_t *next, const uint32_t *vertices,
                              const uint32_t *splits, uint32_t subset) {
  if ((subset & (subset - 1U)) == 0U) {
    return vertices[rw_ctz_u64(subset)];
  }
  const uint32_t right = splits[subset];
  const uint32_t left_node = build_subtree(nodes, next, vertices, splits, subset ^ right);
  const uint32_t right_node = build_subtree(nodes, next, vertices, splits, right);
  return join_nodes(nodes, next, left_node, right_node);
}

static uint32_t build_component(rw_node_t *nodes, uint32_t *next, const uint32_t *vertices,
                                const uint32_t *adj, uint32_t size, qsop_error_t *error) {
  if (size == 1U) {
    return vertices[0];
  }
  const uint32_t count = UINT32_C(1) << size;
  uint8_t *width = calloc(count, sizeof(*width));
  uint32_t *splits = calloc(count, sizeof(*splits));
  if (width == NULL || splits == NULL) {
    free(width);
    free(splits);
    qsop_set_error(error, "out of memory allocating rankwidth exact subset tables");
    return UINT32_MAX;
  }
  uint32_t basis[RW_EXACT_MAX_VARS + 1U] = {0};
  const uint32_t all = count - 1U;
  compute_cut_ranks(adj, basis, 0U, all, 0U, width);

  /* Proper submasks have already been solved. The low bit stays on the left.
   * Even at the full set, a connected component with edges has width at least one. */
  for (uint32_t subset = 1U; subset <= all; subset++) {
    const uint32_t rest = subset & (subset - 1U);
    if (rest == 0U) {
      continue;
    }
    const uint8_t lower = width[subset] > 0U ? width[subset] : 1U;
    uint8_t best = UINT8_MAX;
    for (uint32_t right = rest; right != 0U; right = (right - 1U) & rest) {
      const uint8_t a = width[subset ^ right], b = width[right];
      const uint8_t candidate = a > b ? a : b;
      if (candidate < best) {
        best = candidate;
        splits[subset] = right;
        if (best <= lower) {
          break;
        }
      }
    }
    width[subset] = best > lower ? best : lower;
  }
  const uint32_t root = build_subtree(nodes, next, vertices, splits, all);
  free(width);
  free(splits);
  return root;
}

typedef struct {
  size_t head;
  uint32_t local_bit;
  uint32_t component_size;
} exact_vertex_t;

typedef struct {
  size_t next;
  uint32_t vertex;
} exact_edge_t;

static bool build_components(const qsop_instance_t *qsop, uint32_t limit, uint64_t budget,
                             uint64_t *refused_bytes,
                             qsop_rankwidth_decomposition_t *decomposition, qsop_error_t *error) {
  const uint64_t edge_slots = 2ULL * qsop->nedges + 1U;
  if (edge_slots > SIZE_MAX / sizeof(exact_edge_t)) {
    qsop_set_error(error, "rankwidth exact adjacency is too large");
    return false;
  }
  exact_vertex_t *vertices = calloc(qsop->nvars, sizeof(*vertices));
  exact_edge_t *edges = calloc((size_t)edge_slots, sizeof(*edges));
  uint32_t *order = calloc(qsop->nvars, sizeof(*order));
  bool ok = false;
  if (vertices == NULL || edges == NULL || order == NULL) {
    qsop_set_error(error, "out of memory allocating rankwidth exact adjacency");
    goto done;
  }
  size_t slot = 1U;
  for (uint32_t e = 0; e < qsop->nedges; e++) {
    const uint32_t u = qsop->edge_u[e], v = qsop->edge_v[e];
    edges[slot] = (exact_edge_t){.next = vertices[u].head, .vertex = v};
    vertices[u].head = slot++;
    edges[slot] = (exact_edge_t){.next = vertices[v].head, .vertex = u};
    vertices[v].head = slot++;
  }

  rw_node_t *nodes = decomposition->nodes;
  uint32_t end = 0U, largest = 0U;
  for (uint32_t start = 0; start < qsop->nvars; start++) {
    nodes[start] = (rw_node_t){.kind = RW_NODE_LEAF, .var = start};
    if (vertices[start].local_bit != 0U) {
      continue;
    }
    uint32_t *queue = order + end;
    queue[0] = start;
    uint32_t size = 1U;
    vertices[start].local_bit = 1U;
    for (uint32_t i = 0; i < size; i++) {
      for (size_t edge = vertices[queue[i]].head; edge != 0U; edge = edges[edge].next) {
        const uint32_t v = edges[edge].vertex;
        if (vertices[v].local_bit == 0U) {
          if (size == limit) {
            qsop_set_error(error,
                           "rankwidth exact found a component exceeding the limit of %" PRIu32
                           " vertices (--rankwidth-exact-max-vars)",
                           limit);
            goto done;
          }
          vertices[v].local_bit = UINT32_C(1) << size;
          queue[size++] = v;
        }
      }
    }
    vertices[start].component_size = size;
    end += size;
    if (size > largest) {
      largest = size;
    }
  }

  /* The two tables are live together, one component at a time. */
  const uint64_t bytes =
      largest > 1U ? (UINT64_C(1) << largest) * (sizeof(uint8_t) + sizeof(uint32_t)) : 0U;
  if (bytes > SIZE_MAX) {
    qsop_set_error(error, "rankwidth exact subset tables are too large");
    goto done;
  }
  if (budget != 0U && bytes > budget) {
    if (refused_bytes != NULL) {
      *refused_bytes = bytes;
    }
    qsop_set_error(error, "rankwidth exact subset tables need %" PRIu64
                          " bytes, exceeding the memory budget of %" PRIu64 " bytes",
                   bytes, budget);
    goto done;
  }

  uint32_t next = qsop->nvars, root = UINT32_MAX;
  for (uint32_t offset = 0; offset < end;) {
    const uint32_t *queue = order + offset;
    const uint32_t size = vertices[queue[0]].component_size;
    uint32_t adj[RW_EXACT_MAX_VARS] = {0};
    for (uint32_t i = 0; i < size; i++) {
      for (size_t edge = vertices[queue[i]].head; edge != 0U; edge = edges[edge].next) {
        adj[i] |= vertices[edges[edge].vertex].local_bit;
      }
    }
    const uint32_t part = build_component(nodes, &next, queue, adj, size, error);
    if (part == UINT32_MAX) {
      goto done;
    }
    root = root == UINT32_MAX ? part : join_nodes(nodes, &next, root, part);
    offset += size;
  }
  decomposition->root = root;
  ok = true;

done:
  free(order);
  free(edges);
  free(vertices);
  return ok;
}

qsop_rankwidth_decomposition_t *rw_generate_exact(const qsop_instance_t *qsop, uint32_t limit,
                                                  uint64_t budget, uint64_t *refused_bytes,
                                                  qsop_error_t *error) {
  if (limit == 0U) {
    limit = RW_EXACT_DEFAULT_MAX_VARS;
  }
  if (limit > RW_EXACT_MAX_VARS) {
    qsop_set_error(error, "rankwidth exact supports a limit of at most %u vertices per component",
                   RW_EXACT_MAX_VARS);
    return NULL;
  }
  const uint32_t n = qsop->nvars;
  const size_t words = qsop_bitset_words(n);
  const uint64_t nnodes = n == 0U ? 0U : 2ULL * n - 1U;
  if (nnodes > UINT32_MAX || (words != 0U && nnodes > SIZE_MAX / sizeof(uint64_t) / words)) {
    qsop_set_error(error, "rankwidth exact decomposition is too large");
    return NULL;
  }
  qsop_rankwidth_decomposition_t *decomposition = calloc(1, sizeof(*decomposition));
  if (decomposition == NULL || n == 0U) {
    if (decomposition == NULL) {
      qsop_set_error(error, "out of memory allocating rankwidth exact decomposition");
    }
    return decomposition;
  }
  decomposition->nvars = n;
  decomposition->nnodes = (uint32_t)nnodes;
  decomposition->words = words;
  decomposition->nodes = calloc((size_t)nnodes, sizeof(*decomposition->nodes));
  if (decomposition->nodes == NULL) {
    qsop_set_error(error, "out of memory allocating rankwidth exact nodes");
    qsop_rankwidth_decomposition_free(decomposition);
    return NULL;
  }
  if (!build_components(qsop, limit, budget, refused_bytes, decomposition, error)) {
    qsop_rankwidth_decomposition_free(decomposition);
    return NULL;
  }
  decomposition->node_vars = calloc((size_t)nnodes * words, sizeof(*decomposition->node_vars));
  decomposition->postorder = calloc((size_t)nnodes, sizeof(*decomposition->postorder));
  if (decomposition->node_vars == NULL || decomposition->postorder == NULL) {
    qsop_set_error(error, "out of memory allocating rankwidth exact node data");
    qsop_rankwidth_decomposition_free(decomposition);
    return NULL;
  }
  return decomposition;
}
