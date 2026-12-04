#include "../core/qsop_internal.h"
#include "rankwidth_internal.h"

#include <inttypes.h>
#include <stdlib.h>

static uint64_t component_estimate_ns(uint32_t size) {
  if (size <= 1U) {
    return 0U;
  }
  uint64_t power = 1U;
  for (uint32_t i = 0; i < size; i++) {
    power *= 3U;
  }
  /* One split per unordered pair of disjoint nonempty subsets in the worst case. */
  const uint64_t entries = UINT64_C(1) << size;
  const uint64_t pairs = (power - 2U * entries + 1U) / 2U;
  /* Two row insertions can each visit every pivot. */
  const uint64_t cut_ns = rw_estimated_ns_for_work(7U + 2U * size) * entries;
  return pairs + cut_ns;
}

static uint32_t insert_row(uint32_t *basis, uint32_t row, qsop_work_budget_t *work) {
  while (row != 0U) {
    if (!qsop_charge_work(work, 1U)) {
      return UINT32_MAX;
    }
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
static bool compute_cut_ranks(const uint32_t *adj, uint32_t *basis, uint32_t subset,
                              uint32_t remaining, uint32_t rank, uint8_t *width,
                              qsop_work_budget_t *work) {
  if (!qsop_charge_work(work, 1U)) {
    return false;
  }
  width[subset] = (uint8_t)(rank - qsop_popcount_u64(subset));
  while (remaining != 0U) {
    if (!qsop_charge_work(work, 3U)) {
      return false;
    }
    const uint32_t v = rw_ctz_u64(remaining);
    const uint32_t bit = UINT32_C(1) << v;
    remaining ^= bit;
    const uint32_t unit = insert_row(basis, bit, work);
    if (unit == UINT32_MAX) {
      return false;
    }
    const uint32_t row = insert_row(basis, adj[v], work);
    if (row == UINT32_MAX) {
      return false;
    }
    const uint32_t added =
        (uint32_t)(unit != RW_EXACT_MAX_VARS) + (uint32_t)(row != RW_EXACT_MAX_VARS);
    if (!compute_cut_ranks(adj, basis, subset | bit, remaining, rank + added, width, work)) {
      return false;
    }
    /* Each insertion writes only its new pivot. The extra slot is for dependent rows. */
    basis[unit] = 0U;
    basis[row] = 0U;
  }
  return true;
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
                                const uint32_t *adj, uint32_t size, qsop_work_budget_t *work,
                                qsop_error_t *error) {
  if (size == 1U) {
    return vertices[0];
  }
  const uint32_t count = UINT32_C(1) << size;
  if (!qsop_charge_work(work, 2ULL * count)) {
    return UINT32_MAX;
  }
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
  uint32_t root = UINT32_MAX;
  if (!compute_cut_ranks(adj, basis, 0U, all, 0U, width, work)) {
    goto done;
  }

  /* Proper submasks have already been solved. The low bit stays on the left.
   * Even at the full set, a connected component with edges has width at least one. */
  for (uint32_t subset = 1U; subset <= all; subset++) {
    if (!qsop_charge_work(work, 1U)) {
      goto done;
    }
    const uint32_t rest = subset & (subset - 1U);
    if (rest == 0U) {
      continue;
    }
    const uint8_t lower = width[subset] > 0U ? width[subset] : 1U;
    uint8_t best = UINT8_MAX;
    for (uint32_t right = rest; right != 0U; right = (right - 1U) & rest) {
      if (!qsop_charge_work(work, 1U)) {
        goto done;
      }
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
  root = build_subtree(nodes, next, vertices, splits, all);
done:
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

struct rw_exact_graph {
  exact_vertex_t *vertices;
  exact_edge_t *edges;
  uint32_t *order;
};

void rw_exact_graph_free(rw_exact_graph_t *graph) {
  if (graph != NULL) {
    free(graph->order);
    free(graph->edges);
    free(graph->vertices);
    free(graph);
  }
}

rw_exact_graph_t *rw_exact_prepare(const qsop_instance_t *qsop, uint32_t limit, uint64_t memory,
                                   uint64_t *refused_bytes, uint64_t *estimate_ns,
                                   qsop_work_budget_t *work, qsop_error_t *error) {
  limit = limit == 0U ? RW_EXACT_DEFAULT_MAX_VARS : limit;
  if (limit > RW_EXACT_MAX_VARS) {
    qsop_set_error(error, "rankwidth exact supports a limit of at most %u vertices per component",
                   RW_EXACT_MAX_VARS);
    return NULL;
  }
  const uint64_t edge_slots = 2ULL * qsop->nedges + 1U;
  if (edge_slots > SIZE_MAX / sizeof(exact_edge_t)) {
    qsop_set_error(error, "rankwidth exact adjacency is too large");
    return NULL;
  }
  const uint64_t graph_size = (uint64_t)qsop->nvars + qsop->nedges;
  if (!qsop_charge_work(work, 6U * graph_size)) {
    return NULL;
  }
  rw_exact_graph_t *graph = calloc(1, sizeof(*graph));
  if (graph == NULL) {
    qsop_set_error(error, "out of memory allocating rankwidth exact adjacency");
    return NULL;
  }
  if (estimate_ns != NULL) {
    *estimate_ns = 8U * graph_size;
  }
  if (qsop->nvars == 0U) {
    return graph;
  }
  exact_vertex_t *vertices = graph->vertices = calloc(qsop->nvars, sizeof(*vertices));
  exact_edge_t *edges = graph->edges = calloc((size_t)edge_slots, sizeof(*edges));
  uint32_t *order = graph->order = calloc(qsop->nvars, sizeof(*order));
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

  uint32_t end = 0U, largest = 0U;
  for (uint32_t start = 0; start < qsop->nvars; start++) {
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
    if (estimate_ns != NULL) {
      qsop_add_saturating_u64(estimate_ns, component_estimate_ns(size));
    }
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
  if (memory != 0U && bytes > memory) {
    if (refused_bytes != NULL) {
      *refused_bytes = bytes;
    }
    qsop_set_error(error, "rankwidth exact subset tables need %" PRIu64
                          " bytes, exceeding the memory budget of %" PRIu64 " bytes",
                   bytes, memory);
    goto done;
  }
  return graph;

done:
  rw_exact_graph_free(graph);
  return NULL;
}

static bool build_components(const rw_exact_graph_t *graph,
                             qsop_rankwidth_decomposition_t *decomposition,
                             qsop_work_budget_t *work, qsop_error_t *error) {
  const exact_vertex_t *vertices = graph->vertices;
  const exact_edge_t *edges = graph->edges;
  rw_node_t *nodes = decomposition->nodes;
  const uint32_t n = decomposition->nvars;
  for (uint32_t v = 0; v < n; v++) {
    nodes[v] = (rw_node_t){.kind = RW_NODE_LEAF, .var = v};
  }
  uint32_t next = n, root = UINT32_MAX;
  for (uint32_t offset = 0; offset < n;) {
    const uint32_t *queue = graph->order + offset;
    const uint32_t size = vertices[queue[0]].component_size;
    uint32_t adj[RW_EXACT_MAX_VARS] = {0};
    for (uint32_t i = 0; i < size; i++) {
      for (size_t edge = vertices[queue[i]].head; edge != 0U; edge = edges[edge].next) {
        adj[i] |= vertices[edges[edge].vertex].local_bit;
      }
    }
    const uint32_t part = build_component(nodes, &next, queue, adj, size, work, error);
    if (part == UINT32_MAX) {
      return false;
    }
    root = root == UINT32_MAX ? part : join_nodes(nodes, &next, root, part);
    offset += size;
  }
  decomposition->root = root;
  return true;
}

qsop_rankwidth_decomposition_t *rw_generate_exact(const qsop_instance_t *qsop, uint32_t limit,
                                                  uint64_t budget, uint64_t *refused_bytes,
                                                  const rw_exact_graph_t *graph,
                                                  qsop_work_budget_t *work, qsop_error_t *error) {
  const uint32_t n = qsop->nvars;
  const size_t words = qsop_bitset_words(n);
  const uint64_t nnodes = n == 0U ? 0U : 2ULL * n - 1U;
  if (nnodes > UINT32_MAX || (words != 0U && nnodes > SIZE_MAX / sizeof(uint64_t) / words)) {
    qsop_set_error(error, "rankwidth exact decomposition is too large");
    return NULL;
  }
  rw_exact_graph_t *owned = NULL;
  if (graph == NULL) {
    graph = owned = rw_exact_prepare(qsop, limit, budget, refused_bytes, NULL, work, error);
  }
  if (graph == NULL || !qsop_charge_work(work, 2ULL * n + 2ULL * qsop->nedges)) {
    rw_exact_graph_free(owned);
    return NULL;
  }
  qsop_rankwidth_decomposition_t *decomposition = calloc(1, sizeof(*decomposition));
  if (decomposition == NULL || n == 0U) {
    rw_exact_graph_free(owned);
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
    rw_exact_graph_free(owned);
    qsop_set_error(error, "out of memory allocating rankwidth exact nodes");
    qsop_rankwidth_decomposition_free(decomposition);
    return NULL;
  }
  const bool built = build_components(graph, decomposition, work, error);
  rw_exact_graph_free(owned);
  if (!built) {
    qsop_rankwidth_decomposition_free(decomposition);
    return NULL;
  }
  if (!qsop_charge_work(work, nnodes * (words + 1U))) {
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
