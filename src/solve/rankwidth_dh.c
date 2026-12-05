#include "../core/qsop_internal.h"
#include "rankwidth_internal.h"

#include <inttypes.h>
#include <stdlib.h>

typedef struct dh_step {
  uint32_t vertex;
  uint32_t anchor;
} dh_step_t;

typedef struct dh_arc {
  size_t reverse;
  uint32_t to;
} dh_arc_t;

typedef struct dh_bucket_link {
  uint32_t next;
  uint32_t *back;
} dh_bucket_link_t;

typedef struct dh_vertex {
  size_t first;
  uint64_t key;
  uint64_t open_hash;
  dh_bucket_link_t links[2];
  uint32_t degree;
  bool pending;
  bool seen;
} dh_vertex_t;

typedef struct dh_graph {
  dh_vertex_t *vertices;
  dh_arc_t *arcs;
  uint32_t (*buckets)[2];
  uint64_t *marked;
  uint32_t *pending;
  size_t pending_count;
  uint32_t n;
  qsop_work_budget_t *budget;
} dh_graph_t;

static uint64_t mix64(uint64_t v) {
  /* SplitMix64 finalizer. */
  v = (v ^ (v >> 30U)) * UINT64_C(0xbf58476d1ce4e5b9);
  v = (v ^ (v >> 27U)) * UINT64_C(0x94d049bb133111eb);
  return v ^ (v >> 31U);
}

static void build_adjacency(dh_graph_t *graph, const qsop_instance_t *qsop) {
  dh_vertex_t *vertices = graph->vertices;
  for (uint32_t e = 0; e < qsop->nedges; e++) {
    const uint32_t u = qsop->edge_u[e], v = qsop->edge_v[e];
    if (u != v) {
      vertices[u].degree++;
      vertices[v].degree++;
    }
  }

  size_t first = 0;
  for (uint32_t v = 0; v < graph->n; v++) {
    vertices[v].first = first;
    first += vertices[v].degree;
    vertices[v].degree = 0;
  }
  for (uint32_t e = 0; e < qsop->nedges; e++) {
    const uint32_t u = qsop->edge_u[e], v = qsop->edge_v[e];
    if (u == v) {
      continue;
    }
    const size_t a = vertices[u].first + vertices[u].degree++;
    const size_t b = vertices[v].first + vertices[v].degree++;
    graph->arcs[a] = (dh_arc_t){.to = v, .reverse = b};
    graph->arcs[b] = (dh_arc_t){.to = u, .reverse = a};
  }

  uint64_t seed = graph->n;
  /* Both rows keep the first occurrence of each edge, so its reverse arc survives too. */
  for (uint32_t v = 0; v < graph->n; v++) {
    dh_vertex_t *vertex = &vertices[v];
    const size_t end = vertex->first + vertex->degree;
    size_t next = vertex->first;
    uint64_t row_hash = 0;
    for (size_t i = vertex->first; i < end; i++) {
      const dh_arc_t arc = graph->arcs[i];
      if (qsop_bitset_get(graph->marked, arc.to)) {
        continue;
      }
      qsop_bitset_set(graph->marked, arc.to);
      graph->arcs[next] = arc;
      graph->arcs[arc.reverse].reverse = next++;
      /* Mix each undirected edge once, independent of input order. */
      if (v < arc.to) {
        row_hash += mix64((uint64_t)v << 32U | arc.to);
      }
    }
    seed = mix64(seed + row_hash);
    vertex->degree = (uint32_t)(next - vertex->first);
    for (size_t i = vertex->first; i < next; i++) {
      qsop_bitset_clear(graph->marked, graph->arcs[i].to);
    }
  }
  for (uint32_t v = 0; v < graph->n; v++) {
    vertices[v].key = mix64(seed + v + 1U);
  }
  for (uint32_t v = 0; v < graph->n; v++) {
    dh_vertex_t *vertex = &vertices[v];
    for (size_t i = vertex->first; i < vertex->first + vertex->degree; i++) {
      vertex->open_hash ^= vertices[graph->arcs[i].to].key;
    }
  }
}

static uint64_t neighborhood_hash(const dh_vertex_t *vertex, unsigned closed) {
  return vertex->open_hash ^ (closed ? vertex->key : 0U);
}

static void insert_buckets(dh_graph_t *graph, uint32_t v) {
  dh_vertex_t *vertex = &graph->vertices[v];
  for (unsigned closed = 0; closed < 2; closed++) {
    const uint64_t hash = neighborhood_hash(vertex, closed);
    uint32_t *head = &graph->buckets[hash % graph->n][closed];
    dh_bucket_link_t *link = &vertex->links[closed];
    link->next = *head;
    link->back = head;
    if (*head != 0) {
      graph->vertices[*head - 1U].links[closed].back = &link->next;
    }
    *head = v + 1U;
  }
}

static void remove_buckets(dh_graph_t *graph, uint32_t v) {
  for (unsigned closed = 0; closed < 2; closed++) {
    dh_bucket_link_t *link = &graph->vertices[v].links[closed];
    *link->back = link->next;
    if (link->next != 0) {
      graph->vertices[link->next - 1U].links[closed].back = link->back;
    }
  }
}

static bool are_twins(const dh_graph_t *graph, uint32_t u, uint32_t v, bool adjacent) {
  const dh_vertex_t *a = &graph->vertices[u], *b = &graph->vertices[v];
  if (a->degree != b->degree) {
    return false;
  }
  if (!qsop_charge_work(graph->budget, 3ULL * a->degree)) {
    return false;
  }
  for (size_t i = a->first; i < a->first + a->degree; i++) {
    qsop_bitset_set(graph->marked, graph->arcs[i].to);
  }
  bool match = qsop_bitset_get(graph->marked, v) == adjacent;
  /* The degrees agree, so containment suffices after skipping the mutual edge. */
  for (size_t i = b->first; match && i < b->first + b->degree; i++) {
    const uint32_t w = graph->arcs[i].to;
    match = w == u || qsop_bitset_get(graph->marked, w);
  }
  for (size_t i = a->first; i < a->first + a->degree; i++) {
    qsop_bitset_clear(graph->marked, graph->arcs[i].to);
  }
  return match;
}

static uint32_t find_anchor(const dh_graph_t *graph, uint32_t v) {
  const dh_vertex_t *vertex = &graph->vertices[v];
  if (vertex->degree == 1) {
    return graph->arcs[vertex->first].to;
  }
  /* Each bucket preserves reverse insertion order, including for all exact twins. */
  for (unsigned closed = 0; closed < 2; closed++) {
    const uint64_t hash = neighborhood_hash(vertex, closed);
    uint32_t entry = graph->buckets[hash % graph->n][closed];
    while (entry != 0 && qsop_charge_work(graph->budget, 1U)) {
      const uint32_t u = entry - 1U;
      const dh_vertex_t *other = &graph->vertices[u];
      if (u != v && neighborhood_hash(other, closed) == hash &&
          are_twins(graph, v, u, closed != 0U)) {
        return u;
      }
      entry = other->links[closed].next;
    }
  }
  return UINT32_MAX;
}

static void schedule(dh_graph_t *graph, uint32_t v) {
  dh_vertex_t *vertex = &graph->vertices[v];
  if (vertex->pending) {
    return;
  }
  vertex->pending = true;

  size_t i = graph->pending_count++;
  while (i > 0) {
    const size_t parent = (i - 1U) / 2U;
    if (graph->pending[parent] <= v) {
      break;
    }
    graph->pending[i] = graph->pending[parent];
    i = parent;
  }
  graph->pending[i] = v;
}

static uint32_t pop_pending(dh_graph_t *graph) {
  const uint32_t v = graph->pending[0];
  const size_t count = --graph->pending_count;
  const uint32_t last = graph->pending[count];
  size_t i = 0;
  while (i < count / 2U) {
    size_t child = 2U * i + 1U;
    if (child + 1U < count && graph->pending[child + 1U] < graph->pending[child]) {
      child++;
    }
    if (last <= graph->pending[child]) {
      break;
    }
    graph->pending[i] = graph->pending[child];
    i = child;
  }
  graph->pending[i] = last;
  graph->vertices[v].pending = false;
  return v;
}

static uint32_t collect_component(dh_graph_t *graph, uint32_t seed, dh_step_t *steps) {
  uint32_t count = 1;
  steps[0].vertex = seed;
  graph->vertices[seed].seen = true;
  for (uint32_t i = 0; i < count; i++) {
    const uint32_t v = steps[i].vertex;
    const dh_vertex_t *vertex = &graph->vertices[v];
    insert_buckets(graph, v);
    schedule(graph, v);
    for (size_t j = vertex->first; j < vertex->first + vertex->degree; j++) {
      const uint32_t u = graph->arcs[j].to;
      if (!graph->vertices[u].seen) {
        graph->vertices[u].seen = true;
        steps[count++].vertex = u;
      }
    }
  }
  return count;
}

static void remove_vertex(dh_graph_t *graph, uint32_t v) {
  const dh_vertex_t *vertex = &graph->vertices[v];
  remove_buckets(graph, v);
  for (size_t i = vertex->first; i < vertex->first + vertex->degree; i++) {
    const dh_arc_t arc = graph->arcs[i];
    dh_vertex_t *neighbor = &graph->vertices[arc.to];
    remove_buckets(graph, arc.to);

    /* Swap-delete the reverse arc to keep the live part of the row packed. */
    const size_t last = neighbor->first + --neighbor->degree;
    if (arc.reverse != last) {
      graph->arcs[arc.reverse] = graph->arcs[last];
      graph->arcs[graph->arcs[last].reverse].reverse = arc.reverse;
    }

    neighbor->open_hash ^= vertex->key;
    insert_buckets(graph, arc.to);
    /* A new pruning step must involve a vertex whose neighborhood changed. */
    schedule(graph, arc.to);
  }
}

static uint32_t subtree_leaves(const uint32_t *leaves, uint32_t n, uint32_t node) {
  return node < n ? 1U : leaves[node - n];
}

static void reroot_at_centroid(qsop_rankwidth_decomposition_t *decomposition, uint32_t root) {
  const uint32_t n = decomposition->nvars;
  rw_node_t *nodes = decomposition->nodes;
  /* The postorder buffer can hold both the sizes and a traversal of the joins. */
  uint32_t *leaves = decomposition->postorder;
  uint32_t *joins = leaves + n - 1U;
  uint32_t len = 1U;
  joins[0] = root;
  for (uint32_t i = 0; i < len; i++) {
    const rw_node_t *join = &nodes[joins[i]];
    if (join->left >= n) {
      joins[len++] = join->left;
    }
    if (join->right >= n) {
      joins[len++] = join->right;
    }
  }
  while (len > 0) {
    const uint32_t join = joins[--len];
    leaves[join - n] =
        subtree_leaves(leaves, n, nodes[join].left) + subtree_leaves(leaves, n, nodes[join].right);
  }

  /* Slide the root toward the largest branch while the smaller side grows. */
  rw_node_t *top = &nodes[root];
  for (;;) {
    const uint32_t left = subtree_leaves(leaves, n, top->left);
    const uint32_t right = subtree_leaves(leaves, n, top->right);
    if (left == right) {
      return;
    }
    const bool left_heavier = left > right;
    const uint32_t heavy = left_heavier ? top->left : top->right;
    const uint32_t light = left_heavier ? top->right : top->left;
    const uint32_t light_size = left_heavier ? right : left;
    rw_node_t *join = &nodes[heavy];
    const uint32_t a = subtree_leaves(leaves, n, join->left);
    const uint32_t b = subtree_leaves(leaves, n, join->right);
    const uint32_t next_size = a >= b ? a : b;
    if (next_size <= light_size) {
      return;
    }
    uint32_t *next = a >= b ? &join->left : &join->right;
    top->left = *next;
    top->right = heavy;
    *next = light;
    leaves[heavy - n] = n - next_size;
  }
}

bool rw_build_dh(const qsop_instance_t *qsop, qsop_rankwidth_decomposition_t *decomposition,
                 qsop_work_budget_t *budget, qsop_error_t *error) {
  const uint32_t n = decomposition->nvars;
  if (!qsop_charge_work(budget, 24ULL * n + 14ULL * qsop->nedges)) {
    return false;
  }
  dh_graph_t graph = {
      .vertices = calloc(n, sizeof(*graph.vertices)),
      .arcs = calloc(qsop->nedges == 0 ? 1U : qsop->nedges, 2U * sizeof(*graph.arcs)),
      .buckets = calloc(n, sizeof(*graph.buckets)),
      .marked = calloc(decomposition->words, sizeof(*graph.marked)),
      .pending = calloc(n, sizeof(*graph.pending)),
      .n = n,
      .budget = budget,
  };
  dh_step_t *steps = calloc(n, sizeof(*steps));
  uint32_t **leaf_link = calloc(n, sizeof(*leaf_link));
  bool ok = false;
  if (graph.vertices == NULL || graph.arcs == NULL || graph.buckets == NULL ||
      graph.marked == NULL || graph.pending == NULL || steps == NULL || leaf_link == NULL) {
    qsop_delegate_refuse(error, "out of memory while building dh rankwidth decomposition");
    goto done;
  }
  build_adjacency(&graph, qsop);

  rw_node_t *nodes = decomposition->nodes;
  uint32_t next_join = n;
  uint32_t *roots = decomposition->postorder;
  uint32_t nroots = 0U;
  for (uint32_t seed = 0; seed < n; seed++) {
    if (graph.vertices[seed].seen) {
      continue;
    }
    graph.pending_count = 0;
    const uint32_t count = collect_component(&graph, seed, steps);
    uint32_t remaining = count;
    uint32_t root = seed;
    /* Check pending vertices in ID order. */
    while (remaining > 1U && graph.pending_count != 0) {
      if (!qsop_charge_work(budget, 1U)) {
        goto done;
      }
      const uint32_t vertex = pop_pending(&graph);
      const uint32_t anchor = find_anchor(&graph, vertex);
      if (anchor != UINT32_MAX) {
        remove_vertex(&graph, vertex);
        steps[--remaining] = (dh_step_t){.vertex = vertex, .anchor = anchor};
        root = anchor;
      }
    }
    if (remaining > 1U) {
      qsop_set_error(error,
                     "dh generator requires a distance-hereditary graph. "
                     "%" PRIu32 " vertices remain after pruning the component",
                     remaining);
      goto done;
    }

    remove_buckets(&graph, root);
    leaf_link[root] = &root;
    /* Each reversed step subdivides the edge to the anchor leaf. */
    for (uint32_t i = 1; i < count; i++) {
      const uint32_t vertex = steps[i].vertex;
      const uint32_t anchor = steps[i].anchor;
      const uint32_t join = next_join++;
      nodes[join] = (rw_node_t){.kind = RW_NODE_JOIN, .left = anchor, .right = vertex};
      *leaf_link[anchor] = join;
      leaf_link[anchor] = &nodes[join].left;
      leaf_link[vertex] = &nodes[join].right;
    }
    roots[nroots++] = root;
  }
  decomposition->root = rw_join_component_roots(nodes, roots, nroots, &next_join);
  if (nroots == 1U) {
    reroot_at_centroid(decomposition, decomposition->root);
  }
  ok = true;

done:
  free(leaf_link);
  free(steps);
  free(graph.pending);
  free(graph.marked);
  free(graph.buckets);
  free(graph.arcs);
  free(graph.vertices);
  return ok;
}
