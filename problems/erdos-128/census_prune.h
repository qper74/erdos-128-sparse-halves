/* Included in TriangleRamsey 1.1 at its canonical expansion routine. */
#include <assert.h>
#include <stdint.h>

static unsigned long long examined[33], discarded[33];
static uint32_t sparse_neighbors[32];

static int can_remove(uint32_t kept, uint32_t candidates, int drops, int edges) {
    if (edges <= SPARSE_BUDGET) return 1;
    if (drops == 0 || __builtin_popcount(candidates) < drops) return 0;

    int histogram[33] = {0}, maximum = -1, vertex = -1;
    for (uint32_t rest = candidates; rest; rest &= rest-1) {
        int i = __builtin_ctz(rest);
        int degree = __builtin_popcount(sparse_neighbors[i] & kept);
        ++histogram[degree];
        if (degree > maximum) {
            maximum = degree;
            vertex = i;
        }
    }
    int lower = edges, left = drops;
    for (int d = maximum; d > 0 && left > 0; --d) {
        int used = histogram[d] < left ? histogram[d] : left;
        lower -= used*d;
        left -= used;
    }
    if (lower > SPARSE_BUDGET) return 0;

    uint32_t bit = UINT32_C(1) << vertex;
    return can_remove(kept ^ bit, candidates ^ bit, drops-1, edges-maximum)
        || can_remove(kept, candidates ^ bit, drops, edges);
}

static int contains_sparse_set(void) {
    ++examined[nv];
    if (nv < SPARSE_SIZE) return 0;
    assert(nv < 32);
    int twice_edges = 0;
    for (int v = 0; v < nv; ++v) {
        uint32_t neighbors = 0;
        for (int j = 0; j < current_graph.adj[v]; ++j) {
            neighbors |= UINT32_C(1) << current_graph.g[v][j];
        }
        sparse_neighbors[v] = neighbors;
        twice_edges += current_graph.adj[v];
    }
    uint32_t all = (UINT32_C(1) << nv)-1;
    int sparse = can_remove(all, all, nv-SPARSE_SIZE, twice_edges/2);
    discarded[nv] += sparse;
    return sparse;
}
