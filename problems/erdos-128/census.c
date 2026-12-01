/* Read graph6 or triangleramsey multicode and measure sparsest halves exactly. */
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { MAX_ORDER = 19 };

struct result {
    uint64_t count;
    int maximum[2];
    uint32_t witness[2][MAX_ORDER];
};

static _Noreturn void fail(const char *message) {
    fprintf(stderr, "%s\n", message);
    exit(EXIT_FAILURE);
}

static int popcount(uint32_t set) {
    return __builtin_popcount(set);
}

static int least_vertex(uint32_t set) {
    return __builtin_ctz(set);
}

static int read_multicode(uint32_t *adjacency) {
    int order = getchar();

    if (order == EOF) {
        if (ferror(stdin)) fail("Input error");
        return 0;
    }
    if (order < 3 || order > MAX_ORDER) fail("Order outside 3..19");

    for (int v = 0; v < order - 1; ++v) {
        int u;
        while ((u = getchar()) != 0) {
            if (u < v + 2 || u > order) fail("Invalid multicode neighbor");
            uint32_t bit = UINT32_C(1) << (u - 1);
            if (adjacency[v] & bit) fail("Duplicate multicode neighbor");
            adjacency[v] |= bit;
            adjacency[u - 1] |= UINT32_C(1) << v;
        }
    }
    return order;
}

static int read_graph6(uint32_t *adjacency) {
    char line[64];
    if (fgets(line, sizeof(line), stdin) == NULL) {
        if (ferror(stdin)) fail("Input error");
        return 0;
    }
    size_t length = strcspn(line, "\r\n");
    int order = line[0] - 63;
    if (order < 3 || order > MAX_ORDER) fail("Order outside 3..19");
    int edge_slots = order * (order - 1) / 2;
    if (length != (size_t)(1 + (edge_slots + 5) / 6)) fail("Invalid graph6 length");
    for (size_t i = 1; i < length; ++i) {
        if (line[i] < 63 || line[i] > 126) fail("Invalid graph6 character");
    }

    int index = 0;
    for (int v = 1; v < order; ++v) {
        for (int u = 0; u < v; ++u, ++index) {
            int symbol = line[1 + index / 6] - 63;
            if (symbol & (1 << (5 - index % 6))) {
                adjacency[u] |= UINT32_C(1) << v;
                adjacency[v] |= UINT32_C(1) << u;
            }
        }
    }
    return order;
}

static void check_maximal_triangle_free(const uint32_t *adjacency, int order) {
    for (int u = 0; u < order; ++u) {
        for (int v = u + 1; v < order; ++v) {
            int edge = !!(adjacency[u] & (UINT32_C(1) << v));
            int common_neighbor = !!(adjacency[u] & adjacency[v]);
            if (edge == common_neighbor) fail("Input graph is not maximal triangle-free");
        }
    }
}

/* Explore combinations in increasing vertex order up to the edge budget. */
static int has_sparse_set(const uint32_t *adjacency, uint32_t chosen,
                          uint32_t candidates, int remaining, int budget) {
    if (remaining == 0) return 1;

    while (popcount(candidates) >= remaining) {
        int v = least_vertex(candidates);
        uint32_t bit = UINT32_C(1) << v;
        candidates ^= bit;
        int cost = popcount(adjacency[v] & chosen);
        if (cost <= budget &&
            has_sparse_set(adjacency, chosen | bit, candidates, remaining - 1,
                           budget - cost)) {
            return 1;
        }
    }
    return 0;
}

static void record_bound(struct result *result, const uint32_t *adjacency,
                         int order, int parity) {
    int size = (order + parity) / 2;
    int maximum = result->maximum[parity];
    uint32_t vertices = (UINT32_C(1) << order) - 1;

    while (!has_sparse_set(adjacency, 0, vertices, size, maximum)) {
        ++maximum;
    }
    if (result->count == 1 || maximum > result->maximum[parity]) {
        result->maximum[parity] = maximum;
        for (int v = 0; v < order; ++v) {
            result->witness[parity][v] = adjacency[v];
        }
    }
}

static void print_witness(const struct result *result, int order, int parity) {
    printf("witness %d %s", order, parity ? "ceil" : "floor");
    for (int u = 0; u < order; ++u) {
        for (int v = u + 1; v < order; ++v) {
            if (result->witness[parity][u] & (UINT32_C(1) << v)) {
                printf(" %d-%d", u, v);
            }
        }
    }
    putchar('\n');
}

int main(int argc, char **argv) {
    struct result results[MAX_ORDER + 1] = {0};
    if (argc != 2) fail("Usage: census graph6|multicode < input");
    int (*read_graph)(uint32_t *);
    if (strcmp(argv[1], "graph6") == 0) {
        read_graph = read_graph6;
    } else if (strcmp(argv[1], "multicode") == 0) {
        read_graph = read_multicode;
    } else {
        fail("Usage: census graph6|multicode < input");
    }

    for (;;) {
        uint32_t adjacency[MAX_ORDER] = {0};
        int order = read_graph(adjacency);
        if (order == 0) break;

        check_maximal_triangle_free(adjacency, order);
        struct result *result = &results[order];
        ++result->count;
        record_bound(result, adjacency, order, 0);
        if (order % 2) record_bound(result, adjacency, order, 1);
    }

    puts("order maximal_triangle_free floor_max ceil_max");
    for (int order = 3; order <= MAX_ORDER; ++order) {
        const struct result *result = &results[order];
        if (result->count == 0) continue;
        int ceil_parity = order % 2;
        printf("%d %" PRIu64 " %d %d\n", order, result->count, result->maximum[0],
               result->maximum[ceil_parity]);
        print_witness(result, order, 0);
        if (ceil_parity) print_witness(result, order, 1);
    }
}
