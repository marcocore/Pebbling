#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include "gfa.h"
#include "PCpebbling.h"

int main(int argc, char *argv[])
{
    if (argc != 2) {
        fprintf(stderr, "Usage: %s <graph.gfa>\n", argv[0]);
        return 1;
    }

    gfa_t *graph = gfa_read(argv[1]);
    if (graph == NULL) {
        fprintf(stderr, "Error: cannot load GFA file\n");
        return 1;
    }
    uint32_t n_vtx = gfa_n_vtx(graph);

    int32_t inf = (int32_t)n_vtx;

    int32_t *cov = malloc(n_vtx * sizeof(*cov));
    if (cov == NULL) {
        fprintf(stderr, "Memory allocation error\n");
        return 1;
    }

    int32_t *pos = calloc(n_vtx, sizeof(*pos));
    if (pos == NULL) {
        fprintf(stderr, "Memory allocation error\n");
        return 1;
    }

    /*
    PathCover *pc = getPathCover(graph);
    uint32_t k = pc->k;
    uint32_t *pc_idx = pc->idx;
    */

    uint32_t k = graph->n_walk;

    int32_t *f2r = malloc(n_vtx * sizeof(*f2r));
    if (f2r == NULL) {
        fprintf(stderr, "Memory allocation error\n");
        return 1;
    }

    size_t n_cells = (size_t)n_vtx * k;
    int32_t *u = malloc(n_cells * sizeof(*u));
    if (u == NULL) {
        fprintf(stderr, "Memory allocation error\n");
        return 1;
    }

    for (size_t i = 0; i < n_cells; i++)
        u[i] = (int32_t)n_vtx;

    for (uint32_t v = 0; v < n_vtx; v++) {
        cov[v] = -1;
    }


    
    for (uint32_t c = 0; c < k; c++) {
        const gfa_walk_t *w = &graph->walk[c]; // const gfa_walk_t *w = &graph->walk[pc_idx[c]];

        for (int32_t j = 0; j < w->n_v; j++) {
            uint32_t v = w->v[j];

            if (cov[v] == -1) {
                cov[v] = (int)c;
                pos[v] = j;
            }
        }
    }

    for (uint32_t c = 0; c < k; c++) {
        const gfa_walk_t *w = &graph->walk[c]; // const gfa_walk_t *w = &graph->walk[pc_idx[c]];
        first2reach(f2r, w, n_vtx);
        if (f2r == NULL) {
            fprintf(stderr, "Memory allocation error\n");
            return 1;
        }

        for (uint32_t  v = 0; v < n_vtx; v++) {

            uint32_t out_degree = gfa_arc_n(graph, v);
            if (out_degree >= 2) {
                u[(size_t)v * k + c] = getSecondSmallest(f2r, n_vtx);
            }  
        }
        free(f2r);
    }

    //doAlgo1WithOtherTest();

    gfa_destroy(graph);
    free(u);
    free(cov);
    free(pos);
    //free(pc);

    return 0;
}