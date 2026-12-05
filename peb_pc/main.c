#include <stdio.h>
#include <stdlib.h>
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

    int *cov = malloc(n_vtx * sizeof(int));
    if (cov == NULL) {
        fprintf(stderr, "Memory allocation error\n");
        return 1;
    }

    int *pos = calloc(n_vtx, sizeof(int));
    if (pos == NULL) {
        fprintf(stderr, "Memory allocation error\n");
        return 1;
    }

    PathCover *pc = NULL; // replace with obtainPathCover(graph);

    int k = pc->k;
    int *pc_idx = pc->idx;

    int *u = malloc(n_vtx * k * sizeof(int));
    if (u == NULL) {
        fprintf(stderr, "Memory allocation error\n");
        return 1;
    }

    size_t n_cells = (size_t)n_vtx * (size_t)k;

    for (size_t i = 0; i < n_cells; i++)
        u[i] = n_vtx;

    for (size_t v = 0; v < n_vtx; v++) {
        cov[v] = -1;
    }


    int *f2r = malloc(n_vtx * sizeof(int));
    if (f2r == NULL) {
        fprintf(stderr, "Memory allocation error\n");
        return 1;
    }

    for (int c = 0; c < k; c++) {
        const gfa_walk_t *w = &graph->walk[pc_idx[c]];

        for (int j = 0; j < w->n_v; j++) {
            uint32_t v = w->v[j];

            if (cov[v] == -1) {
                cov[v] = c;
                pos[v] = j;
            }
        }
    }

    for (int c = 0; c < k; c++) {
        const gfa_walk_t *w = &graph->walk[pc_idx[c]];
        f2r = NULL; // replace with first2reach(w);

        for (int v = 0; v < n_vtx; v++) {

            uint32_t out_degree = gfa_arc_n(graph, v);
            if (out_degree >= 2) {
                u[v * k + c] = 0; // replace with obtainSecondSmallest(f);
            }  
        }
    }

    //doAlgo1WithOtherTest();

    gfa_destroy(graph);
    free(u);
    free(cov);
    free(pos);
    free(pc);

    return 0;
}