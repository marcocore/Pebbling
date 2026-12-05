#include <stdint.h>
#include <stdlib.h>
#include "gfa.h"
#include "PCpebbling.h"

PCpebData *set_PCpebbling(char *gfa) {

    PCpebData *data = malloc(sizeof(*data));
    if (!data) {
        return NULL;
    }

    gfa_t *graph = gfa_read(gfa);
    if (!graph) {
        free(data);
        return NULL;
    }

    uint32_t n_vtx = gfa_n_vtx(graph);
    uint32_t k = graph->n_walk;

    int32_t *cov = malloc(n_vtx * sizeof(*cov));
    if (!cov) {
        gfa_destroy(graph);
        free(data);
        return NULL;
    }
    for (uint32_t v = 0; v < n_vtx; v++) {
        cov[v] = -1;
    }

    int32_t *pos = malloc(n_vtx * sizeof(*pos));
    if (!pos) {
        gfa_destroy(graph);
        free(data);
        free(cov);
        return NULL;
    }
    for (uint32_t v = 0; v < n_vtx; v++) {
        pos[v] = -1;
    }

    int32_t *f2r = malloc(n_vtx * sizeof(*f2r));
    if (!f2r) {
        gfa_destroy(graph);
        free(data);
        free(cov);
        free(pos);
        return NULL;
    }

    size_t n_cells = (size_t)n_vtx * k;
    int32_t *u = malloc(n_cells * sizeof(*u));
    if (!u) {
        gfa_destroy(graph);
        free(data);
        free(cov);
        free(pos);
        free(f2r);
        return NULL;
    }


    for (size_t i = 0; i < n_cells; i++)
        u[i] = (int32_t)n_vtx;


    for (uint32_t c = 0; c < k; c++) {
        const gfa_walk_t *w = &graph->walk[c];
        for (int32_t j = 0; j < w->n_v; j++) {
            uint32_t v = w->v[j];

            if (cov[v] == -1) {
                cov[v] = (int32_t)c;
                pos[v] = j;
            }
        }
    }

    data->graph = graph;
    data->cov = cov;
    data->pos = pos;
    data->u = u;
    data->k = k;

    set_u(data, f2r);

    free(f2r);

    return data;

}

void free_PCpebbling(PCpebData *data) {
    gfa_destroy(data->graph);
    free(data->cov);
    free(data->pos);
    free(data->u);
    free(data);
}

void set_u(PCpebData *data, int32_t *f2r) {

    if (!data || !f2r) {
        return;
    }

    gfa_t *graph = data->graph;
    uint32_t n_vtx = gfa_n_vtx(graph);
    uint32_t k = data->k;
    int32_t *u = data->u;

    for (uint32_t c = 0; c < k; c++) {
        const gfa_walk_t *w = &graph->walk[c];
        first2reach(f2r, w, n_vtx);
        
        for (uint32_t v = 0; v < n_vtx; v++) {

            uint32_t out_degree = gfa_arc_n(graph, v);
            if (out_degree >= 2) {
                u[(size_t)v * k + c] = getSecondSmallest(f2r, n_vtx);
            }  
        }
    }
}

void first2reach(int32_t *f2r, const gfa_walk_t *w, uint32_t n_vtx) {
    if (f2r == NULL || w == NULL)
        return;

    int32_t n_v = w->n_v;

    uint32_t *pos_c = malloc(n_vtx * sizeof(*pos_c));
    if (pos_c == NULL)
        return;
    for (uint32_t i = 0; i < n_vtx; i++) {
        pos_c[i] = n_vtx;
    }
    for (int32_t j = 0; j < n_v; j++) {
        uint32_t v = w->v[j];  
        pos_c[v] = j;
    }

}

int32_t getSecondSmallest(int32_t *f2r, uint32_t n_vtx) {
    int32_t min1 = f2r[0];
    int32_t min2 = f2r[1];

    if (min2 < min1) {
        int32_t temp = min1;
        min1 = min2;
        min2 = temp;
    }

    for (uint32_t i = 2; i < n_vtx; i++) {
        if (f2r[i] < min1) {
            min2 = min1;
            min1 = f2r[i];
        } else if (f2r[i] < min2) {
            min2 = f2r[i];
        }
    }

    return min2;
}