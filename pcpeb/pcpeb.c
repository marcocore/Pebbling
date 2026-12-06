#include <stdint.h>
#include <stdlib.h>
#include "gfa.h"
#include "pcpeb.h"

static const uint32_t inf = UINT32_MAX;

PCpebData *pcpeb_init(const char *gfa) {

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

    if (k == 0) {
        gfa_destroy(graph);
        free(data);
        return NULL;
    }

    uint32_t *cov = malloc(n_vtx * sizeof(*cov));
    if (!cov) {
        gfa_destroy(graph);
        free(data);
        return NULL;
    }
    for (uint32_t v = 0; v < n_vtx; v++) {
        cov[v] = inf;
    }

    uint32_t *pos = malloc(n_vtx * sizeof(*pos));
    if (!pos) {
        gfa_destroy(graph);
        free(data);
        free(cov);
        return NULL;
    }
    for (uint32_t v = 0; v < n_vtx; v++) {
        pos[v] = inf;
    }

    uint32_t *f2r = malloc(n_vtx * sizeof(*f2r));
    if (!f2r) {
        gfa_destroy(graph);
        free(data);
        free(cov);
        free(pos);
        return NULL;
    }

    size_t n_cells = (size_t)n_vtx * k;
    uint32_t *u = malloc(n_cells * sizeof(*u));
    if (!u) {
        gfa_destroy(graph);
        free(data);
        free(cov);
        free(pos);
        free(f2r);
        return NULL;
    }


    for (size_t i = 0; i < n_cells; i++)
        u[i] = inf;

    for (uint32_t c = 0; c < k; c++) {
        const gfa_walk_t *w = &graph->walk[c];
        uint32_t n_v = (uint32_t)w->n_v;
        for (uint32_t j = 0; j < n_v; j++) {
            uint32_t v = w->v[j];

            if (cov[v] == inf) {
                cov[v] = c;
                pos[v] = j;
            }
        }
    }

    data->graph = graph;
    data->cov = cov;
    data->pos = pos;
    data->u = u;
    data->k = k;

    pcpeb_set_u(data, f2r);

    free(f2r);

    return data;

}

void pcpeb_free(PCpebData *data) {
    gfa_destroy(data->graph);
    free(data->cov);
    free(data->pos);
    free(data->u);
    free(data);
}

void pcpeb_set_u(PCpebData *data, uint32_t *f2r) {

    if (!data || !f2r) {
        return;
    }

    gfa_t *graph = data->graph;
    uint32_t n_vtx = gfa_n_vtx(graph);
    uint32_t k = data->k;
    uint32_t *u = data->u;

    for (uint32_t c = 0; c < k; c++) {
        const gfa_walk_t *w = &graph->walk[c];
        pcpeb_first2reach(graph, f2r, w, n_vtx);
        
        for (uint32_t v = 0; v < n_vtx; v++) {

            uint32_t out_degree = gfa_arc_n(graph, v);
            if (out_degree >= 2) {
                u[(size_t)v * k + c] = pcpeb_get_m2(graph, f2r, v);
            }  
        }
    }
}

void pcpeb_first2reach(const gfa_t *graph, uint32_t *f2r, const gfa_walk_t *w, uint32_t n_vtx) {
    if (f2r == NULL || w == NULL)
        return;

    for (uint32_t v = 0; v < n_vtx; v++)
        f2r[v] = inf;

    uint32_t n_v = (uint32_t)w->n_v;
    for (uint32_t j = 0; j < n_v; j++) {
        uint32_t v = w->v[j];  
        f2r[v] = j;
    }

    for (uint32_t v = n_vtx; v-- > 0; ) {
        if (f2r[v] != inf)
            continue;

        uint32_t best = inf;
        const gfa_arc_t *a = gfa_arc_a(graph, v);
        uint32_t out_degree = gfa_arc_n(graph, v);

        for (uint32_t t = 0; t < out_degree; t++) {
            if (a[t].del)
                continue;
            uint32_t fz = f2r[a[t].w];
            if (fz < best)
                best = fz;
        }

        f2r[v] = best;
    }
}

uint32_t pcpeb_get_m2(const gfa_t *graph, uint32_t *f2r, uint32_t v) {
    uint32_t m1 = inf, m2 = inf;
    const gfa_arc_t *a = gfa_arc_a(graph, v);
    uint32_t out_degree = gfa_arc_n(graph, v);

    for (uint32_t t = 0; t < out_degree; t++) {
        if (a[t].del)
            continue;

        uint32_t fz = f2r[a[t].w];
        if (fz < m1) {
            m2 = m1;
            m1 = fz;
        }
        else if (fz < m2) {
            m2 = fz;
        }
    }

    return m2;
}