#ifndef PCPEB_H
#define PCPEB_H

#include <stdint.h>
#include <stdlib.h>
#include "gfa.h"

/*
*   v1 assumption:
*   - GFA is topologically ordered and well-formed
*   - Every link in the GFA is covered by at least one walk
*   - No deleted links
*   - Walks only step into '+' vertices
*/



typedef struct {
    uint32_t *idx; // array degli indici nel gfa dei walk di C
    uint32_t k; // dimensione path cover
} PathCover;

typedef struct {
    uint32_t *edges;
    size_t n;
} Guardian;

typedef struct {
    gfa_t *graph;
    uint32_t *cov;
    uint32_t *pos;
    uint32_t *u;
    uint32_t k;
    Guardian *pebbling;
} PCpebData;

PCpebData *pcpeb_init(const char *gfa);
void pcpeb_set_u(PCpebData *data, uint32_t *f2r);
void pcpeb_free(PCpebData *data);
void pcpeb_first2reach(const gfa_t *graph, uint32_t *f2r, const gfa_walk_t *w, uint32_t n_vtx);
uint32_t pcpeb_get_m2(const gfa_t *graph, uint32_t *f2r, uint32_t v);
void pcpeb_msp(PCpebData *data);

#endif