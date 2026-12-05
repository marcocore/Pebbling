#ifndef PCPEBBLING_H
#define PCPEBBLING_H

typedef struct {
    uint32_t *idx; // array degli indici nel gfa dei walk di C
    uint32_t k; // dimensione path cover
} PathCover;

typedef struct {
    gfa_t *graph;
    int32_t *cov;
    int32_t *pos;
    int32_t *u;
    uint32_t k;
} PCpebData;

PCpebData *set_PCpebbling(char *gfa);
void set_u(PCpebData *data, int32_t *f2r);
void free_PCpebbling(PCpebData *data);
void first2reach(int32_t *f2r, const gfa_walk_t *w, uint32_t n_vtx);
int32_t getSecondSmallest(int32_t *f2r, uint32_t n_vtx);

#endif