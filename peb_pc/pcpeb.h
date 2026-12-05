#ifndef PCPEB_H
#define PCPEB_H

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

PCpebData *pcpeb_init(char *gfa);
void pcpeb_set_u(PCpebData *data, int32_t *f2r);
void pcpeb_free(PCpebData *data);
void pcpeb_first2reach(int32_t *f2r, const gfa_walk_t *w, uint32_t n_vtx);
int32_t pcpeb_get_m2(const gfa_t *graph, uint32_t v, int32_t *f2r);

#endif