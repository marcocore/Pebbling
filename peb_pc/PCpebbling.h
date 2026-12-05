
typedef struct {
    uint32_t *idx; // array degli indici nel gfa dei walk di C
    uint32_t k; // dimensione path cover
} PathCover;

void *first2reach(int32_t *f2r, const gfa_walk_t *w, uint32_t n_vtx);
int32_t getSecondSmallest(int32_t *f2r, uint32_t n_vtx);