#include <stdint.h>
#include "gfa.h"

void first2reach(int32_t *f2r, const gfa_walk_t *w, uint32_t n_vtx) {
    if (f2r == NULL || w == NULL)
        return;

    for (uint32_t i = 0; i < n_vtx; i++) {
        f2r[i] = n_vtx;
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