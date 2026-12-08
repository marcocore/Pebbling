#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include "vcf_pairwise_matrices.h"

int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr, "Usage: %s <file_in.vcf.gz> <dist_matrix_out.txt> <sim_matrix_out.txt> <chr1> [chr2 chr3 ...]\n", argv[0]);
        return 1;
    }

    char *fn_in = argv[1];
    char *fn_out1= argv[2];
    char *fn_out2= argv[3];

    char *regions = format_regions(argv, 4, argc);
    if (!regions)
        return 1;

    PairwiseMatrices *pairwise_matrices = easy_get_vcf_pairwise_matrices(fn_in, regions, true);
    if (!pairwise_matrices) {
        free(regions);
        return 1;
    }

    int saved = save_pairwise_matrices_tsv(fn_out1, fn_out2, pairwise_matrices);

    free_pairwise_matrices(pairwise_matrices);
    free(regions);
    
    if(saved)
        return 1;

    return 0;
}