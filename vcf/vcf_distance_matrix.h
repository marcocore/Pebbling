#ifndef VCF_distance_matrix_H
#define VCF_distance_matrix_H

#include <stdint.h>
#include <stdbool.h>
#include <htslib/synced_bcf_reader.h>

typedef enum {
    GT_MATCH,
    GT_MISMATCH,
    GT_UNKNOWN,
    GT_DIFF_PLOIDY 
} GtComparisonResult;

typedef struct {
    int *allele_counts;
    int ploidy;
    int missing_count;
} GenotypeInfo;

typedef struct {
    double *score;
    double *compared;
    int n_samples;
    char **samples;
} VcfDistanceMatrix;

// Main function
VcfDistanceMatrix *get_vcf_distance_matrix(const char *fn, char *regions);

// Genotype functions
GtComparisonResult gt_cmp(const GenotypeInfo *gt_i, const GenotypeInfo *gt_j, int n_allele);
GenotypeInfo *get_genotype_info(const int32_t *gt, int max_ploidy, int n_allele);
void free_genotype_info(GenotypeInfo *gt_info);

// Matrix functions
VcfDistanceMatrix *init_vcf_distance_matrix(const bcf_hdr_t *hdr);
void free_vcf_distance_matrix(VcfDistanceMatrix *distance_matrix);
int save_vcf_distance_matrix_tsv(const char *fn1, const char *fn2, VcfDistanceMatrix *distance_matrix);

// Others
char *format_regions(char *list[], int start_idx, int n);
bcf_srs_t *set_reader_for_vcf_distance_matrix(const char *fn, const char *regions);

#endif 
