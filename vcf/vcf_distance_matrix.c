#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <htslib/synced_bcf_reader.h>
#include "vcf_distance_matrix.h"

// Helper functions declaration
static VcfDistanceMatrix *open_vcf_distance_matrix(const char *fn, char *regions, bcf_srs_t **sr_out, bcf_hdr_t **hdr_out);
static int write_matrix_tsv(const char *fn, const double *mtx, size_t n, char **samples);



// Main function
VcfDistanceMatrix *get_vcf_distance_matrix(const char *fn, char *regions) {
    bcf_srs_t *sr;
    bcf_hdr_t *hdr;
    VcfDistanceMatrix *dist_mtx = open_vcf_distance_matrix(fn, regions, &sr, &hdr);
    if(!dist_mtx)
        return NULL;

    int32_t *gt_arr = NULL;
    int ngt_arr = 0;
    size_t n = (size_t)dist_mtx->n_samples;

    GenotypeInfo **gt_info = malloc(n * sizeof(*gt_info));
    if (!gt_info) {
        free_vcf_distance_matrix(dist_mtx);
        bcf_sr_destroy(sr);
        return NULL;
    }

    while (bcf_sr_next_line(sr)) {
        bcf1_t *rec = bcf_sr_get_line(sr, 0);
        if (!rec) {
            free(gt_arr);
            free_vcf_distance_matrix(dist_mtx);
            bcf_sr_destroy(sr);
            free(gt_info);
            return NULL;
        }

        int ngt = bcf_get_genotypes(hdr, rec, &gt_arr, &ngt_arr);
        if (ngt <= 0) {
            continue;
        }

        if (ngt % n != 0) {
            free(gt_arr);
            free_vcf_distance_matrix(dist_mtx);
            bcf_sr_destroy(sr);
            free(gt_info);
            return NULL;
        }

        int max_ploidy = ngt / n;
        int n_allele = rec->n_allele;

        for (size_t k = 0; k < n; k++) {
            int32_t *gt_k = gt_arr + k * max_ploidy;
            gt_info[k] = get_genotype_info(gt_k, max_ploidy, n_allele);

            if (!gt_info[k]) {
                for (size_t j = 0; j < k; j++) {
                    free_genotype_info(gt_info[j]);
                }
                free_vcf_distance_matrix(dist_mtx);
                bcf_sr_destroy(sr);
                free(gt_info);
                free(gt_arr);
                return NULL;
            }
        }

        for (size_t i = 0; i < n; i++) {
            double *score_row = dist_mtx->score + i * n;
            double *compared_row = dist_mtx->compared + i * n;

            for (size_t j = i + 1; j < n; j++) {
                switch(gt_cmp(gt_info[i], gt_info[j], n_allele)) {
                    case GT_MISMATCH: {
                        score_row[j]++;
                        compared_row[j]++;  
                    }
                    break;                        
                    case GT_MATCH:
                        compared_row[j]++;                      
                    break;
                    case GT_UNKNOWN:
                        break;
                    break;                        
                    case GT_DIFF_PLOIDY:
                        break;                     
                    break;
                }                    
            }
        }  

        for (size_t k=0; k < n; k++) {
            free_genotype_info(gt_info[k]);
            gt_info[k] = NULL;
        }
    }

    if (sr->errnum != 0) {
        free(gt_arr);
        free_vcf_distance_matrix(dist_mtx);
        bcf_sr_destroy(sr);
        free(gt_info);
        return NULL;
    }

    for (size_t i = 0; i < n; i++) {
        double *score_row = dist_mtx->score + i * n;
        double *compared_row = dist_mtx->compared + i * n;

        for (size_t j = i + 1; j < n; j++) {
            dist_mtx->score[j * n + i] = score_row[j];
            dist_mtx->compared[j * n + i] = compared_row[j];
        }
    }

    bcf_sr_destroy(sr);
    free(gt_arr); 
    free(gt_info);

    return dist_mtx;
}



// Genotype functions

GtComparisonResult gt_cmp(const GenotypeInfo *gt_i, const GenotypeInfo *gt_j, int n_allele) {

    if (!gt_i || !gt_j || n_allele <= 0 || !gt_i->allele_counts || !gt_j->allele_counts || gt_i->ploidy <= 0 || gt_j->ploidy <= 0)
        return GT_UNKNOWN;

    if (gt_i->ploidy != gt_j->ploidy)
        return GT_DIFF_PLOIDY;

    int required = 0;

    for (int k = 0; k < n_allele; k++) {
        int a1 = gt_i->allele_counts[k];
        int a2 = gt_j->allele_counts[k];

        if (a1 < 0 || a2 < 0)
            return GT_UNKNOWN;

        required += (a1 > a2) ? a1 : a2;
    }

    if (required > gt_i->ploidy)
        return GT_MISMATCH;

    if (gt_i->missing_count > 0 || gt_j->missing_count > 0) {
        return GT_UNKNOWN;
    }

    return GT_MATCH; 
}

GenotypeInfo *get_genotype_info(const int32_t *gt, int max_ploidy, int n_allele) {
    if (!gt || max_ploidy <= 0 || n_allele <= 0)
        return NULL;

    GenotypeInfo *gt_info = malloc(sizeof(*gt_info));
    if (!gt_info)
        return NULL;

    int *allele_counts = calloc((size_t)n_allele, sizeof(int));

    if (!allele_counts) {
        free(gt_info);
        return NULL;
    }

    int missing_count = 0;
    int ploidy = 0;

    for (int k = 0; k < max_ploidy; k++) {

        if (gt[k] == bcf_int32_vector_end)
            break;

        ploidy++;

        if (bcf_gt_is_missing(gt[k])) {
            missing_count++;
            continue;
        }

        int allele = bcf_gt_allele(gt[k]);

        if (allele < 0 || allele >= n_allele) {
            free(allele_counts);
            free(gt_info);
            return NULL;
        }

        allele_counts[allele]++;
    }

    gt_info->allele_counts = allele_counts;
    gt_info->missing_count = missing_count;
    gt_info->ploidy = ploidy;

    return gt_info;
}

void free_genotype_info(GenotypeInfo *gt_info) {
    if (!gt_info)
        return;
    free(gt_info->allele_counts);
    free(gt_info);
}



// Matrix functions

VcfDistanceMatrix *init_vcf_distance_matrix(const bcf_hdr_t *hdr) {
    if (!hdr || !hdr->samples)
        return NULL;

    int n_samples = bcf_hdr_nsamples(hdr);
    if (n_samples <=0)
        return NULL;

    size_t n = (size_t)n_samples;

    double *score = calloc(n * n, sizeof(double));
    if (!score) {
        return NULL;
    }

    double *compared = calloc(n * n, sizeof(double));
    if (!compared) {
        free(score);
        return NULL;
    }

    VcfDistanceMatrix *dist_mtx = malloc(sizeof(VcfDistanceMatrix));
    if (!dist_mtx) {
        free(score);
        free(compared);
        return NULL;
    }

    char **samples = malloc(n * sizeof(char *));
    if(!samples) {
        free(score);
        free(compared);
        free(dist_mtx);
        return NULL;
    }

    for (size_t i = 0; i < n; i++) {
        samples[i] = strdup(hdr->samples[i]);
        if (!samples[i]) {
            for (size_t j = 0; j < i; j++)
                free(samples[j]);
            free(score);
            free(compared);
            free(dist_mtx);
            free(samples);
            return NULL;
        }
    }

    dist_mtx->score = score;
    dist_mtx->compared = compared;
    dist_mtx->n_samples = n_samples;
    dist_mtx->samples = samples;

    return dist_mtx;
}

void free_vcf_distance_matrix(VcfDistanceMatrix *dist_mtx) {  
    if (!dist_mtx)
        return;

    free(dist_mtx->score);
    free(dist_mtx->compared);

    size_t n = dist_mtx->n_samples;

    if (dist_mtx->samples) {
        for (size_t i = 0; i < n; i++)
            free(dist_mtx->samples[i]);
        free(dist_mtx->samples);
    }

    free(dist_mtx);
}

// -1 Invalid arguments, -2 File error, 0 success
int save_vcf_distance_matrix_tsv(const char *fn1, const char *fn2, VcfDistanceMatrix *dist_mtx) {

    if (!dist_mtx ||
        !dist_mtx->score ||
        !dist_mtx->compared ||
        dist_mtx->n_samples <= 0 ||
        !dist_mtx->samples ||
        !fn1 ||
        !fn2) 
    {
        return -1;
    }

    size_t n = dist_mtx->n_samples;
    char **samples = dist_mtx->samples;

    if (write_matrix_tsv(fn1, dist_mtx->score, n, samples) != 0)
        return -2;

    return write_matrix_tsv(fn2, dist_mtx->compared, n, samples);
}



// Others

char *format_regions(char *list[], int start_idx, int n) { 
    if (!list || start_idx < 0 || n < 0 || start_idx >= n)
        return NULL;

    int len = 1; 
    for (int i = start_idx; i < n; i++) {
        if (!list[i])
            return NULL;
        len += strlen(list[i]) + (i > start_idx ? 1 : 0);
    }
        
    char *regions = malloc(len);
    if (!regions)
        return NULL;

    regions[0] = '\0';

    for (int i = start_idx; i < n; i++) {
        if (i > start_idx)
            strcat(regions, ",");
        strcat(regions, list[i]);
    }

    return regions;  
}

bcf_srs_t *set_reader_for_vcf_distance_matrix(const char *fn, const char *regions) {
    if(!regions || !fn)
        return NULL;

    bcf_srs_t *sr = bcf_sr_init();
    if (!sr) {
        return NULL;
    }

    if (bcf_sr_set_opt(sr, BCF_SR_REQUIRE_IDX) ||
        !bcf_sr_add_reader(sr, fn) ||
        bcf_sr_set_regions(sr, regions, 0) < 0)
    {
        bcf_sr_destroy(sr);
        return NULL;
    }

    return sr;
}



// Helper functions definition
static VcfDistanceMatrix *open_vcf_distance_matrix(const char *fn, char *regions, bcf_srs_t **sr_out, bcf_hdr_t **hdr_out) {
    bcf_srs_t *sr = set_reader_for_vcf_distance_matrix(fn, regions);
    if (!sr)
        return NULL;

    bcf_hdr_t *hdr = bcf_sr_get_header(sr, 0);
    if (!hdr || bcf_hdr_nsamples(hdr) <= 0) {
        bcf_sr_destroy(sr);
        return NULL;
    }

    VcfDistanceMatrix *dist_mtx = init_vcf_distance_matrix(hdr);
    if (!dist_mtx) {
        bcf_sr_destroy(sr);
        return NULL;
    }

    *sr_out = sr;
    *hdr_out = hdr;
    return dist_mtx;
}

static int write_matrix_tsv(const char *fn, const double *mtx, size_t n, char **samples) {
    FILE *file = fopen(fn, "w");
    if (!file)
        return -2;

    fprintf(file, "sample");
    for (size_t i = 0; i < n; i++)
        fprintf(file, "\t%s", samples[i]);
    fprintf(file, "\n");

    for (size_t i = 0; i < n; i++) {
        fprintf(file, "%s", samples[i]);
        for (size_t j = 0; j < n; j++)
            fprintf(file, "\t%f", mtx[i * n + j]);
        fprintf(file, "\n");
    }

    int err = ferror(file);
    if (fclose(file) != 0 || err)
        return -2;

    return 0;
}