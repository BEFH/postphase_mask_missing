#include "mask_common.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

int append_command_header(bcf_hdr_t *hdr, int argc, char **argv) {
    time_t now = time(NULL);
    struct tm tm_now;
    char date_buf[64] = "unknown";
    if (now != (time_t)-1 && localtime_r(&now, &tm_now) != NULL) {
        strftime(date_buf, sizeof(date_buf), "%a %b %e %H:%M:%S %Y", &tm_now);
    }

    size_t cmd_len = 1;
    for (int i = 0; i < argc; i++) {
        cmd_len += strlen(argv[i]) + 1;
    }

    char *cmd_str = (char *)malloc(cmd_len);
    if (!cmd_str) return -1;

    size_t pos = 0;
    for (int i = 0; i < argc; i++) {
        int n = snprintf(cmd_str + pos, cmd_len - pos, "%s%s", (i > 0) ? " " : "", argv[i]);
        if (n < 0 || (size_t)n >= cmd_len - pos) {
            free(cmd_str);
            return -1;
        }
        pos += (size_t)n;
    }

    int rc = bcf_hdr_printf(hdr, "##mask_missingCommand=%s; Date=%s", cmd_str, date_buf);
    if (rc == 0) {
        rc = bcf_hdr_sync(hdr);
    }

    free(cmd_str);
    return rc;
}

int headers_samples_match(const bcf_hdr_t *h1, const bcf_hdr_t *h2) {
    int n1 = bcf_hdr_nsamples(h1);
    int n2 = bcf_hdr_nsamples(h2);
    if (n1 != n2) {
        fprintf(stderr, "Sample count mismatch (%d vs %d).\n", n1, n2);
        return 0;
    }
    for (int i = 0; i < n1; i++) {
        if (strcmp(h1->samples[i], h2->samples[i]) != 0) {
            fprintf(stderr, "Sample mismatch at index %d: '%s' vs '%s'\n",
                    i, h1->samples[i], h2->samples[i]);
            return 0;
        }
    }
    return 1;
}

int find_contig_rank(const bcf_hdr_t *hdr, const char *chrom) {
    if (!chrom) return -1;
    for (int i = 0; i < hdr->n[BCF_DT_CTG]; i++) {
        const char *name = bcf_hdr_id2name(hdr, i);
        if (name && strcmp(name, chrom) == 0) {
            return i;
        }
    }
    return -1;
}

int compare_site(
    const bcf_hdr_t *hdr_raw, const bcf1_t *rec_raw,
    const bcf_hdr_t *hdr_ph,  const bcf1_t *rec_ph,
    int *incompatible
) {
    *incompatible = 0;
    const char *c_raw = bcf_hdr_id2name(hdr_raw, rec_raw->rid);
    const char *c_ph  = bcf_hdr_id2name(hdr_ph,  rec_ph->rid);

    if (c_raw && c_ph && strcmp(c_raw, c_ph) == 0) {
        if (rec_raw->pos < rec_ph->pos) return -1;
        if (rec_raw->pos > rec_ph->pos) return  1;
        return 0;
    }

    int rank_raw_in_ph = find_contig_rank(hdr_ph, c_raw);
    int rank_ph_in_raw = find_contig_rank(hdr_raw, c_ph);

    if (rank_raw_in_ph >= 0 && rec_ph->rid >= 0) {
        return (rank_raw_in_ph < rec_ph->rid) ? -1 : 1;
    }
    if (rank_ph_in_raw >= 0 && rec_raw->rid >= 0) {
        return (rec_raw->rid < rank_ph_in_raw) ? -1 : 1;
    }

    *incompatible = 1;
    return 1;
}

int mask_record_missing(
    const bcf_hdr_t *hdr_raw,
    const bcf_hdr_t *hdr_ph,
    const bcf_hdr_t *hdr_out,
    bcf1_t *rec_raw,
    bcf1_t *rec_ph,
    int n_samples,
    int32_t **gt_raw,
    int *m_raw,
    int32_t **gt_ph,
    int *m_ph
) {
    bcf_unpack(rec_raw, BCF_UN_FMT);
    bcf_unpack(rec_ph, BCF_UN_FMT);

    int ngt_raw = bcf_get_genotypes(hdr_raw, rec_raw, gt_raw, m_raw);
    int ngt_ph  = bcf_get_genotypes(hdr_ph,  rec_ph,  gt_ph,  m_ph);

    if (ngt_raw > 0 && ngt_ph > 0) {
        int ploidy_raw = ngt_raw / n_samples;
        int ploidy_ph  = ngt_ph  / n_samples;
        int changed = 0;

        for (int s = 0; s < n_samples; s++) {
            int any_missing = 0;
            const int32_t *r_ptr = (*gt_raw) + (size_t)s * ploidy_raw;
            for (int k = 0; k < ploidy_raw; k++) {
                if (bcf_gt_is_missing(r_ptr[k])) {
                    any_missing = 1;
                    break;
                }
            }
            if (any_missing) {
                int32_t *p_ptr = (*gt_ph) + (size_t)s * ploidy_ph;
                p_ptr[0] = bcf_gt_missing;
                for (int k = 1; k < ploidy_ph; k++) {
                    if (p_ptr[k] != bcf_int32_vector_end) {
                        p_ptr[k] = bcf_gt_missing;
                    }
                }
                changed = 1;
            }
        }

        if (changed) {
            if (bcf_update_genotypes(hdr_out, rec_ph, *gt_ph, ngt_ph) != 0) {
                fprintf(stderr, "Failed updating genotypes at %s:%ld\n",
                        bcf_hdr_id2name(hdr_ph, rec_ph->rid), (long)(rec_ph->pos + 1));
                return -1;
            }
        }
    }
    return 0;
}
