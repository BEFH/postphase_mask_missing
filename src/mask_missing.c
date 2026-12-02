#include "mask_common.h"

#include <stdio.h>
#include <stdlib.h>
#include <htslib/hts.h>
#include <htslib/vcf.h>

int main(int argc, char **argv) {
    if (argc != 4) {
        fprintf(stderr, "Usage: %s <unphased.bcf> <phased.bcf> <out.bcf>\n", argv[0]);
        return 1;
    }

    htsFile *in_raw = hts_open(argv[1], "r");
    htsFile *in_ph  = hts_open(argv[2], "r");
    if (!in_raw || !in_ph) {
        fprintf(stderr, "Error opening input files.\n");
        return 1;
    }

    bcf_hdr_t *hdr_raw = bcf_hdr_read(in_raw);
    bcf_hdr_t *hdr_ph  = bcf_hdr_read(in_ph);
    if (!hdr_raw || !hdr_ph) {
        fprintf(stderr, "Error reading BCF headers.\n");
        return 1;
    }

    if (!headers_samples_match(hdr_raw, hdr_ph)) {
        return 1;
    }

    bcf_hdr_t *hdr_out = bcf_hdr_dup(hdr_ph);
    if (!hdr_out) {
        fprintf(stderr, "Error duplicating header.\n");
        return 1;
    }

    if (append_command_header(hdr_out, argc, argv) != 0) {
        fprintf(stderr, "Error appending command header line.\n");
        return 1;
    }

    htsFile *out = hts_open(argv[3], "wb");
    if (!out) {
        fprintf(stderr, "Error opening output BCF file '%s'.\n", argv[3]);
        return 1;
    }

    if (bcf_hdr_write(out, hdr_out) != 0) {
        fprintf(stderr, "Error writing output header.\n");
        return 1;
    }

    int n_samples = bcf_hdr_nsamples(hdr_ph);

    bcf1_t *rec_raw = bcf_init();
    bcf1_t *rec_ph  = bcf_init();

    int32_t *gt_raw = NULL, *gt_ph = NULL;
    int m_raw = 0, m_ph = 0;

    int have_raw = (bcf_read(in_raw, hdr_raw, rec_raw) == 0);
    int exit_code = 0;

    while (bcf_read(in_ph, hdr_ph, rec_ph) == 0) {
        int matched = 0;
        int incompat = 0;

        while (have_raw) {
            int cmp = compare_site(hdr_raw, rec_raw, hdr_ph, rec_ph, &incompat);
            if (incompat) {
                fprintf(stderr, "Incompatible contigs: raw='%s' vs phased='%s'\n",
                        bcf_hdr_id2name(hdr_raw, rec_raw->rid),
                        bcf_hdr_id2name(hdr_ph,  rec_ph->rid));
                exit_code = 1;
                break;
            }
            if (cmp < 0) {
                have_raw = (bcf_read(in_raw, hdr_raw, rec_raw) == 0);
            } else if (cmp == 0) {
                matched = 1;
                break;
            } else {
                break;
            }
        }

        if (exit_code != 0) break;

        if (!matched) {
            const char *c_ph = bcf_hdr_id2name(hdr_ph, rec_ph->rid);
            fprintf(stderr, "Warning: dropping phased site %s:%ld (absent from unphased input)\n",
                    c_ph ? c_ph : "?", (long)(rec_ph->pos + 1));
            continue;
        }

        if (mask_record_missing(
                hdr_raw, hdr_ph, hdr_out,
                rec_raw, rec_ph, n_samples,
                &gt_raw, &m_raw, &gt_ph, &m_ph) != 0) {
            exit_code = 1;
            break;
        }

        if (bcf_write(out, hdr_out, rec_ph) != 0) {
            fprintf(stderr, "Error writing record.\n");
            exit_code = 1;
            break;
        }
    }

    free(gt_raw);
    free(gt_ph);
    bcf_destroy(rec_raw);
    bcf_destroy(rec_ph);
    bcf_hdr_destroy(hdr_raw);
    bcf_hdr_destroy(hdr_ph);
    bcf_hdr_destroy(hdr_out);
    hts_close(in_raw);
    hts_close(in_ph);
    hts_close(out);
    return exit_code;
}
