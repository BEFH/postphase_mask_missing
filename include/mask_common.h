#ifndef MASK_COMMON_H
#define MASK_COMMON_H

#include <stdint.h>
#include <htslib/vcf.h>

int append_command_header(bcf_hdr_t *hdr, int argc, char **argv);
int headers_samples_match(const bcf_hdr_t *h1, const bcf_hdr_t *h2);
int find_contig_rank(const bcf_hdr_t *hdr, const char *chrom);

// Returns:
//   -1 if raw is strictly before ph
//    0 if raw and ph are at the same contig and position
//   +1 if raw is strictly after ph (or contigs are incompatible)
int compare_site(
    const bcf_hdr_t *hdr_raw, const bcf1_t *rec_raw,
    const bcf_hdr_t *hdr_ph,  const bcf1_t *rec_ph,
    int *incompatible
);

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
);

#endif // MASK_COMMON_H
