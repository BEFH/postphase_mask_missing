#include "mask_common.h"

#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <htslib/hts.h>
#include <htslib/vcf.h>

typedef struct {
    bcf1_t *raw;
    bcf1_t *ph;
} BatchItem;

typedef struct {
    int num_threads;
    int batch_count;
    BatchItem *items;
    const bcf_hdr_t *hdr_raw;
    const bcf_hdr_t *hdr_ph;
    int n_samples;
    int error_code;
    pthread_mutex_t job_mutex;
    pthread_cond_t  job_cond;
    pthread_cond_t  done_cond;
    int generation;
    int active_workers;
    int shutdown;
} PoolState;

typedef struct {
    int thread_id;
    PoolState *pool;
} WorkerArg;

static void *worker_main(void *arg) {
    WorkerArg *warg = (WorkerArg *)arg;
    PoolState *pool = warg->pool;
    int tid = warg->thread_id;
    int seen_gen = 0;

    int32_t *gt_raw = NULL, *gt_ph = NULL;
    int m_raw = 0, m_ph = 0;

    while (1) {
        pthread_mutex_lock(&pool->job_mutex);
        while (!pool->shutdown && pool->generation == seen_gen) {
            pthread_cond_wait(&pool->job_cond, &pool->job_mutex);
        }
        if (pool->shutdown) {
            pthread_mutex_unlock(&pool->job_mutex);
            break;
        }
        seen_gen = pool->generation;
        int count = pool->batch_count;
        int nthreads = pool->num_threads;
        const bcf_hdr_t *hdr_raw = pool->hdr_raw;
        const bcf_hdr_t *hdr_ph = pool->hdr_ph;
        int n_samples = pool->n_samples;
        BatchItem *items = pool->items;
        pthread_mutex_unlock(&pool->job_mutex);

        int local_err = 0;
        for (int i = tid; i < count; i += nthreads) {
            if (mask_record_missing(
                    hdr_raw, hdr_ph, hdr_ph,
                    items[i].raw, items[i].ph,
                    n_samples,
                    &gt_raw, &m_raw, &gt_ph, &m_ph) != 0) {
                local_err = -1;
                break;
            }
        }

        pthread_mutex_lock(&pool->job_mutex);
        if (local_err != 0) pool->error_code = -1;
        pool->active_workers--;
        if (pool->active_workers == 0) {
            pthread_cond_signal(&pool->done_cond);
        }
        pthread_mutex_unlock(&pool->job_mutex);
    }

    free(gt_raw);
    free(gt_ph);
    return NULL;
}

int main(int argc, char **argv) {
    if (argc < 4 || argc > 6) {
        fprintf(stderr, "Usage: %s <unphased.bcf> <phased.bcf> <out.bcf> [threads] [batch_size]\n", argv[0]);
        return 1;
    }

    const char *raw_path = argv[1];
    const char *ph_path  = argv[2];
    const char *out_path = argv[3];
    int nthreads   = (argc >= 5) ? atoi(argv[4]) : 4;
    int batch_size = (argc >= 6) ? atoi(argv[5]) : 1024;
    if (nthreads < 1) nthreads = 1;
    if (batch_size < 1) batch_size = 1;

    htsFile *in_raw = hts_open(raw_path, "r");
    htsFile *in_ph  = hts_open(ph_path,  "r");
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

    if (append_command_header(hdr_ph, argc, argv) != 0) {
        fprintf(stderr, "Error appending command header line.\n");
        return 1;
    }

    htsFile *out = hts_open(out_path, "wb");
    if (!out) {
        fprintf(stderr, "Error opening output BCF file '%s'.\n", out_path);
        return 1;
    }

    if (bcf_hdr_write(out, hdr_ph) != 0) {
        fprintf(stderr, "Error writing output header.\n");
        return 1;
    }

    int n_samples = bcf_hdr_nsamples(hdr_ph);

    BatchItem *batch = (BatchItem *)calloc((size_t)batch_size, sizeof(BatchItem));
    for (int i = 0; i < batch_size; i++) {
        batch[i].raw = bcf_init();
        batch[i].ph  = bcf_init();
    }

    PoolState pool = {
        .num_threads = nthreads,
        .batch_count = 0,
        .items = batch,
        .hdr_raw = hdr_raw,
        .hdr_ph = hdr_ph,
        .n_samples = n_samples,
        .error_code = 0,
        .job_mutex = PTHREAD_MUTEX_INITIALIZER,
        .job_cond = PTHREAD_COND_INITIALIZER,
        .done_cond = PTHREAD_COND_INITIALIZER,
        .generation = 0,
        .active_workers = 0,
        .shutdown = 0
    };

    WorkerArg *wargs = (WorkerArg *)calloc((size_t)nthreads, sizeof(WorkerArg));
    pthread_t *threads = (pthread_t *)calloc((size_t)nthreads, sizeof(pthread_t));
    for (int t = 0; t < nthreads; t++) {
        wargs[t].thread_id = t;
        wargs[t].pool = &pool;
        pthread_create(&threads[t], NULL, worker_main, &wargs[t]);
    }

    bcf1_t *cur_raw = bcf_init();
    int have_raw = (bcf_read(in_raw, hdr_raw, cur_raw) == 0);
    int eof_ph = 0;
    int exit_code = 0;

    while (!eof_ph && exit_code == 0) {
        int count = 0;

        while (count < batch_size) {
            bcf_clear(batch[count].ph);
            int r2 = bcf_read(in_ph, hdr_ph, batch[count].ph);
            if (r2 < 0) {
                eof_ph = 1;
                break;
            }

            int matched = 0;
            int incompat = 0;
            while (have_raw) {
                int cmp = compare_site(hdr_raw, cur_raw, hdr_ph, batch[count].ph, &incompat);
                if (incompat) {
                    fprintf(stderr, "Incompatible contigs: raw='%s' vs phased='%s'\n",
                            bcf_hdr_id2name(hdr_raw, cur_raw->rid),
                            bcf_hdr_id2name(hdr_ph,  batch[count].ph->rid));
                    exit_code = 1;
                    break;
                }
                if (cmp < 0) {
                    bcf_clear(cur_raw);
                    have_raw = (bcf_read(in_raw, hdr_raw, cur_raw) == 0);
                } else if (cmp == 0) {
                    matched = 1;
                    break;
                } else {
                    break;
                }
            }

            if (exit_code != 0) break;

            if (!matched) {
                const char *c_ph = bcf_hdr_id2name(hdr_ph, batch[count].ph->rid);
                fprintf(stderr, "Warning: dropping phased site %s:%ld (absent from unphased input)\n",
                        c_ph ? c_ph : "?", (long)(batch[count].ph->pos + 1));
                continue;
            }

            bcf_copy(batch[count].raw, cur_raw);
            count++;
        }

        if (exit_code != 0 || count == 0) break;

        pthread_mutex_lock(&pool.job_mutex);
        pool.batch_count = count;
        pool.active_workers = nthreads;
        pool.generation++;
        pthread_cond_broadcast(&pool.job_cond);

        while (pool.active_workers > 0) {
            pthread_cond_wait(&pool.done_cond, &pool.job_mutex);
        }
        int err = pool.error_code;
        pthread_mutex_unlock(&pool.job_mutex);

        if (err != 0) {
            exit_code = 1;
            break;
        }

        for (int i = 0; i < count; i++) {
            if (bcf_write(out, hdr_ph, batch[i].ph) != 0) {
                fprintf(stderr, "Error writing record at batch index %d.\n", i);
                exit_code = 1;
                break;
            }
            bcf_clear(batch[i].raw);
            bcf_clear(batch[i].ph);
        }
    }

    pthread_mutex_lock(&pool.job_mutex);
    pool.shutdown = 1;
    pthread_cond_broadcast(&pool.job_cond);
    pthread_mutex_unlock(&pool.job_mutex);

    for (int t = 0; t < nthreads; t++) {
        pthread_join(threads[t], NULL);
    }

    bcf_destroy(cur_raw);
    for (int i = 0; i < batch_size; i++) {
        bcf_destroy(batch[i].raw);
        bcf_destroy(batch[i].ph);
    }
    free(batch);
    free(wargs);
    free(threads);
    bcf_hdr_destroy(hdr_raw);
    bcf_hdr_destroy(hdr_ph);
    hts_close(in_raw);
    hts_close(in_ph);
    hts_close(out);
    return exit_code;
}
