# postphase_mask_missing

Tools to mask variants per-sample in the output of phasing tools such as SHAPEIT5 that impute missing genotypes where that behavior is not desired.

Given an unphased input BCF/VCF and a corresponding phased BCF/VCF, these programs restore missing genotypes per-sample wherever the unphased input has a missing allele, writing a compressed BCF output file.

## Programs

- **`mask_missing`** (`src/mask_missing.c`): Single-threaded implementation.
- **`mask_missing_par`** (`src/mask_missing_par.c`): Multi-threaded implementation using a `pthread` worker pool with configurable thread count and batch size.
- Shared helpers live in `include/mask_common.h` and `src/mask_common.c`.

## Behavior

1. Verifies that both input files have the exact same sample count and sample order.
2. Walks both inputs in genomic coordinate order:
   - Phased sites not present in the unphased input are dropped with a warning on `stderr`.
   - Incompatible contig orders between inputs cause an error exit.
3. For each matched site and sample, if any allele in the unphased genotype is missing, the phased genotype for that sample is set to missing.
4. Appends a `##mask_missingCommand=...; Date=...` header line to the output BCF header.

## Requirements

- C compiler (`gcc` or compatible)
- [htslib](https://www.htslib.org/) (`-lhts`)
- POSIX threads (`-lpthread`)
- `bcftools` (for running `make test`)

## Building and Testing

```bash
make
make test
```

To remove compiled binaries:

```bash
make clean
```

## Usage

### Serial (`mask_missing`)

```bash
./mask_missing <unphased.bcf> <phased.bcf> <out.bcf>
```

### Parallel (`mask_missing_par`)

```bash
./mask_missing_par <unphased.bcf> <phased.bcf> <out.bcf> [threads] [batch_size]
```

- `threads`: Number of worker threads (default: `4`).
- `batch_size`: Number of matched records per batch (default: `1024`).

## Acknowledgments

Coding was performed with the assistance of Google Gemini.

## License

Licensed under the MIT License. See [LICENCE.md](LICENCE.md).
