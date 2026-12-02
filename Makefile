ifeq ($(origin CC),default)
CC = gcc
endif
ifdef HTSLIB_DIR
PKG_CPPFLAGS := -Iinclude -I$(HTSLIB_DIR)
PKG_LIBS := $(HTSLIB_DIR)/libhts.a -lz -lm -lpthread
else
PKG_CPPFLAGS := -Iinclude
PKG_LIBS := -lhts -lpthread
endif
CFLAGS ?= -O3 -Wall -Wextra
PREFIX ?= /usr/local
SHELL := /bin/bash

SRC_DIR := src
BUILD_DIR := build
TARGETS := mask_missing mask_missing_par

.PHONY: all install test clean

all: $(TARGETS)

$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

$(BUILD_DIR)/%.o: $(SRC_DIR)/%.c include/mask_common.h | $(BUILD_DIR)
	$(CC) $(PKG_CPPFLAGS) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

mask_missing: $(BUILD_DIR)/mask_missing.o $(BUILD_DIR)/mask_common.o
	$(CC) $(CFLAGS) $(LDFLAGS) $^ $(PKG_LIBS) -o $@

mask_missing_par: $(BUILD_DIR)/mask_missing_par.o $(BUILD_DIR)/mask_common.o
	$(CC) $(CFLAGS) $(LDFLAGS) $^ $(PKG_LIBS) -o $@

install: all
	install -d "$(DESTDIR)$(PREFIX)/bin"
	install -m 755 $(TARGETS) "$(DESTDIR)$(PREFIX)/bin"

test: all
	@set -euo pipefail; \
	tmpdir=$$(mktemp -d); \
	trap 'rm -rf "$$tmpdir"' EXIT; \
	bcftools view -Ob -o "$$tmpdir/raw_valid.bcf" tests/inputs/raw_valid.vcf; \
	bcftools view -Ob -o "$$tmpdir/phased_valid.bcf" tests/inputs/phased_valid.vcf; \
	bcftools view -Ob -o "$$tmpdir/phased_wrong_order.bcf" tests/inputs/phased_wrong_order.vcf; \
	bcftools view -Ob -o "$$tmpdir/phased_wrong_count.bcf" tests/inputs/phased_wrong_count.vcf; \
	\
	run_valid() { \
		local bin="$$1"; \
		shift; \
		local out_bcf="$$tmpdir/out_$${bin}.bcf"; \
		local err_log="$$tmpdir/err_$${bin}.log"; \
		echo "Testing $$bin (valid)..."; \
		./"$$bin" "$$tmpdir/raw_valid.bcf" "$$tmpdir/phased_valid.bcf" "$$out_bcf" "$$@" 2>"$$err_log"; \
		grep -qF "Warning: dropping phased site chr1:17500 (absent from unphased input)" "$$err_log" || { \
			echo "FAIL ($$bin valid): expected drop warning not found"; cat "$$err_log"; exit 1; \
		}; \
		diff -u tests/outputs/result.vcf <(bcftools view "$$out_bcf" | grep -Ev '^##(bcftools_|mask_missingCommand)') || { \
			echo "FAIL ($$bin valid): output VCF mismatch"; exit 1; \
		}; \
	}; \
	\
	run_expect_fail() { \
		local bin="$$1"; \
		local label="$$2"; \
		local phased_bcf="$$3"; \
		local expected_msg="$$4"; \
		local out_bcf="$$tmpdir/out_$${bin}_$${label}.bcf"; \
		local err_log="$$tmpdir/err_$${bin}_$${label}.log"; \
		echo "Testing $$bin ($$label)..."; \
		if ./"$$bin" "$$tmpdir/raw_valid.bcf" "$$phased_bcf" "$$out_bcf" 2>"$$err_log"; then \
			echo "FAIL ($$bin $$label): expected non-zero exit"; exit 1; \
		fi; \
		grep -qF "$$expected_msg" "$$err_log" || { \
			echo "FAIL ($$bin $$label): expected '$$expected_msg'"; cat "$$err_log"; exit 1; \
		}; \
	}; \
	\
	run_valid mask_missing; \
	run_valid mask_missing_par 4 4; \
	run_expect_fail mask_missing wrong_order "$$tmpdir/phased_wrong_order.bcf" "Sample mismatch at index 1: 'S2' vs 'S3'"; \
	run_expect_fail mask_missing_par wrong_order "$$tmpdir/phased_wrong_order.bcf" "Sample mismatch at index 1: 'S2' vs 'S3'"; \
	run_expect_fail mask_missing wrong_count "$$tmpdir/phased_wrong_count.bcf" "Sample count mismatch (3 vs 2)."; \
	run_expect_fail mask_missing_par wrong_count "$$tmpdir/phased_wrong_count.bcf" "Sample count mismatch (3 vs 2)."; \
	echo "All tests passed."

clean:
	rm -rf $(BUILD_DIR) $(TARGETS)
