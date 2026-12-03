#!/usr/bin/env bash
#
# readlen_hist.sh -- read-length histogram + summary for one FASTQ or FASTA.
#
# Emits a long-format TSV on stdout so several files can simply be concatenated:
#
#   <sample>  <source>  hist  <bin_start>   <count>
#   <sample>  <source>  stat  n_reads       <n>
#   <sample>  <source>  stat  total_bases   <n>
#   <sample>  <source>  stat  min_len       <n>
#   <sample>  <source>  stat  max_len       <n>
#
# Lengths are binned so the output stays small no matter how large the input
# (a multi-GB FASTQ still produces a few dozen rows).
#
# Usage: readlen_hist.sh <sample> <source_label> <file> <fastq|fasta> [bin_width]
#
# Plain or gzipped input is handled by gzip -cdf, which passes uncompressed
# files through untouched.
set -euo pipefail

sample=$1
source_label=$2
file=$3
fmt=$4
bin=${5:-500}

gzip -cdf "$file" | awk -v sample="$sample" -v src="$source_label" \
                        -v fmt="$fmt" -v bin="$bin" '
    function emit(len) {
        if (len <= 0) return
        n++
        total += len
        if (min == 0 || len < min) min = len
        if (len > max) max = len
        h[int(len / bin) * bin]++
    }

    # FASTQ: sequence is every 2nd line of each 4-line record.
    fmt == "fastq" {
        if (NR % 4 == 2) emit(length($0))
        next
    }

    # FASTA: accumulate until the next header, so wrapped records are handled.
    /^>/ { emit(cur); cur = 0; next }
          { cur += length($0) }

    END {
        if (fmt != "fastq") emit(cur)
        # %.0f, not %d: awk stores these as doubles, and some awks (busybox,
        # older mawk) clamp %d to INT32_MAX, so total_bases for a HiFi run came
        # out as exactly 2147483647 for every sample. %.0f prints the double
        # without an int conversion and is exact to 2^53.
        for (b in h) printf "%s\t%s\thist\t%.0f\t%.0f\n", sample, src, b, h[b]
        printf "%s\t%s\tstat\tn_reads\t%.0f\n",     sample, src, n
        printf "%s\t%s\tstat\ttotal_bases\t%.0f\n", sample, src, total
        printf "%s\t%s\tstat\tmin_len\t%.0f\n",     sample, src, min
        printf "%s\t%s\tstat\tmax_len\t%.0f\n",     sample, src, max
    }'
