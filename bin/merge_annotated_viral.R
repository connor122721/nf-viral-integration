#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# merge_annotated_viral.R
#
# This script does a proper outer merge using data.table, preserving the
# column names and the canonical column order. Both files are expected to be
# CSVs WITHOUT a header (they are at the point of the join in the .nf script);
# the column names are passed via --annot_cols and --viral_cols so the merge
# can produce a correctly-labeled output.
#
# Usage:
#   Rscript merge_annotated_viral.R \
#       --annotated sampleX_annotated.csv \
#       --viral sampleX.viral_tmp.csv \
#       --annot_key_col 7 \
#       --viral_key_col 1 \
#       --out sampleX.combined.csv
# ------------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
})
opt <- parse_args(OptionParser(option_list = list(
  make_option("--annotated", type = "character"),
  make_option("--viral", type = "character"),
  make_option("--annot_key_col", type = "integer", default = 7L,
              help = "1-based key column index in the annotated file"),
  make_option("--viral_key_col", type = "integer", default = 1L,
              help = "1-based key column index in the viral file"),
  make_option("--out", type = "character", default = "combined.csv")
)))
annot <- fread(opt$annotated,  fill = TRUE)
viral <- fread(opt$viral, sep = ",", fill = TRUE)

# ------------------------------------------------------------------------------
# Read-ID normalisation.
#
# mask.py / unmask.py append a strand suffix to every FASTA header they write
# ('<readname>/0' forward, '<readname>/1' reverse), so anything derived from
# those FASTAs carries it, while parseSAM keys the master frame on the bare BAM
# QNAME. Normalise both sides here so the join does not depend on an upstream
# sed. Only a trailing /0 or /1 is removed, which leaves PacBio '.../ccs' and
# ONT UUID names intact.
# ------------------------------------------------------------------------------
normalize_read_id <- function(x) sub("/[01]$", "", trimws(as.character(x)))

for (dt in list(annot, viral)) {
  if (!"READ" %in% names(dt)) {
    stop("merge_annotated_viral.R: no 'READ' column in input (found: ",
         paste(names(dt), collapse = ", "), ")")
  }
}
annot[, READ := normalize_read_id(READ)]
viral[, READ := normalize_read_id(READ)]

out <- merge(annot, viral, by = "READ")

if (nrow(out) == 0L && nrow(annot) > 0L && nrow(viral) > 0L) {
  stop(sprintf(paste0("merge_annotated_viral.R: no read IDs are shared between the two inputs ",
                      "(%d annotated, %d viral).\n  example annotated READ: %s\n  example viral READ:     %s\n",
                      "  Both should be bare BAM QNAMEs. If they differ by a suffix, ",
                      "normalize_read_id() in this script needs to cover it."),
              nrow(annot), nrow(viral), annot$READ[1], viral$READ[1]))
}

fwrite(out, opt$out, sep = ",", quote = TRUE, na = "")
message(sprintf("[merge_annotated_viral.R] %d annotated + %d viral -> %d combined (%d cols)",
                nrow(annot), nrow(viral), nrow(out), ncol(out)))
