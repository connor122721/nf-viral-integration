#!/usr/bin/env Rscript
# ------------------------------------------------------------------------------
# 5.Create_Diagnostics_HTML.R
#
# Project-wide diagnostics report, built from files already produced by the
# pipeline. Every section is optional: if its inputs are missing the section
# renders a short note instead of failing, so one odd sample never costs you
# the whole report.
#
# Inputs (globbed from --indir, which is normally the task work directory):
#   *_mapping_comparison.txt  reads mapped to each viral reference (per sample)
#   *.annotated.csv           per-read integration calls (per sample)
#   *.readlen.tsv             read-length histograms from readlen_hist.sh
#
# Usage:
#   Rscript 5.Create_Diagnostics_HTML.R --indir . --run_name RUN --out diag.html
# ------------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
})

opt <- parse_args(OptionParser(option_list = list(
  make_option("--indir",    type = "character", default = "."),
  make_option("--run_name", type = "character", default = "viral_integration_run"),
  make_option("--sample",   type = "character", default = NULL,
              help = "Render a single-sample report with this label"),
  make_option("--out",      type = "character", default = "diagnostics_report.html")
)))

# Single-sample mode. The per-sample task stages exactly one sample's files,
# so nothing is filtered here -- this only switches presentation: the title,
# no cross-sample faceting, and no "Samples" tile.
SAMPLE_MODE <- !is.null(opt$sample) && nzchar(opt$sample)
TITLE <- if (SAMPLE_MODE) opt$sample else opt$run_name

HAS_GGPLOT <- requireNamespace("ggplot2", quietly = TRUE)
if (HAS_GGPLOT) suppressPackageStartupMessages(library(ggplot2))

# One panel per sample in the project report; a single sample needs no strip.
facet_by_sample <- function(scales = "free") {
  if (SAMPLE_MODE || !HAS_GGPLOT) NULL else facet_wrap(~ sample, scales = scales)
}

# ---- small helpers -----------------------------------------------------------
esc <- function(x) {
  x <- as.character(x); x[is.na(x)] <- ""
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;",  x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}
fmt_n <- function(x) ifelse(is.na(x), "-", formatC(as.numeric(x), format = "d", big.mark = ","))

# Sample name from a file name, dropping the known suffix.
sample_of <- function(path, suffix) sub(suffix, "", basename(path))

glob <- function(pat) sort(Sys.glob(file.path(opt$indir, pat)))

# Render a data.table as an HTML table.
tbl <- function(dt, caption = NULL) {
  if (is.null(dt) || !nrow(dt)) return('<p class="muted">No data.</p>')
  head_html <- paste0("<tr>", paste0("<th>", esc(names(dt)), "</th>", collapse = ""), "</tr>")
  body_html <- paste(apply(dt, 1, function(r)
    paste0("<tr>", paste0("<td>", esc(r), "</td>", collapse = ""), "</tr>")), collapse = "")
  paste0(if (!is.null(caption)) paste0('<p class="cap">', esc(caption), "</p>") else "",
         "<table><thead>", head_html, "</thead><tbody>", body_html, "</tbody></table>")
}

# Render a ggplot as an <img>. Embeds base64 when an encoder is available,
# otherwise writes the PNG beside the HTML and links to it relatively.
plot_html <- function(p, file, width = 1000, height = 420) {
  if (!HAS_GGPLOT) return('<p class="muted">ggplot2 not available - plot skipped.</p>')
  png_path <- file.path(dirname(opt$out), file)
  ok <- tryCatch({
    grDevices::png(png_path, width = width, height = height, res = 110)
    print(p); grDevices::dev.off(); TRUE
  }, error = function(e) { try(grDevices::dev.off(), silent = TRUE); FALSE })
  if (!ok || !file.exists(png_path)) return('<p class="muted">Plot could not be rendered.</p>')

  raw_bytes <- readBin(png_path, "raw", file.info(png_path)$size)
  b64 <- NULL
  if (requireNamespace("base64enc", quietly = TRUE)) {
    b64 <- base64enc::base64encode(raw_bytes)
  } else if (requireNamespace("openssl", quietly = TRUE)) {
    b64 <- openssl::base64_encode(raw_bytes)
  }
  if (!is.null(b64)) {
    unlink(png_path)
    return(paste0('<img src="data:image/png;base64,', b64, '" />'))
  }
  paste0('<img src="', esc(basename(png_path)), '" />')
}

section <- function(title, ...) paste0("<h2>", esc(title), "</h2>", paste0(..., collapse = ""))

# Wrap each section so a failure degrades to a note rather than killing the run.
# The section is passed as a function, not a braced expression, so the early
# `return()` calls used for the "no data" paths are inside a function body.
# As a bare expression they raise "no function to return from" and a missing
# input would report that instead of its own note.
safely <- function(f, label) {
  tryCatch(f(), error = function(e)
    paste0('<p class="muted">', esc(paste0(label, " could not be built: ", conditionMessage(e))), "</p>"))
}

# ---- 1. load inputs ----------------------------------------------------------
cmp_files <- glob("*_mapping_comparison.txt")
ann_files <- glob("*.annotated.csv")
len_files <- glob("*.readlen.tsv")

cat(sprintf("[diagnostics] %d mapping comparisons, %d annotated CSVs, %d read-length files\n",
            length(cmp_files), length(ann_files), length(len_files)))

cmp <- rbindlist(lapply(cmp_files, function(f) {
  d <- tryCatch(fread(f, fill = TRUE), error = function(e) NULL)
  if (is.null(d) || !nrow(d)) return(NULL)
  d[, sample := sample_of(f, "_mapping_comparison\\.txt$")][]
}), fill = TRUE)

ann <- rbindlist(lapply(ann_files, function(f) {
  d <- tryCatch(fread(f, fill = TRUE), error = function(e) NULL)
  if (is.null(d) || !nrow(d)) return(NULL)
  d[, sample := sample_of(f, "\\.annotated\\.csv$")][]
}), fill = TRUE)

len <- rbindlist(lapply(len_files, function(f) {
  d <- tryCatch(fread(f, header = FALSE, sep = "\t",
                      col.names = c("sample", "source", "kind", "key", "value")),
                error = function(e) NULL)
  d
}), fill = TRUE)

# ---- 2. per-sample summary ---------------------------------------------------
read_stats <- data.table()
if (nrow(len)) {
  read_stats <- dcast(len[kind == "stat"], sample + source ~ key, value.var = "value")
}

# A sample with no viral hits has no annotated CSV and may have no mapping
# comparison, so the row is seeded from the label when nothing else names it.
seeded <- sort(unique(c(ann$sample, cmp$sample, read_stats$sample)))
if (!length(seeded) && SAMPLE_MODE) seeded <- opt$sample
per_sample <- data.table(sample = seeded)

if (nrow(read_stats)) {
  raw <- read_stats[source == "raw",  .(sample, raw_reads = n_reads, raw_bases = total_bases)]
  hiv <- read_stats[source == "hiv",  .(sample, hiv_reads = n_reads)]
  if (nrow(raw)) per_sample <- merge(per_sample, raw, by = "sample", all.x = TRUE)
  if (nrow(hiv)) per_sample <- merge(per_sample, hiv, by = "sample", all.x = TRUE)
}

if (nrow(ann)) {
  has <- function(col) col %in% names(ann)
  agg <- ann[, {
    sites <- if (has("chromosome") && has("integration_pos"))
      uniqueN(paste(chromosome, integration_pos)) else NA_integer_
    clones <- if (has("CLONE_ID")) uniqueN(CLONE_ID[!is.na(CLONE_ID) & CLONE_ID != ""]) else NA_integer_
    reads <- if (has("READ")) uniqueN(READ) else .N
    .(integration_reads = reads, integration_sites = sites, clones = clones)
  }, by = sample]
  per_sample <- merge(per_sample, agg, by = "sample", all.x = TRUE)
}

if (nrow(cmp) && all(c("Reference", "Mapped_Reads") %in% names(cmp))) {
  sort_col <- if ("Score" %in% names(cmp)) "Score" else "Mapped_Reads"
  best <- cmp[order(sample, -get(sort_col))][, .SD[1], by = sample][
            , .(sample, best_reference = Reference, best_ref_mapped_reads = Mapped_Reads)]
  per_sample <- merge(per_sample, best, by = "sample", all.x = TRUE)
}

if ("raw_reads" %in% names(per_sample) && "hiv_reads" %in% names(per_sample)) {
  per_sample[, pct_hiv := ifelse(is.na(raw_reads) | raw_reads == 0, NA_real_,
                                 round(100 * hiv_reads / raw_reads, 3))]
}

# ---- 3. build the sections ---------------------------------------------------
num_cols <- c("raw_reads", "raw_bases", "hiv_reads", "integration_reads",
              "integration_sites", "clones", "best_ref_mapped_reads")

summary_tbl <- safely(function() {
  d <- copy(per_sample)
  for (cl in intersect(num_cols, names(d))) d[, (cl) := fmt_n(get(cl))]
  tbl(d, "One row per sample. 'hiv_reads' are reads that hit the viral panel; 'clones' counts distinct CLONE_IDs.")
}, "Per-sample summary")

totals_html <- safely(function() {
  n_samples <- nrow(per_sample)
  tile <- function(lab, val) paste0('<div class="tile"><div class="v">', val,
                                    '</div><div class="l">', esc(lab), "</div></div>")
  vals <- if (SAMPLE_MODE) character(0) else tile("Samples", fmt_n(n_samples))
  if ("raw_reads" %in% names(per_sample))
    vals <- c(vals, tile("Raw reads", fmt_n(sum(per_sample$raw_reads, na.rm = TRUE))))
  if ("hiv_reads" %in% names(per_sample))
    vals <- c(vals, tile("Viral-hit reads", fmt_n(sum(per_sample$hiv_reads, na.rm = TRUE))))
  if ("integration_reads" %in% names(per_sample))
    vals <- c(vals, tile("Integration reads", fmt_n(sum(per_sample$integration_reads, na.rm = TRUE))))
  if ("integration_sites" %in% names(per_sample))
    vals <- c(vals, tile("Integration sites", fmt_n(sum(per_sample$integration_sites, na.rm = TRUE))))
  if ("clones" %in% names(per_sample))
    vals <- c(vals, tile("Clones", fmt_n(sum(per_sample$clones, na.rm = TRUE))))
  paste0('<div class="tiles">', paste(vals, collapse = ""), "</div>")
}, "Run totals")

genome_html <- safely(function() {
  if (!nrow(cmp)) return('<p class="muted">No *_mapping_comparison.txt files found.</p>')
  d <- cmp[, .(sample, Reference, Mapped_Reads,
               Avg_MAPQ = if ("Avg_MAPQ" %in% names(cmp)) Avg_MAPQ else NA)]
  p <- NULL
  if (HAS_GGPLOT) {
    top <- d[order(-Mapped_Reads)][, head(.SD, 10), by = sample]
    p <- ggplot(top, aes(x = reorder(Reference, Mapped_Reads), y = Mapped_Reads)) +
      geom_col(fill = "#2c7fb8") + coord_flip() +
      facet_by_sample("free") +
      labs(x = "Viral reference", y = "Reads mapped") +
      theme_bw(base_size = 9)
  }
  paste0(plot_html(p, "reads_per_genome.png", height = max(320, 150 * ceiling(uniqueN(d$sample) / 3))),
         tbl(d[order(sample, -Mapped_Reads)], "Reads mapped to each viral reference, per sample."))
}, "Reads per viral genome")

sites_html <- safely(function() {
  if (!nrow(ann) || !all(c("chromosome", "integration_pos") %in% names(ann)))
    return('<p class="muted">No annotated integration calls found.</p>')
  s <- unique(ann[grepl("^chr", chromosome) & !is.na(integration_pos),
                  .(sample, chromosome, integration_pos)])
  if (!nrow(s)) return('<p class="muted">No host integration sites called.</p>')

  per_chr <- s[, .N, by = .(sample, chromosome)][order(-N)]
  p1 <- p2 <- NULL
  if (HAS_GGPLOT) {
    p1 <- ggplot(per_chr, aes(x = chromosome, y = N, fill = sample)) +
      geom_col() + labs(x = NULL, y = "Integration sites") +
      theme_bw(base_size = 9) +
      theme(axis.text.x = element_text(angle = 60, hjust = 1))
    p2 <- ggplot(s, aes(x = integration_pos / 1e6, y = chromosome, colour = sample)) +
      geom_point(alpha = 0.7, size = 1.6) +
      labs(x = "Position (Mb)", y = NULL) + theme_bw(base_size = 9)
  }
  paste0(plot_html(p1, "sites_per_chrom.png", height = 360),
         plot_html(p2, "site_positions.png", height = 420),
         tbl(per_chr, "Integration sites per chromosome."))
}, "Integration sites")

clone_html <- safely(function() {
  if (!nrow(ann) || !("CLONE_ID" %in% names(ann)))
    return('<p class="muted">No CLONE_ID column in the annotated calls.</p>')
  cl <- ann[!is.na(CLONE_ID) & CLONE_ID != "", .N, by = .(sample, CLONE_ID)][order(-N)]
  if (!nrow(cl)) return('<p class="muted">No clones called.</p>')
  p <- NULL
  if (HAS_GGPLOT) {
    p <- ggplot(cl, aes(x = N)) +
      geom_histogram(binwidth = 1, fill = "#756bb1") +
      facet_by_sample("free_y") +
      labs(x = "Reads supporting a clone", y = "Clones") + theme_bw(base_size = 9)
  }
  paste0(plot_html(p, "clone_sizes.png", height = max(320, 150 * ceiling(uniqueN(cl$sample) / 3))),
         tbl(head(cl, 40), "Largest clones by supporting reads (top 40)."))
}, "Clones")

len_html <- safely(function() {
  if (!nrow(len)) return('<p class="muted">No *.readlen.tsv files found.</p>')
  h <- len[kind == "hist"]
  if (!nrow(h)) return('<p class="muted">No read-length histogram rows.</p>')
  h[, `:=`(bin = as.numeric(key), count = as.numeric(value))]
  h[, source := ifelse(source == "raw", "All reads", "Viral-hit reads")]
  p <- NULL
  if (HAS_GGPLOT) {
    # Proportion within each sample/source so the two curves are comparable
    # even though viral-hit reads are a small subset.
    h[, frac := count / sum(count), by = .(sample, source)]
    p <- ggplot(h, aes(x = bin / 1000, y = frac, colour = source)) +
      geom_step(linewidth = 0.6) +
      facet_by_sample("free_y") +
      labs(x = "Read length (kb)", y = "Fraction of reads", colour = NULL) +
      theme_bw(base_size = 9) + theme(legend.position = "top")
  }
  stat_tbl <- data.table()
  if (nrow(read_stats)) {
    stat_tbl <- copy(read_stats)
    stat_tbl[, source := ifelse(source == "raw", "All reads", "Viral-hit reads")]
    for (cl in intersect(c("n_reads", "total_bases", "min_len", "max_len"), names(stat_tbl)))
      stat_tbl[, (cl) := fmt_n(get(cl))]
  }
  paste0(plot_html(p, "read_lengths.png", height = max(340, 160 * ceiling(uniqueN(h$sample) / 3))),
         tbl(stat_tbl, "Read-length summary. Viral-hit lengths are whole-read lengths, not the viral span."))
}, "Read lengths")

# ---- 4. write the page -------------------------------------------------------
css <- "
body{font-family:-apple-system,Segoe UI,Roboto,Helvetica,Arial,sans-serif;margin:0;padding:32px;
     color:#1a1a1a;background:#fff;max-width:1180px}
h1{font-size:22px;margin:0 0 4px} h2{font-size:16px;margin:34px 0 10px;padding-bottom:6px;
   border-bottom:2px solid #e3e3e3} .sub{color:#666;font-size:13px;margin:0 0 20px}
table{border-collapse:collapse;font-size:12px;margin:10px 0;width:100%}
th,td{border:1px solid #ddd;padding:4px 8px;text-align:left} th{background:#f5f7fa}
tbody tr:nth-child(even){background:#fafbfc}
img{max-width:100%;height:auto;margin:10px 0;border:1px solid #eee;border-radius:4px}
.muted{color:#888;font-style:italic;font-size:13px} .cap{color:#555;font-size:12px;margin:6px 0 2px}
.tiles{display:flex;flex-wrap:wrap;gap:12px;margin:16px 0}
.tile{border:1px solid #e3e3e3;border-radius:6px;padding:12px 18px;min-width:120px;background:#fbfcfd}
.tile .v{font-size:20px;font-weight:600} .tile .l{font-size:11px;color:#666;text-transform:uppercase}
"

html <- paste0(
  "<!doctype html><html><head><meta charset='utf-8'>",
  "<title>", esc(TITLE), " - diagnostics</title><style>", css, "</style></head><body>",
  "<h1>", esc(TITLE), if (SAMPLE_MODE) " - sample diagnostics" else " - pipeline diagnostics", "</h1>",
  '<p class="sub">Generated ', esc(format(Sys.time(), "%Y-%m-%d %H:%M")), "</p>",
  totals_html,
  section(if (SAMPLE_MODE) "Summary" else "Per-sample summary", summary_tbl),
  section("Reads mapped to each viral genome", genome_html),
  section("Integration sites", sites_html),
  section("Clones", clone_html),
  section("Read lengths", len_html),
  "</body></html>")

writeLines(html, opt$out, useBytes = TRUE)
cat(sprintf("[diagnostics] wrote %s (%.1f KB)\n", opt$out, file.info(opt$out)$size / 1024))
