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
  make_option("--db",       type = "character", default = NULL,
              help = "Also write every annotated.csv concatenated to this path"),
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

# Above this many samples, a grid of small panels is unreadable, so the
# cross-sample views switch to a form that stays legible as samples grow:
# a heatmap instead of faceted bars, one box per sample instead of faceted
# histograms, and two source panels instead of one panel per sample.
MANY <- 6L
# Colourbar breaks for a log1p fill: round values spread over the range, so
# the labels do not pile up at the high end of the bar.
hm_breaks <- function(v) {
  v <- v[is.finite(v)]
  if (!length(v) || max(v) <= 0) return(0)
  b <- unique(round(expm1(seq(0, log1p(max(v)), length.out = 5))))
  b[b >= 0]
}
n_distinct_samples <- function(x) length(unique(x[!is.na(x)]))
# Height that grows with the number of rows a plot actually needs.
grid_height <- function(n, per_row = 3, row_px = 170, floor_px = 340) {
  max(floor_px, row_px * ceiling(n / per_row))
}

# ---- small helpers -----------------------------------------------------------
esc <- function(x) {
  x <- as.character(x); x[is.na(x)] <- ""
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;",  x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}
fmt_n <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  # format = "d" coerces to int32 and yields NA past 2^31; a HiFi run has
  # tens of Gbases, so stay in double precision.
  ifelse(is.na(x), "-", formatC(x, format = "f", digits = 0, big.mark = ","))
}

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
  d <- tryCatch(fread(f, fill = TRUE, integer64 = "double"), error = function(e) NULL)
  if (is.null(d) || !nrow(d)) return(NULL)
  d[, sample := sample_of(f, "_mapping_comparison\\.txt$")][]
}), fill = TRUE)

ann <- rbindlist(lapply(ann_files, function(f) {
  d <- tryCatch(fread(f, fill = TRUE, integer64 = "double"), error = function(e) NULL)
  if (is.null(d) || !nrow(d)) return(NULL)
  d[, sample := sample_of(f, "\\.annotated\\.csv$")][]
}), fill = TRUE)

len <- rbindlist(lapply(len_files, function(f) {
  d <- tryCatch(fread(f, header = FALSE, sep = "\t", integer64 = "double",
                      col.names = c("sample", "source", "kind", "key", "value")),
                error = function(e) NULL)
  d
}), fill = TRUE)

# total_bases for a HiFi run exceeds int32, so fread would type the column as
# integer64. Without the bit64 package installed, as.numeric() on integer64
# reinterprets the raw 8 bytes as a double and yields ~1e-320 garbage, which
# surfaced as zeroed read counts everywhere. integer64 = "double" above reads
# such values straight into doubles instead, so no bit64 dependency is added
# to the R container. This line then only guards a genuinely non-numeric cell.
# key must stay character: it holds the bin start on hist rows but the stat
# name ("n_reads", "total_bases", ...) on stat rows, and the hist section
# converts it to a number locally where that is the right reading.
if (nrow(len)) len[, value := suppressWarnings(as.numeric(value))]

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
  # The reference names are long accessions; the panel label is the useful part.
  d[, ref_short := sub("\\.sorted$", "", Reference)]
  ns <- n_distinct_samples(d$sample)
  p <- NULL
  if (HAS_GGPLOT && ns > MANY) {
    # A grid of 13 bar panels is unreadable. One cell per sample x reference
    # stays legible however many samples there are, and the winning reference
    # per sample is still obvious as the darkest cell in its column.
    p <- ggplot(d, aes(x = sample, y = ref_short, fill = Mapped_Reads)) +
      geom_tile(colour = "white", linewidth = 0.3) +
      # log1p keeps a 3-read sample visible next to a 1,500-read one. Breaks are
      # chosen on the raw scale and thinned, because evenly spaced log breaks
      # collide at the top of the bar.
      scale_fill_gradient(low = "#eaf3f8", high = "#08519c", trans = "log1p",
                          breaks = hm_breaks(d$Mapped_Reads),
                          labels = function(v) formatC(v, format = "f", digits = 0, big.mark = ",")) +
      labs(x = NULL, y = NULL, fill = "Reads mapped") +
      theme_bw(base_size = 9) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1),
            panel.grid = element_blank(), legend.position = "right")
  } else if (HAS_GGPLOT) {
    top <- d[order(-Mapped_Reads)][, head(.SD, 10), by = sample]
    p <- ggplot(top, aes(x = reorder(ref_short, Mapped_Reads), y = Mapped_Reads)) +
      geom_col(fill = "#2c7fb8") + coord_flip() +
      facet_by_sample("free") +
      labs(x = "Viral reference", y = "Reads mapped") +
      theme_bw(base_size = 9)
  }
  h <- if (ns > MANY) max(360, 26 * n_distinct_samples(d$ref_short) + 120) else grid_height(ns)
  paste0(plot_html(p, "reads_per_genome.png", height = h),
         '<p class="cap">Mapped_Reads counts SAM alignment records, not distinct reads: ',
         'secondary and supplementary alignments are included, so a chimeric ',
         'virus-host read contributes several. It is therefore larger than the ',
         'viral-hit read count in the summary above.</p>',
         tbl(d[order(sample, -Mapped_Reads)][, .(sample, Reference = ref_short, Mapped_Reads, Avg_MAPQ)],
             "Reads mapped to each viral reference, per sample."))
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
  ns <- n_distinct_samples(cl$sample)
  p <- NULL
  if (HAS_GGPLOT && ns > MANY) {
    # One box per sample: clone-size spread stays comparable across samples
    # without shrinking each histogram to a few pixels.
    p <- ggplot(cl, aes(x = sample, y = N)) +
      geom_boxplot(outlier.size = 0.6, fill = "#dadaeb", linewidth = 0.35) +
      geom_jitter(width = 0.18, height = 0, alpha = 0.45, size = 0.8, colour = "#54278f") +
      labs(x = NULL, y = "Reads supporting a clone") +
      theme_bw(base_size = 9) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  } else if (HAS_GGPLOT) {
    p <- ggplot(cl, aes(x = N)) +
      geom_histogram(binwidth = 1, fill = "#756bb1") +
      facet_by_sample("free_y") +
      labs(x = "Reads supporting a clone", y = "Clones") + theme_bw(base_size = 9)
  }
  n_per_sample <- cl[, .(clones = .N, largest = max(N)), by = sample][order(-clones)]
  paste0(plot_html(p, "clone_sizes.png", height = if (ns > MANY) 400 else grid_height(ns)),
         tbl(n_per_sample, "Clones called per sample, and the largest clone size."),
         tbl(head(cl, 40), "Largest clones by supporting reads (top 40)."))
}, "Clones")

# ---- proviral structure -----------------------------------------------------
# findHIVSIVGeneRegionsV9.6 writes MATCH_TYPE, the IPDA_* probe calls and
# EPISOME_FLAG per read; merge_annotated_viral.R folds them into annotated.csv,
# so no extra input is needed. annotated.csv has one row per read per site, so
# everything here is deduplicated to one row per read first.
MATCH_LEVELS <- c("INTACT", "PUTATIVELY INTACT", "INDETERMINATE",
                  "INTERNAL DELETION", "TRUNCATED", "HEAVILY TRUNCATED")
MATCH_COLOURS <- c("INTACT"            = "#1a7f37",
                   "PUTATIVELY INTACT" = "#6cc24a",
                   "INDETERMINATE"     = "#b8b8b8",
                   "INTERNAL DELETION" = "#f0a93b",
                   "TRUNCATED"         = "#e06c3b",
                   "HEAVILY TRUNCATED" = "#a81f1f")

proviral_html <- safely(function() {
  if (!nrow(ann) || !("MATCH_TYPE" %in% names(ann)))
    return('<p class="muted">No MATCH_TYPE column in the annotated calls - the proviral BLAST screen produced nothing to summarise.</p>')
  key <- intersect(c("sample", "READ"), names(ann))
  pv <- unique(ann, by = key)
  pv[, MATCH_TYPE := toupper(trimws(as.character(MATCH_TYPE)))]
  pv <- pv[!is.na(MATCH_TYPE) & MATCH_TYPE != ""]
  if (!nrow(pv)) return('<p class="muted">No proviral structure calls.</p>')

  lev <- c(intersect(MATCH_LEVELS, unique(pv$MATCH_TYPE)), setdiff(unique(pv$MATCH_TYPE), MATCH_LEVELS))
  pv[, MATCH_TYPE := factor(MATCH_TYPE, levels = lev)]

  counts <- pv[, .N, by = .(sample, MATCH_TYPE)]
  counts[, frac := N / sum(N), by = sample]

  p1 <- p2 <- NULL
  if (HAS_GGPLOT) {
    cols <- MATCH_COLOURS[lev]
    cols[is.na(cols)] <- "#777777"
    names(cols) <- lev
    # Proportion, so samples with very different read depth stay comparable;
    # the absolute counts are in the table below.
    p1 <- ggplot(counts, aes(x = sample, y = frac, fill = MATCH_TYPE)) +
      geom_col(width = 0.8) +
      scale_fill_manual(values = cols, drop = FALSE) +
      scale_y_continuous(labels = function(v) paste0(round(100 * v), "%")) +
      labs(x = NULL, y = "Share of viral reads", fill = NULL) +
      theme_bw(base_size = 9) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right")
    if (SAMPLE_MODE) p1 <- p1 + theme(axis.text.x = element_blank())
  }

  # IPDA probe calls: the intactness assay readouts, when present.
  ipda_cols <- intersect(c("IPDA_PSI", "IPDA_RRE", "IPDA_INTACT",
                           "IPDA_LTR_GAG", "IPDA_POL", "IPDA_ENV",
                           "IPDA_V2_INTACT", "EPISOME_FLAG"), names(pv))
  ipda_tbl <- data.table()
  if (length(ipda_cols)) {
    ipda <- melt(pv[, c("sample", ipda_cols), with = FALSE], id.vars = "sample",
                 variable.name = "probe", value.name = "value")
    ipda[, pos := suppressWarnings(as.numeric(value))]
    ipda_tbl <- ipda[!is.na(pos), .(reads = .N, positive = sum(pos > 0),
                                    pct = round(100 * sum(pos > 0) / .N, 1)),
                     by = .(sample, probe)]
    if (HAS_GGPLOT && nrow(ipda_tbl)) {
      p2 <- ggplot(ipda_tbl, aes(x = probe, y = sample, fill = pct)) +
        geom_tile(colour = "white", linewidth = 0.3) +
        scale_fill_gradient(low = "#f7f7f7", high = "#08519c", limits = c(0, 100)) +
        labs(x = NULL, y = NULL, fill = "% reads positive") +
        theme_bw(base_size = 9) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
    }
  }

  wide <- dcast(counts, sample ~ MATCH_TYPE, value.var = "N", fill = 0, drop = FALSE)
  nsm <- n_distinct_samples(counts$sample)
  paste0(plot_html(p1, "proviral_types.png", height = if (SAMPLE_MODE) 260 else max(320, 22 * nsm + 150)),
         tbl(wide, "Reads per proviral structure call (MATCH_TYPE), deduplicated to one row per read."),
         if (!is.null(p2)) plot_html(p2, "proviral_ipda.png", height = max(300, 22 * nsm + 140)) else "",
         if (nrow(ipda_tbl)) tbl(ipda_tbl[order(sample, probe)],
            "IPDA probe calls: reads scored, reads positive, and the percentage positive.") else "")
}, "Proviral structure")

len_html <- safely(function() {
  if (!nrow(len)) return('<p class="muted">No *.readlen.tsv files found.</p>')
  h <- len[kind == "hist"]
  if (!nrow(h)) return('<p class="muted">No read-length histogram rows.</p>')
  h[, `:=`(bin = as.numeric(key), count = as.numeric(value))]
  h[, source := ifelse(source == "raw", "All reads", "Viral-hit reads")]
  ns <- n_distinct_samples(h$sample)
  p <- NULL
  if (HAS_GGPLOT) {
    # Proportion within each sample/source so the two curves are comparable
    # even though viral-hit reads are a small subset.
    # A source with no reads at all (a sample with no viral hits) would give
    # frac = NaN and a warning from geom_step; drop those groups instead.
    h <- h[, if (sum(count) > 0) .SD, by = .(sample, source)]
    h[, frac := count / sum(count), by = .(sample, source)]
    if (ns > MANY) {
      # Two panels, one per source, with every sample overlaid: comparing
      # samples is the point here, and it does not shrink with sample count.
      p <- ggplot(h, aes(x = bin / 1000, y = frac, colour = sample)) +
        geom_step(linewidth = 0.5) +
        facet_wrap(~ source, ncol = 1, scales = "free_y") +
        labs(x = "Read length (kb)", y = "Fraction of reads", colour = NULL) +
        theme_bw(base_size = 9) + theme(legend.position = "right")
    } else {
      p <- ggplot(h, aes(x = bin / 1000, y = frac, colour = source)) +
        geom_step(linewidth = 0.6) +
        facet_by_sample("free_y") +
        labs(x = "Read length (kb)", y = "Fraction of reads", colour = NULL) +
        theme_bw(base_size = 9) + theme(legend.position = "top")
    }
  }
  stat_tbl <- data.table()
  if (nrow(read_stats)) {
    stat_tbl <- copy(read_stats)
    stat_tbl[, source := ifelse(source == "raw", "All reads", "Viral-hit reads")]
    for (cl in intersect(c("n_reads", "total_bases", "min_len", "max_len"), names(stat_tbl)))
      stat_tbl[, (cl) := fmt_n(get(cl))]
  }
  paste0(plot_html(p, "read_lengths.png", height = if (ns > MANY) 560 else grid_height(ns, row_px = 160)),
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
  section("Proviral structure", proviral_html),
  section("Read lengths", len_html),
  "</body></html>")

# ---- 5. combined database ----------------------------------------------------
# Every sample's annotated.csv in one table, with a leading sample column, so
# the whole run can be loaded in one read. Written from the same already-staged
# files the report is built from, and columns are unioned (fill = TRUE) so a
# sample missing a column does not drop the others.
if (!is.null(opt$db) && nzchar(opt$db)) {
  ok <- tryCatch({
    if (!nrow(ann)) {
      cat("[diagnostics] no annotated.csv files - combined database not written\n")
    } else {
      db <- copy(ann)
      setcolorder(db, c("sample", setdiff(names(db), "sample")))
      fwrite(db, opt$db, sep = ",", quote = TRUE, na = "")
      cat(sprintf("[diagnostics] wrote %s (%d rows, %d cols, %.1f KB)\n",
                  opt$db, nrow(db), ncol(db), file.info(opt$db)$size / 1024))
    }
    TRUE
  }, error = function(e) {
    cat(sprintf("[diagnostics] combined database failed: %s\n", conditionMessage(e))); FALSE
  })
}

writeLines(html, opt$out, useBytes = TRUE)
cat(sprintf("[diagnostics] wrote %s (%.1f KB)\n", opt$out, file.info(opt$out)$size / 1024))
