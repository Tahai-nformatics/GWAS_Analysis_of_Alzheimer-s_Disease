# BMIN5210 final project - Alzheimer's disease GWAS
# Bellenguez et al. (2022), GCST90027158, GRCh38
# https://doi.org/10.1038/s41588-022-01024-z
# Gene reference: Ensembl release 113
# Run from the project folder: source("GWAS_code_fixed.R")
# install.packages(c("data.table", "R.utils", "flextable", "officer", "msigdbr", "png"))

# 1. Packages and data
required <- c("data.table", "R.utils", "flextable", "officer", "msigdbr", "png")
missing <- required[!vapply(required, requireNamespace,
                            logical(1), quietly = TRUE)]
if (length(missing)) {
  stop("Install missing packages: ", paste(missing, collapse = ", "))
}
library(data.table)
library(flextable)

 Read the GWAS data from the course directory.
input_file <- path.expand(getOption(
  "gwas.input_file",
  "~/P00_Final_Project_Data/GCST90027158_buildGRCh38.tsv.gz"
))

if (!file.exists(input_file)) stop("GWAS input not found: ", input_file)
output_dir <- file.path(getwd(), "outputs")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(output_dir) || file.access(output_dir, 2L) != 0L) {
  stop("Cannot write to output directory: ", output_dir)
}
output_dir <- normalizePath(output_dir, mustWork = TRUE)
out <- function(filename) file.path(output_dir, filename)
cat("Input file:", normalizePath(input_file), "\n")
cat("Output directory:", output_dir, "\n")
show_plot <- getOption("gwas.show.plot",
                       interactive() || "IRkernel" %in% loadedNamespaces())

# Check each export as soon as it is written.
check_output <- function(filename) {
  path <- out(filename)
  if (!file.exists(path) || is.na(file.size(path)) || file.size(path) <= 0) {
    stop("Output was not written: ", path)
  }
  cat("Saved:", path, "\n")
  invisible(path)
}
options(timeout = max(3600, getOption("timeout")))
make_qq_plot <- FALSE  # Set TRUE to save the QQ plot as well.

# Download to a temporary file so an incomplete download is not reused.
download_to <- function(url, dest) {
  tmp <- tempfile(tmpdir = dirname(dest), fileext = ".download")
  on.exit(unlink(tmp), add = TRUE)
  status <- download.file(url, tmp, mode = "wb", method = "libcurl")
  if (status != 0 || !file.exists(tmp) || file.size(tmp) == 0) {
    stop("Download failed: ", url)
  }
  if (!file.rename(tmp, dest)) stop("Could not save ", dest)
}

# Load only the columns needed. Keep P-values as text to avoid underflow.
needed <- c("variant_id", "variant_alternate_id", "chromosome",
            "base_pair_location", "effect_allele", "other_allele",
            "effect_allele_frequency", "beta", "odds_ratio",
            "ci_lower", "ci_upper", "p_value")
header_connection <- gzfile(input_file, open = "rt")
header <- strsplit(readLines(header_connection, n = 1L), "\t",
                   fixed = TRUE)[[1L]]
close(header_connection)
if (!all(needed %in% header)) {
  stop("Missing expected GWAS columns: ",
       paste(setdiff(needed, header), collapse = ", "))
}
gwas <- fread(input_file, select = needed,
              colClasses = c(p_value = "character"))
n_original <- nrow(gwas)
cat("Input dimensions:", n_original, "rows;", length(header),
    "columns in source file\n")

# Use the coordinate/allele ID when an rsID is missing.
gwas[, SNP := variant_id]
gwas[is.na(SNP) | SNP == "" | SNP == ".", SNP := variant_alternate_id]

# 2. Quality control and P-value transformation
# For very small P-values, calculate -log10(P) directly from scientific notation.
p_numeric <- suppressWarnings(as.numeric(gwas$p_value))
logp <- rep(NA_real_, n_original)
valid <- is.finite(p_numeric) & p_numeric > 0 & p_numeric <= 1
logp[valid] <- -log10(p_numeric[valid])

tiny <- which(is.finite(p_numeric) & p_numeric >= 0 & p_numeric < 1e-300)
raw_tiny <- trimws(gwas$p_value[tiny])
scientific <- grepl("^[+]?[0-9]*\\.?[0-9]+[eE][+-]?[0-9]+$", raw_tiny)
coef <- suppressWarnings(as.numeric(sub("[eE].*$", "", raw_tiny)))
expo <- suppressWarnings(as.numeric(sub("^.*[eE]", "", raw_tiny)))
recover <- which(scientific & is.finite(coef) & coef > 0 & is.finite(expo))
logp[tiny[recover]] <- -(log10(coef[recover]) + expo[recover])

# Exclude zeros and other P-values whose significance cannot be recovered.
zero_p <- sum(!is.na(p_numeric) & p_numeric == 0 & is.na(logp))
n_recovered <- length(recover)
rm(p_numeric, valid, tiny, raw_tiny, scientific, coef, expo, recover)

# Keep row indices to recover the original records; rsIDs may not be unique.
plot_df <- gwas[, .(Row = .I, Chromosome = chromosome,
                    Position = base_pair_location)]
plot_df[, logP := logp]
rm(logp)
plot_df <- plot_df[Chromosome %in% 1:22 &
                     !is.na(Position) & Position > 0 &
                     is.finite(logP) & logP >= 0]
stopifnot(nrow(plot_df) > 0L)
n_qc <- nrow(plot_df)
cat("Retained autosomal variants:", n_qc, "\n")
cat("Excluded rows:", n_original - n_qc, "\n")
cat("Extreme scientific-notation P-values recovered:", n_recovered, "\n")
cat("Unresolved zero P-values:", zero_p, "\n")

# 3. Genome-wide significant associations
cat("Section 3: Significant associations\n")
# Apply P < 5e-8 to the full dataset and rank by -log10(P).
threshold <- 5e-8
log_threshold <- -log10(threshold)
sig <- plot_df[logP > log_threshold]
if (!nrow(sig)) stop("No significant associations found after QC.")
setorder(sig, -logP, Row)
top_snps <- gwas[sig$Row, .(
  SNP, Chr = chromosome, Position = base_pair_location,
  EA = effect_allele, OA = other_allele,
  EAF = effect_allele_frequency, Beta = beta, OR = odds_ratio,
  CI_lower = ci_lower, CI_upper = ci_upper, P_value = p_value
)]
top_snps[, `:=`(Row = sig$Row, logP = sig$logP)]

# Label one lead per chromosome to avoid crowding at APOE.
# These are not LD-independent signals.
lead_per_chr <- top_snps[!duplicated(Chr)]
setorder(lead_per_chr, -logP, Row)
lead5 <- head(lead_per_chr, 5L)
if (nrow(lead5) < 3L) {
  warning("Fewer than three chromosomes have significant associations.")
}
cat("Significant variants:", nrow(top_snps), "\n")

# 4. Positional gene annotation
cat("Section 4: Gene annotation\n")
# Cache the GRCh38 protein-coding genes from Ensembl 113 for reuse.
reference_file <- "Ensembl113_GRCh38_gene_reference.tsv"
gtf_url <- paste0("https://ftp.ensembl.org/pub/release-113/gtf/",
                  "homo_sapiens/Homo_sapiens.GRCh38.113.gtf.gz")

# Read the gene name or biotype from the GTF attributes.
get_attribute <- function(x, key) {
  pattern <- paste0('(?:^|;[[:space:]]*)', key,
                    '[[:space:]]+"([^\"]+)"')
  hits <- regmatches(x, regexec(pattern, x, perl = TRUE))
  vapply(hits, function(h) if (length(h) >= 2L) h[2L] else NA_character_,
         character(1))
}

# Read the GTF in chunks and keep only gene records to save memory.
read_gene_gtf <- function(path) {
  con <- gzfile(path, open = "rt")
  on.exit(close(con), add = TRUE)
  chunks <- list()
  repeat {
    lines <- readLines(con, n = 100000L, warn = FALSE)
    if (!length(lines)) break
    lines <- lines[grepl("^[^#\\t]+\\t[^\\t]+\\tgene\\t", lines, perl = TRUE)]
    if (!length(lines)) next
    fields <- strsplit(lines, "\t", fixed = TRUE)
    fields <- fields[lengths(fields) == 9L]
    if (!length(fields)) next
    mat <- t(vapply(fields, identity, character(9L)))
    genes <- data.table(
      Chr = suppressWarnings(as.integer(mat[, 1L])),
      Start = as.integer(mat[, 4L]),
      End = as.integer(mat[, 5L]),
      Gene = get_attribute(mat[, 9L], "gene_name"),
      Biotype = get_attribute(mat[, 9L], "gene_biotype")
    )
    genes <- genes[Chr %in% 1:22 & Biotype == "protein_coding" &
                     !is.na(Gene) & nzchar(Gene) &
                     !is.na(Start) & !is.na(End) & Start <= End]
    if (nrow(genes)) chunks[[length(chunks) + 1L]] <- genes
  }
  if (!length(chunks)) stop("No valid gene features found in Ensembl GTF.")
  unique(rbindlist(chunks), by = c("Chr", "Start", "End", "Gene"))
}

valid_reference <- function(x) {
  all(c("Chr", "Start", "End", "Gene", "Biotype") %in% names(x)) &&
    nrow(x) > 10000L && all(1:22 %in% x$Chr) &&
    all(!is.na(x$Gene) & nzchar(x$Gene)) &&
    all(is.finite(x$Start) & is.finite(x$End) & x$Start <= x$End) &&
    all(!is.na(x$Biotype) & x$Biotype == "protein_coding")
}

build_gene_reference <- function() {
  tmp <- tempfile(fileext = ".gtf.gz")
  on.exit(unlink(tmp), add = TRUE)
  download_to(gtf_url, tmp)
  read_gene_gtf(tmp)
}
if (file.exists(reference_file)) {
  genes <- fread(reference_file)
} else {
  genes <- build_gene_reference()
  if (!valid_reference(genes)) stop("Incomplete Ensembl gene reference.")
  fwrite(genes, reference_file, sep = "\t")
}
if (!valid_reference(genes)) {
  stop("Invalid cached gene reference. Remove ", reference_file,
       " and rerun to rebuild it.")
}
genes_by_chr <- split(genes, genes$Chr)
cat("Protein-coding gene reference records:", nrow(genes), "\n")

# Map the variant start to overlapping genes, or the closest gene boundary.
# Keep ties; proximity does not establish causality.
map_gene <- function(chr, pos) {
  g <- genes_by_chr[[as.character(chr)]]
  if (is.null(g) || !nrow(g)) stop("No gene reference for chromosome ", chr)
  distance <- pmax(g$Start - pos, pos - g$End, 0)
  d <- min(distance)
  list(Gene = paste(sort(unique(g$Gene[distance == d])), collapse = "/"),
       Mapping = if (d == 0) "Overlapping" else "Nearest",
       Distance_bp = d)
}

# Map only the variants needed for the table and plot, matching by row ID.
targets <- unique(rbindlist(list(head(top_snps, 10L), lead5),
                            use.names = TRUE), by = "Row")
annotation <- rbindlist(Map(map_gene, targets$Chr, targets$Position))
targets[, `:=`(Gene = annotation$Gene, Mapping = annotation$Mapping,
               Distance_bp = annotation$Distance_bp)]
stopifnot(all(!is.na(targets$Gene) & nzchar(targets$Gene)))
top10 <- targets[match(head(top_snps$Row, 10L), Row)]
label_df <- targets[match(lead5$Row, Row)]
stopifnot(identical(top10$Row, head(top_snps$Row, 10L)),
          identical(label_df$Row, lead5$Row))

# Keep gene annotations with the significant variants in a single export.
top_snps[, `:=`(Gene = NA_character_, Mapping = "Not annotated",
                Distance_bp = NA_real_)]
top_snps[targets, on = "Row", `:=`(Gene = i.Gene, Mapping = i.Mapping,
                                   Distance_bp = i.Distance_bp)]
top_snps[, `:=`(In_top10_table = Row %in% top10$Row,
                In_manhattan_labels = Row %in% label_df$Row)]
fwrite(top_snps, out("Significant_Variants.tsv"), sep = "\t", na = "NA")
check_output("Significant_Variants.tsv")

# 5. Manhattan plot
cat("Section 5: Manhattan plot\n")
# Keep all P < 1e-4 hits and sample up to 500,000 background variants.
# Sampling is only for the figure.
set.seed(42)
background <- which(plot_df$logP <= 4)
background_sample <- if (length(background)) {
  background[sample.int(length(background), min(length(background), 500000L))]
} else integer(0L)
plot_subset <- rbindlist(list(plot_df[logP > 4], plot_df[background_sample]))
rm(background, background_sample)

# Calculate chromosome offsets from the full dataset.
chr_layout <- plot_df[, .(Length = max(as.numeric(Position))), by = Chromosome]
setorder(chr_layout, Chromosome)
gap <- 5e6
chr_layout[, Offset := c(0, head(cumsum(Length + gap), -1L))]
chr_layout[, Midpoint := Offset + Length / 2]
offset <- setNames(chr_layout$Offset, chr_layout$Chromosome)
plot_subset[, X := as.numeric(Position) + offset[as.character(Chromosome)]]
label_df[, X := as.numeric(Position) + offset[as.character(Chr)]]
stopifnot(all(label_df$Row %in% plot_subset$Row), all(is.finite(label_df$X)))

# Cap the plotted values at 60 and leave space for the five labels.
y_cap <- 60
x_end <- max(chr_layout$Offset + chr_layout$Length)
setorder(label_df, X)
label_x <- if (nrow(label_df) == 1L) x_end / 2 else
  seq(0.10 * x_end, 0.90 * x_end, length.out = nrow(label_df))
label_y <- y_cap + 12
label_text <- paste0(label_df$SNP, "\n(", label_df$Gene, ")")

grDevices::png(out("AD_Manhattan_Annotated.png"), width = 4200, height = 1800,
               res = 300, bg = "white")
par(mar = c(5, 5, 3, 1.5), xpd = FALSE)
plot(NA_real_, NA_real_, type = "n", xlim = c(0, x_end),
     ylim = c(0, y_cap + 18), axes = FALSE, xaxs = "i", yaxs = "i",
     xlab = "Chromosome", ylab = expression(-log[10](italic(P))),
     main = "Alzheimer's disease GWAS")
for (i in seq_len(nrow(chr_layout))) {
  chr <- chr_layout$Chromosome[i]
  d <- plot_subset[Chromosome == chr]
  points(d$X, pmin(d$logP, y_cap), pch = 16, cex = 0.22,
         col = if (chr %% 2L) "steelblue4" else "skyblue3")
}
axis(1, at = chr_layout$Midpoint, labels = chr_layout$Chromosome,
     cex.axis = 0.85, tick = FALSE)
axis(2, at = seq(0, y_cap, by = 10), las = 1)
box(bty = "l")
abline(h = log_threshold, col = "firebrick3", lty = 2, lwd = 1.3)
# Grey line marks the display cap.
abline(h = y_cap, col = "gray75", lty = 3)
segments(label_df$X, pmin(label_df$logP, y_cap), label_x, label_y - 3,
         col = "gray40", lwd = 1)
points(label_df$X, pmin(label_df$logP, y_cap), pch = 21,
       bg = "firebrick3", col = "white", cex = 1.3)
text(label_x, label_y, labels = label_text, cex = 0.85, font = 2)
mtext(paste0(nrow(label_df),
             " chromosome-level lead variants; gene symbols are positional candidates"),
      side = 3, line = 0.1, cex = 0.75)
dev.off()
check_output("AD_Manhattan_Annotated.png")

# 6. Genomic inflation and optional QQ plot
cat("Section 6: Genomic inflation\n")
# Use the full ranked distribution for lambda and the optional QQ plot.
observed <- sort(plot_df$logP, decreasing = TRUE)
n <- length(observed)
# Lambda GC = observed median chi-square / expected median (1 df).
# Use log probabilities to avoid underflow.
middle <- c(floor((n + 1) / 2), ceiling((n + 1) / 2))
median_chisq <- mean(qchisq(-observed[middle] * log(10), df = 1,
                            lower.tail = FALSE, log.p = TRUE))
lambda <- median_chisq / qchisq(0.5, df = 1)
cat("Genomic inflation factor:", round(lambda, 2), "\n")

# The QQ plot is optional; the report only uses lambda GC.
if (make_qq_plot) {
  ranks <- sort(unique(c(seq_len(min(10000L, n)),
                         round(exp(seq(0, log(n), length.out = 50000L))),
                         round(seq(1, n, length.out = 100000L)))))
  ranks <- ranks[ranks >= 1 & ranks <= n]
  expected_qq <- -log10((ranks - 0.5) / n)
  observed_qq <- observed[ranks]
  
  qq_cap <- 80
  png(out("AD_QQ_Plot.png"), width = 1800, height = 1800,
      res = 300, bg = "white")
  par(mar = c(5, 5, 4, 2))
  plot(expected_qq, observed_qq, pch = 16, cex = 0.3, col = "steelblue4",
       ylim = c(0, qq_cap), xlim = c(0, 8), xaxs = "i", yaxs = "i", las = 1,
       xlab = expression(Expected~~-log[10](italic(P))),
       ylab = expression(Observed~~-log[10](italic(P))),
       main = "Alzheimer's disease GWAS QQ plot")
  abline(0, 1, col = "firebrick3", lty = 2, lwd = 2)
  legend("topleft", legend = bquote(lambda[GC] == .(sprintf("%.2f", lambda))),
         bty = "n", cex = 1)
  mtext(paste0("Display restricted to observed -log10(P) <= ", qq_cap),
        side = 3, line = 0.2, cex = 0.7)
  dev.off()
}

# 7. Reactome pathway annotation
cat("Section 7: Reactome pathway annotation\n")
# Get human Reactome gene sets and record the database version used.
reactome <- as.data.table(msigdbr::msigdbr(
  species = "Homo sapiens", collection = "C2", subcollection = "CP:REACTOME"
))
stopifnot(nrow(reactome) > 0L)
cat("MSigDB version:", paste(unique(reactome$db_version), collapse = ", "), "\n")
cat("msigdbr version:", as.character(packageVersion("msigdbr")), "\n")

pathway_map <- unique(reactome[, .(gene_symbol, gs_name)])
pathway_map[, Pathway_size := uniqueN(gene_symbol), by = gs_name]
target_genes <- unique(unlist(strsplit(top10$Gene, "/", fixed = TRUE)))
gene_pathways <- pathway_map[gene_symbol %in% target_genes]

# Show up to two examples per variant, favouring smaller gene sets.
# This is pathway membership, not an enrichment test.
setorder(gene_pathways, Pathway_size, gs_name)
gene_pathways[, Pathway := gsub("_", " ", sub("^REACTOME_", "", gs_name))]

get_pathways <- function(gene) {
  if (is.na(gene) || !nzchar(gene)) return("No mapped pathway")
  symbols <- strsplit(gene, "/", fixed = TRUE)[[1L]]
  pathways <- unique(gene_pathways[gene_symbol %in% symbols, Pathway])
  if (!length(pathways)) return("No mapped pathway")
  paste(head(pathways, 2L), collapse = "; ")
}

top10[, Pathway := vapply(Gene, get_pathways, character(1))]

# 8. Top 10 variants table
cat("Section 8: Top 10 variants table\n")
# Format P-values from logP rather than converting back to numeric P.
format_p <- function(logP) {
  result <- rep(NA_character_, length(logP))
  ok <- is.finite(logP) & logP >= 0
  exponent <- floor(-logP[ok])
  mantissa <- signif(10^(-logP[ok] - exponent), 3)
  # Handle rounding of the mantissa to 10.
  carry <- mantissa >= 10
  mantissa[carry] <- mantissa[carry] / 10
  exponent[carry] <- exponent[carry] + 1
  result[ok] <- sprintf("%.2fE%+d", mantissa, as.integer(exponent))
  result
}
fmt_or <- function(or, lo, hi) {
  ifelse(is.finite(or) & is.finite(lo) & is.finite(hi),
         sprintf("%.3f (%.3f-%.3f)", or, lo, hi), "NA")
}
# Match the columns used in Table 1 of the report.
table_data <- top10[, .(
  SNP, Chr, Gene, Pathway,
  OR_CI = fmt_or(OR, CI_lower, CI_upper),
  P_value = format_p(logP)
)]
ft <- flextable(as.data.frame(table_data))
ft <- set_header_labels(ft, SNP = "Variant", Chr = "Chr", Gene = "Gene",
                        Pathway = "Reactome pathway examples",
                        OR_CI = "OR (95% CI)", P_value = "P-value")
ft <- theme_vanilla(ft)
ft <- font(ft, fontname = "Arial", part = "all")
ft <- fontsize(ft, size = 11, part = "all")
ft <- bold(ft, part = "header")
ft <- bold(ft, j = "Gene", part = "body")
ft <- bg(ft, bg = "#243B53", part = "header")
ft <- color(ft, color = "white", part = "header")
if (nrow(table_data) >= 2L) {
  ft <- bg(ft, i = seq(2L, nrow(table_data), by = 2L), bg = "#F0F4F8")
}
ft <- align(ft, align = "center", part = "all")
ft <- align(ft, j = "Pathway", align = "left", part = "body")
ft <- valign(ft, valign = "center", part = "all")
ft <- padding(ft, padding = 3, part = "all")
ft <- width(ft, j = names(table_data),
            width = c(0.95, 0.35, 0.75, 2.40, 1.55, 1.00))
ft <- add_footer_lines(ft, values = paste(
  "OR: odds ratio; CI: confidence interval. Genes are positional candidates",
  "(Ensembl 113, GRCh38). Up to two Reactome pathway examples are shown",
  "per variant; pathway membership does not imply enrichment."
))
ft <- fontsize(ft, size = 11, part = "footer")
ft <- set_table_properties(ft, layout = "fixed")
# Set Word page margins to match the report.
section <- officer::prop_section(
  page_size = officer::page_size(width = 8.5, height = 11),
  page_margins = officer::page_mar(top = 0.75, bottom = 0.75,
                                   left = 0.75, right = 0.75))
save_as_docx(`Table 1. Top 10 associated variants` = ft,
             path = out("Top10_SNPs_with_Genes.docx"), pr_section = section)
check_output("Top10_SNPs_with_Genes.docx")


# 9. Summary of results
cat("Section 9: GWAS results summary\n")
# Summarise the results for Table 2 of the report.
fmt_count <- function(x) {
  format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
}

analysis_summary <- data.table(
  Metric = c(
    "Total variants",
    "Retained after QC",
    "Excluded after QC",
    "Genome-wide significant variants",
    "Significant variants (%)",
    "Genomic inflation factor (lambda GC)",
    "Lead variant and P-value"
  ),
  Value = c(
    fmt_count(n_original),
    fmt_count(n_qc),
    fmt_count(n_original - n_qc),
    fmt_count(nrow(top_snps)),
    sprintf("%.2f%%", 100 * nrow(top_snps) / n_qc),
    sprintf("%.2f", lambda),
    paste0(top10$SNP[1L], " (", top10$Gene[1L], "); ",
           format_p(top10$logP[1L]))
  )
)


# Format the summary for copying into Word.
summary_table <- flextable(as.data.frame(analysis_summary))
summary_table <- theme_vanilla(summary_table)
summary_table <- font(summary_table, fontname = "Arial", part = "all")
summary_table <- fontsize(summary_table, size = 11, part = "all")
summary_table <- bold(summary_table, part = "header")
summary_table <- bg(summary_table, bg = "#243B53", part = "header")
summary_table <- color(summary_table, color = "white", part = "header")
summary_table <- bg(summary_table,
                    i = seq(2L, nrow(analysis_summary), by = 2L),
                    bg = "#F0F4F8", part = "body")
summary_table <- align(summary_table, align = "left", part = "all")
summary_table <- padding(summary_table, padding = 3, part = "all")
summary_table <- width(summary_table, j = "Metric", width = 3.25)
summary_table <- width(summary_table, j = "Value", width = 3.25)
summary_table <- set_table_properties(summary_table, layout = "fixed")

# Save Table 2 as an editable Word table using the same page margins.
save_as_docx(`Table 2. Summary of GWAS results` = summary_table,
             path = out("GWAS_Results_Summary.docx"), pr_section = section)
check_output("GWAS_Results_Summary.docx")

# Confirm that all required output files are present.
expected_outputs <- c("AD_Manhattan_Annotated.png", "Top10_SNPs_with_Genes.docx",
                      "GWAS_Results_Summary.docx", "Significant_Variants.tsv")
stopifnot(all(file.exists(out(expected_outputs))))
cat("\nAnalysis complete. Outputs saved to:", output_dir, "\n")
cat(paste(expected_outputs, collapse = "\n"), "\n")

# Display the saved figure before running the remaining analyses.
# A notebook can force display with options(gwas.show.plot = TRUE).
if (isTRUE(show_plot)) {
  tryCatch({
    grid::grid.newpage()
    grid::grid.raster(png::readPNG(out("AD_Manhattan_Annotated.png"), native = TRUE))
  }, error = function(e) {
    message("Figure saved, but plot preview failed: ", conditionMessage(e))
  })
}
