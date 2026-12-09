
# BIOM 5350 final project - Alzheimer's disease GWAS
# Bellenguez et al. (2022), GCST90027158, GRCh38
# https://doi.org/10.1038/s41588-022-01024-z
# Gene reference: Ensembl release 113
# install.packages(c("data.table", "R.utils", "flextable", "officer", "msigdbr", "png"))


# ======================================================================
# 1. Packages and data
# ======================================================================
# Check that the required packages are installed before starting.
# Default to the course data directory but allow an alternative local input path.
# Save all generated figures, tables and results to outputs/.
# Check each export to catch missing or empty files.
# Download reference files to a temporary file to avoid reusing incomplete downloads.
# Load only the required columns to reduce memory usage.
# Keep P-values as text to preserve extremely small values that may round to zero.
# Use rsIDs where available; otherwise use the coordinate/allele ID to retain the variant.

required <- c("data.table", "R.utils", "flextable", "officer", "msigdbr", "png")
missing <- required[!vapply(required, requireNamespace,
                            logical(1), quietly = TRUE)]

if (length(missing)) {
  stop("Install missing packages: ", paste(missing, collapse = ", "))
}

library(data.table)
library(flextable)

# Input file and output directory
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

# Output validation
check_output <- function(filename) {
  path <- out(filename)
  if (!file.exists(path) || is.na(file.size(path)) || file.size(path) <= 0) {
    stop("Output was not written: ", path)
  }
  cat("Saved:", path, "\n")
  invisible(path)
}

options(timeout = max(3600, getOption("timeout")))

# Download helper
download_to <- function(url, dest) {
  tmp <- tempfile(tmpdir = dirname(dest), fileext = ".download")
  on.exit(unlink(tmp), add = TRUE)
  status <- download.file(url, tmp, mode = "wb", method = "libcurl")
  if (status != 0 || !file.exists(tmp) || file.size(tmp) == 0) {
    stop("Download failed: ", url)
  }
  if (!file.rename(tmp, dest)) stop("Could not save ", dest)
}

# Read the required GWAS columns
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

# Standardise variant identifiers (rsID or alternate ID)
gwas[, SNP := variant_id]
gwas[is.na(SNP) | SNP == "" | SNP == ".", SNP := variant_alternate_id]


# ======================================================================
# 2. Exploratory data analysis
# ======================================================================
# Inspect the first few rows and verify column data types before analysis.
# Check for missing values that may affect downstream analysis.
# Examine variant counts across chromosomes to assess genomic coverage.
# Summarise effect allele frequencies to check their distribution and range.
# Summarise beta coefficients and odds ratios to examine the magnitude
# and direction of genetic associations.
# Exploration is descriptive only; no variants are removed at this stage.

cat("\nSection 2: Exploratory data analysis\n")

# Preview the dataset
cat("\nFirst six rows:\n")
print(head(gwas))

# Inspect dataset structure and variable types
cat("\nDataset structure:\n")
str(gwas)

# Check missing values across columns
cat("\nMissing values per column:\n")
print(vapply(gwas, function(x) sum(is.na(x)), numeric(1)))

# Distribution of variants across chromosomes
cat("\nNumber of variants per chromosome:\n")
print(table(gwas$chromosome, useNA = "ifany"))

# Effect allele frequency distribution
cat("\nEffect allele frequency summary:\n")
print(summary(gwas$effect_allele_frequency))
eaf_summary <- summary(gwas$effect_allele_frequency)

# Beta coefficient distribution
cat("\nBeta coefficient summary:\n")
print(summary(gwas$beta))
beta_summary <- summary(gwas$beta)

# Odds ratio distribution
cat("\nOdds ratio summary:\n")
print(summary(gwas$odds_ratio))
or_summary <- summary(gwas$odds_ratio)



# Release unused memory before quality control
gc()


# ======================================================================
# 3. Quality control and P-value transformation
# ======================================================================
# Calculate -log10(P) directly from scientific notation for extremely small P-values.
# This avoids numerical underflow and preserves the ranking of strong associations.
# Retain variants with valid positions and recoverable P-values in [0, 1].
# Keep the original row index because rsIDs may not uniquely identify records.
# Record the number of retained, excluded and recovered records for reporting.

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

zero_p <- sum(!is.na(p_numeric) & p_numeric == 0 & is.na(logp))
n_recovered <- length(recover)
rm(p_numeric, valid, tiny, raw_tiny, scientific, coef, expo, recover)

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


# ======================================================================
# 4. Genome-wide significant associations
# ======================================================================
# Apply the conventional genome-wide threshold (P < 5e-8) to all QC-passed variants.
# Rank by -log10(P) to identify the strongest associations without underflow.
# Select the strongest variant per chromosome, then keep up to five for plot labels.
# This avoids labels clustering around APOE; these are not LD-independent signals.

cat("Section 3: Significant associations\n")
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

lead_per_chr <- top_snps[!duplicated(Chr)]
setorder(lead_per_chr, -logP, Row)
lead5 <- head(lead_per_chr, 5L)
if (nrow(lead5) < 3L) {
  warning("Fewer than three chromosomes have significant associations.")
}
cat("Significant variants:", nrow(top_snps), "\n")


# ======================================================================
# 5. Positional gene annotation
# ======================================================================
# Use Ensembl release 113 (GRCh38) to match the genome build of the GWAS data.
# Read the GTF in chunks and retain autosomal protein-coding genes to reduce memory use.
# Extract gene names and biotypes from GTF attributes; cache the validated reference for reuse.
# Map variants to overlapping genes or the closest gene boundary, retaining ties.
# Gene proximity suggests candidates for follow-up but does not establish causality.
# Annotate only the top 10 variants and plot leads to avoid unnecessary computation.
# Match records by row index and export all significant variants with available annotations.

cat("Section 4: Gene annotation\n")
reference_file <- "Ensembl113_GRCh38_gene_reference.tsv"
gtf_url <- paste0("https://ftp.ensembl.org/pub/release-113/gtf/",
                  "homo_sapiens/Homo_sapiens.GRCh38.113.gtf.gz")

# Extract GTF attributes
get_attribute <- function(x, key) {
  pattern <- paste0('(?:^|;[[:space:]]*)', key,
                    '[[:space:]]+"([^\"]+)"')
  hits <- regmatches(x, regexec(pattern, x, perl = TRUE))
  vapply(hits, function(h) if (length(h) >= 2L) h[2L] else NA_character_,
         character(1))
}

# Build the gene reference in chunks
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

# Find overlapping or nearest genes
map_gene <- function(chr, pos) {
  g <- genes_by_chr[[as.character(chr)]]
  if (is.null(g) || !nrow(g)) stop("No gene reference for chromosome ", chr)
  distance <- pmax(g$Start - pos, pos - g$End, 0)
  d <- min(distance)
  list(Gene = paste(sort(unique(g$Gene[distance == d])), collapse = "/"),
       Mapping = if (d == 0) "Overlapping" else "Nearest",
       Distance_bp = d)
}

# Annotate the variants used in the report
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

# Export significant variants and available gene annotations
top_snps[, `:=`(Gene = NA_character_, Mapping = "Not annotated",
                Distance_bp = NA_real_)]
top_snps[targets, on = "Row", `:=`(Gene = i.Gene, Mapping = i.Mapping,
                                   Distance_bp = i.Distance_bp)]
top_snps[, `:=`(In_top10_table = Row %in% top10$Row,
                In_manhattan_labels = Row %in% label_df$Row)]
fwrite(top_snps, out("Significant_Variants.tsv"), sep = "\t", na = "NA")
check_output("Significant_Variants.tsv")


# ======================================================================
# 6. Manhattan plot
# ======================================================================
# Keep all variants with P < 1e-4 and sample up to 500,000 background variants.
# Use a fixed seed for reproducible sampling and reduce the number of plotted points.
# **Sampling affects the figure only; statistical results use the full QC-passed dataset.**
# Calculate chromosome offsets from the full dataset to preserve genomic positions.
# Cap plotted -log10(P) values at 60 so extreme APOE signals do not obscure other peaks.
# The grey line marks the display cap; the original association values are unchanged.
# Label up to five chromosome-level leads and save the figure at 300 dpi.

cat("Section 5: Manhattan plot\n")
set.seed(42)
background <- which(plot_df$logP <= 4)
background_sample <- if (length(background)) {
  background[sample.int(length(background), min(length(background), 500000L))]
} else integer(0L)
plot_subset <- rbindlist(list(plot_df[logP > 4], plot_df[background_sample]))
rm(background, background_sample)

chr_layout <- plot_df[, .(Length = max(as.numeric(Position))), by = Chromosome]
setorder(chr_layout, Chromosome)
gap <- 5e6
chr_layout[, Offset := c(0, head(cumsum(Length + gap), -1L))]
chr_layout[, Midpoint := Offset + Length / 2]
offset <- setNames(chr_layout$Offset, chr_layout$Chromosome)
plot_subset[, X := as.numeric(Position) + offset[as.character(Chromosome)]]
label_df[, X := as.numeric(Position) + offset[as.character(Chr)]]
stopifnot(all(label_df$Row %in% plot_subset$Row), all(is.finite(label_df$X)))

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


# ======================================================================
# 7. Genomic inflation factor (lambda GC)
# ======================================================================
# Use all QC-passed variants rather than the sampled Manhattan plot data.
# Calculate lambda GC as the observed median chi-square divided by the expected median (1 df).
# Use log probabilities to convert P-values without numerical underflow.
# Lambda GC measures overall inflation but does not distinguish confounding from polygenicity.

cat("Section 6: Genomic inflation\n")
observed <- sort(plot_df$logP, decreasing = TRUE)
n <- length(observed)
middle <- c(floor((n + 1) / 2), ceiling((n + 1) / 2))
median_chisq <- mean(qchisq(-observed[middle] * log(10), df = 1,
                            lower.tail = FALSE, log.p = TRUE))
lambda <- median_chisq / qchisq(0.5, df = 1)
cat("Genomic inflation factor:", round(lambda, 2), "\n")


# ======================================================================
# 8. Reactome pathway annotation
# ======================================================================
# Retrieve human Reactome gene sets using msigdbr and record the database version.
# Match the positional genes for the top 10 variants to Reactome pathways.
# Show up to two pathway examples per variant, favouring smaller gene sets for a concise table.
# These are examples of pathway membership, not results of an enrichment test.

cat("Section 7: Reactome pathway annotation\n")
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


# ======================================================================
# 9. Top 10 variants table
# ======================================================================
# Format P-values directly from logP so extremely small values are not reported as zero.
# Report odds ratios with 95% confidence intervals to show effect size and uncertainty.
# Include positional genes and Reactome pathway examples to provide biological context.
# Use flextable and officer to export an editable Word table matching the report format.

cat("Section 8: Top 10 variants table\n")
format_p <- function(logP) {
  result <- rep(NA_character_, length(logP))
  ok <- is.finite(logP) & logP >= 0
  exponent <- floor(-logP[ok])
  mantissa <- signif(10^(-logP[ok] - exponent), 3)
  # Adjust the exponent if rounding makes the mantissa equal to 10.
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
# Set the Word page size and margins.
section <- officer::prop_section(
  page_size = officer::page_size(width = 8.5, height = 11),
  page_margins = officer::page_mar(top = 0.75, bottom = 0.75,
                                   left = 0.75, right = 0.75))
save_as_docx(`Table 1. Top 10 associated variants` = ft,
             path = out("Top10_SNPs_with_Genes.docx"), pr_section = section)
check_output("Top10_SNPs_with_Genes.docx")


# ======================================================================
# 10. Summary of results
# ======================================================================
# Summarise the QC counts, significant associations, lambda GC and strongest variant.
# Calculate the significant variant percentage using the number of QC-passed variants.
# Export Table 2 as an editable Word table using the same page margins as Table 1.

# ======================================================================
# 10. Summary of dataset characteristics and association results
# ======================================================================
# Combine exploratory statistics, QC results and association findings.
# Report medians and quartiles to describe allele frequencies and effect sizes.
# Include genomic inflation to assess deviation from expected test statistics.
# Calculate all values directly from the analysis for reproducibility.
# Export the summary as an editable Word table.

# ======================================================================
# 10. Summary of dataset characteristics and association results
# ======================================================================
# Summarise exploratory statistics using medians and quartiles.
# Separate dataset characteristics from QC and association results.
# Report genomic inflation to assess deviation from expected test statistics.
# Export the summary as an editable Word table.

cat("\nSection 10: GWAS results summary\n")

# Format variant counts
fmt_count <- function(x) {
  format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
}

# Format median and quartiles
fmt_quartiles <- function(x, digits = 3) {
  paste0(
    formatC(x["Median"], format = "f", digits = digits), " (",
    formatC(x["1st Qu."], format = "f", digits = digits), ", ",
    formatC(x["3rd Qu."], format = "f", digits = digits), ")"
  )
}

# Generate summary table
analysis_summary <- data.table(
  Metric = c(
    "Dataset characteristics",
    "Total variants",
    "Effect allele frequency",
    "Beta coefficient",
    "Odds ratio",
    "Quality control and association results",
    "Excluded variants",
    "Significant variants",
    "Genomic inflation (λGC)"
  ),
  Value = c(
    "",
    fmt_count(n_original),
    fmt_quartiles(eaf_summary, digits = 3),
    fmt_quartiles(beta_summary, digits = 3),
    fmt_quartiles(or_summary, digits = 2),
    "",
    paste0(
      fmt_count(n_original - n_qc), " (",
      sprintf("%.2f%%", 100 * (n_original - n_qc) / n_original),
      ")"
    ),
    paste0(
      fmt_count(nrow(top_snps)), " (",
      sprintf("%.2f%%", 100 * nrow(top_snps) / n_qc),
      ")"
    ),
    sprintf("%.2f", lambda)
  )
)

print(analysis_summary)

# Format summary table
summary_table <- flextable(as.data.frame(analysis_summary))
summary_table <- border_remove(summary_table)

# Header formatting
summary_table <- bg(summary_table, bg = "#243B53", part = "header")
summary_table <- color(summary_table, color = "white", part = "header")
summary_table <- bold(summary_table, part = "header")

# Group related metrics under separate subheadings
summary_table <- merge_at(summary_table, i = 1, j = 1:2)
summary_table <- merge_at(summary_table, i = 6, j = 1:2)

summary_table <- bg(
  summary_table, i = c(1, 6),
  bg = "#E8EDF2", part = "body"
)

summary_table <- bold(
  summary_table, i = c(1, 6),
  part = "body"
)

# Define summary statistics and significance threshold
summary_table <- add_footer_lines(
  summary_table,
  values = paste(
    "Continuous variables are reported as median (Q1, Q3).",
    "Genome-wide significance: P < 5 × 10⁻⁸."
  )
)

# General formatting
summary_table <- font(summary_table, fontname = "Arial", part = "all")
summary_table <- fontsize(summary_table, size = 11, part = "all")
summary_table <- align(summary_table, align = "left", part = "all")
summary_table <- valign(summary_table, valign = "center", part = "all")
summary_table <- padding(summary_table, padding = 3, part = "all")

summary_table <- width(summary_table, j = "Metric", width = 4)
summary_table <- width(summary_table, j = "Value", width = 3)
summary_table <- set_table_properties(summary_table, layout = "fixed")

# Export Table 2 without automatic heading numbering
save_as_docx(
  summary_table,
  path = out("GWAS_Results_Summary.docx"),
  pr_section = section
)

check_output("GWAS_Results_Summary.docx")


# ======================================================================
# 11. Verify outputs and display the Manhattan plot
# ======================================================================
# Confirm that all four required output files exist before reporting completion.
# Display the saved figure in interactive sessions after the exports are complete.
# In a notebook, use options(gwas.show.plot = TRUE) to force the figure preview.

if (isTRUE(show_plot)) {
  tryCatch({
    grid::grid.newpage()
    grid::grid.raster(png::readPNG(out("AD_Manhattan_Annotated.png"), native = TRUE))
  }, error = function(e) {
    message("Figure saved, but plot preview failed: ", conditionMessage(e))
  })
}

expected_outputs <- c("AD_Manhattan_Annotated.png", "Top10_SNPs_with_Genes.docx",
                      "GWAS_Results_Summary.docx", "Significant_Variants.tsv")
stopifnot(all(file.exists(out(expected_outputs))))
cat("\nAnalysis complete. Outputs saved to:", output_dir, "\n")
cat(paste(expected_outputs, collapse = "\n"), "\n")

