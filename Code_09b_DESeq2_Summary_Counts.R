# === Code_09b: DESeq2 summary counts for the thesis text (items 3a, 2c, 2l, 2m, 1c) ===
# Project: Cortisol-induced Stress Response Transcriptomic Analysis
# Description: Re-runs the DESeq2 model of Code_09 exactly as it is (same input,
#              same groups, design ~ condition) and PRINTS every number that the
#              text reports, so that each number now comes from code:
#   A. genes in the count matrix, after Gene Symbol mapping (38,348?)
#   B. all-zero genes, low-count genes removed by independent filtering,
#      genes with a valid padj (14,453 / 12 / 23,883?)
#   C. Cook's distance: how many counts DESeq2 flagged and replaced (item 2m)
#   D. p <= 0.05, |log2FC| >= 1, both (749 / 1,544 / 185 = 104 up + 81 down?),
#      padj < 0.05 (MT1E only?) and writes the 185 DEGs to a file (item 2l)
#   E. which Gene Symbols differ between DESeq2 (38,348) and the ranked matrix (38,336) (item 2c)
#   F. sensitivity check: same model + library type (5 MERGED_LIB vs 35 single-lane) (item 1c)
# Code_09 itself is NOT changed: its outputs stay as they are.

suppressPackageStartupMessages({
  library(readxl)
  library(DESeq2)
  library(org.Hs.eg.db)
})

# === Paths (same as Code_09) ===
files_dir   <- "C:/Users/User/Desktop/Soultana/Msc Bioinformatics/Διπλωματική-Msc/07_Miscellaneous/Sfikakis_Yavropoulou/RNA-seq/files/"
excel_path  <- paste0(files_dir, "Low_High_Cortizol_6_4_2026.xlsx")
counts_path <- paste0(files_dir, "featureCounts_raw_counts.txt")
ranked_symbols_path <- paste0(files_dir, "Counted_Batch1_2_RawRead_PC_ranked_Symbols.txt")
out_degs    <- paste0(files_dir, "DESeq_DEGs_nominal_p005_LFC1.tsv")

RUN_BATCH_SENSITIVITY <- TRUE   # section F (takes a few extra minutes)

# === 1. Metadata (identical to Code_09) ===
metadata <- as.data.frame(read_excel(excel_path))
metadata <- metadata[!is.na(metadata[[1]]), ]
metadata <- metadata[metadata[[1]] != "AVG" & metadata[[1]] != "TTEST", ]
colnames(metadata)[1] <- "sample_id"
metadata <- metadata[!duplicated(metadata$sample_id), ]
metadata$condition <- NA
metadata$condition[1:20] <- "high"
metadata$condition[21:nrow(metadata)] <- "low"

# === 2. Counts (identical to Code_09) ===
counts <- read.table(counts_path, header = TRUE, sep = "\t", comment.char = "#", stringsAsFactors = FALSE)
cat("Rows in featureCounts_raw_counts.txt:", nrow(counts), "\n")
cat("Duplicated Ensembl IDs removed:", sum(duplicated(counts[, 1])), "\n")
counts <- counts[!duplicated(counts[, 1]), ]
rownames(counts) <- counts[, 1]
counts_matrix <- as.matrix(counts[, -1])
mode(counts_matrix) <- "integer"
orig_names <- colnames(counts_matrix)
colnames(counts_matrix) <- sub(".*(25K[0-9]{3}).*", "\\1", orig_names)
cat("Duplicated sample columns (replicates to aggregate with rowsum):",
    sum(duplicated(colnames(counts_matrix))), "\n")
if (any(duplicated(colnames(counts_matrix)))) {
  counts_matrix <- t(rowsum(t(counts_matrix), group = colnames(counts_matrix)))
}

common <- intersect(colnames(counts_matrix), metadata$sample_id)
counts_matrix <- counts_matrix[, common]
metadata <- metadata[metadata$sample_id %in% common, ]
metadata <- metadata[!is.na(metadata$condition), ]
metadata <- metadata[match(colnames(counts_matrix), metadata$sample_id), ]
rownames(metadata) <- metadata$sample_id
metadata$condition <- factor(metadata$condition, levels = c("low", "high"))

# Library type for section F: MERGED_LIB (lanes merged at BAM level) vs single lane
merged_codes <- unique(sub(".*(25K[0-9]{3}).*", "\\1", orig_names[grepl("MERGED", orig_names)]))
metadata$library <- factor(ifelse(metadata$sample_id %in% merged_codes, "merged", "single"),
                           levels = c("single", "merged"))
cat("Samples:", ncol(counts_matrix), "| High:", sum(metadata$condition == "high"),
    "| Low:", sum(metadata$condition == "low"), "\n")
cat("MERGED_LIB samples:", paste(merged_codes, collapse = ", "), "\n")
print(table(Library = metadata$library, Group = metadata$condition))

# === 3. DESeq2 (identical model to Code_09) ===
dds <- DESeqDataSetFromMatrix(countData = counts_matrix, colData = metadata, design = ~ condition)
dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", "high", "low"))

cat("\n=== A. Genes ===\n")
cat("Genes in the DESeq2 model (Ensembl IDs):", nrow(res), "\n")

# Same Gene Symbol mapping as Code_09
res_df <- as.data.frame(res)
sym <- mapIds(org.Hs.eg.db, keys = gsub("\\..*", "", rownames(res_df)),
              column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
map <- data.frame(Ensembl = rownames(res_df), Symbol = sym, stringsAsFactors = FALSE)
n_na  <- sum(is.na(map$Symbol) | map$Symbol == "")
map <- map[!is.na(map$Symbol) & map$Symbol != "", ]
n_dup <- sum(duplicated(map$Symbol))
map <- map[!duplicated(map$Symbol), ]
res_sym <- res_df[map$Ensembl, ]
rownames(res_sym) <- map$Symbol
cat("Removed - no Gene Symbol:", n_na, "| duplicated Gene Symbol:", n_dup, "\n")
cat("Genes after mapping (unique Gene Symbols):", nrow(res_sym), "\n")

summ <- function(r, label) {
  zero   <- sum(r$baseMean == 0)
  lowcnt <- sum(r$baseMean > 0 & !is.na(r$pvalue) & is.na(r$padj))
  outl   <- sum(r$baseMean > 0 & is.na(r$pvalue))
  valid  <- sum(!is.na(r$padj))
  cat(sprintf("%-28s all-zero %6d | low count (indep. filtering) %5d | p = NA (outlier) %4d | valid padj %6d\n",
              label, zero, lowcnt, outl, valid))
}
cat("\n=== B. Filtering ===\n")
summ(res_df,  "All Ensembl IDs:")
summ(res_sym, "After Gene Symbol mapping:")
cat("Independent filtering threshold (baseMean):",
    signif(metadata(res)$filterThreshold, 4), "\n")
cat("\nDESeq2 summary() on all Ensembl IDs:\n")
summary(res)

cat("\n=== C. Cook's distance ===\n")
n_rep_counts <- if ("replaceCounts" %in% assayNames(dds)) {
  sum(assays(dds)[["replaceCounts"]] != counts(dds))
} else 0
n_rep_genes <- if (!is.null(mcols(dds)$replace)) sum(mcols(dds)$replace, na.rm = TRUE) else 0
cat("Samples per group >= 7, so DESeq2 REPLACES outlier counts instead of removing genes.\n")
cat("Genes with at least one replaced count:", n_rep_genes, "\n")
cat("Individual counts replaced:", n_rep_counts, "\n")
cat("Genes with p = NA because of outliers:", sum(res_df$baseMean > 0 & is.na(res_df$pvalue)), "\n")

cat("\n=== D. Differential expression (after Gene Symbol mapping, as in Code_09) ===\n")
p05  <- !is.na(res_sym$pvalue) & res_sym$pvalue <= 0.05
lfc1 <- !is.na(res_sym$log2FoldChange) & abs(res_sym$log2FoldChange) >= 1
up   <- p05 & res_sym$log2FoldChange >= 1
down <- p05 & res_sym$log2FoldChange <= -1
cat("p <= 0.05:", sum(p05), "\n")
cat("|log2FC| >= 1 (any p):", sum(lfc1), "\n")
cat("p <= 0.05 AND |log2FC| >= 1:", sum(up | down), "(up", sum(up), "| down", sum(down), ")\n")
sig <- res_sym[!is.na(res_sym$padj) & res_sym$padj < 0.05, ]
cat("padj < 0.05:", nrow(sig), "->", paste(rownames(sig), collapse = ", "), "\n")
print(signif(sig[, c("baseMean", "log2FoldChange", "pvalue", "padj")], 4))

degs <- res_sym[up | down, ]
degs <- degs[order(degs$pvalue), ]
degs$Direction <- ifelse(degs$log2FoldChange > 0, "Up", "Down")
write.table(degs, out_degs, sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)
cat("185-DEG file written to:", out_degs, "\n")
cat("Top 10 by p-value:\n")
print(signif(head(degs[, c("log2FoldChange", "pvalue", "padj")], 10), 4))

cat("\n=== E. DESeq2 symbols vs ranked-matrix symbols ===\n")
if (file.exists(ranked_symbols_path)) {
  rk <- read.table(ranked_symbols_path, header = TRUE, sep = "\t", row.names = 1,
                   check.names = FALSE, quote = "", comment.char = "")
  rk_sym <- rownames(rk)
  only_deseq  <- setdiff(rownames(res_sym), rk_sym)
  only_ranked <- setdiff(rk_sym, rownames(res_sym))
  cat("Ranked matrix symbols:", length(rk_sym), "| DESeq2 symbols:", nrow(res_sym), "\n")
  cat("Only in DESeq2 (", length(only_deseq), "):", paste(head(only_deseq, 30), collapse = ", "), "\n")
  cat("Only in ranked (", length(only_ranked), "):", paste(head(only_ranked, 30), collapse = ", "), "\n")
} else {
  cat("File not found, section E skipped:", ranked_symbols_path, "\n")
}

if (RUN_BATCH_SENSITIVITY) {
  cat("\n=== F. Sensitivity: design ~ library + condition ===\n")
  dds_b <- DESeqDataSetFromMatrix(countData = counts_matrix, colData = metadata,
                                  design = ~ library + condition)
  dds_b <- DESeq(dds_b, quiet = TRUE)
  res_lib <- results(dds_b, name = "library_merged_vs_single")
  res_b   <- results(dds_b, contrast = c("condition", "high", "low"))
  cat("Genes with padj < 0.05 for library type (merged vs single):",
      sum(res_lib$padj < 0.05, na.rm = TRUE), "\n")
  rb <- as.data.frame(res_b)[map$Ensembl, ]
  rownames(rb) <- map$Symbol
  p05b <- !is.na(rb$pvalue) & rb$pvalue <= 0.05 & abs(rb$log2FoldChange) >= 1
  cat("High vs Low, adjusted for library: padj < 0.05:", sum(rb$padj < 0.05, na.rm = TRUE),
      "->", paste(rownames(rb)[which(rb$padj < 0.05)], collapse = ", "), "\n")
  cat("High vs Low, adjusted for library: p <= 0.05 & |log2FC| >= 1:", sum(p05b),
      "| shared with the 185:", length(intersect(rownames(rb)[p05b], rownames(degs))), "\n")
  for (g in c("MT1E", "CNN3")) {
    if (g %in% rownames(rb)) cat(sprintf("  %-5s log2FC %.2f  p %.2e  padj %.3g\n",
                                         g, rb[g, "log2FoldChange"], rb[g, "pvalue"], rb[g, "padj"]))
  }
}
cat("\nDone. R version:", R.version.string, "| DESeq2", as.character(packageVersion("DESeq2")), "\n")
