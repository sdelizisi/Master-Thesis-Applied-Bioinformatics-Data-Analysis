# === GeTMM normalization with edgeR (Smid et al., 2018) ===
# Project: Cortisol-induced Stress Response Transcriptomic Analysis
# Description:
#   1. Reads the raw featureCounts matrix (78,724 genes x 40 samples) and the
#      gene lengths from featureCounts_annotation.txt.
#   2. Gene-length correction: RPK = counts / (gene length in kb).
#   3. TMM normalization factors with edgeR::calcNormFactors on the RPK values.
#   4. GeTMM = RPK / (library size x TMM factor) x 10^6  (edgeR::cpm).
#   5. Exports log2(GeTMM + 1) for the non-ranked machine learning analysis.
#   Prints the numbers used in the thesis text (zeros, range, mean, TMM factors).
#
# If edgeR is missing, run once in the Console:
#   if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
#   BiocManager::install("edgeR")

library(edgeR)

# === Paths ===
files_dir   <- "C:/Users/User/Desktop/Soultana/Msc Bioinformatics/Διπλωματική-Msc/07_Miscellaneous/Sfikakis_Yavropoulou/RNA-seq/files/"
counts_path <- paste0(files_dir, "featureCounts_raw_counts.txt")
annot_path  <- paste0(files_dir, "featureCounts_annotation.txt")
output_path <- paste0(files_dir, "GeTMM_edgeR_log2.txt")

# === 1. Load raw counts (genes as rows, samples as columns) ===
counts <- read.table(counts_path, header = TRUE, sep = "\t", row.names = 1,
                     check.names = FALSE, comment.char = "#")
counts <- as.matrix(counts)
mode(counts) <- "numeric"
cat("Raw counts:", nrow(counts), "genes x", ncol(counts), "samples\n")
stopifnot(ncol(counts) == 40)

# === 2. Load gene lengths and align them to the count matrix ===
annot <- read.table(annot_path, header = TRUE, sep = "\t", quote = "",
                    comment.char = "", colClasses = c("character", rep("NULL", 4), "numeric"))
colnames(annot) <- c("GeneID", "Length")
gene_length <- annot$Length[match(rownames(counts), annot$GeneID)]
if (any(is.na(gene_length))) stop("Some genes have no length in the annotation file")
cat("Gene lengths matched for all", length(gene_length), "genes\n")

# === 3. Gene-length correction (reads per kilobase) ===
rpk <- counts / (gene_length / 1000)

# === 4. TMM normalization on the RPK values (edgeR) ===
dge <- DGEList(counts = rpk)
dge <- calcNormFactors(dge, method = "TMM")
cat(sprintf("TMM normalization factors: min = %.3f, max = %.3f, mean = %.3f\n",
            min(dge$samples$norm.factors), max(dge$samples$norm.factors),
            mean(dge$samples$norm.factors)))

# === 5. GeTMM values and log2 transformation ===
getmm      <- cpm(dge, normalized.lib.sizes = TRUE, log = FALSE)
log2_getmm <- log2(getmm + 1)

cat(sprintf("Zero values in the matrix: %.2f%%\n", 100 * mean(counts == 0)))
cat(sprintf("log2(GeTMM + 1): min = %.2f, max = %.2f, mean = %.2f\n",
            min(log2_getmm), max(log2_getmm), mean(log2_getmm)))

# === 6. Export ===
out <- data.frame(Ensembl_ID = rownames(log2_getmm), log2_getmm, check.names = FALSE)
write.table(out, output_path, sep = "\t", quote = FALSE, row.names = FALSE)
cat("Saved:", output_path, "\n")
cat("Dimensions:", nrow(log2_getmm), "genes x", ncol(log2_getmm), "samples\n")
