# === Random Forest Feature Stability across 100 runs (90/10) (NON-RANKED: log2(GeTMM+1)) ===
# Project: Cortisol-induced Stress Response Transcriptomic Analysis
# Description: Reads the 100 per-run importance files written by Code_17
#              (genes with Importance > 0 and their rank in each run),
#              computes for every gene:
#                - Total_Occurrences_Out_of_100 : runs with Importance > 0
#                - Mean_Importance_Score        : sum of importances / 100 runs
#                - Mean_Rank_Position           : mean rank over the runs where the gene was active
#              maps Ensembl IDs to Gene Symbols (org.Hs.eg.db), prints the
#              frequency distribution and exports:
#                1. the full stability table
#                2. the list of stable genes (Occurrences >= threshold) for g:Profiler

library(AnnotationDbi)
library(org.Hs.eg.db)

# === Paths and settings ===
base_dir     <- "C:/Users/User/Desktop/Soultana/Msc Bioinformatics/Διπλωματική-Msc/07_Miscellaneous/Sfikakis_Yavropoulou/RNA-seq/files/"
input_dir    <- paste0(base_dir, "RF_100_Runs_Ensembl_noRank")
output_table <- paste0(base_dir, "RF_Unified_100_Runs_Stability_Table_noRank.txt")
output_list  <- paste0(base_dir, "RF_Stable_Genes_for_gProfiler_noRank.txt")

STABLE_THRESHOLD <- 10   # gene counted as "stable" if active in >= 10 of the 100 runs

# === 1. Read the 100 run files ===
run_files <- list.files(input_dir, pattern = "^RF_run_[0-9]{3}_importance\\.txt$", full.names = TRUE)
n_runs <- length(run_files)
cat("Run files found:", n_runs, "\n")
stopifnot(n_runs == 100)

all_runs <- do.call(rbind, lapply(run_files, function(f) {
  read.table(f, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
}))
all_runs <- all_runs[all_runs$Importance_Score > 0, ]
cat("Active gene entries across all runs:", nrow(all_runs), "\n")
cat("Mean number of active genes per run:", round(nrow(all_runs) / n_runs, 1), "\n")

# === 2. Aggregate per gene ===
occ        <- tapply(all_runs$Importance_Score, all_runs$Ensembl_ID, length)
sum_imp    <- tapply(all_runs$Importance_Score, all_runs$Ensembl_ID, sum)
mean_rank  <- tapply(all_runs$Rank,             all_runs$Ensembl_ID, mean)

stab <- data.frame(
  Ensembl_ID                   = names(occ),
  Total_Occurrences_Out_of_100 = as.integer(occ),
  Mean_Importance_Score        = as.numeric(sum_imp[names(occ)]) / n_runs,
  Mean_Rank_Position           = as.numeric(mean_rank[names(occ)]),
  stringsAsFactors = FALSE
)

# === 3. Map Ensembl IDs to Gene Symbols ===
symbols <- mapIds(org.Hs.eg.db,
                  keys      = gsub("\\..*", "", stab$Ensembl_ID),
                  column    = "SYMBOL",
                  keytype   = "ENSEMBL",
                  multiVals = "first")
stab$Gene_Symbol <- as.character(symbols)
stab <- stab[, c("Ensembl_ID", "Gene_Symbol", "Total_Occurrences_Out_of_100",
                 "Mean_Importance_Score", "Mean_Rank_Position")]

# Sort: most frequent first, then best (lowest) mean rank
stab <- stab[order(-stab$Total_Occurrences_Out_of_100, stab$Mean_Rank_Position), ]

# === 4. Frequency distribution (Table 12) ===
n_total <- nrow(stab)
cat("\nUnique genes active in >= 1 run:", n_total, "\n")
cat("Mean occurrences per gene:", round(mean(stab$Total_Occurrences_Out_of_100), 2),
    "| SD:", round(sd(stab$Total_Occurrences_Out_of_100), 2), "\n")
cat("Genes with exactly 1 occurrence:", sum(stab$Total_Occurrences_Out_of_100 == 1),
    sprintf("(%.2f%%)", 100 * mean(stab$Total_Occurrences_Out_of_100 == 1)), "\n")

cat("\nThreshold  Genes  Percent\n")
for (k in c(1, 5, 10, 15, 20, 25, 30)) {
  n_k <- sum(stab$Total_Occurrences_Out_of_100 >= k)
  cat(sprintf(">= %-7d %-6d %.2f%%\n", k, n_k, 100 * n_k / n_total))
}

# === 5. Stable genes (>= threshold) ===
stable <- stab[stab$Total_Occurrences_Out_of_100 >= STABLE_THRESHOLD, ]
stable_symbols <- unique(stable$Gene_Symbol[!is.na(stable$Gene_Symbol) & stable$Gene_Symbol != ""])
cat("\nStable genes (>=", STABLE_THRESHOLD, "runs):", nrow(stable), "Ensembl IDs |",
    length(stable_symbols), "unique Gene Symbols\n")

# === 6. Export ===
write.table(stab, output_table, sep = "\t", row.names = FALSE, quote = FALSE)
writeLines(stable_symbols, output_list)
cat("\nFull stability table saved to:", output_table, "\n")
cat("Stable gene list for g:Profiler saved to:", output_list, "\n")

cat("\nTop 20 genes:\n")
print(head(stab, 20), row.names = FALSE)
