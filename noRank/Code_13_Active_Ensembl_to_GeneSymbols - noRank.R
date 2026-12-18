# === PIPELINE: Active RF genes (Importance > 0) - Ensembl IDs to Official Gene Symbols (NON-RANKED: log2(GeTMM+1)) ===
# Project: Cortisol-induced Stress Response - Machine Learning Post-Analysis
# Description: Keeps only the genes with Gini Importance > 0 from the full
#              importance table, maps Ensembl IDs to official Gene Symbols
#              using org.Hs.eg.db, removes unmapped/duplicate entries and
#              exports the final table. Prints the counts of every step.

# === Load Required Bioconductor Libraries ===
library(AnnotationDbi)
library(org.Hs.eg.db)

# === Define Absolute File Paths ===
files_dir   <- "C:\\Users\\User\\Desktop\\Soultana\\Msc Bioinformatics\\Διπλωματική-Msc\\07_Miscellaneous\\Sfikakis_Yavropoulou\\RNA-seq\\files\\"
input_file  <- paste0(files_dir, "all_importance_genes_noRank.txt")
output_file <- paste0(files_dir, "Final_Table_Active_Genes_noRank.txt")

# === Load the full importance table (78,724 genes) ===
all_genes <- read.table(input_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
cat("Genes in importance table:", nrow(all_genes), "\n")

# === Keep only the genes with positive Gini Importance ===
active <- all_genes[all_genes$Importance_Score > 0, ]
active <- active[order(-active$Importance_Score), ]
cat("Genes with Importance > 0:", nrow(active), "\n")

# === Clean Ensembl IDs (strip trailing version numbers) ===
ensembl_ids_clean <- gsub("\\..*", "", active$Ensembl_ID)

# === Query Local Homo Sapiens Annotation Database ===
gene_symbols <- mapIds(
  org.Hs.eg.db,
  keys      = ensembl_ids_clean,
  column    = "SYMBOL",
  keytype   = "ENSEMBL",
  multiVals = "first"
)

# === Construct Consolidated Final Dataset ===
final_dataframe <- data.frame(
  Ensembl_ID       = active$Ensembl_ID,
  Gene_Symbol      = as.character(gene_symbols),
  Importance_Score = active$Importance_Score,
  stringsAsFactors = FALSE
)

# === Quality Control & Filtering (prints the number of genes at each step) ===
# 1. Remove rows where mapping failed (NAs) or returned empty strings
n_before <- nrow(final_dataframe)
final_dataframe <- final_dataframe[!is.na(final_dataframe$Gene_Symbol) &
                                     final_dataframe$Gene_Symbol != "", ]
cat("Removed (no Gene Symbol):", n_before - nrow(final_dataframe), "\n")

# 2. Remove duplicate Gene Symbols (keep the entry with the highest importance)
n_before <- nrow(final_dataframe)
final_dataframe <- final_dataframe[!duplicated(final_dataframe$Gene_Symbol), ]
cat("Removed (duplicate Gene Symbol):", n_before - nrow(final_dataframe), "\n")

# === Export Final Table ===
write.table(
  final_dataframe,
  file      = output_file,
  row.names = FALSE,
  sep       = "\t",
  quote     = FALSE
)

cat("Mapping complete. Final table saved to:", output_file, "\n")
cat("Total mapped and unique active genes:", nrow(final_dataframe), "\n")
cat("\nTop 20 mapped genes:\n")
print(head(final_dataframe, 20), row.names = FALSE)
