# === PCA Analysis in R: All genes vs Active RF genes ===
# Project: Cortisol-induced Stress Response Transcriptomic Analysis
# Description: PCA on (1) the full ranked matrix and (2) the matrix of the
#              active RF genes (Importance > 0, mapped Gene Symbols).
#              The High/Low group of every sample is read from the Excel and
#              matched by sample code (25Kxxx), not by column position.
library(ggplot2)
library(patchwork)
library(readxl)

# 1. Define File Paths
files_dir   <- "C:/Users/User/Desktop/Soultana/Msc Bioinformatics/Διπλωματική-Msc/07_Miscellaneous/Sfikakis_Yavropoulou/RNA-seq/files/"
full_path   <- paste0(files_dir, "Counted_Batch1_2_RawRead_PC_ranked.txt")
active_path <- paste0(files_dir, "Filtered_Active_Ranked_Matrix.txt")
excel_path  <- paste0(files_dir, "Low_High_Cortizol_6_4_2026.xlsx")
output_path <- paste0(files_dir, "PCA_Comparison_R.png")

# 2. Load Datasets (genes as rows, samples as columns)
full_df   <- read.table(full_path,   header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)
active_df <- read.table(active_path, header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)
stopifnot(identical(colnames(full_df), colnames(active_df)))

# 3. Group of every sample from the Excel (first 20 rows = High, rest = Low)
meta <- as.data.frame(read_excel(excel_path))
meta <- meta[!is.na(meta[[1]]) & !(meta[[1]] %in% c("AVG", "TTEST")), ]
group_by_id <- setNames(ifelse(seq_len(nrow(meta)) <= 20, "High Cortisol", "Low Cortisol"), meta[[1]])

sample_codes <- sub(".*(25K[0-9]{3}).*", "\\1", colnames(full_df))
if (any(!sample_codes %in% names(group_by_id))) {
  stop("Samples not found in Excel: ", paste(sample_codes[!sample_codes %in% names(group_by_id)], collapse = ", "))
}
condition <- unname(group_by_id[sample_codes])
cat("Groups:", table(condition)[["High Cortisol"]], "High /", table(condition)[["Low Cortisol"]], "Low\n")
cat("First 5 samples:", paste(sample_codes[1:5], condition[1:5], sep = " = ", collapse = "; "), "\n")

# 4. Transpose (samples as rows) and remove zero-variance genes
X_full   <- t(as.matrix(full_df))
X_active <- t(as.matrix(active_df))
X_full   <- X_full[,   apply(X_full,   2, sd) > 0]
X_active <- X_active[, apply(X_active, 2, sd) > 0]

cat("All genes: ", nrow(full_df),   "in matrix ->", ncol(X_full),   "used in PCA (zero-variance removed)\n")
cat("Active genes:", nrow(active_df), "in matrix ->", ncol(X_active), "used in PCA\n")

# 5. PCA
pca_full   <- prcomp(X_full,   scale. = TRUE)
pca_active <- prcomp(X_active, scale. = TRUE)

var_full   <- pca_full$sdev^2   / sum(pca_full$sdev^2)   * 100
var_active <- pca_active$sdev^2 / sum(pca_active$sdev^2) * 100

cat(sprintf("All genes    -> PC1 = %.1f%%, PC2 = %.1f%%\n", var_full[1],   var_full[2]))
cat(sprintf("Active genes -> PC1 = %.1f%%, PC2 = %.1f%%\n", var_active[1], var_active[2]))

df_full   <- data.frame(PC1 = pca_full$x[, 1],   PC2 = pca_full$x[, 2],   Condition = condition)
df_active <- data.frame(PC1 = pca_active$x[, 1], PC2 = pca_active$x[, 2], Condition = condition)

# 6. Visualization
colors <- c("High Cortisol" = "#E41A1C", "Low Cortisol" = "#377EB8")

make_plot <- function(df, title, var_exp) {
  ggplot(df, aes(x = PC1, y = PC2, color = Condition)) +
    geom_point(size = 3, alpha = 0.8) +
    scale_color_manual(values = colors) +
    theme_minimal() +
    labs(title = title,
         x = paste0("PC1 (", round(var_exp[1], 1), "%)"),
         y = paste0("PC2 (", round(var_exp[2], 1), "%)")) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold", size = 11))
}

p1 <- make_plot(df_full,   paste0("All Genes (N = ", ncol(X_full), " with variance > 0)"), var_full)
p2 <- make_plot(df_active, paste0("Active RF Genes (N = ", ncol(X_active), ")"),           var_active)

final_plot <- (p1 | p2) + plot_annotation(
  title = "Principal Component Analysis: All Genes vs Active RF Genes",
  theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))
)

# 7. Save Output Image
ggsave(output_path, plot = final_plot, width = 12, height = 6, dpi = 300)
cat("PCA plot saved to:", output_path, "\n")

print(final_plot)
