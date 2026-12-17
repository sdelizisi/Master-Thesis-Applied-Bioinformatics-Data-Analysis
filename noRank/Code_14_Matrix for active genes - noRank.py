#!/usr/bin/env python3
# === MATRIX for the Active RF Genes (Importance > 0, mapped to Gene Symbols) (NON-RANKED: log2(GeTMM+1)) ===
# Project: Cortisol-induced Stress Response Transcriptomic Analysis
# Description: Filters the full ranked matrix (78,724 genes x 40 samples) to keep
#              only the active genes listed in Final_Table_Active_Genes.txt
#              (Gini Importance > 0, mapped and unique Gene Symbols).
#              The output matrix is used by the PCA (Code_15).

import pandas as pd

# === Define Absolute File Paths ===
files_dir = r"C:\Users\User\Desktop\Soultana\Msc Bioinformatics\Διπλωματική-Msc\07_Miscellaneous\Sfikakis_Yavropoulou\RNA-seq\files" + "\\"

# 1. Input: the full ranked matrix with all 78,724 genes across the 40 samples
full_matrix_path = files_dir + "GeTMM_edgeR_log2.txt"

# 2. Input: the table of active genes (Ensembl ID, Gene Symbol, Importance Score)
active_genes_path = files_dir + "Final_Table_Active_Genes_noRank.txt"

# 3. Output: the smaller ranked matrix with only the active genes
output_matrix_path = files_dir + "Filtered_Active_Matrix_noRank.txt"

# === Load the full ranked matrix ===
full_df = pd.read_csv(full_matrix_path, sep="\t")
full_df.rename(columns={full_df.columns[0]: "Ensembl_ID"}, inplace=True)
print(f"Full matrix: {full_df.shape[0]} genes x {full_df.shape[1] - 1} samples")

# === Load the active genes table ===
active_df = pd.read_csv(active_genes_path, sep="\t")
print(f"Active mapped genes in table: {len(active_df)}")

# === Keep only the active genes (same order as the importance table) ===
merged_df = pd.merge(active_df[["Ensembl_ID"]], full_df, on="Ensembl_ID", how="inner")

# === Integrity checks ===
missing = set(active_df["Ensembl_ID"]) - set(merged_df["Ensembl_ID"])
if missing:
    print(f"WARNING: {len(missing)} active genes not found in the full matrix: {sorted(missing)[:10]}")
assert merged_df.shape[1] - 1 == 40, "The matrix should contain 40 samples"

# === Export the filtered matrix ===
merged_df.to_csv(output_matrix_path, sep="\t", index=False)

print("\nSuccess! The filtered matrix was generated.")
print(f"File saved to: {output_matrix_path}")
print(f"Matrix dimensions -> Rows (genes): {merged_df.shape[0]} | "
      f"Columns (Ensembl_ID + samples): {merged_df.shape[1]}")
print(f"Genes removed from the full matrix: {full_df.shape[0] - merged_df.shape[0]}")
