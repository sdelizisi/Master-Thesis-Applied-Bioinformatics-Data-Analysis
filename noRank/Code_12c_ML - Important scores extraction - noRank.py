#!/usr/bin/env python3
# === ML Feature Importance Extraction (NON-RANKED: log2(GeTMM+1) values) ===
# Project: Cortisol-induced Stress Response Transcriptomic Analysis

import random
from numpy import genfromtxt
import numpy as np
import pandas as pd
import re
from sklearn.ensemble import RandomForestClassifier

# === Seed Initialization for Reproducibility ===
np.random.seed(1)
random.seed("Soultana")


# === Load Data Function ===
def load_data(dataset_path):
  dataset = genfromtxt(dataset_path, delimiter="\t", dtype="str")

  # Extract Ensembl Gene IDs from the first column (excluding header)
  gene_ids = dataset[1:, 0]

  # Extract numeric matrix and transpose (samples as rows, genes as columns)
  data = dataset[1:, 1:].astype("float").T

  print(f"Data Shape verified (Samples, Genes): {data.shape}")
  print(f"Total Gene IDs loaded: {len(gene_ids)}")
  return data, gene_ids


# === Load Labels Function (matched to sample IDs from the Excel) ===
EXCEL_PATH = r"C:\Users\User\Desktop\Soultana\Msc Bioinformatics\Διπλωματική-Msc\07_Miscellaneous\Sfikakis_Yavropoulou\RNA-seq\files\Low_High_Cortizol_6_4_2026.xlsx"


def load_labels(dataset_path, excel_path=EXCEL_PATH):
  # 1 = High Cortisol (first 20 Excel rows), 0 = Low Cortisol
  meta = pd.read_excel(excel_path)
  meta = meta[meta.iloc[:, 0].notna() & ~meta.iloc[:, 0].isin(["AVG", "TTEST"])]
  group = {sid: (1 if i < 20 else 0) for i, sid in enumerate(meta.iloc[:, 0])}

  # Read only the header of the matrix and extract the sample code (25Kxxx)
  cols = pd.read_csv(dataset_path, sep="\t", index_col=0, nrows=0).columns
  codes = [re.sub(r".*(25K[0-9]{3}).*", r"\1", c) for c in cols]
  missing = [c for c in codes if c not in group]
  if missing:
    raise ValueError(f"Samples not found in Excel: {missing}")

  labels = np.array([group[c] for c in codes])
  print(f"Labels loaded from Excel: {labels.sum()} High / {(labels == 0).sum()} Low")
  print("First 5 samples:", list(zip(codes[:5], labels[:5])))
  return labels


# === Feature Importance Extraction Function ===
def extract_feature_importance(
    X, y, gene_ids, output_all_path, output_top500_path
):
  classifier = RandomForestClassifier(criterion="gini", random_state=1)
  classifier.fit(X, y)

  importances = classifier.feature_importances_

  # Alignment verification between features and gene IDs
  if len(gene_ids) != len(importances):
    print(
        f"Alignment warning: Gene IDs ({len(gene_ids)}) and model features"
        f" ({len(importances)}) mismatch. Aligning..."
    )
    gene_ids = gene_ids[: len(importances)]

  # Create DataFrame and sort in descending order of importance
  importance_df = pd.DataFrame(
      {"Ensembl_ID": gene_ids, "Importance_Score": importances}
  ).sort_values(by="Importance_Score", ascending=False, kind="mergesort")

  # Summary of genes with positive importance (used in sections 4.7 and 4.8)
  n_pos = (importance_df["Importance_Score"] > 0).sum()
  print(f"Genes with Importance > 0: {n_pos} / {len(importance_df)}")
  print(importance_df.head(10).to_string(index=False))

  # 1. Export the full table with ALL genes (78,724)
  importance_df.to_csv(output_all_path, sep="\t", index=False)
  print(f"1. Complete dataset (All genes) saved to:\n   {output_all_path}")

  # 2. Isolate and export the top 500 most influential gene features
  top_500_genes = importance_df.head(500)
  top_500_genes.to_csv(output_top500_path, sep="\t", index=False)
  print(f"2. Top 500 features saved to:\n   {output_top500_path}")


# === Main Function ===
def main():
  ranked_matrix_path = r"C:\Users\User\Desktop\Soultana\Msc Bioinformatics\Διπλωματική-Msc\07_Miscellaneous\Sfikakis_Yavropoulou\RNA-seq\files\GeTMM_edgeR_log2.txt"
  output_all_path = r"C:\Users\User\Desktop\Soultana\Msc Bioinformatics\Διπλωματική-Msc\07_Miscellaneous\Sfikakis_Yavropoulou\RNA-seq\files\all_importance_genes_noRank.txt"
  output_top500_path = r"C:\Users\User\Desktop\Soultana\Msc Bioinformatics\Διπλωματική-Msc\07_Miscellaneous\Sfikakis_Yavropoulou\RNA-seq\files\top_500_importance_genes_noRank.txt"

  # Load data and labels (single pass read)
  data, gene_ids = load_data(ranked_matrix_path)
  labels = load_labels(ranked_matrix_path)

  # Train on 100% of data (N=40) and extract importance rankings
  extract_feature_importance(
      data, labels, gene_ids, output_all_path, output_top500_path
  )


if __name__ == "__main__":
  main()