#!/usr/bin/env python3
# === Random Forest Robustness & AUC Evaluation (100 Iterations, 90/10) (NON-RANKED: log2(GeTMM+1)) ===
# Runs Random Forest 100 times on the full log2(GeTMM+1) matrix (78,724 Ensembl IDs,
# the same feature space as the nested CV and the 100/0 model). Each run uses
# a different stratified 90/10 split (random_state = run number).
# For every run it saves:
#   - the genes with Importance > 0 (sorted, with their rank) -> used by Code_18
#   - the test-set AUC and the confusion matrix counts -> used by Code_19
# The High/Low label of each sample is read from the Excel by sample code.

import os
import re
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import train_test_split
from sklearn.metrics import roc_auc_score, confusion_matrix

# === Paths ===
BASE_DIR = r"C:\Users\User\Desktop\Soultana\Msc Bioinformatics\Διπλωματική-Msc\07_Miscellaneous\Sfikakis_Yavropoulou\RNA-seq\files"
RANKED_MATRIX_PATH = os.path.join(BASE_DIR, "GeTMM_edgeR_log2.txt")
EXCEL_PATH = os.path.join(BASE_DIR, "Low_High_Cortizol_6_4_2026.xlsx")
OUTPUT_SUBFOLDER = os.path.join(BASE_DIR, "RF_100_Runs_Ensembl_noRank")
SUMMARY_PATH = os.path.join(BASE_DIR, "RF_100_Runs_Summary_noRank.txt")

N_RUNS = 100


# === Load Data Function ===
def load_data(dataset_path):
    print(f"Loading log2(GeTMM+1) expression matrix from: {dataset_path}")
    df = pd.read_csv(dataset_path, sep="\t", index_col=0)
    feature_names = df.index.astype(str).str.strip().tolist()
    data = df.values.T
    print(f"--> Data shape (Samples, Genes): {data.shape}")
    return data, feature_names


# === Load Labels Function (matched to sample IDs from the Excel) ===
def load_labels(dataset_path, excel_path=EXCEL_PATH):
    # 1 = High Cortisol (first 20 Excel rows), 0 = Low Cortisol
    meta = pd.read_excel(excel_path)
    meta = meta[meta.iloc[:, 0].notna() & ~meta.iloc[:, 0].isin(["AVG", "TTEST"])]
    group = {sid: (1 if i < 20 else 0) for i, sid in enumerate(meta.iloc[:, 0])}

    cols = pd.read_csv(dataset_path, sep="\t", index_col=0, nrows=0).columns
    codes = [re.sub(r".*(25K[0-9]{3}).*", r"\1", c) for c in cols]
    missing = [c for c in codes if c not in group]
    if missing:
        raise ValueError(f"Samples not found in Excel: {missing}")

    labels = np.array([group[c] for c in codes])
    print(f"Labels loaded from Excel: {labels.sum()} High / {(labels == 0).sum()} Low")
    print("First 5 samples:", list(zip(codes[:5], labels[:5])))
    return labels, codes


# === Main Pipeline ===
def main():
    os.makedirs(OUTPUT_SUBFOLDER, exist_ok=True)

    data, feature_names = load_data(RANKED_MATRIX_PATH)
    labels, codes = load_labels(RANKED_MATRIX_PATH)

    summary_rows = []
    print(f"\nRunning {N_RUNS} iterations (90/10). Please wait...")

    for run in range(1, N_RUNS + 1):
        idx = np.arange(len(labels))
        idx_train, idx_test = train_test_split(
            idx, test_size=0.1, random_state=run, stratify=labels
        )
        X_train, X_test = data[idx_train], data[idx_test]
        y_train, y_test = labels[idx_train], labels[idx_test]

        clf = RandomForestClassifier(criterion="gini", random_state=run, n_jobs=-1)
        clf.fit(X_train, y_train)

        # Test-set performance
        probs = clf.predict_proba(X_test)[:, 1]
        preds = (probs >= 0.5).astype(int)
        run_auc = roc_auc_score(y_test, probs)
        tn, fp, fn, tp = confusion_matrix(y_test, preds, labels=[0, 1]).ravel()

        summary_rows.append({
            "Run": run,
            "AUC": run_auc,
            "TN": tn, "FP": fp, "FN": fn, "TP": tp,
            "Test_Samples": ",".join(codes[i] for i in idx_test),
        })

        # Importances: keep only the genes used by this model (Importance > 0)
        df_run = pd.DataFrame({
            "Ensembl_ID": feature_names,
            "Importance_Score": clf.feature_importances_,
        }).sort_values(by="Importance_Score", ascending=False, kind="mergesort")
        df_run["Rank"] = np.arange(1, len(df_run) + 1)
        df_run = df_run[df_run["Importance_Score"] > 0]

        out_file = os.path.join(OUTPUT_SUBFOLDER, f"RF_run_{run:03d}_importance.txt")
        df_run.to_csv(out_file, sep="\t", index=False)

        if run % 10 == 0:
            print(f"  ... {run} / {N_RUNS} runs completed")

    # === Save and print the summary ===
    summary = pd.DataFrame(summary_rows)
    summary.to_csv(SUMMARY_PATH, sep="\t", index=False)

    aucs = summary["AUC"].values
    cm = summary[["TN", "FP", "FN", "TP"]].sum()
    total = cm.sum()

    print("\n" + "=" * 55)
    print(">>> 100 x 90/10 RESULTS (Ensembl IDs, 78,724 genes) <<<")
    print(f"Mean AUC: {aucs.mean():.4f}")
    print(f"SD AUC (population, ddof=0): {aucs.std(ddof=0):.4f}")
    print(f"SD AUC (sample, ddof=1):     {aucs.std(ddof=1):.4f}")
    print(f"Min AUC: {aucs.min():.4f} | Max AUC: {aucs.max():.4f}")
    print("\nAUC of the first 10 runs:")
    print(summary[["Run", "AUC"]].head(10).to_string(index=False))
    print(f"\nAggregated confusion matrix ({total} test predictions):")
    print(f"  TN = {cm['TN']}, FP = {cm['FP']}")
    print(f"  FN = {cm['FN']}, TP = {cm['TP']}")
    print(f"Accuracy over all test predictions: {(cm['TN'] + cm['TP']) / total:.4f}")
    print("=" * 55)
    print(f"\nPer-run importance files saved in: {OUTPUT_SUBFOLDER}")
    print(f"Summary (AUC + confusion counts per run) saved to: {SUMMARY_PATH}")


if __name__ == "__main__":
    main()
