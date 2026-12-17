#!/usr/bin/env python3
# === Confusion matrices: 100/0 resubstitution vs 100 x 90/10 (NON-RANKED) ===
# Left : Random Forest trained and evaluated on all 40 samples (78,724 Ensembl IDs).
# Right: sum of the 100 test sets of Code_17, read from RF_100_Runs_Summary.txt,
#        so the confusion matrix and the AUC come from exactly the same 100 runs.
# Labels: 1 = High Cortisol, 0 = Low Cortisol, read from the Excel by sample code
#         (same coding as all other scripts).

import os
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import confusion_matrix, ConfusionMatrixDisplay

# === Paths ===
BASE_DIR = r"C:\Users\User\Desktop\Soultana\Msc Bioinformatics\Διπλωματική-Msc\07_Miscellaneous\Sfikakis_Yavropoulou\RNA-seq\files"
RANKED_MATRIX_PATH = os.path.join(BASE_DIR, "GeTMM_edgeR_log2.txt")
EXCEL_PATH = os.path.join(BASE_DIR, "Low_High_Cortizol_6_4_2026.xlsx")
SUMMARY_PATH = os.path.join(BASE_DIR, "RF_100_Runs_Summary_noRank.txt")
OUTPUT_FIGURE = os.path.join(BASE_DIR, "confusion_matrices_final_noRank.png")


# === Load Labels Function (matched to sample IDs from the Excel) ===
def load_labels(dataset_path, excel_path=EXCEL_PATH):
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
    return labels


# === 1. 100/0 resubstitution (all 40 samples) ===
X = pd.read_csv(RANKED_MATRIX_PATH, sep="\t", index_col=0).values.T
y = load_labels(RANKED_MATRIX_PATH)

rf_100 = RandomForestClassifier(criterion="gini", random_state=1, n_jobs=-1)
rf_100.fit(X, y)
cm_100 = confusion_matrix(y, rf_100.predict(X), labels=[0, 1])

# === 2. 90/10: sum of the 100 test sets saved by Code_17 ===
summary = pd.read_csv(SUMMARY_PATH, sep="\t")
assert len(summary) == 100, "RF_100_Runs_Summary.txt should contain 100 runs"
tot = summary[["TN", "FP", "FN", "TP"]].sum()
cm_90 = np.array([[tot["TN"], tot["FP"]],
                  [tot["FN"], tot["TP"]]])

print("\n100/0 resubstitution confusion matrix [[TN, FP], [FN, TP]]:\n", cm_100)
print("\n90/10, sum of 100 runs [[TN, FP], [FN, TP]]:\n", cm_90)
print(f"Mean AUC of the same 100 runs: {summary['AUC'].mean():.4f}")
for name, cm in [("100/0", cm_100), ("90/10", cm_90)]:
    tn, fp, fn, tp = cm.ravel()
    print(f"{name}: accuracy = {(tn + tp) / cm.sum():.4f}, "
          f"sensitivity = {tp / (tp + fn):.4f}, specificity = {tn / (tn + fp):.4f}")

# === 3. Visualization: TN/FP/FN/TP + % per true class + absolute count ===
names = ["Low Cortisol", "High Cortisol"]          # 0 = Low, 1 = High
cell_labels = np.array([["TN", "FP"],
                        ["FN", "TP"]])

fig, ax = plt.subplots(1, 2, figsize=(12, 5))
titles = ["100/0 Resubstitution (N = 40)",
          f"90/10, sum of 100 runs (N = {cm_90.sum()} predictions)"]
for a, cm, title_text in zip(ax, [cm_100, cm_90], titles):
    cm_pct = cm / cm.sum(axis=1, keepdims=True) * 100
    disp = ConfusionMatrixDisplay(confusion_matrix=cm_pct, display_labels=names)
    disp.plot(ax=a, cmap="Blues", colorbar=False)
    for r in range(2):
        for c in range(2):
            t = disp.text_[r, c]
            t.set_text(f"{cell_labels[r, c]}\n{cm_pct[r, c]:.1f}%\n(n = {cm[r, c]})")
            t.set_fontsize(12)
            t.set_fontweight("bold")
    a.set_title(title_text, fontsize=13, fontweight="bold", pad=12)

plt.tight_layout()
plt.savefig(OUTPUT_FIGURE, dpi=300)
print(f"\nFigure saved to: {OUTPUT_FIGURE}")
plt.show()
