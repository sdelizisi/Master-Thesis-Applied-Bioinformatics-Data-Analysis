#!/usr/bin/env python3
# === Code_21: Ranked vs NON-ranked pipeline - Spearman comparison ===
# Project: Cortisol-induced Stress Response Transcriptomic Analysis
# Description: Compares the results of the pipeline run on within-sample ranks
#              (Counted_Batch1_2_RawRead_PC_ranked.txt) with the same pipeline
#              run on log2(GeTMM+1) values without ranking (GeTMM_edgeR_log2.txt).
#   1. 100/0 Random Forest: Gini importance per gene (Code_12c outputs)
#   2. 100 x 90/10: AUC per run, same test samples in both (Code_17 summaries)
#   3. 100 x 90/10: occurrences per gene out of 100 runs (Code_18 tables)
#   4. Stable genes (>= 10 runs): overlap (Jaccard) of Ensembl IDs and Gene Symbols
# Outputs: Code21_Ranked_vs_noRank_Summary.txt and Code21_Ranked_vs_noRank.png

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import spearmanr, wilcoxon

# === Paths ===
BASE_DIR = r"C:\Users\User\Desktop\Soultana\Msc Bioinformatics\Διπλωματική-Msc\07_Miscellaneous\Sfikakis_Yavropoulou\RNA-seq\files"

FILES = {
    "imp_r":   "all_importance_genes.txt",
    "imp_n":   "all_importance_genes_noRank.txt",
    "sum_r":   "RF_100_Runs_Summary.txt",
    "sum_n":   "RF_100_Runs_Summary_noRank.txt",
    "stab_r":  "RF_Unified_100_Runs_Stability_Table.txt",
    "stab_n":  "RF_Unified_100_Runs_Stability_Table_noRank.txt",
    "sym_r":   "RF_Stable_Genes_for_gProfiler.txt",
    "sym_n":   "RF_Stable_Genes_for_gProfiler_noRank.txt",
}
OUT_TXT = os.path.join(BASE_DIR, "Code21_Ranked_vs_noRank_Summary.txt")
OUT_PNG = os.path.join(BASE_DIR, "Code21_Ranked_vs_noRank.png")
STABLE_THRESHOLD = 10

# Nested CV results (3x10) printed by Code_12a (Correct = ranked, noRank)
NESTED_CV = pd.DataFrame({
    "Classifier": ["KNN", "SVM", "RF"],
    "Ranked_mean_%":  [67.77, 47.44, 52.75],
    "Ranked_SD_%":    [8.14, 1.81, 7.67],
    "noRank_mean_%":  [55.13, 49.63, 62.82],
    "noRank_SD_%":    [10.09, 10.83, 9.07],
})

lines = []
def out(text=""):
    print(text)
    lines.append(str(text))

def path(key):
    p = os.path.join(BASE_DIR, FILES[key])
    if not os.path.exists(p):
        raise FileNotFoundError(f"Missing file: {p}")
    return p

def jaccard(a, b):
    return len(a & b) / len(a | b) if (a | b) else float("nan")

# === 1. 100/0 Gini importance ===
imp_r = pd.read_csv(path("imp_r"), sep="\t", index_col=0).iloc[:, 0]
imp_n = pd.read_csv(path("imp_n"), sep="\t", index_col=0).iloc[:, 0]
assert imp_r.index.equals(imp_n.index) or set(imp_r.index) == set(imp_n.index), "Gene lists differ"
imp_n = imp_n.reindex(imp_r.index)

act_r, act_n = set(imp_r[imp_r > 0].index), set(imp_n[imp_n > 0].index)
union_imp = sorted(act_r | act_n)
rho_imp, p_imp = spearmanr(imp_r[union_imp], imp_n[union_imp])
both = sorted(act_r & act_n)
rho_imp_b, p_imp_b = spearmanr(imp_r[both], imp_n[both]) if len(both) > 2 else (np.nan, np.nan)

out("=" * 70)
out("1. 100/0 Random Forest - Gini importance (78,724 genes)")
out("=" * 70)
out(f"Genes with Importance > 0: ranked {len(act_r)} | noRank {len(act_n)} | shared {len(both)} "
    f"| Jaccard {jaccard(act_r, act_n):.3f}")
out(f"Spearman on the union of active genes (n = {len(union_imp)}): rho = {rho_imp:.3f}, p = {p_imp:.2e}")
out(f"Spearman on genes active in both (n = {len(both)}): rho = {rho_imp_b:.3f}, p = {p_imp_b:.2e}")
top_r = list(imp_r.sort_values(ascending=False, kind="mergesort").index[:10])
top_n = list(imp_n.sort_values(ascending=False, kind="mergesort").index[:10])
out(f"Shared genes in the two top-10 lists: {len(set(top_r) & set(top_n))}")

# === 2. 100 x 90/10 - AUC per run ===
sum_r = pd.read_csv(path("sum_r"), sep="\t").sort_values("Run").reset_index(drop=True)
sum_n = pd.read_csv(path("sum_n"), sep="\t").sort_values("Run").reset_index(drop=True)
assert len(sum_r) == len(sum_n) == 100, "Both summaries must contain 100 runs"
same_tests = (sum_r["Test_Samples"] == sum_n["Test_Samples"]).all()
rho_auc, p_auc = spearmanr(sum_r["AUC"], sum_n["AUC"])
diff = sum_n["AUC"] - sum_r["AUC"]
w = wilcoxon(sum_r["AUC"], sum_n["AUC"])

def cm_stats(df):
    tn, fp, fn, tp = df[["TN", "FP", "FN", "TP"]].sum()
    return tn, fp, fn, tp, (tn + tp) / (tn + fp + fn + tp), tp / (tp + fn), tn / (tn + fp)

out()
out("=" * 70)
out("2. 100 x 90/10 - AUC per run (paired)")
out("=" * 70)
out(f"Same 4 test samples in every run: {same_tests}")
out(f"Mean AUC: ranked {sum_r['AUC'].mean():.4f} (SD {sum_r['AUC'].std(ddof=1):.4f}) | "
    f"noRank {sum_n['AUC'].mean():.4f} (SD {sum_n['AUC'].std(ddof=1):.4f})")
out(f"Spearman of per-run AUC: rho = {rho_auc:.3f}, p = {p_auc:.2e}")
out(f"Runs where noRank AUC is higher / lower / equal: {(diff > 0).sum()} / {(diff < 0).sum()} / {(diff == 0).sum()}")
out(f"Paired Wilcoxon signed-rank test: statistic = {w.statistic:.1f}, p = {w.pvalue:.3f}")
for name, df in [("ranked", sum_r), ("noRank", sum_n)]:
    tn, fp, fn, tp, acc, sens, spec = cm_stats(df)
    out(f"  {name:7s} TN {tn:3d} FP {fp:3d} FN {fn:3d} TP {tp:3d} | "
        f"accuracy {acc:.3f} sensitivity {sens:.3f} specificity {spec:.3f}")

# === 3. Occurrences over 100 runs ===
col = "Total_Occurrences_Out_of_100"
stab_r = pd.read_csv(path("stab_r"), sep="\t")
stab_n = pd.read_csv(path("stab_n"), sep="\t")
occ = pd.merge(stab_r[["Ensembl_ID", col]], stab_n[["Ensembl_ID", col]],
               on="Ensembl_ID", how="outer", suffixes=("_ranked", "_noRank")).fillna(0)
o_r, o_n = occ[f"{col}_ranked"], occ[f"{col}_noRank"]
rho_occ, p_occ = spearmanr(o_r, o_n)
sel5 = (o_r >= 5) | (o_n >= 5)
rho_occ5, p_occ5 = spearmanr(o_r[sel5], o_n[sel5])

out()
out("=" * 70)
out("3. 100 x 90/10 - occurrences per gene out of 100 runs")
out("=" * 70)
out(f"Genes active in >= 1 run: ranked {len(stab_r)} | noRank {len(stab_n)} | union {len(occ)}")
out(f"Spearman of occurrences (union, n = {len(occ)}): rho = {rho_occ:.3f}, p = {p_occ:.2e}")
out(f"Spearman of occurrences (genes with >= 5 runs in either, n = {sel5.sum()}): "
    f"rho = {rho_occ5:.3f}, p = {p_occ5:.2e}")

# === 4. Stable genes (>= threshold) ===
st_r = set(stab_r.loc[stab_r[col] >= STABLE_THRESHOLD, "Ensembl_ID"])
st_n = set(stab_n.loc[stab_n[col] >= STABLE_THRESHOLD, "Ensembl_ID"])
sym_r = set(pd.read_csv(path("sym_r"), header=None)[0].astype(str))
sym_n = set(pd.read_csv(path("sym_n"), header=None)[0].astype(str))

out()
out("=" * 70)
out(f"4. Stable genes (>= {STABLE_THRESHOLD} of 100 runs)")
out("=" * 70)
out(f"Ensembl IDs: ranked {len(st_r)} | noRank {len(st_n)} | shared {len(st_r & st_n)} | Jaccard {jaccard(st_r, st_n):.3f}")
out(f"Gene Symbols: ranked {len(sym_r)} | noRank {len(sym_n)} | shared {len(sym_r & sym_n)} | Jaccard {jaccard(sym_r, sym_n):.3f}")
top10_sym_r = stab_r.dropna(subset=["Gene_Symbol"]).head(10)["Gene_Symbol"].tolist()
out(f"Top-10 stable symbols (ranked) also stable in noRank: "
    f"{sum(g in sym_n for g in top10_sym_r)}/10 -> {', '.join(top10_sym_r)}")

# === 5. Nested CV side by side ===
out()
out("=" * 70)
out("5. Nested 3x10 cross-validation (from Code_12a outputs)")
out("=" * 70)
out(NESTED_CV.to_string(index=False))

with open(OUT_TXT, "w", encoding="utf-8") as f:
    f.write("\n".join(lines) + "\n")
print(f"\nSummary saved to: {OUT_TXT}")

# === Figure ===
# Shows: Ranked vs non-ranked: two scatter panels, ranked on x, non-ranked on y; per-run AUC of the 100 runs, and occurrences per gene out of 100 runs, each with its Spearman rho.
# Methods:
# 1. AUC of each of the 100 runs of 90/10 from the two Code_17 summaries, paired by run (same test samples).
# 2. Occurrences out of 100 runs for every gene active in at least one run, from the two Code_18 tables; 0 where a gene never appears.
# 3. Spearman rank correlation for each panel; points jittered slightly so that ties are visible.
rng = np.random.default_rng(1)
fig, ax = plt.subplots(1, 2, figsize=(11, 5))
j = lambda x, s: x + rng.uniform(-s, s, len(x))
ax[0].scatter(j(sum_r["AUC"].values, 0.02), j(sum_n["AUC"].values, 0.02), s=18, alpha=0.6, color="#2b6cb0")
ax[0].plot([0, 1], [0, 1], ls="--", color="grey", lw=1)
ax[0].set_xlim(-0.05, 1.05); ax[0].set_ylim(-0.05, 1.05)
ax[0].set_xlabel("AUC per run - ranked"); ax[0].set_ylabel("AUC per run - non-ranked")
ax[0].set_title(f"100 x 90/10 AUC (Spearman rho = {rho_auc:.2f})")
ax[1].scatter(j(o_r.values, 0.25), j(o_n.values, 0.25), s=6, alpha=0.25, color="#2b6cb0")
mx = max(o_r.max(), o_n.max()) + 1
ax[1].plot([0, mx], [0, mx], ls="--", color="grey", lw=1)
ax[1].axvline(STABLE_THRESHOLD - 0.5, color="#c05621", lw=0.8); ax[1].axhline(STABLE_THRESHOLD - 0.5, color="#c05621", lw=0.8)
ax[1].set_xlabel("Occurrences out of 100 runs - ranked"); ax[1].set_ylabel("Occurrences out of 100 runs - non-ranked")
ax[1].set_title(f"Gene occurrences (Spearman rho = {rho_occ:.2f})")
fig.tight_layout()
fig.savefig(OUT_PNG, dpi=200)
plt.close(fig)
print(f"Figure saved to: {OUT_PNG}")
