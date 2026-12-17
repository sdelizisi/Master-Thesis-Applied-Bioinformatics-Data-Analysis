#!/usr/bin/env python3
# === Code_22: Classic glucocorticoid target genes (positive-control check) ===
# Project: Cortisol-induced Stress Response Transcriptomic Analysis
# Description: Checks whether well-known glucocorticoid-induced genes differ
#              between the High and Low cortisol groups and whether they
#              correlate with the measured cortisol / ACTH values.
#   Expression: log2(GeTMM+1) from edgeR (GeTMM_edgeR_log2.txt), non-ranked.
#   Groups:     first 20 Excel rows = High (1), the rest = Low (0), matched by sample ID.
#   Tests:      Mann-Whitney U (High vs Low) and Spearman correlation with each
#               cortisol / ACTH variable; Benjamini-Hochberg FDR over all tests.
#   Also lists each gene's RF results (100/0 importance and occurrences out of
#   100 runs of 90/10, ranked and non-ranked).
# Outputs: Code22_GC_Target_Genes_Results.txt and Code22_GC_Target_Genes.png

import os
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu, spearmanr

# === Paths ===
BASE_DIR = r"C:\Users\User\Desktop\Soultana\Msc Bioinformatics\Διπλωματική-Msc\07_Miscellaneous\Sfikakis_Yavropoulou\RNA-seq\files"
EXPR_PATH  = os.path.join(BASE_DIR, "GeTMM_edgeR_log2.txt")
EXCEL_PATH = os.path.join(BASE_DIR, "Low_High_Cortizol_6_4_2026.xlsx")
OUT_TXT = os.path.join(BASE_DIR, "Code22_GC_Target_Genes_Results.txt")
OUT_PNG = os.path.join(BASE_DIR, "Code22_GC_Target_Genes.png")
RF_FILES = {
    "Imp_100_0_ranked":  "all_importance_genes.txt",
    "Imp_100_0_noRank":  "all_importance_genes_noRank.txt",
    "Occ_90_10_ranked":  "RF_Unified_100_Runs_Stability_Table.txt",
    "Occ_90_10_noRank":  "RF_Unified_100_Runs_Stability_Table_noRank.txt",
}

# Classic glucocorticoid-induced genes (Ensembl IDs without version)
GC_GENES = {
    "FKBP5":   "ENSG00000096060",
    "TSC22D3": "ENSG00000157514",   # GILZ
    "DUSP1":   "ENSG00000120129",
    "PER1":    "ENSG00000179094",
    "ZBTB16":  "ENSG00000109906",
    "KLF9":    "ENSG00000119138",
    "SGK1":    "ENSG00000118515",
}

# Cortisol / ACTH variables from the Excel (exact column names)
VARIABLES = {
    "Saliva_D1_08h":      "DAY 1   sal cort 8 ",
    "Saliva_mean_08h":    None,                       # mean of DAY 1-3 08:00, computed below
    "Saliva_D1_AUC":      "DAY 1 AUC",
    "Serum_cortisol":     "S.Cort.(6,24-18μg/dl)",
    "Plasma_ACTH":        "P. ACTH (4,7-48,8)",
}
MORNING_COLS = ["DAY 1   sal cort 8 ", "DAY 2   sal cort 8 ", "DAY 3   sal cort 8 "]

def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p)
    q = p[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(q, 1)
    return out

# === 1. Excel: groups and cortisol variables ===
meta = pd.read_excel(EXCEL_PATH)
meta = meta[meta.iloc[:, 0].notna() & ~meta.iloc[:, 0].isin(["AVG", "TTEST"])].reset_index(drop=True)
meta["Sample"] = meta.iloc[:, 0].astype(str)
meta["Group"] = np.where(meta.index < 20, 1, 0)
meta["Saliva_mean_08h"] = meta[MORNING_COLS].apply(pd.to_numeric, errors="coerce").mean(axis=1)
meta = meta.set_index("Sample")

# === 2. Expression of the GC genes ===
expr = pd.read_csv(EXPR_PATH, sep="\t", index_col=0)
codes = [re.sub(r".*(25K[0-9]{3}).*", r"\1", c) for c in expr.columns]
missing = [c for c in codes if c not in meta.index]
if missing:
    raise ValueError(f"Samples not found in Excel: {missing}")
expr.columns = codes
base_ids = expr.index.str.replace(r"\..*", "", regex=True)
meta = meta.loc[codes]
group = meta["Group"].values
print(f"Samples: {len(codes)} ({group.sum()} High / {(group == 0).sum()} Low)")

rows, values = [], {}
for sym, ens in GC_GENES.items():
    hit = expr.index[base_ids == ens]
    if len(hit) == 0:
        print(f"WARNING: {sym} ({ens}) not found in the expression matrix")
        continue
    y = expr.loc[hit[0]].values.astype(float)
    values[sym] = y
    hi, lo = y[group == 1], y[group == 0]
    mw = mannwhitneyu(hi, lo, alternative="two-sided")
    rows.append({"Gene": sym, "Ensembl_ID": hit[0], "Test": "High vs Low (Mann-Whitney)",
                 "Statistic": hi.mean() - lo.mean(),
                 "n": len(y), "p": mw.pvalue,
                 "Mean_High": hi.mean(), "Mean_Low": lo.mean(), "Zero_%": 100 * np.mean(y == 0)})
    for var, col in VARIABLES.items():
        x = pd.to_numeric(meta[col if col else var], errors="coerce").values
        ok = ~np.isnan(x)
        rho, p = spearmanr(y[ok], x[ok])
        rows.append({"Gene": sym, "Ensembl_ID": hit[0], "Test": f"Spearman vs {var}",
                     "Statistic": rho, "n": int(ok.sum()), "p": p})

res = pd.DataFrame(rows)
res["FDR_BH"] = bh(res["p"].values)

# === 3. RF results for the same genes ===
rf = pd.DataFrame(index=[res.loc[res.Gene == g, "Ensembl_ID"].iloc[0] for g in values])
for key, fname in RF_FILES.items():
    p = os.path.join(BASE_DIR, fname)
    if not os.path.exists(p):
        rf[key] = np.nan
        continue
    t = pd.read_csv(p, sep="\t")
    if key.startswith("Imp"):
        s = t.set_index(t.columns[0]).iloc[:, 0]
    else:
        s = t.set_index("Ensembl_ID")["Total_Occurrences_Out_of_100"]
    rf[key] = s.reindex(rf.index).fillna(0).values
rf.insert(0, "Gene", list(values))

# === 4. Print and save ===
pd.set_option("display.width", 200)
hv = res[res.Test.str.startswith("High")][["Gene", "Mean_High", "Mean_Low", "Statistic", "p", "FDR_BH", "Zero_%"]]
hv = hv.rename(columns={"Statistic": "Diff_High-Low"})
sp = res[res.Test.str.startswith("Spearman")].pivot(index="Gene", columns="Test", values="Statistic")
spp = res[res.Test.str.startswith("Spearman")].pivot(index="Gene", columns="Test", values="p")
spq = res[res.Test.str.startswith("Spearman")].pivot(index="Gene", columns="Test", values="FDR_BH")

text = []
text.append("=== 1. High vs Low cortisol (log2 GeTMM+1, Mann-Whitney U) ===")
text.append(hv.round(4).to_string(index=False))
text.append("\n=== 2. Spearman rho with cortisol / ACTH variables ===")
text.append(sp.round(3).to_string())
text.append("\n--- raw p-values ---")
text.append(spp.round(4).to_string())
text.append("\n--- BH-FDR (over all tests in this script) ---")
text.append(spq.round(4).to_string())
text.append("\n=== 3. Random Forest results for the same genes ===")
text.append(rf.round(6).to_string(index=False))
text.append(f"\nTests in total: {len(res)} | smallest raw p = {res.p.min():.4f} | "
            f"tests with FDR < 0.05: {(res.FDR_BH < 0.05).sum()}")
report = "\n".join(text)
print(report)
with open(OUT_TXT, "w", encoding="utf-8") as f:
    f.write(report + "\n\nFull table:\n" + res.round(6).to_string(index=False) + "\n")
print(f"\nResults saved to: {OUT_TXT}")

# === 5. Figure ===
# Shows: Glucocorticoid target genes: one strip plot per gene, group across (Low, High), log2(GeTMM+1) up, with each panel's Mann-Whitney p.
# Methods:
# 1. Expression of seven classic glucocorticoid-induced genes from the edgeR GeTMM matrix, as log2(GeTMM+1), no ranking.
# 2. Samples matched to the Excel by sample ID; first 20 rows = High cortisol, the other 20 = Low.
# 3. Each dot is one sample; the black line is the group median.
# 4. Two-sided Mann-Whitney U test per gene, raw p shown in the panel title.
genes = list(values)
fig, axes = plt.subplots(1, len(genes), figsize=(2.3 * len(genes), 3.8), sharey=False)
rng = np.random.default_rng(1)
for a, g in zip(np.atleast_1d(axes), genes):
    y = values[g]
    for k, (lab, col) in enumerate([(0, "#4a90c2"), (1, "#c0504d")]):
        v = y[group == lab]
        a.scatter(k + rng.uniform(-0.12, 0.12, len(v)), v, s=14, color=col, alpha=0.8)
        a.hlines(np.median(v), k - 0.25, k + 0.25, color="black", lw=1.5)
    p = res.loc[(res.Gene == g) & res.Test.str.startswith("High"), "p"].iloc[0]
    a.set_xticks([0, 1]); a.set_xticklabels(["Low", "High"])
    a.set_xlim(-0.6, 1.6)
    a.set_title(f"{g}\np = {p:.2f}", fontsize=10)
np.atleast_1d(axes)[0].set_ylabel("log2(GeTMM + 1)")
fig.tight_layout()
fig.savefig(OUT_PNG, dpi=200)
plt.close(fig)
print(f"Figure saved to: {OUT_PNG}")
