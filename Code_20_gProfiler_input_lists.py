#!/usr/bin/env python3
# === Input lists for the g:Profiler enrichment analysis ===
# Writes the three lists that are pasted into g:Profiler (https://biit.cs.ut.ee/gprofiler/gost):
#   1. gProfiler_query_active_271.txt  : the active RF genes (Importance > 0, 100/0 model)
#   2. gProfiler_query_stable.txt      : the stable genes (>= 10 of the 100 runs, 90/10)
#   3. gProfiler_background.txt        : custom background = all genes expressed in the
#                                        40 samples (variance > 0), Ensembl IDs without version
# The background matters: RF can only select genes that vary between samples,
# so enrichment is tested against the genes that were actually measurable in blood.

import os
import pandas as pd

BASE_DIR = r"C:\Users\User\Desktop\Soultana\Msc Bioinformatics\Διπλωματική-Msc\07_Miscellaneous\Sfikakis_Yavropoulou\RNA-seq\files"

ranked = pd.read_csv(os.path.join(BASE_DIR, "Counted_Batch1_2_RawRead_PC_ranked.txt"), sep="\t", index_col=0)
active = pd.read_csv(os.path.join(BASE_DIR, "Final_Table_Active_Genes.txt"), sep="\t")
with open(os.path.join(BASE_DIR, "RF_Stable_Genes_for_gProfiler.txt"), encoding="utf-8") as f:
    stable = [line.strip() for line in f if line.strip()]

# 1. Active genes (Gene Symbols)
active_symbols = active["Gene_Symbol"].dropna().astype(str).tolist()

# 2. Stable genes (Gene Symbols) - already written by Code_18

# 3. Background: genes with variance > 0 across the 40 samples, version removed
expressed = ranked.index[ranked.std(axis=1) > 0]
background = sorted({gene.split(".")[0] for gene in expressed})

outputs = {
    "gProfiler_query_active_271.txt": active_symbols,
    "gProfiler_query_stable.txt": stable,
    "gProfiler_background.txt": background,
}
for name, genes in outputs.items():
    path = os.path.join(BASE_DIR, name)
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(genes) + "\n")
    print(f"{name}: {len(genes)} genes -> {path}")
