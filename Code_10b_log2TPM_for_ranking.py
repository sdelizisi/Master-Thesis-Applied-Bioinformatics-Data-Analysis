#Code 10b

# === Length-normalized expression matrix used as input for gene ranking (Code_11) ===
# Output: GeTMM_normalized_counts.txt = log2(TPM + 1) per gene and sample.
# The per-sample scaling factor computed in step 4 cancels out in step 5
# (each sample is divided by its own total), so the values equal log2(TPM + 1).
# Within each sample, TPM and GeTMM differ only by a constant factor, so the
# within-sample gene ranks (Code_11) are the same as for GeTMM.
# The GeTMM matrix used elsewhere in the thesis is produced by Code_10_GeTMM_edgeR.R.

import pandas as pd
import numpy as np

# 1. Load Data
count_matrix_file = r"C:\Users\User\Desktop\Soultana\Msc Bioinformatics\Διπλωματική-Msc\07_Miscellaneous\Sfikakis_Yavropoulou\RNA-seq\files\featureCounts_raw_counts.txt"
annotation_file = r"C:\Users\User\Desktop\Soultana\Msc Bioinformatics\Διπλωματική-Msc\07_Miscellaneous\Sfikakis_Yavropoulou\RNA-seq\files\featureCounts_annotation.txt"

count_matrix_df = pd.read_csv(count_matrix_file, sep="\t", index_col=0)
gene_df = pd.read_csv(annotation_file, sep="\t", index_col=0)

# 2. Gene Alignment & Length Extraction (in Kilobases)
common_genes = count_matrix_df.index.intersection(gene_df.index)
count_matrix_df = count_matrix_df.loc[common_genes]
gene_lengths_kb = gene_df.loc[common_genes, "Length"] / 1000.0

# 3. Divide by Gene Length (RPK)
rpk_df = count_matrix_df.div(gene_lengths_kb, axis=0)

# 4. Per-sample scaling factor (cancels out in step 5)
rpk_transposed = rpk_df.transpose()
rpk_lib_sizes = rpk_transposed.sum(axis=1)

log_rpk = np.log(rpk_transposed.div(rpk_lib_sizes, axis=0) + 1e-8)
reference_sample = log_rpk.mean(axis=0)
m_values = log_rpk.sub(reference_sample, axis=1)

trimmed_m = m_values.apply(lambda row: row[(row >= row.quantile(0.3)) & (row <= row.quantile(0.7))].mean(), axis=1).fillna(0.0)
scaling_factors = np.exp(trimmed_m)

# 5. Scale each sample to one million (result = TPM) and log-transform
rpk_scaled = rpk_transposed.div(scaling_factors, axis=0)
tpm_matrix = rpk_scaled.div(rpk_scaled.sum(axis=1), axis=0) * 1e6

# log2(TPM + 1)
final_log2 = np.log2(tpm_matrix + 1)
final_output = final_log2.transpose()

# 6. Save Output (file name kept, as it is the input of Code_11)
output_file = r"C:\Users\User\Desktop\Soultana\Msc Bioinformatics\Διπλωματική-Msc\07_Miscellaneous\Sfikakis_Yavropoulou\RNA-seq\files\GeTMM_normalized_counts.txt"
final_output.to_csv(output_file, sep="\t")
print("The file GeTMM_normalized_counts.txt (log2(TPM + 1)) was successfully created!")
