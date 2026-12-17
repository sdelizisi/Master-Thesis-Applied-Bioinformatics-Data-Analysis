# Master-Thesis-Applied-Bioinformatics-Data-Analysis
Transcriptomic Analysis of the Response to Transient Stress – Correlation of Transcriptional Profile with Cortisol Levels

MSc in Applied Bioinformatics and Data Analysis, Democritus University of Thrace — Soultana Delizisi

Whole-blood RNA-seq of 40 samples (20 high / 20 low morning salivary cortisol). Group labels are matched to the sample codes (25Kxxx) from the metadata Excel file in every machine-learning script.

## Pipeline

| Step | Script | Language | Output |
|---|---|---|---|
| Differential expression | `Code_09_R.code-volcano plot_DGE_DESeq2_Pipeline.R` | R | DESeq2 results, volcano plot |
| DESeq2 summary counts, Cook's distance, library-type sensitivity | `Code_09b_DESeq2_Summary_Counts.R` | R | Counts reported in the thesis, nominal DEG list |
| GeTMM normalization (edgeR) | `Code_10_GeTMM_edgeR.R` | R | `GeTMM_edgeR_log2.txt` |
| Length-normalized matrix for ranking | `Code_10b_log2TPM_for_ranking.py` | Python | `GeTMM_normalized_counts.txt` (log2(TPM + 1)) |
| Within-sample rank transformation | `Code_11_Gene_Ranking.R` | R | `Counted_Batch1_2_RawRead_PC_ranked.txt` |
| Ensembl → Gene Symbol mapping | `Code_11b_Ensembl_to_Gene_Symbol.R` | R | Symbol-annotated ranked matrix |
| Nested cross-validation (KNN, SVM, RF) | `Code_12a_Nested Cross-Validation.py` | Python | Accuracy per outer fold |
| Random Forest, 100/0 resubstitution | `Code_12b_ML-RF.py` | Python | Resubstitution metrics |
| Gini importance extraction | `Code_12c_ML - Important scores extraction.py` | Python | `all_importance_genes.txt` |
| Genes with Importance > 0 → Gene Symbols | `Code_13_Active_Ensembl_to_GeneSymbols.R` | R | `Final_Table_Active_Genes.txt` |
| Matrix of active genes | `Code_14_Matrix for active genes.py` | Python | `Filtered_Active_Ranked_Matrix.txt` |
| PCA (all expressed genes vs active genes) | `Code_15_PCA_Analysis.R` | R | `PCA_Comparison_R.png` |
| RF and ROC on all genes / active genes | `Code_16_ML-RF-all genes.py`, `Code_16_ML-RF-only for active genes.py` | Python | ROC curves |
| 100 × stratified 90/10 repeated hold-out | `Code_17_RFx100times.py` | Python | `RF_100_Runs_Ensembl_Correct/`, `RF_100_Runs_Summary.txt` |
| Gene stability across the 100 runs | `Code_18_RF_Unified_Frequency.R` | R | `RF_Unified_100_Runs_Stability_Table.txt` |
| Confusion matrices (100/0 and 90/10) | `Code_19_Confusion_Matrix.py` | Python | `confusion_matrices_final.png` |
| g:Profiler input lists and background | `Code_20_gProfiler_input_lists.py` | Python | Query and background gene lists |
| Ranked vs non-ranked comparison | `Code_21_Spearman_Ranked_vs_noRank.py` | Python | `Code21_Ranked_vs_noRank.png` |
| Glucocorticoid target genes vs cortisol | `Code_22_Glucocorticoid_Target_Genes.py` | Python | `Code22_GC_Target_Genes_Results.png` |

## `noRank/`

The machine-learning pipeline (Code_12a–Code_19) repeated on log2(GeTMM + 1) values without the rank transformation (input: `GeTMM_edgeR_log2.txt`). These outputs are compared with the main analysis by `Code_21`.
