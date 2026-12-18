#!/usr/bin/env python3
# === ML Predictions with Random Forest (Filtered Feature Importance > 0, 100/0 Strategy) (NON-RANKED) ===
# This script filters the log2(GeTMM+1) dataset to keep only genes with an Importance Score > 0,
# trains a RandomForest classifier on 100% of the data, and evaluates resubstitution performance.

# === Libraries ===
import os
import random
import pandas as pd
import re
import numpy as np
import matplotlib.pyplot as plt
from sklearn.metrics import accuracy_score, classification_report, confusion_matrix, roc_curve, auc
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import RocCurveDisplay

# === Seed Initialization ===
np.random.seed(1)
random.seed('Soultana')

# === Feature Selection: Get Active Genes Function ===
def get_active_genes(importance_file_path):
    print(f"Reading importance values from: {importance_file_path}")
    df_importance = pd.read_csv(importance_file_path, sep='\t')
    
    df_active = df_importance[df_importance['Importance_Score'] > 0]
    active_genes_list = df_active['Ensembl_ID'].tolist()
    
    print(f"--> Total genomic features with Gini Importance > 0: {len(active_genes_list)}")
    return active_genes_list

# === Load and Filter Data Function ===
def load_filtered_data(dataset_path, active_genes_list):
    print(f"Loading log2(GeTMM+1) expression matrix from: {dataset_path}")
    df = pd.read_csv(dataset_path, sep='\t', index_col=0)
    
    df_filtered = df.loc[df.index.isin(active_genes_list)]
    data = df_filtered.values.T
    
    print(f"--> Transposed Matrix Shape for ML (Samples, Filtered Genes): {data.shape}")
    return data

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

# === Train Classifier Function ===
def train_classifier(X_train, y_train):
    classifier = RandomForestClassifier(criterion='gini', random_state=1)
    classifier.fit(X_train, y_train)
    return classifier

# === Evaluate Model Function (Resubstitution / 100% Training) ===
def evaluate_model(classifier, X_train, y_train):
    
    probs = classifier.predict_proba(X_train)
    preds = probs[:, 1]
    
    fpr, tpr, _ = roc_curve(y_train, preds)
    roc_auc = auc(fpr, tpr)
    print(f"AUC Score (Resubstitution): {roc_auc:.4f}")

    target_dir = r"C:\Users\User\Desktop\Soultana\Msc Bioinformatics\Διπλωματική-Msc\07_Miscellaneous\Sfikakis_Yavropoulou\RNA-seq\files"
    os.makedirs(target_dir, exist_ok=True)

    # 1st Plot
    plt.figure()  
    RocCurveDisplay.from_predictions(
        y_train, 
        preds, 
        drop_intermediate=False, 
        name='Random Forest (100% Training)', 
        ax=plt.gca()
    )
    plt.title('ROC Curve (Resubstitution)')
    
    output_path_1 = os.path.join(target_dir, "AUC1_important_noRank.png")
    plt.savefig(output_path_1)
    plt.close()

    # Classification Report & Metrics
    mylist = (preds >= 0.5).astype(int)
    print("\nClassification Report (Resubstitution):")
    print(classification_report(y_train, mylist, zero_division=0))
    
    cm = confusion_matrix(y_train, mylist)
    print(f"Confusion Matrix [[TN, FP], [FN, TP]]:\n{cm}")
    if cm.size == 4:
        tn, fp, fn, tp = cm.ravel()
        specificity = tn / (tn + fp) if (tn + fp) > 0 else 0
        sensitivity = tp / (tp + fn) if (tp + fn) > 0 else 0
        print(f"Specificity: {specificity:.4f}")
        print(f"Sensitivity: {sensitivity:.4f}")
    
    accuracy = accuracy_score(y_train, mylist)
    print(f"Accuracy: {accuracy:.4f}")

    # 2nd Plot
    plt.figure()  
    plt.title('Receiver Operating Characteristic (Resubstitution)')
    plt.plot(fpr, tpr, 'b', label=f'AUC = {roc_auc:.4f}')
    plt.legend(loc='lower right')
    plt.plot([0, 1], [0, 1], 'r--')
    plt.xlim([0, 1])
    plt.ylim([0, 1])
    plt.ylabel('True Positive Rate (Sensitivity)')
    plt.xlabel('False Positive Rate (1 - Specificity)')
    
    output_path_2 = os.path.join(target_dir, "AUC2_important_noRank.png")
    plt.savefig(output_path_2)
    plt.close() 
    
    print("ROC Curve plots successfully saved as 'AUC1_important_noRank.png' and 'AUC2_important_noRank.png' in your target directory.")

# === Main Function ===
def main():
    ranked_matrix_path = r"C:\Users\User\Desktop\Soultana\Msc Bioinformatics\Διπλωματική-Msc\07_Miscellaneous\Sfikakis_Yavropoulou\RNA-seq\files\GeTMM_edgeR_log2.txt"
    importance_file_path = r"C:\Users\User\Desktop\Soultana\Msc Bioinformatics\Διπλωματική-Msc\07_Miscellaneous\Sfikakis_Yavropoulou\RNA-seq\files\Final_Table_Active_Genes_noRank.txt"
    
    active_genes = get_active_genes(importance_file_path)
    data = load_filtered_data(ranked_matrix_path, active_genes)
    labels = load_labels(ranked_matrix_path)
    
    X_train = data
    y_train = labels
    print(f"Training and evaluating model on 100% of the dataset (N = {len(y_train)} samples)...")
    
    classifier = train_classifier(X_train, y_train)
    evaluate_model(classifier, X_train, y_train)

if __name__ == "__main__":
    main()
