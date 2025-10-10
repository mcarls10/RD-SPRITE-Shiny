import sys
import os
import re
import subprocess
import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
from cooltools.lib.numutils import iterative_correction_symmetric
from matplotlib.colors import LinearSegmentedColormap


#define arguments
#--------------------------------
exp = sys.argv[1]
ncRNA_names = sys.argv[2]
RNA = sys.argv[3]

batch1_name = sys.argv[4]
batch2_name = sys.argv[5]

clamp_combine_str = sys.argv[6].lower()
if clamp_combine_str == "true":
    clamp_combine_bool = True
elif clamp_combine_str == "false":
    clamp_combine_bool = False
#--------------------------------

def rna_rna_matrix(batch, exp, labels):
    """
    labels_value: list of labels with pairwise interactions that are unique to the batch
    df_matrix_count: count matrix of pairwise interactions
    df_matrix_norm: ICE-normalized matrix of pairwise interactions
    adjusted_max_value: used for the heatmap to define the upper limit of the colorbar for the ICE-normalized matrix
    df_matrix_lognorm: log-transformed matrix (with +1 pseudocount) to minimize the range between high and low RNA levels
    log_norm_min: lower bound of log-transformed matrix for min/max scaling
    log_norm_max: upper bound of log-transformed matrix for min/max scaling
    """
    os.chdir(f'/users/ssgunase/rotations/larschan_lab/rd_sprite/make_visualizations/rna_rna_contacts/{exp}/datasets_matrix')
    matrix = pd.read_pickle(str(batch) + '_' + 'RNA_RNA_allRNA_matrix.pkl')
    df = pd.DataFrame(matrix)
    df = df.loc[labels, labels]

    labels_value = []
    for label in labels:
        if not (df[label] == 0).all(): #any vs. all
            labels_value.append(label)

    df_matrix_col = df[labels_value]
    df_matrix_row = df_matrix_col[(df_matrix_col != 0).any(axis=1)]
    df_matrix_count = df_matrix_row
    
    # count per million transformation
    # df_matrix_cpm = counts_per_million(df_matrix_count, batch, exp)
    # df_matrix_cpm = df_matrix_count
    
    df_matrix = df_matrix_count

    #ICE NORMALIZATION
    normed  = iterative_correction_symmetric(np.array(df_matrix)) 
    df_matrix_norm = pd.DataFrame(normed[0], index=df_matrix.index, columns =df_matrix.columns)
    max_value = df_matrix_norm.max().max()
    adjusted_max_value = max_value / 10
    # adjusted_max_value = max_value
    
    #LOG NORMALIZATION (1+input value)
    df_matrix_lognorm = np.log1p(df_matrix_norm)
    df_matrix_lognorm[np.isinf(df_matrix_lognorm)] = 0

    lognorm_min = df_matrix_lognorm.min().min()
    lognorm_max = df_matrix_lognorm.max().max()
        
    return labels_value, df_matrix_count, df_matrix_norm, adjusted_max_value, df_matrix_lognorm, lognorm_min, lognorm_max

def subtraction_matrix(df_1, df_2):
    df_subtraction = df_1 - df_2
    subtraction_matrix = df_subtraction.values.copy()
    subtraction_max_value = subtraction_matrix.max().max()
    subtraction_min_value = subtraction_matrix.min().min()
    intermediate_value = (subtraction_max_value + subtraction_min_value) / 2
    np.fill_diagonal(subtraction_matrix, intermediate_value)
    subtraction_matrix = np.where(subtraction_matrix == 0, intermediate_value, subtraction_matrix)
    df_subtraction = pd.DataFrame(subtraction_matrix, columns=df_1.columns, index=df_1.index)
    
    return df_subtraction, subtraction_max_value, subtraction_min_value

def final_labels(labels_value1, labels_value2, df_1, df_2):
    """
    when comparing two different batches, each batch has a unique set of RNAs that have pairwise interactions
    to make the differential matrix, both matrices must represent the same interactions
    inputs: 
    labels_value1: labels from batch1
    labels_value2: labels from batch2
    
    outputs:
    final_labels: shared labels from batches 1 and 2
    df_1: df with final_labels
    df_2: df with final_labels
    """
    final_labels = []
    if labels_value1 != labels_value2:
        intermediate_labels = [label for label in labels_value1 if label in labels_value2]
        for label1 in intermediate_labels: 
            for label2 in intermediate_labels:
                if label1 == label2:
                    final_labels.append(label1)
        if final_labels: 
            df_1 = df_1.loc[final_labels, final_labels]
            df_2 = df_2.loc[final_labels, final_labels]
    else: 
        final_labels = labels_value1
        df_1 = df_1
        df_2 = df_2
    return final_labels, df_1, df_2

#START
with open(f'/oscar/home/ssgunase/rotations/larschan_lab/rd_sprite/make_visualizations/ncRNA_names/{ncRNA_names}', "r") as file: 
    lines = file.readlines()

labels = [line.strip() for line in lines if line.strip()] #all lines 
print(labels)

batch1 = batch1_name 
labels1, count1, norm1, max_value1, lognorm1, lognorm_min1, lognorm_max1 = rna_rna_matrix(batch1, exp, labels)

if 'CLAMPRNAi_set1' in batch1_name and clamp_combine_bool == True:
    batch1_5 = batch1_name.replace('set1', 'set2')
    labels1_5, count1_5, norm1_5, max_value1_5, lognorm1_5, lognorm_min1_5, lognorm_max1_5 = rna_rna_matrix(batch1_5, exp, labels)
    
    # Keep only shared labels
    labels1 = [x for x in labels1 if x in labels1_5]
    
    norm1 = norm1.loc[labels1, labels1] #ice normalized
    norm1_5 = norm1_5.loc[labels1, labels1]
    
    lognorm1 = lognorm1.loc[labels1, labels1]
    lognorm1_5 = lognorm1_5.loc[labels1, labels1]
    
    # Average matrices/values
    norm1 = (norm1 + norm1_5) / 2
    max_value1 = (max_value1 + max_value1_5) / 2
    lognorm1 = (lognorm1 + lognorm1_5) / 2
    lognorm_min1 = (lognorm_min1 + lognorm_min1_5) / 2
    lognorm_max1 = (lognorm_max1 + lognorm_max1_5) / 2

# sub_dir = f'/users/ssgunase/rotations/larschan_lab/rd_sprite/make_visualizations/rna_rna_contacts/{exp}/figures/{RNA}/comparisons'
# subprocess.run(['mkdir', '-p', sub_dir])
# os.chdir(sub_dir)
# count1.to_csv(batch1 + '_' + RNA + '_' + 'count' + '_RNA_interaction.csv', index=True)
# norm1.to_csv(batch1 + '_' + RNA + '_' + 'ice' + '_RNA_interaction.csv', index=True)

# Batch 2
batch2 = batch2_name 
labels2, count2, norm2, max_value2, lognorm2, lognorm_min2, lognorm_max2 = rna_rna_matrix(batch2, exp, labels)

if 'CLAMPRNAi_set1' in batch2_name and clamp_combine_bool == True:
    batch2_5 = batch2_name.replace('set1', 'set2')
    labels2_5, count2_5, norm2_5, max_value2_5, lognorm2_5, lognorm_min2_5, lognorm_max2_5 = rna_rna_matrix(batch2_5, exp, labels)

    # Keep only shared labels
    labels2 = [x for x in labels2 if x in labels2_5]
    
    norm2 = norm2.loc[labels2, labels2] #ice normalized
    norm2_5 = norm2_5.loc[labels2, labels2]
    
    lognorm2 = lognorm2.loc[labels2, labels2]
    lognorm2_5 = lognorm2_5.loc[labels2, labels2]

    # Average matrices/values
    norm2 = (norm2 + norm2_5) / 2
    max_value2 = (max_value2 + max_value2_5) / 2
    lognorm2 = (lognorm2 + lognorm2_5) / 2
    lognorm_min2 = (lognorm_min2 + lognorm_min2_5) / 2
    lognorm_max2 = (lognorm_max2 + lognorm_max2_5) / 2

if 'CLAMPRNAi_set1' in batch1_name and clamp_combine_bool == True:
    batch1 = batch1.replace('_set1', '')
if 'CLAMPRNAi_set1' in batch2_name and clamp_combine_bool == True:
    batch2 = batch2.replace('_set1', '')

# os.chdir(sub_dir)
# count2.to_csv(batch2 + '_' + RNA + '_' + 'count' + '_RNA_interaction.csv', index=True)
# norm2.to_csv(batch2 + '_' + RNA + '_' + 'ice' + '_RNA_interaction.csv', index=True)

df_1 = lognorm1
df_2 = lognorm2

global_min = min(lognorm_min1, lognorm_min2)
global_max = max(lognorm_max1, lognorm_max2)

#min/max normalization
df_1 = (df_1 - global_min) / (global_max - global_min)
df_2 = (df_2 - global_min) / (global_max - global_min)

final_labels, df_1, df_2 = final_labels(labels1, labels2, df_1, df_2)

structure = batch1 + '_' + batch2 #naming convention
df_subtraction, subtraction_max_value, subtraction_min_value = subtraction_matrix(df_1, df_2)

sub_dir = f'/oscar/home/ssgunase/rotations/larschan_lab/rd_sprite/make_visualizations/rna_rna_contacts/{exp}/figures/{RNA}/{structure}'
subprocess.run(['mkdir', '-p', sub_dir])

ice_log_samples = [
    {
        "df": df_1,
        "batch": batch1,
    },
    {
        "df": df_2,
        "batch": batch2,
    }
]

ice_samples = [
    {
        "df": norm1,
        "batch": batch1,
        "max_value": max_value1,
        "batch_labels": labels1
    },
    {
        "df": norm2,
        "batch": batch2,
        "max_value": max_value2,
        "batch_labels": labels2
    }
]     

#SUBTRACTION PLOTTING
plt.figure(figsize=(10, 8)) 
sns.set(font_scale=1)
ax = sns.heatmap(df_subtraction, annot=False, xticklabels=final_labels, yticklabels=final_labels, cmap="coolwarm", vmin = subtraction_min_value, vmax = subtraction_max_value)
cbar = ax.collections[0].colorbar
cbar.set_ticks([subtraction_min_value, subtraction_max_value])
cbar.set_ticklabels([batch2, batch1])
plt.title(f"Differential RNA-RNA Interactions {batch1} vs. {batch2}")
plt.tight_layout()

os.chdir(sub_dir)
plt.savefig(structure + '-subtraction-' + RNA + '_' + 'ice+log' + '_RNA_interaction.png', dpi=300)
df_subtraction.to_csv(structure + '-subtraction-' + RNA + '_' + 'ice+log' + '_RNA_interaction.csv', index=True)

for sample in ice_log_samples: 
    df = sample["df"]
    batch = sample["batch"]

    #LOG INDIVIDUAL PLOTTING
    plt.figure(figsize=(10, 8)) 
    sns.set(font_scale=1)
    sns.heatmap(df, annot=False, xticklabels=final_labels, yticklabels=final_labels, cmap="coolwarm", cbar_kws={'label': 'Normalized Contacts'}, vmin = 0, vmax = 1)
    plt.title(f"RNA-RNA Interactions {batch}, ice+log_normalized")
    plt.tight_layout()
    
    os.chdir(sub_dir)
    plt.savefig(structure + '-' + batch + '-' + RNA + '_' + 'ice+log' + '_RNA_interaction.png', dpi=300)
    df.to_csv(structure + '-' + batch + '-' + RNA + '_' + 'ice+log' + '_RNA_interaction.csv', index=True)

for sample in ice_samples: 
    df = sample["df"]
    batch = sample["batch"]
    max_value = sample["max_value"]
    batch_label = sample["batch_labels"]

    print(batch)

    #STD INDIVIDUAL PLOTTING
    plt.figure(figsize=(10, 8)) 
    sns.set(font_scale=1)
    sns.heatmap(df, annot=False, xticklabels=batch_label, yticklabels=batch_label, cmap="coolwarm", cbar_kws={'label': 'Normalized Contacts'}, vmin = 0, vmax = max_value)
    plt.title(f"RNA-RNA Interactions {batch}, ice_normalized")
    plt.tight_layout()
    
    os.chdir(f'/users/ssgunase/rotations/larschan_lab/rd_sprite/make_visualizations/rna_rna_contacts/{exp}/figures/{RNA}')
    plt.savefig(batch + '_' + RNA + '_' + 'ice' + '_RNA_interaction.png', dpi=300)
    df.to_csv(batch + '_' + RNA + '_' + 'ice' + '_RNA_interaction.csv', index=True)