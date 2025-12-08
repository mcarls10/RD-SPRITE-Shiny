import os
import re
import time
import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
from io import BytesIO
import base64
from itertools import combinations
from cooltools.lib.numutils import iterative_correction_symmetric
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import pdist

# Directory containing cluster files
rna_dir = "./clusters"

# Map batch names to cluster file paths
batch_to_cluster = {
    "Batch 1 Male (2.5)": os.path.join(rna_dir, "EXP1_S2_2_5_clusters_RPM_RPM-DPM.txt"),
    "Batch 1 Male (5)": os.path.join(rna_dir, "EXP1_S2_5_clusters_RPM_RPM-DPM.txt"),
    "Batch 1 Female (2.5)": os.path.join(rna_dir, "EXP1_KC_2_5_clusters_RPM_RPM-DPM.txt"),
    "Batch 1 Female (5)": os.path.join(rna_dir, "EXP1_KC_5_clusters_RPM_RPM-DPM.txt"),
    "Batch 2 Male (5)": os.path.join(rna_dir, "EXP2_S2_5_clusters_RPM_RPM-DPM.txt"),
    "Batch 2 Male (10)": os.path.join(rna_dir, "EXP2_S2_10_clusters_RPM_RPM-DPM.txt"),
    "Batch 2 Female (5)": os.path.join(rna_dir, "EXP2_KC_5_clusters_RPM_RPM-DPM.txt"),
    "Batch 2 Female (10)": os.path.join(rna_dir, "EXP2_KC_10_clusters_RPM_RPM-DPM.txt")
}

########################### RNA MATRIX GENERATION ##############################

def generate_rna_rna_matrix(batch, RNA_labels):
    """
    Generate an RNA-RNA co-occurrence matrix for a given batch and list of ncRNAs.

    Parameters
    ----------
    batch : str
        Batch name (e.g., "Batch 1 Male (5)") selected by Shiny input.
    RNA_labels : list[str]
        List of ncRNA regex patterns selected in Shiny.

    Returns
    -------
    df : pandas.DataFrame
        Symmetric RNA-RNA co-occurrence matrix.
    stats : dict
        Timing and summary info useful for logging or Shiny UI.
    """

    start_time = time.time()

    if batch not in batch_to_cluster:
        raise ValueError(f"Batch '{batch}' not found in batch_to_cluster mapping.")
    input_file = batch_to_cluster[batch]

    if not os.path.exists(input_file):
        raise FileNotFoundError(f"Input file not found: {input_file}")

    # Preprocess RNA labels into regex patterns
    # Each element in compiled_patterns is either a single regex or a list of regexes
    compiled_patterns = []
    for label in RNA_labels:
        # Strip " (ALL)" if present
        clean_label = label.replace(" (ALL)", "").strip()
        if label == "U1 (ALL)":
            clean_label = "U1:"
        elif label =="U4 (ALL)":
            clean_label = "U4:"
        elif label =="U6 (ALL)":
            clean_label = "U6:"
        if ";" in clean_label:
            # Split by semicolon and compile each separately
            ###COME BACK
            #sub_labels = [re.compile(sub.strip()) for sub in clean_label.split(";")]
            sub_labels = [re.compile(re.escape(sub.strip())) for sub in clean_label.split(";")]
            #compiled_patterns.append(re.compile(re.escape(clean_label)))
            compiled_patterns.append(sub_labels)
        else:
            # compiled_patterns.append(re.compile(re.escape(clean_label)))
            compiled_patterns.append(re.compile(rf"{re.escape(clean_label)}(?=[\.:;_]|$)"))


    print(f"Prepared {len(compiled_patterns)} RNA regex patterns (some may be multi-part).")

    # Read cluster lines
    with open(input_file, "r") as f:
        lines = f.readlines()

    # Initialize matrix
    matrix = {label1: {label2: 0 for label2 in RNA_labels} for label1 in RNA_labels}

    for line in lines:
        cluster = line.strip().split("\t")[1:]  # Skip barcode
        labeled_reads = []

        for read in cluster:
            for i, pattern_entry in enumerate(compiled_patterns):
                match_found = False
                if isinstance(pattern_entry, list):
                    # Semicolon case: all patterns must match somewhere in read
                    if all(p.search(read) for p in pattern_entry):
                        match_found = True
                else:
                    if pattern_entry.search(read):
                        match_found = True

                if match_found:
                    labeled_reads.append((RNA_labels[i], read))
                    break  # stop at first matching label

        # Count unique unordered label pairs
        for (label1, read1), (label2, read2) in combinations(labeled_reads, 2):
            if read1 != read2:
                if label1 != label2:
                    matrix[label1][label2] += 1
                    matrix[label2][label1] += 1
                else:
                    matrix[label1][label2] += 1

    df = pd.DataFrame(matrix).fillna(0).astype(int)

    elapsed = time.time() - start_time
    stats = {
        "batch": batch,
        "n_labels": len(RNA_labels),
        "n_clusters": len(lines),
        "elapsed_sec": round(elapsed, 2),
    }

    print(f"{batch} completed in {elapsed:.2f} seconds with {len(RNA_labels)} RNAs.")

    return df, stats

################################# PLOTTING #####################################

def rna_rna_processing(batch_name, RNA_labels, df_matrix):
    """
    ICE and log normalization of a matrix.
    """
    ##COME BACK HERE LATER
    df_matrix = df_matrix.reindex(index=RNA_labels, columns=RNA_labels, fill_value=0)

    # KEEP all labels — do NOT drop zero rows/columns
    active_labels = RNA_labels  
    # df_matrix = df_matrix.loc[RNA_labels, RNA_labels]

    # # Remove RNAs with all-zero interactions
    # active_labels = [label for label in RNA_labels if not (df_matrix[label] == 0).all()]
    # df_matrix = df_matrix.loc[active_labels, active_labels]

    # ICE normalization
    normed = iterative_correction_symmetric(np.array(df_matrix))
    df_norm = pd.DataFrame(normed[0], index=df_matrix.index, columns=df_matrix.columns)
    max_value = df_norm.max().max() / 10

    # Log normalization
    df_log = np.log1p(df_norm)
    df_log[np.isinf(df_log)] = 0
    log_min = df_log.min().min()
    log_max = df_log.max().max()

    return active_labels, df_norm, df_log, max_value, log_min, log_max


def match_labels(df1, df2, labels1, labels2, RNA_labels):
    ### COME BACK HERE
    # labels_value1 = set(labels1)
    # labels_value2 = set(labels2)
    # # Find shared labels
    # shared_labels = list(labels_value1.union(labels_value2))
    full_labels = list(RNA_labels)
    ### final_labels = [label for label in labels if label in shared_labels]
    # df1 = df1.reindex(index=shared_labels, columns=shared_labels, fill_value=0)
    # df2 = df2.reindex(index=shared_labels, columns=shared_labels, fill_value=0)
    df1 = df1.reindex(index=full_labels, columns=full_labels, fill_value=0)
    df2 = df2.reindex(index=full_labels, columns=full_labels, fill_value=0)

    # shared_labels = sorted(set(labels1) & set(labels2))
    # df1 = df1.loc[shared_labels, shared_labels]
    # df2 = df2.loc[shared_labels, shared_labels]
    # return shared_labels, df1, df2
    return full_labels, df1, df2


def subtraction_matrix(df1, df2): 
    df_sub = df1 - df2
    max_val = df_sub.max().max()
    min_val = df_sub.min().min()
    mid_val = (max_val + min_val) / 2

    #np.fill_diagonal(df_sub.values, mid_val)
    #df_sub = df_sub.replace(0, mid_val)
    return df_sub, min_val, max_val


def plot_heatmap(df, title, vmin=None, vmax=None,
                 xticklabels=None, yticklabels=None, colorbar_label=None, cmap="coolwarm", center_zero=False, sub_label_1=None, sub_label_2=None):
    #hierarchical clustering
    if df.shape[0] > 1 and df.shape[1] > 1:
        
        epsilon = 1e-6
        df_scaled = 1/(df + epsilon)

        # Compute linkage for rows and columns
        row_linkage = linkage(pdist(df_scaled.values), method='average', metric='euclidean')
        col_linkage = linkage(pdist(df_scaled.values.T), method='average', metric='euclidean')

        # Get leaf ordering
        row_order = leaves_list(row_linkage)
        col_order = leaves_list(col_linkage)

        # Reorder dataframe
        df = df.iloc[row_order, col_order]

        # Update tick labels to reflect new order if they were provided
        if xticklabels is not None:
            xticklabels = [df.columns[i] for i in range(len(df.columns))]
        if yticklabels is not None:
            yticklabels = [df.index[i] for i in range(len(df.index))]
    
    plt.figure(figsize=(10, 8))
    sns.set(font_scale=1)
    ax = sns.heatmap(
        df,
        cmap=cmap,
        xticklabels=xticklabels,
        yticklabels=yticklabels,
        annot=False,
        vmin=vmin,
        vmax=vmax,
        center=0 if center_zero else None,
        cbar_kws={'label': colorbar_label} if colorbar_label else None,
    )
    cbar = ax.collections[0].colorbar
    if sub_label_1 is not None and sub_label_2 is not None:
        cbar.set_ticklabels([sub_label_2, sub_label_1])
        cbar.set_ticks([vmin, vmax])

    plt.title(title, fontsize=16, weight="bold", pad=20)
    plt.tight_layout()

    # Save figure to memory instead of disk
    buf = BytesIO()
    plt.savefig(buf, format="png", dpi=300)
    plt.close()
    buf.seek(0)

    # Return raw bytes (or base64 string if preferred)
    img_bytes = buf.read()
    img_b64 = base64.b64encode(img_bytes).decode("utf-8")
    return img_b64


def run_rna_rna_plotting(RNA_labels, batch1, batch2=None):
    #restricting order so colormap is always red female and blue male
    if "Female" in batch1 and "Male" in batch2:
        batch1, batch2 = batch2,  batch1
    df1, stats1 = generate_rna_rna_matrix(batch1, RNA_labels)
    labels1, norm1, log1, max1, min1, max1_log = rna_rna_processing(batch1, RNA_labels, df1)
    if "Male" in batch1:
        cmap1="Blues"
    else:
        cmap1="Reds"
    img1_b64 = plot_heatmap(
        norm1,
        title=f"RNA-RNA Interactions {batch1}",
        vmin=0,
        vmax=max1,
        xticklabels=labels1,
        yticklabels=labels1,
        cmap=cmap1
    )

    result = {
        "batch1_matrix": log1,
        "batch1_img": img1_b64,
    }

    if batch2:
        df2, stats2 = generate_rna_rna_matrix(batch2, RNA_labels)
        labels2, norm2, log2, max2, min2, max2_log = rna_rna_processing(batch2, RNA_labels, df2)
        if "Male" in batch2:
            cmap2="Blues"
        else:
            cmap2="Reds"

        shared_labels, log1, log2 = match_labels(log1, log2, labels1, labels2, RNA_labels)
        global_min = min(min1, min2)
        global_max = max(max1_log, max2_log)

        log1 = (log1 - global_min) / (global_max - global_min)
        log2 = (log2 - global_min) / (global_max - global_min)

        df_sub, sub_min, sub_max = subtraction_matrix(log1, log2)
        
        img2_b64 = plot_heatmap(
            norm2,
            title=f"RNA-RNA Interactions {batch2}",
            vmin=0,
            vmax=max2,
            xticklabels=labels2,
            yticklabels=labels2,
            cmap=cmap2
        )

        if "Female" in batch1 and "Male" in batch2:
            cmap_sub="RdBu"
        elif "Male" in batch1 and "Female" in batch2:
            cmap_sub="RdBu"
        else: 
            cmap_sub="PRGn"

        img_sub_b64 = plot_heatmap(
            df_sub,
            title=f"Differential RNA-RNA Interactions: {batch1} vs {batch2}",
            vmin=-1,
            vmax=1,
            xticklabels=shared_labels,
            yticklabels=shared_labels,
            cmap=cmap_sub,
            center_zero=True,
            sub_label_1=batch1,
            sub_label_2=batch2
        )

        result.update({
            "batch2_matrix": log2,
            "batch2_img": img2_b64,
            "subtraction_matrix": df_sub,
            "subtraction_img": img_sub_b64,
        })

    return result



def main(RNA_labels, batches):
    if not isinstance(batches, list) or len(batches) == 0:
        raise ValueError("batches must be a list of 1 or 2 batch names.")
    if len(batches) > 2:
        raise ValueError("Only 1 or 2 batches supported.")

    batch1 = batches[0]
    batch2 = batches[1] if len(batches) == 2 else None

    result = run_rna_rna_plotting(RNA_labels, batch1, batch2)
    return result
