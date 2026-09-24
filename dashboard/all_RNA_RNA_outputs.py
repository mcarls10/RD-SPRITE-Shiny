import os
import re
import time
import pandas as pd
import numpy as np
import seaborn as sns
from matplotlib.figure import Figure
from io import BytesIO
import base64
from itertools import combinations
from collections import defaultdict
from cooltools.lib.numutils import iterative_correction_symmetric
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import pdist
from skmisc.loess import loess

# Directory containing cluster files
rna_dir = "./clusters"

# Map batch names to cluster file paths
batch_to_cluster = {
    "Batch 1 Male (2.5)": os.path.join(rna_dir, "EXP1_S2_2_5_clusters_RPM_RPM-DPM.txt"),
    "Batch 1 Male (5)": os.path.join(rna_dir, "EXP1_S2_5_clusters_RPM_RPM-DPM.txt"),
    "Batch 1 Male (ALL)": os.path.join(rna_dir, "EXP1_S2_ALL_clusters_RPM_RPM-DPM.txt"),
    "Batch 1 Female (2.5)": os.path.join(rna_dir, "EXP1_KC_2_5_clusters_RPM_RPM-DPM.txt"),
    "Batch 1 Female (5)": os.path.join(rna_dir, "EXP1_KC_5_clusters_RPM_RPM-DPM.txt"),
    "Batch 1 Female (ALL)": os.path.join(rna_dir, "EXP1_KC_ALL_clusters_RPM_RPM-DPM.txt"),
    "Batch 2 Male (5)": os.path.join(rna_dir, "EXP2_S2_5_clusters_RPM_RPM-DPM.txt"),
    "Batch 2 Male (10)": os.path.join(rna_dir, "EXP2_S2_10_clusters_RPM_RPM-DPM.txt"),
    "Batch 2 Male (ALL)": os.path.join(rna_dir, "EXP2_S2_ALL_clusters_RPM_RPM-DPM.txt"),
    "Batch 2 Female (5)": os.path.join(rna_dir, "EXP2_KC_5_clusters_RPM_RPM-DPM.txt"),
    "Batch 2 Female (10)": os.path.join(rna_dir, "EXP2_KC_10_clusters_RPM_RPM-DPM.txt"),
    "Batch 2 Female (ALL)": os.path.join(rna_dir, "EXP2_KC_ALL_clusters_RPM_RPM-DPM.txt")
}

def batch_sex(batch):
    """Return 'Female' or 'Male' for a batch name like 'Batch 1 Female (5)'."""
    return "Female" if "Female" in batch else "Male"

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
            sub_labels = [re.compile(re.escape(sub.strip())) for sub in clean_label.split(";")]
            compiled_patterns.append(sub_labels)
        else:
            compiled_patterns.append(re.compile(rf"{re.escape(clean_label)}(?=[\.:;_]|$)"))


    print(f"Prepared {len(compiled_patterns)} RNA regex patterns (some may be multi-part).")

    # Read cluster lines
    with open(input_file, "r") as f:
        lines = f.readlines()

    # Initialize matrix
    matrix = {label1: {label2: 0 for label2 in RNA_labels} for label1 in RNA_labels}
    abundance = defaultdict(int)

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

        for label, read in labeled_reads:
            abundance[label] += 1

        # Count unique unordered label pairs
        for (label1, read1), (label2, read2) in combinations(labeled_reads, 2):
            if read1 != read2:
                if label1 != label2:
                    matrix[label1][label2] += 1
                    matrix[label2][label1] += 1
                else:
                    matrix[label1][label2] += 1

    # for label in RNA_labels:
    #     matrix[label][label] = 0

    df = pd.DataFrame(matrix).fillna(0).astype(int)
    abundance_df = pd.DataFrame.from_dict(abundance, orient='index')
    print(abundance_df)

    elapsed = time.time() - start_time
    stats = {
        "batch": batch,
        "n_labels": len(RNA_labels),
        "n_clusters": len(lines),
        "elapsed_sec": round(elapsed, 2),
    }

    print(f"{batch} completed in {elapsed:.2f} seconds with {len(RNA_labels)} RNAs.")

    return df, abundance_df, stats

def filter_for_abundance(df, abundance_df, min_abundance):
    mask = abundance_df[0] >= min_abundance
    filtered_abundance_df = abundance_df.loc[mask]
    valid_labels = filtered_abundance_df.index

    count_matrix = df.loc[
        df.index.intersection(valid_labels),
        df.columns.intersection(valid_labels)
    ]

    return count_matrix, valid_labels

################################# PLOTTING #####################################

def rna_rna_processing(batch_name, RNA_labels, df_matrix, abundance_df, min_abundance):
    """
    ICE and log normalization of a matrix.
    """
    df_matrix = df_matrix.reindex(index=RNA_labels, columns=RNA_labels, fill_value=0)
    df_matrix, valid_labels = filter_for_abundance(df_matrix, abundance_df, min_abundance)

    # KEEP all labels — do NOT drop zero rows/columns
    active_labels = list(valid_labels)
    df_matrix = df_matrix.loc[active_labels, active_labels]
    if df_matrix.shape[0] == 0:
        raise ValueError(f"No RNAs passed abundance filter in {batch_name}")

    # ICE normalization
    normed = iterative_correction_symmetric(np.array(df_matrix))
    df_norm = pd.DataFrame(normed[0], index=df_matrix.index, columns=df_matrix.columns)
    max_value = df_norm.max().max() 

    # Log normalization
    df_log = np.log1p(df_norm)
    df_log[np.isinf(df_log)] = 0
    log_min = df_log.min().min()
    log_max = df_log.max().max()

    return active_labels, df_norm, df_log, max_value, log_min, log_max


def match_labels(df1, df2, labels1, labels2):
    
    shared_labels = sorted(set(labels1) & set(labels2))

    df1 = df1.loc[shared_labels, shared_labels]
    df2 = df2.loc[shared_labels, shared_labels]

    return shared_labels, df1, df2


############################ DIFFERENTIAL ANALYSIS #############################

FC_THRESHOLD = 2  # fold enrichment between batches that gets a numeric label
PSEUDOCOUNT = 1   # prevents log(0)


def matrix_to_long(matrix, count_colname):
    """Convert wide RNA-RNA matrix to long format, upper triangle only, nonzero pairs."""
    long_df = matrix.stack().reset_index()
    long_df.columns = ["rna1", "rna2", count_colname]
    long_df = long_df[long_df["rna1"] <= long_df["rna2"]]
    long_df = long_df[long_df[count_colname] > 0]
    return long_df.reset_index(drop=True)


def differential_matrix(df1, df2):
    """
    LOESS-normalized log2 fold change (batch1 / batch2) for each RNA pair.

    df1 and df2 are ICE-normalized matrices over the same labels. Pairs seen in
    only one batch are not computed: they are pinned 1 beyond the observed
    range and flagged in the returned `imputed` matrix (+1 only in batch 1,
    -1 only in batch 2, 0 otherwise). `loess_fitted` is False
    when there were too few shared pairs and median-centered log2 fold change
    was used instead.
    """
    labels = list(df1.index)

    # Self-pairs are excluded from the differential
    diagonal = np.eye(len(labels), dtype=bool)
    df1 = df1.mask(diagonal, 0)
    df2 = df2.mask(diagonal, 0)

    df = pd.merge(
        matrix_to_long(df1, "count_cond1"),
        matrix_to_long(df2, "count_cond2"),
        on=["rna1", "rna2"], how="outer"
    ).fillna(0)

    both = (df["count_cond1"] > 0) & (df["count_cond2"] > 0)
    only_cond1 = (df["count_cond1"] > 0) & (df["count_cond2"] == 0)
    only_cond2 = (df["count_cond1"] == 0) & (df["count_cond2"] > 0)
    print(f"RNA pairs: {both.sum()} in both, {only_cond1.sum()} only in batch 1, "
          f"{only_cond2.sum()} only in batch 2")

    # M = log2 fold change, A = average signal; normalize only on shared pairs
    c1 = df.loc[both, "count_cond1"] + PSEUDOCOUNT
    c2 = df.loc[both, "count_cond2"] + PSEUDOCOUNT
    M = np.log2(c1 / c2)
    A = 0.5 * np.log2(c1 * c2)

    try:
        fit = loess(A.values, M.values)
        fit.fit()
        M_normalized = M - fit.outputs.fitted_values
        loess_fitted = True
    except Exception as e:  # too few shared pairs to fit a curve
        print(f"LOESS normalization skipped ({e!r}); using median-centered log2 fold change.")
        M_normalized = M - M.median() if both.any() else M
        loess_fitted = False

    m_max = M_normalized.max() if both.any() else 0
    m_min = M_normalized.min() if both.any() else 0
    df.loc[both, "M_normalized"] = M_normalized
    df.loc[only_cond1, "M_normalized"] = m_max + 1
    df.loc[only_cond2, "M_normalized"] = m_min - 1

    # Pivot to a symmetric wide matrix; pairs absent from both batches are 0
    fc = df.pivot(index="rna1", columns="rna2", values="M_normalized")
    fc = fc.combine_first(fc.T).reindex(index=labels, columns=labels).fillna(0)
    fc = fc.rename_axis(index=None, columns=None)

    # +1 = pair only in batch 1, -1 = only in batch 2, 0 = computed
    imputed = pd.DataFrame(0, index=labels, columns=labels)
    for side, mask in ((1, only_cond1), (-1, only_cond2)):
        for rna1, rna2 in df.loc[mask, ["rna1", "rna2"]].itertuples(index=False):
            imputed.loc[rna1, rna2] = imputed.loc[rna2, rna1] = side

    return fc, imputed, loess_fitted


def plot_differential_heatmap(fc, imputed, title, batch1, batch2, cmap="RdBu"):
    """
    Heatmap of log2 fold change. Cells beyond +/-log2(FC_THRESHOLD) show their
    value; pairs present in only one batch show an asterisk and the darkest
    color at that batch's end of the scale.
    """
    log_fc_threshold = np.log2(FC_THRESHOLD)
    abs_max = np.abs(fc.values).max() or 1.0

    vals = fc.values
    annot = np.where(
        imputed.values != 0, "*",
        np.where(np.abs(vals) >= log_fc_threshold, np.char.mod("%.2f", vals), "")
    )
    colored = fc.where(imputed == 0, imputed * abs_max)

    fig = Figure(figsize=(10, 10))
    sns.set(font_scale=1)
    ax = sns.heatmap(
        colored,
        ax=fig.subplots(),
        cmap=cmap,
        center=0,
        vmin=-abs_max,
        vmax=abs_max,
        xticklabels=fc.columns,
        yticklabels=fc.index,
        annot=annot,
        fmt="",
        annot_kws={"size": 8},
        linewidths=0.5,
        linecolor="white",
        square=True,
        cbar_kws={"orientation": "horizontal", "shrink": 0.6, "label": "log2 fold change"},
    )
    ax.tick_params(axis="x", rotation=90)
    ax.tick_params(axis="y", rotation=0)

    # Enlarge asterisks marking pairs present in only one batch, shrinking to fit many RNAs
    star_size = min(24, max(8, 250 / len(fc)))
    for text in ax.texts:
        if text.get_text() == "*":
            text.set_fontsize(star_size)
            text.set_fontweight("bold")

    cbar = ax.collections[0].colorbar
    cbar.set_ticks([-abs_max, abs_max])
    cbar.set_ticklabels([batch2, batch1])

    ax.set_title(title, fontsize=16, weight="bold", pad=20)
    fig.tight_layout()

    buf = BytesIO()
    fig.savefig(buf, format="png", dpi=300)
    buf.seek(0)
    return base64.b64encode(buf.read()).decode("utf-8")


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
    
    # Figure objects (not pyplot) so concurrent sessions can plot from threads
    fig = Figure(figsize=(10, 8))
    sns.set(font_scale=1)
    ax = sns.heatmap(
        df,
        ax=fig.subplots(),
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

    ax.set_title(title, fontsize=16, weight="bold", pad=20)
    fig.tight_layout()

    # Save figure to memory instead of disk
    buf = BytesIO()
    fig.savefig(buf, format="png", dpi=300)
    buf.seek(0)

    # Return raw bytes (or base64 string if preferred)
    img_bytes = buf.read()
    img_b64 = base64.b64encode(img_bytes).decode("utf-8")
    return img_b64

def run_rna_rna_plotting(RNA_labels, batch1, batch2=None, min_abundance=5, progress=None):
    """
    `progress`, if given, is called as progress(fraction_done, message) at the
    start of each stage.
    """
    n_steps = 5 if batch2 else 2
    def report(step, message):
        if progress is not None:
            progress(step / n_steps, message)

    #restricting order so colormap is always red female and blue male
    if batch2 and batch_sex(batch1) == "Female" and batch_sex(batch2) == "Male":
        batch1, batch2 = batch2, batch1
    report(0, f"Counting RNA pairs in {batch1}")
    df1, abundance1, stats1 = generate_rna_rna_matrix(batch1, RNA_labels)
    labels1, norm1, log1, max1, min1, max1_log = rna_rna_processing(batch1, RNA_labels, df1, abundance1, min_abundance)
    cmap1 = "Blues" if batch_sex(batch1) == "Male" else "Reds"
    report(1, f"Drawing heatmap for {batch1}")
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
        report(2, f"Counting RNA pairs in {batch2}")
        df2, abundance2, stats2 = generate_rna_rna_matrix(batch2, RNA_labels)
        labels2, norm2, log2, max2, min2, max2_log = rna_rna_processing(batch2, RNA_labels, df2, abundance2, min_abundance)
        cmap2 = "Blues" if batch_sex(batch2) == "Male" else "Reds"

        report(3, "Computing differential interactions (LOESS)")
        shared_labels, shared1, shared2 = match_labels(norm1, norm2, labels1, labels2)
        df_sub, imputed, loess_fitted = differential_matrix(shared1, shared2)

        report(4, "Drawing heatmap and differential matrix")
        img2_b64 = plot_heatmap(
            norm2,
            title=f"RNA-RNA Interactions {batch2}",
            vmin=0,
            vmax=max2,
            xticklabels=labels2,
            yticklabels=labels2,
            cmap=cmap2
        )

        cmap_sub = "RdBu" if batch_sex(batch1) != batch_sex(batch2) else "PRGn"

        img_sub_b64 = plot_differential_heatmap(
            df_sub,
            imputed,
            title=f"Differential RNA-RNA Interactions: {batch1} vs {batch2}",
            batch1=batch1,
            batch2=batch2,
            cmap=cmap_sub,
        )

        result.update({
            "batch2_matrix": log2,
            "batch2_img": img2_b64,
            "subtraction_matrix": df_sub,
            "subtraction_img": img_sub_b64,
            "loess_fitted": loess_fitted,
        })

    return result



def main(RNA_labels, batches, min_abundance=5, progress=None):
    if not isinstance(batches, list) or len(batches) == 0:
        raise ValueError("batches must be a list of 1 or 2 batch names.")
    if len(batches) > 2:
        raise ValueError("Only 1 or 2 batches supported.")

    batch1 = batches[0]
    batch2 = batches[1] if len(batches) == 2 else None

    result = run_rna_rna_plotting(RNA_labels, batch1, batch2, min_abundance=min_abundance, progress=progress)
    return result
