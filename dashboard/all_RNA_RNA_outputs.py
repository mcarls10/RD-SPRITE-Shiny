import os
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
from scipy.cluster.hierarchy import linkage, leaves_list, optimal_leaf_ordering
from scipy.spatial.distance import pdist
from skmisc.loess import loess
from clusters.extract_RNAs_v2 import RPM_READ, annotation_names, label_matches_read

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

    # Selected labels for each read annotation, computed once per distinct annotation.
    # Labels match whole feature names (the rules the v2 lists are built with), and a
    # read annotated to several features (e.g. a snoRNA in its host gene) counts for
    # every selected label it matches.
    labels_for_annotation = {}

    def labels_for(annotation):
        if annotation not in labels_for_annotation:
            names = annotation_names(annotation)
            labels_for_annotation[annotation] = [
                label for label in RNA_labels if names and label_matches_read(label, names)
            ]
        return labels_for_annotation[annotation]

    # Initialize matrix
    matrix = {label1: {label2: 0 for label2 in RNA_labels} for label1 in RNA_labels}
    abundance = defaultdict(int)
    n_clusters = 0

    # Stream the cluster file line by line rather than loading it all into memory
    with open(input_file, "r") as f:
        for line in f:
            n_clusters += 1
            cluster = line.strip().split("\t")[1:]  # Skip barcode
            labeled_reads = []

            for read in cluster:
                match = RPM_READ.match(read)
                if not match:
                    continue  # DNA (DPM) reads are not RNAs
                for label in labels_for(match.group(1)):
                    labeled_reads.append((label, read))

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

    elapsed = time.time() - start_time
    stats = {
        "batch": batch,
        "n_labels": len(RNA_labels),
        "n_clusters": n_clusters,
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

    # ICE normalization, with self-pairs zeroed beforehand as in the make_matrix
    # notebook. Counts must be float: ICE divides in place, so an integer array is
    # truncated at every iteration and most cells end up 0.
    counts = df_matrix.astype(float).mask(np.eye(len(df_matrix), dtype=bool), 0.0)
    normed = iterative_correction_symmetric(counts.to_numpy())
    df_norm = pd.DataFrame(normed[0], index=df_matrix.index, columns=df_matrix.columns)
    max_value = df_norm.max().max()

    # The individual heatmap and the differential use the same zero-diagonal matrix
    df_norm_diff = df_norm

    # Log normalization
    df_log = np.log1p(df_norm)
    df_log[np.isinf(df_log)] = 0
    log_min = df_log.min().min()
    log_max = df_log.max().max()

    return active_labels, df_norm, df_log, max_value, log_min, log_max, df_norm_diff


def match_labels(df1, df2, labels1, labels2):
    
    shared_labels = sorted(set(labels1) & set(labels2))

    df1 = df1.loc[shared_labels, shared_labels]
    df2 = df2.loc[shared_labels, shared_labels]

    return shared_labels, df1, df2


############################ DIFFERENTIAL ANALYSIS #############################

MIN_ABUNDANCE = 5  # RNAs with fewer reads than this in a sample are left out of its matrix
FC_THRESHOLD = 2  # fold enrichment between batches that gets a numeric label
MIN_LOESS_PAIRS = 20       # fewer shared pairs than this falls back to median-centering (as in the notebook)
MIN_LOESS_DISTINCT_A = 4   # LOESS also needs this many distinct average-signal values
MIN_ONE_SIDED = 1.0  # one-batch pairs below this ICE value are too weak to mark (as in the notebook)
DOT_SIZE = 0.2  # diameter of the dot marking one-batch pairs, as a fraction of the cell width
DOT_COLOR_INSET = 0.1  # how far in from each end of the colormap (0-0.5) the dot colors are taken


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
    only one batch are not computed: those with at least MIN_ONE_SIDED in that
    batch are pinned 1 beyond the observed range and flagged in the returned
    `imputed` matrix (+1 only in batch 1, -1 only in batch 2, 0 otherwise);
    weaker ones are left at 0, like pairs seen in neither batch. `loess_fitted`
    is False when there were too few shared pairs and median-centered log2 fold
    change was used instead.
    """
    labels = list(df1.index)

    # Self-pairs are excluded from the differential
    diagonal = np.eye(len(labels), dtype=bool)
    df1 = df1.mask(diagonal, 0) # individual matrices set to 0 before normalization so they don't mess with ICE
    df2 = df2.mask(diagonal, 0)

    df = pd.merge(
        matrix_to_long(df1, "count_cond1"),
        matrix_to_long(df2, "count_cond2"),
        on=["rna1", "rna2"], how="outer"
    ).fillna(0)

    both = (df["count_cond1"] > 0) & (df["count_cond2"] > 0)
    # One-batch pairs are only marked when the signal there is substantial
    only_cond1 = (df["count_cond1"] >= MIN_ONE_SIDED) & (df["count_cond2"] == 0)
    only_cond2 = (df["count_cond1"] == 0) & (df["count_cond2"] >= MIN_ONE_SIDED)
    weak = ((df["count_cond1"] == 0) | (df["count_cond2"] == 0)) & ~only_cond1 & ~only_cond2
    print(f"RNA pairs: {both.sum()} in both, {only_cond1.sum()} only in batch 1, "
          f"{only_cond2.sum()} only in batch 2, {weak.sum()} one-batch pairs too weak to mark")

    # M = log2 fold change, A = average signal; normalize only on shared pairs.
    # No pseudocount: shared pairs are nonzero in both batches, and adding one would
    # shrink fold changes (this matches the differential notebook)
    c1 = df.loc[both, "count_cond1"]
    c2 = df.loc[both, "count_cond2"]
    M = np.log2(c1 / c2)
    A = 0.5 * np.log2(c1 * c2)

    # skmisc's loess segfaults (killing the server) rather than raising on too few
    # points, so check the size first instead of relying on the except below
    enough_pairs = len(A) >= MIN_LOESS_PAIRS and A.nunique() >= MIN_LOESS_DISTINCT_A
    try:
        if not enough_pairs:
            raise ValueError(f"only {len(A)} shared pairs ({A.nunique()} distinct signal values)")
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


def differential_cluster_order(fc, imputed):
    """
    RNA order from hierarchically clustering the differential: average linkage on
    correlation between RNAs' fold-change profiles, with optimal leaf ordering so
    similar RNAs sit next to each other. One-batch placeholder values are not fold
    changes, so they count as 0 here.
    """
    labels = list(fc.index)
    if len(labels) < 3:
        return labels
    profiles = fc.mask(imputed != 0, 0.0).to_numpy()
    distances = pdist(profiles, metric="correlation")
    # Correlation is undefined for an RNA with no fold changes; treat it as unrelated
    finite = distances[np.isfinite(distances)]
    distances = np.nan_to_num(distances, nan=finite.max() if finite.size else 1.0)
    tree = optimal_leaf_ordering(linkage(distances, method="average"), distances)
    return [labels[i] for i in leaves_list(tree)]


def plot_differential_heatmap(fc, imputed, title, batch1, batch2, cmap="RdBu"):
    """
    Heatmap of log2 fold change. Cells beyond +/-log2(FC_THRESHOLD) show their
    value; pairs present in only one batch get the scale's neutral middle color
    with a dot in a color near that batch's end of the scale.
    """
    log_fc_threshold = np.log2(FC_THRESHOLD)

    vals = fc.values
    one_batch = imputed.values != 0
    # Symmetric scale set by measured fold changes only; one-batch pairs hold
    # placeholder values (drawn as dots) that would otherwise stretch the scale
    measured = np.abs(vals[~one_batch])
    abs_max = (measured.max() if measured.size else 0) or 1.0
    annot = np.where(
        ~one_batch & (np.abs(vals) >= log_fc_threshold), np.char.mod("%.2f", vals), ""
    )

    # Constrained layout gives the colorbar its own row below the x-axis labels, so
    # they never overlap however long the RNA names are; the colorbar sits in the
    # middle 60% of the width
    fig = Figure(figsize=(10, 10), layout="constrained")
    grid = fig.add_gridspec(2, 3, height_ratios=[20, 1], width_ratios=[0.2, 0.6, 0.2])
    sns.set(font_scale=1)
    ax = sns.heatmap(
        fc,
        ax=fig.add_subplot(grid[0, :]),
        cbar_ax=fig.add_subplot(grid[1, 1]),
        mask=one_batch,  # masked cells are not drawn, so the axes background shows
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
        cbar_kws={"orientation": "horizontal", "label": "log2 fold change"},
    )
    # The scale is symmetric around 0, so the colormap midpoint is the neutral color
    colormap = ax.collections[0].cmap
    ax.set_facecolor(colormap(0.5))
    ax.grid(False)  # seaborn's style grid would otherwise show through the masked cells
    ax.tick_params(axis="x", rotation=90)
    ax.tick_params(axis="y", rotation=0)

    cbar = ax.collections[0].colorbar
    cbar.set_ticks([-abs_max, abs_max])
    cbar.set_ticklabels([batch2, batch1])

    ax.set_title(title, fontsize=16, weight="bold", pad=20)
    fig.draw_without_rendering()  # run the layout now so the axes size measured below is final

    # Dot in each one-batch cell, colored just inside that batch's end of the scale
    # (+1 = batch 1 = top of the colormap). Sized as a fraction of the cell width.
    rows, cols = np.nonzero(one_batch)
    if len(rows):
        dot_colors = [colormap(1 - DOT_COLOR_INSET) if imputed.values[r, c] > 0
                      else colormap(DOT_COLOR_INSET)
                      for r, c in zip(rows, cols)]
        ax.apply_aspect()  # shrink the axes to its final square shape before measuring
        cell_pt = ax.get_window_extent().width / len(fc) * 72 / fig.dpi
        xlim, ylim = ax.get_xlim(), ax.get_ylim()
        ax.scatter(cols + 0.5, rows + 0.5, s=(DOT_SIZE * cell_pt) ** 2,
                   c=dot_colors, linewidths=0, zorder=3)
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)

    buf = BytesIO()
    fig.savefig(buf, format="png", dpi=300)
    buf.seek(0)
    return base64.b64encode(buf.read()).decode("utf-8")


def plot_heatmap(df, title, vmin=None, vmax=None,
                 xticklabels=None, yticklabels=None, colorbar_label=None, cmap="coolwarm", center_zero=False, sub_label_1=None, sub_label_2=None,
                 order=None):
    # A given order (e.g. the differential's) is used as is; otherwise rows and
    # columns are ordered by hierarchical clustering
    if order is not None:
        df = df.loc[order, order]
        if xticklabels is not None:
            xticklabels = list(df.columns)
        if yticklabels is not None:
            yticklabels = list(df.index)
    elif df.shape[0] > 1 and df.shape[1] > 1:
        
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

def run_rna_rna_plotting(RNA_labels, batch1, batch2=None, min_abundance=MIN_ABUNDANCE, progress=None):
    """
    `progress`, if given, is called as progress(fraction_done, message) at the
    start of each stage.
    """
    n_steps = 5 if batch2 else 2
    def report(step, message):
        if progress is not None:
            progress(step / n_steps, message)

    # The differential is always male vs female; male goes first so it gets the
    # blue end of the red-blue scale
    if batch2:
        if batch_sex(batch1) == batch_sex(batch2):
            raise ValueError("The differential compares a male and a female sample.")
        if batch_sex(batch1) == "Female":
            batch1, batch2 = batch2, batch1
    report(0, f"Counting RNA pairs in {batch1}")
    df1, abundance1, stats1 = generate_rna_rna_matrix(batch1, RNA_labels)
    labels1, norm1, log1, max1, min1, max1_log, diff_norm1 = rna_rna_processing(batch1, RNA_labels, df1, abundance1, min_abundance)
    cmap1 = "Blues" if batch_sex(batch1) == "Male" else "Reds"

    def draw_heatmap(norm, batch, vmax, labels, cmap, order=None):
        return plot_heatmap(
            norm,
            title=f"RNA-RNA Interactions {batch}",
            vmin=0,
            vmax=vmax,
            xticklabels=labels,
            yticklabels=labels,
            cmap=cmap,
            order=order,
        )

    result = {
        "batch1": batch1,
        "batch1_matrix": log1,
    }

    if not batch2:
        # Single batch: no differential to take an order from, so cluster
        report(1, f"Drawing heatmap for {batch1}")
        result["batch1_img"] = draw_heatmap(norm1, batch1, max1, labels1, cmap1)

    if batch2:
        report(1, f"Counting RNA pairs in {batch2}")
        df2, abundance2, stats2 = generate_rna_rna_matrix(batch2, RNA_labels)
        labels2, norm2, log2, max2, min2, max2_log, diff_norm2 = rna_rna_processing(batch2, RNA_labels, df2, abundance2, min_abundance)
        cmap2 = "Blues" if batch_sex(batch2) == "Male" else "Reds"

        report(2, "Computing differential interactions (LOESS)")
        shared_labels, shared1, shared2 = match_labels(diff_norm1, diff_norm2, labels1, labels2)
        df_sub, imputed, loess_fitted = differential_matrix(shared1, shared2)

        # Cluster the differential, and give the individual heatmaps the same order so
        # each shared RNA sits in the same place in all three plots; RNAs in only one
        # batch go at the end
        cluster_order = differential_cluster_order(df_sub, imputed)
        df_sub = df_sub.loc[cluster_order, cluster_order]
        imputed = imputed.loc[cluster_order, cluster_order]

        def differential_order(labels):
            shared = set(cluster_order)
            return cluster_order + sorted(label for label in labels if label not in shared)

        report(3, "Drawing individual heatmaps")
        result["batch1_img"] = draw_heatmap(norm1, batch1, max1, labels1, cmap1, differential_order(labels1))
        img2_b64 = draw_heatmap(norm2, batch2, max2, labels2, cmap2, differential_order(labels2))

        report(4, "Drawing differential matrix")
        img_sub_b64 = plot_differential_heatmap(
            df_sub,
            imputed,
            title=f"Differential RNA-RNA Interactions: {batch1} vs {batch2}",
            batch1=batch1,
            batch2=batch2,
        )

        result.update({
            "batch2": batch2,
            "batch2_matrix": log2,
            "batch2_img": img2_b64,
            "subtraction_matrix": df_sub,
            "subtraction_img": img_sub_b64,
            "loess_fitted": loess_fitted,
        })

    return result



def main(RNA_labels, batches, min_abundance=MIN_ABUNDANCE, progress=None):
    if not isinstance(batches, list) or len(batches) == 0:
        raise ValueError("batches must be a list of 1 or 2 batch names.")
    if len(batches) > 2:
        raise ValueError("Only 1 or 2 batches supported.")

    batch1 = batches[0]
    batch2 = batches[1] if len(batches) == 2 else None

    result = run_rna_rna_plotting(RNA_labels, batch1, batch2, min_abundance=min_abundance, progress=progress)
    return result
