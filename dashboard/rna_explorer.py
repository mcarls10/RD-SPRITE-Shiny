import os
from collections import Counter

from clusters.extract_RNAs_v2 import (
    RPM_READ, annotation_names, is_repeat_family, label_matches_name,
)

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

def run_rna_interaction(batch, rna_of_interest, top_n=50, progress=None):
    """
    Count, across clusters containing the selected RNA, how often each other
    (non-rRNA) RNA appears. Reads are named with the same rules as the v2 RNA
    lists: a read annotated to several features counts for each, and RepeatMasker
    families are left out. A partner on the same read as the selected RNA (e.g. a
    snoRNA's host gene) only counts if another read in the cluster carries it,
    as same-read pairs are not counted on the RNA-RNA tab either.
    `progress`, if given, is called as progress(fraction_done, message) while the
    cluster file is scanned.
    """

    if batch not in batch_to_cluster:
        raise ValueError(f"Batch '{batch}' not found in batch_to_cluster mapping.")
    input_file = batch_to_cluster[batch]

    if not os.path.exists(input_file):
        raise FileNotFoundError(f"Input file not found: {input_file}")

    def is_interest(name):
        return label_matches_name(rna_of_interest, name)

    interactions = Counter()

    file_size = os.path.getsize(input_file) or 1
    chars_read = 0
    message = f"Scanning clusters in {batch} for {rna_of_interest}"
    if progress is not None:
        progress(0, message)

    with open(input_file, 'r') as f:
        for line_number, line in enumerate(f, 1):
            chars_read += len(line)
            if progress is not None and line_number % 20000 == 0:
                progress(min(chars_read / file_size, 0.99), message)

            # Feature names on each RNA read (a read is identified by its text, as on
            # the RNA-RNA tab)
            read_names = {}
            for token in line.strip().split('\t')[1:]:
                match = RPM_READ.match(token)
                if match:
                    names = {n for n in annotation_names(match.group(1)) if not is_repeat_family(n)}
                    if names:
                        read_names[token] = names

            interest_reads = {read for read, names in read_names.items() if any(map(is_interest, names))}
            if not interest_reads:
                continue

            partner_reads = {}
            for read, names in read_names.items():
                for name in names:
                    # Skip the selected RNA itself (including its other copies) and rRNAs
                    if not is_interest(name) and "rRNA" not in name:
                        partner_reads.setdefault(name, set()).add(read)

            for name, reads in partner_reads.items():
                # Counted once per cluster, unless its only read is the selected RNA's own
                if reads != interest_reads or len(interest_reads) > 1:
                    interactions[name] += 1

    # -------------------------
    # Build output structure
    # -------------------------
    top_hits = interactions.most_common(top_n)

    table = [
        {"RNA Partner": rna, "Count": count}
        for rna, count in top_hits
    ]

    return {
        "table": table,
        "summary": {
            "rna": rna_of_interest,
            "total": len(interactions)
        }
    }
