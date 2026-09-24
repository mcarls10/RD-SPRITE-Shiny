import re
import os
from collections import Counter
import matplotlib.pyplot as plt
import base64
import io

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

def run_rna_interaction(batch, rna_of_interest, top_n=50):

    if batch not in batch_to_cluster:
        raise ValueError(f"Batch '{batch}' not found in batch_to_cluster mapping.")
    input_file = batch_to_cluster[batch]

    if not os.path.exists(input_file):
        raise FileNotFoundError(f"Input file not found: {input_file}")
    
    def normalize_rna(rna):
        return rna.replace("(ALL)", "").strip()

    def clean_rna(rna):
        parts = rna.split(';')
        cleaned_parts = []

        for part in parts:
            part = part.strip()
            part = re.sub(r'^(?:\+|-)?.none$', '', part)
            part = re.sub(r'Unassigned_[^;]+\.none', '', part)
            part = re.sub(r'\.(?:exon|intron)', '', part)
            part = re.sub(r'\.repeat$', '', part)

            if 'Simple_repeat' in part or 'complexity' in part:
                continue

            if re.match(r'^\([ACGTN]+\)n(_dup\d+)?$', part):
                continue

            if ',' in part:
                items = [x.strip() for x in part.split(',')]
                if len(items) >= 3 and re.search(r'_dup\d+$', items[-1]):
                    items = items[:-1]
                part = ','.join(items)

            if part:
                cleaned_parts.append(part)

        deduped = []
        for p in cleaned_parts:
            if p not in deduped:
                deduped.append(p)

        return ';'.join(deduped) if deduped else None
    
    rna_of_interest_clean = normalize_rna(rna_of_interest)

    rna_pattern = re.compile(r'RPM\[[+-];([^]]+)\]')
    interactions = Counter()

    with open(input_file, 'r') as f:
        for line in f:
            fields = line.strip().split('\t')

            raw_rnas = set()
            for token in fields:
                match = rna_pattern.search(token)
                if match:
                    raw_rnas.add(match.group(1))

            if any(rna_of_interest_clean in r for r in raw_rnas):
                cleaned_rnas = set()

                for r in raw_rnas:
                    cleaned = clean_rna(r)
                    if cleaned:
                        cleaned_rnas.add(cleaned)

                cleaned_interest = clean_rna(rna_of_interest)

                for rna in cleaned_rnas:
                    if rna == cleaned_interest:
                        continue
                    if "rRNA" in rna:
                        continue
                    interactions[rna] += 1

    # -------------------------
    # Build output structure
    # -------------------------
    top_hits = interactions.most_common(top_n)

    table = [
        {"RNA Partner": rna, "Count": count}
        for rna, count in top_hits
    ]

    # -------------------------
    # Create plot in memory
    # -------------------------
    img_b64 = None
    if interactions:
        labels, counts = zip(*top_hits)

        plt.figure()
        plt.barh(range(len(labels)), counts)
        plt.yticks(range(len(labels)), labels)
        plt.gca().invert_yaxis()

        buf = io.BytesIO()
        plt.savefig(buf, format="png")
        plt.close()
        buf.seek(0)

        img_b64 = base64.b64encode(buf.read()).decode()

    return {
        "table": table,
        "plot": img_b64,
        "summary": {
            "rna": rna_of_interest,
            "total": len(interactions)
        }
    }