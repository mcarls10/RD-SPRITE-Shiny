import re
import os
from collections import Counter
from functools import lru_cache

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

def selection_matcher(rna_of_interest):
    """
    Return a function telling whether a cleaned RNA name (possibly several
    ';'-joined annotations) is the selected RNA. A specific RNA matches its exact
    name; "X (ALL)" matches X and its copies (X:..., X.…, X_…), the same rule the
    RNA-RNA tab uses, so e.g. snRNA:U1 does not pick up snRNA:U11.
    """
    if rna_of_interest.endswith(" (ALL)"):
        base = rna_of_interest[: -len(" (ALL)")]
        pattern = re.compile(rf"{re.escape(base)}(?:[.:;_].*)?")
        part_matches = lambda part: pattern.fullmatch(part) is not None
    else:
        part_matches = lambda part: part == rna_of_interest
    return lambda name: any(part_matches(part) for part in name.split(';'))

def run_rna_interaction(batch, rna_of_interest, top_n=50, progress=None):
    """
    Count, across clusters containing the selected RNA, how often each other
    (non-rRNA) RNA appears. `progress`, if given, is called as
    progress(fraction_done, message) while the cluster file is scanned.
    """

    if batch not in batch_to_cluster:
        raise ValueError(f"Batch '{batch}' not found in batch_to_cluster mapping.")
    input_file = batch_to_cluster[batch]

    if not os.path.exists(input_file):
        raise FileNotFoundError(f"Input file not found: {input_file}")

    @lru_cache(maxsize=None)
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

    is_interest = selection_matcher(rna_of_interest)

    rna_pattern = re.compile(r'RPM\[[+-];([^]]+)\]')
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

            fields = line.strip().split('\t')

            raw_rnas = set()
            for token in fields:
                match = rna_pattern.search(token)
                if match:
                    raw_rnas.add(match.group(1))

            cleaned_rnas = {c for c in map(clean_rna, raw_rnas) if c}

            if any(is_interest(r) for r in cleaned_rnas):
                for rna in cleaned_rnas:
                    # Skip the selected RNA itself, including its other copies
                    if is_interest(rna):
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

    return {
        "table": table,
        "summary": {
            "rna": rna_of_interest,
            "total": len(interactions)
        }
    }
