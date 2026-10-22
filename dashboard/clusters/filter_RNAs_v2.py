"""
Filter the complete v2 RNA lists (RNA_lists_v2/<sample>_RNAs_v2.txt, built by
extract_RNAs_v2.py) down to the entries with at least MIN_READS reads in the
sample, for the RNA-RNA and RNA Exploration tabs. The complete lists and the
original *_RNAs.txt lists are left untouched.

Reads are counted the way the RNA-RNA heatmap counts abundance: every RNA (RPM)
read in the cluster file that the entry selects, using the matching rules from
extract_RNAs_v2.py. A read annotated to several features counts for each, and
"X (ALL)" counts every read of X and its copies. So every entry in a filtered list
passes the heatmap's minimum abundance in that sample.

Usage (from this folder): python filter_RNAs_v2.py
Writes RNA_lists_v2/<sample>_RNAs_v2_min<MIN_READS>reads.txt for each complete v2 list.
"""
import glob
import os
from collections import Counter

from extract_RNAs_v2 import OUTPUT_DIR, RPM_READ, annotation_names, label_matches_read

# Keep entries with at least this many reads (5 reads is kept). Matches MIN_ABUNDANCE
# in all_RNA_RNA_outputs.py.
MIN_READS = 5


def read_counts(cluster_file, entries):
    """Reads selected by each list entry in one cluster file."""
    # Reads per distinct annotation, so each entry is matched once per annotation
    annotations = Counter()
    with open(cluster_file) as f:
        for line in f:
            for read in line.rstrip("\n").split("\t")[1:]:
                match = RPM_READ.match(read)
                if match:
                    annotations[match.group(1)] += 1

    counts = Counter()
    specific = {entry for entry in entries if not entry.endswith(" (ALL)")}
    categories = [entry for entry in entries if entry.endswith(" (ALL)")]
    for annotation, n in annotations.items():
        names = annotation_names(annotation)
        if not names:
            continue
        # A specific entry selects a read carrying its exact name (once per read)
        for name in set(names) & specific:
            counts[name] += n
        for category in categories:
            if label_matches_read(category, names):
                counts[category] += n
    return counts


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    for complete_list in sorted(glob.glob(os.path.join(here, OUTPUT_DIR, "*_RNAs_v2.txt"))):
        sample = os.path.basename(complete_list)[: -len("_RNAs_v2.txt")]
        cluster_file = os.path.join(here, f"{sample}_clusters_RPM_RPM-DPM.txt")
        output_file = os.path.join(here, OUTPUT_DIR, f"{sample}_RNAs_v2_min{MIN_READS}reads.txt")
        # Never write over a complete list (v2 or original)
        if output_file.endswith(("_RNAs_v2.txt", "_RNAs.txt")):
            raise RuntimeError(f"Refusing to overwrite a complete list: {output_file}")

        with open(complete_list) as f:
            entries = [line.strip() for line in f if line.strip()]
        counts = read_counts(cluster_file, entries)
        kept = [entry for entry in entries if counts[entry] >= MIN_READS]

        with open(output_file, "w") as out:
            out.writelines(entry + "\n" for entry in kept)
        print(f"{sample}: kept {len(kept)} of {len(entries)} entries with >= {MIN_READS} reads "
              f"-> {os.path.relpath(output_file, here)}")


if __name__ == "__main__":
    main()
