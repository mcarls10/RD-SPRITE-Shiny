"""
Build the v2 RNA lists used by the RNA-RNA tab, leaving the original *_RNAs.txt
lists untouched.

Reads are cleaned exactly as in extract_RNAs.py (its clean_rna is reused), with
these changes:
- A read annotated to several features (e.g. a snoRNA inside its host gene,
  "snoRNA:Me18S-A425;RpL3") counts for each of them, so the list gets each name
  separately instead of the combined "A;B" name.
- RepeatMasker family annotations ("name,class,family", e.g. "DOC,LINE,Jockey")
  are left out of the lists (see INCLUDE_REPEAT_FAMILIES).
- A general "(ALL)" category is listed only when the sample has a read in it.
  "X (ALL)" covers X and its copies (X:..., X.…, X_…) but nothing else, so
  "tRNA (ALL)" does not include mitochondrial tRNAs ("mt:tRNA:...").

Every RNA seen in a sample is listed; filtering by abundance is a separate step.

The RNA-RNA analysis (all_RNA_RNA_outputs.py) matches reads with the same rules,
imported from here, so a list entry always selects the reads it was built from.

Usage (from this folder): python extract_RNAs_v2.py
Writes RNA_lists_v2/<sample>_RNAs_v2.txt for every *_clusters_RPM_RPM-DPM.txt here.
"""
import glob
import os
import re
from functools import lru_cache

try:
    from .extract_RNAs import clean_rna  # imported as clusters.extract_RNAs_v2 by the app
except ImportError:
    from extract_RNAs import clean_rna  # run as a script from this folder

# Set to True to list RepeatMasker families (transposons, rDNA repeat copies, satellites)
INCLUDE_REPEAT_FAMILIES = False

# General categories, as added by extract_RNAs.py
GENERAL_CATEGORIES = [
    "18SrRNA", "28SrRNA", "2SrRNA", "5.8SrRNA", "5SrRNA", "7SLRNA",
    "asRNA", "hpRNA", "mt:tRNA", "pre-rRNA", "scaRNA",
    "snRNA:7SK", "snRNA:LU", "snRNA:U1", "snRNA:U2",
    "snRNA:U4", "snRNA:U5", "snRNA:U6", "snRNA:U7", "snmRNA",
    "snoRNA", "tRNA"
]

# An RNA read in a cluster file: RPM[<strand>;<annotation>]_<location>
RPM_READ = re.compile(r'^RPM\[[\+\-];(.*?)\]')

OUTPUT_DIR = "RNA_lists_v2"


def is_repeat_family(name):
    """RepeatMasker annotations are "name,class,family"; gene names have no commas."""
    return "," in name


@lru_cache(maxsize=None)
def annotation_names(annotation):
    """
    Feature names for one read's annotation (the text inside RPM[strand;...]),
    one per annotated feature, e.g. ("snoRNA:Me18S-A425", "RpL3").
    """
    cleaned = clean_rna(annotation)
    return tuple(cleaned.split(";")) if cleaned else ()


def label_matches_name(label, name):
    """
    Whether a list entry selects a feature name: a specific entry matches its exact
    name; "X (ALL)" matches X and its copies (X:..., X.…, X_…).
    """
    if label.endswith(" (ALL)"):
        base = label[: -len(" (ALL)")]
        return name == base or (name.startswith(base) and name[len(base):len(base) + 1] in (".", ":", ";", "_"))
    return name == label


def label_matches_read(label, names):
    """
    Whether a list entry selects a read with these feature names. A combined
    "A;B" entry (from the original lists) needs every one of its names on the read.
    """
    if ";" in label and not label.endswith(" (ALL)"):
        return all(part in names for part in label.split(";"))
    return any(label_matches_name(label, name) for name in names)


def build_list(cluster_file):
    """Sorted list entries for one cluster file."""
    names = set()
    with open(cluster_file) as f:
        for line in f:
            for read in line.rstrip("\n").split("\t")[1:]:
                match = RPM_READ.match(read)
                if match:
                    names.update(annotation_names(match.group(1)))
    if not INCLUDE_REPEAT_FAMILIES:
        names = {name for name in names if not is_repeat_family(name)}
    categories = {
        f"{category} (ALL)" for category in GENERAL_CATEGORIES
        if any(label_matches_name(f"{category} (ALL)", name) for name in names)
    }
    return sorted(names | categories)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    os.makedirs(os.path.join(here, OUTPUT_DIR), exist_ok=True)
    for cluster_file in sorted(glob.glob(os.path.join(here, "*_clusters_RPM_RPM-DPM.txt"))):
        sample = os.path.basename(cluster_file).split("_clusters_")[0]
        output_file = os.path.join(here, OUTPUT_DIR, f"{sample}_RNAs_v2.txt")
        # Never write over an original list
        if os.path.basename(output_file) == f"{sample}_RNAs.txt":
            raise RuntimeError(f"Refusing to overwrite an original list: {output_file}")
        entries = build_list(cluster_file)
        with open(output_file, "w") as out:
            out.writelines(entry + "\n" for entry in entries)
        print(f"{sample}: {len(entries)} entries -> {os.path.relpath(output_file, here)}")


if __name__ == "__main__":
    main()
