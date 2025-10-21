import re
import os
from collections import Counter
import matplotlib.pyplot as plt


input_file = "EXP1_KC_2_5_clusters_RPM_RPM-DPM.txt"
rna_of_interest = "lncRNA:CR34335" 
output_dir = "junk"
top_n = 20


def clean_rna(rna):
    """
    Clean up individual RNA annotations according to the rules:
    - Remove leading, trailing, or standalone '+.none', '-.none'
    - Remove ';Unassigned_NoFeatures.none', ';Unassigned_Ambiguity.none'
    - Remove '.exon' and '.intron'
    - Remove trailing '.repeat'
    - Remove fragments containing 'Simple_repeat' or 'complexity'
    - Remove pure repeat patterns like (CT)n_dup4
    - Remove duplicates within a semicolon-separated list
    - If transposon-like sequence (comma-separated, ends with _dup...), drop last _dup item
    """
    # Split on semicolons to process each piece individually
    parts = rna.split(';')
    cleaned_parts = []
    for part in parts:
        part = part.strip()
        # Remove leading/trailing/standalone strand.none
        part = re.sub(r'^(?:\+|-)?.none$', '', part)
        part = re.sub(r'^(?:\+|-)?.none;', '', part)
        part = re.sub(r';(?:\+|-)?.none$', '', part)
        # Remove Unassigned bits
        part = re.sub(r'Unassigned_[^;]+\.none', '', part)
        # Remove .exon and .intron
        part = re.sub(r'\.(?:exon|intron)', '', part)
        # Remove trailing .repeat
        part = re.sub(r'\.repeat$', '', part)
        # Remove parts containing Simple_repeat or complexity
        if 'Simple_repeat' in part or 'complexity' in part:
            continue
        # Remove pure repeats like (CT)n_dup4 etc.
        if re.match(r'^\([ACGTN]+\)n(_dup\d+)?$', part):
            continue
        # Handle transposon-like patterns with comma-separated pieces
        if ',' in part:
            items = [x.strip() for x in part.split(',')]
            if len(items) >= 3 and re.search(r'_dup\d+$', items[-1]):
                items = items[:-1]
            part = ','.join(items)
        if part:
            cleaned_parts.append(part)

    # Remove duplicates within the semicolon-separated list
    deduped_parts = []
    for p in cleaned_parts:
        if p not in deduped_parts:
            deduped_parts.append(p)

    if deduped_parts:
        return ';'.join(deduped_parts)
    else:
        return None
# ------------------------------------------------------


os.makedirs(output_dir, exist_ok=True)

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

        if any(rna_of_interest in r for r in raw_rnas):
            cleaned_rnas = set()
            for r in raw_rnas:
                cleaned = clean_rna(r)
                if cleaned:
                    cleaned_rnas.add(cleaned)

            cleaned_interest = clean_rna(rna_of_interest)

            for rna in cleaned_rnas:
                if rna == cleaned_interest:
                    continue
                # skip those i don't care about
                omit_list = ["rRNA"]
                if any(omit in rna for omit in omit_list):
                    continue
                interactions[rna] += 1

clean_interest_str = clean_rna(rna_of_interest) or "RNA_of_interest"
output_txt = os.path.join(output_dir, f"{clean_interest_str}_interactions.txt")

with open(output_txt, "w") as out:
    out.write(f"RNA of interest: {rna_of_interest}\n")
    out.write(f"Total unique interacting RNAs: {len(interactions)}\n\n")
    out.write(f"{'RNA Partner':60s}\tCount\n")
    out.write("-" * 80 + "\n")
    for rna, count in interactions.most_common():
        out.write(f"{rna:60s}\t{count}\n")

print(f"Interaction list written to {output_txt}")

# histogram
if interactions:
    top_hits = interactions.most_common(top_n)
    labels, counts = zip(*top_hits)

    plt.figure(figsize=(10, 6))
    plt.barh(range(len(labels)), counts, tick_label=labels)
    plt.xlabel("Frequency of co-occurrence")
    plt.ylabel("RNA partner (cleaned)")
    plt.title(f"Top {top_n} RNA interactions with {clean_interest_str}")
    plt.gca().invert_yaxis()
    plt.tight_layout()

    output_png = os.path.join(output_dir, f"{clean_interest_str}_histogram.png")
    plt.savefig(output_png, dpi=300)
    plt.close()
    print(f"Histogram saved to {output_png}")
else:
    print("No interactions found — no histogram generated.")
