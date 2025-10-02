#!/usr/bin/env python3
import re
import argparse

def clean_rna(rna):
    """
    Clean up individual RNA annotations according to the rules:
    - Remove leading, trailing, or standalone '+.none', '-.none'
    - Remove ';Unassigned_NoFeatures.none', ';Unassigned_Ambiguity.none'
    - Remove '.exon' and '.intron'
    - Remove trailing '.repeat'
    - Remove fragments containing 'Simple_repeat' or 'complexity'
    - Remove pure repeat patterns like (CT)n_dup4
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
        # Skip empty parts
        if part:
            cleaned_parts.append(part)
    # Recombine parts with semicolons
    if cleaned_parts:
        return ';'.join(cleaned_parts)
    else:
        return None

def main():
    parser = argparse.ArgumentParser(description="Extract unique RNA names from RPM[] entries.")
    parser.add_argument("input_file", help="Path to input file")
    parser.add_argument("output_file", help="Path to output file")
    args = parser.parse_args()

    rna_set = set()

    with open(args.input_file, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            fields = line.split('\t')
            for field in fields:
                # Only process RPM[ fields
                if not field.startswith('RPM['):
                    continue
                # Extract the part inside the brackets after the strand
                match = re.match(r'^RPM\[[\+\-];(.*?)\]', field)
                if match:
                    rna = match.group(1)
                    cleaned = clean_rna(rna)
                    if cleaned:
                        rna_set.add(cleaned)

    # Write sorted unique RNAs to output file
    with open(args.output_file, 'w') as out:
        for rna in sorted(rna_set):
            out.write(rna + '\n')

if __name__ == "__main__":
    main()
