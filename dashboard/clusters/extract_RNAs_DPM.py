import sys

def extract_unique_rnas(bedgraph_file, output_file):
    unique_rnas = set()

    with open(bedgraph_file, 'r') as infile:
        for line in infile:
            if line.strip():
                fields = line.strip().split('\t')
                if len(fields) >= 4:
                    unique_rnas.add(fields[3])

    # Add the general RNA categories
    general_rnas = [
        "asRNA", "hpRNA", "pre-rRNA", "scaRNA",
        "snRNA:7SK", "snRNA:LU", "snRNA:U1", "snRNA:U2",
        "snRNA:U4", "snRNA:U5", "snRNA:U6", "snRNA:U7",
        "snoRNA"
    ]

    for rna in general_rnas:
        unique_rnas.add(f"{rna} (ALL)")

    with open(output_file, 'w') as outfile:
        for rna in sorted(unique_rnas):
            outfile.write(f"{rna}\n")



if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python extract_unique_rnas.py input.bedgraph output.txt")
        sys.exit(1)

    bedgraph_file = sys.argv[1]
    output_file = sys.argv[2]
    extract_unique_rnas(bedgraph_file, output_file)
