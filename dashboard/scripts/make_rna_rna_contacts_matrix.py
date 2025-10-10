import sys
import os
import re
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from itertools import combinations
import time

start_time = time.time()

#define arguments
#--------------------------------
exp = sys.argv[1]
batch = sys.argv[2]
ncRNA_names = sys.argv[3]
#--------------------------------

# Read ncRNA label patterns
with open(f'/oscar/home/ssgunase/rotations/larschan_lab/rd_sprite/make_visualizations/ncRNA_names/{ncRNA_names}', "r") as file: 
    labels = [line.strip() for line in file if line.strip()]

# Precompile label regex patterns for speed
compiled_labels = [re.compile(label) for label in labels]
print(compiled_labels)

os.chdir(f'/oscar/home/ssgunase/rotations/larschan_lab/rd_sprite/datasets/{exp}/{batch}')

# Input file (only clusters containing RNAs)
input_file = f'{batch}_merged_filtered.clusters_RPM_RPM-DPM.txt'
with open(input_file, 'r') as file:
    lines = file.readlines() 
    # lines = [file.readline().strip() for _ in range(10)]

matrix = {label1: {label2: 0 for label2 in labels} for label1 in labels}

for line in lines:
    cluster = line.strip().split("\t")[1:]  # Skip barcode (first element)

    # Extract label for each read (once)
    labeled_reads = []
    for read in cluster:
        found_label = None
        for pattern in compiled_labels:
            match = pattern.search(read)
            if match:
                found_label = match.group()
                break
        if found_label:
            labeled_reads.append((found_label, read))
    # print(labeled_reads)

    # Generate all unique (unordered) pairs of labeled reads
    for (label1, read1), (label2, read2) in combinations(labeled_reads, 2):
        if read1 != read2:  # ignore identical reads, even if labels match
            matrix[label1][label2] += 1
            matrix[label2][label1] += 1  # symmetric update

df = pd.DataFrame(matrix)

directory_name = f'/users/ssgunase/rotations/larschan_lab/rd_sprite/make_visualizations/rna_rna_contacts/{exp}/datasets_matrix'
os.makedirs(directory_name, exist_ok=True)
os.chdir(directory_name)

df.to_pickle(str(batch) + '_' + 'RNA_RNA_allRNA_matrix.pkl')

fig, ax = plt.subplots(figsize=(10, len(df) / 3))  
ax.axis('off')
table = ax.table(cellText=df.values, 
                colLabels=df.columns, 
                rowLabels=df.index,  
                loc='center', 
                cellLoc='center', 
                colColours=["#f0f0f0"] * len(df.columns)) 
table.auto_set_font_size(False)
table.set_fontsize(8) 
table.auto_set_column_width(col=list(range(len(df.columns))))

plt.savefig(str(batch) + '_' + 'RNA_RNA_allRNA_table.png', bbox_inches='tight', dpi=300)

print(batch, "DONE")

end_time = time.time()
elapsed = end_time - start_time
print(f"Elapsed time: {elapsed:.2f} seconds")

