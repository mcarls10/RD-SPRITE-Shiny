import pandas as pd
import os
import sys

#define arguments
#--------------------------------
exp = sys.argv[1]
batch = sys.argv[2]
ncRNA_names = sys.argv[3]
bedgraph_intron = sys.argv[4]
bedgraph_exon = sys.argv[5]
#--------------------------------

#the bedgraph_intron and bedgraph_exon contain the RNA names used to compare to ncRNA_names. The RNA names are not included in the outputted bedgraph for igv.org usage

df_intron = pd.read_csv(
        bedgraph_intron,
        sep='\t',
        names=["Chromosome", "Start", "End", "Gene_Name", "Contact_Frequency"]
    )

df_exon = pd.read_csv(
        bedgraph_exon,
        sep='\t',
        names=["Chromosome", "Start", "End", "Gene_Name", "Contact_Frequency"]
    )

# Combine intron and exon data
df_combined = pd.concat([df_intron, df_exon], axis=0)

with open(f'/oscar/home/ssgunase/rotations/larschan_lab/rd_sprite/make_visualizations/ncRNA_names/{ncRNA_names}', "r") as file: 
    lines = file.readlines()

labels = [line.strip() for line in lines if line.strip()] #all lines 

# Output directory
output_dir = f"/users/ssgunase/rotations/larschan_lab/rd_sprite/make_visualizations/rna_dna_contacts/{exp}/{batch}"
os.makedirs(output_dir, exist_ok=True)

# Filter and save each label
filtered_dfs = {}
for label in labels:
    filtered = df_combined[df_combined["Gene_Name"].str.contains(label, na=False)]
    if not filtered.empty:
        out_path = os.path.join(output_dir, f"{batch}_{label.replace(':', '_')}.bedgraph")
        filtered[['Chromosome', 'Start', 'End', 'Contact_Frequency']].to_csv(
            out_path, sep='\t', header=False, index=False
        )
        filtered_dfs[label] = filtered