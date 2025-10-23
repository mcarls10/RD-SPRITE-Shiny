import pandas as pd
import os
import sys

#define arguments
#--------------------------------
bedgraph = sys.argv[1]
RNA_list = sys.argv[2]
#--------------------------------

#the bedgraph_intron and bedgraph_exon contain the RNA names used to compare to ncRNA_names. The RNA names are not included in the outputted bedgraph for igv.org usage

df = pd.read_csv(
        bedgraph,
        sep='\t',
        names=["Chromosome", "Start", "End", "Gene_Name", "Contact_Frequency"]
    )

labels = RNA_list

# Filter and save each label
filtered_dfs = {}
for label in labels:
    filtered = df[df["Gene_Name"].str.contains(label, na=False)]
    if not filtered.empty:
        out_path = f"{label.replace(':', '_')}_bed"
        filtered[['Chromosome', 'Start', 'End', 'Contact_Frequency']].to_csv(
            out_path, sep='\t', header=False, index=False
        )
        filtered_dfs[label] = filtered