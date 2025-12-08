#!/bin/bash
#SBATCH -N 1
#SBATCH --time=02:00:00
#SBATCH --mem=10G
#SBATCH -p batch
#SBATCH --output="/users/ssgunase/rotations/larschan_lab/rd_sprite/make_visualizations/rna_dna_contacts/log_outputs/bindcompare_%J.log"

module load miniconda3/23.11.0s
source /oscar/runtime/software/external/miniconda3/23.11.0/etc/profile.d/conda.sh 
conda activate conda_ssgunase

exp="rd_sprite_exp1"
batch_file="/users/ssgunase/rotations/larschan_lab/rd_sprite/make_visualizations/${exp}_batches.txt"

while read -r batch; do
    echo "start, $batch"
    python bindcompare.py "$exp" "$batch"
    echo "end, $batch"
done < "$batch_file"
