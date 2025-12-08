#!/bin/bash
#SBATCH -N 1
#SBATCH --time=02:00:00
#SBATCH --mem=10G
#SBATCH -p batch
#SBATCH --output=/users/ssgunase/rotations/larschan_lab/rd_sprite/make_visualizations/log_outputs/bind_explore_%J.log

exp="rd_sprite_exp2"
batch_file="/users/ssgunase/rotations/larschan_lab/rd_sprite/make_visualizations/${exp}_batches.txt"

while read -r batch; do
    echo "start, $batch"
    batch_dir="/users/ssgunase/rotations/larschan_lab/rd_sprite/make_visualizations/rna_dna_contacts/${batch}"
    bindexplore -s 1000 -n "${batch}" -b ${batch_dir}/${batch}_*
    echo "end, $batch"
done < "$batch_file"
