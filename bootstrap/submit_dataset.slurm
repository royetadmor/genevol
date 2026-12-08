#!/bin/bash
#SBATCH --job-name=genevol_dataset
#SBATCH --ntasks=1
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=10G
#SBATCH -A itaym-users_v2
#SBATCH -p itaym-pool
#SBATCH --qos=owner

# Usage:
#   sbatch --array=0-N submit_dataset.slurm <output_dir> <seed> [n_replicates] [min_tree] [max_tree]
#
# Example — generate 100 samples with 200 bootstrap reps, trees 4-20 species:
#   sbatch --array=0-99 submit_dataset.slurm /path/to/output 42 200 4 20

OUTPUT_DIR="${1:?output_dir required}"
SEED="${2:?seed required}"
N_REPS="${3:-100}"
MIN_TREE="${4:-4}"
MAX_TREE="${5:-50}"

REPO_ROOT="/groups/itay_mayrose_nosnap/royetadmor/genevol_proj/genevol"

HOME="/groups/itay_mayrose_nosnap/royetadmor/genevol_proj/genevol" python "${REPO_ROOT}/bootstrap/generate_sample.py" \
    --sample-id  "$SLURM_ARRAY_TASK_ID" \
    --n-replicates "$N_REPS" \
    --output-dir "$OUTPUT_DIR" \
    --seed       "$SEED" \
    --tree-size-range "$MIN_TREE" "$MAX_TREE" \
    --hpc
