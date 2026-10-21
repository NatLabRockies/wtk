#!/bin/bash
#SBATCH --account=<your_allocation>
#SBATCH --time=24:00:00
#SBATCH --job-name=fill_hrrr
#SBATCH --nodes=1
#SBATCH --output=fill_%A_%a.log
#SBATCH --array=2015-2018          # years to gap-fill (one array task each)

module load conda
conda activate hrrr_met

python process_gap_filling.py $SLURM_ARRAY_TASK_ID
