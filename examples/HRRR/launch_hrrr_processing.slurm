#!/bin/bash
# Example SLURM job for one year of HRRR processing. Submit with
# kickoff_processing.sh, which sets HRRR_YEAR for each job.
# Adjust --account, --time and the paths below for your system.

#SBATCH --time=225:00:00
#SBATCH --output=processing/logs/log_%x.%j.out
#SBATCH --account=<your_allocation>
#SBATCH --nodes=1

echo "Running on $SLURM_JOB_NUM_NODES node(s): $SLURM_NODELIST"

# 'conus' or 'alaska'
export WTK_REGION=${WTK_REGION:-conus}
# Output directory (contains extra_data/wtk_meta.csv)
export WTK_OUT_DIR=${WTK_OUT_DIR:-$PWD/${WTK_REGION}_met_toolkit}

srun python process_single_year_hrrr.py $HRRR_YEAR
