#!/bin/bash
#SBATCH --time=225:00:00
#SBATCH --output=processing/logs/log_pres_%x.%j.out
#SBATCH --account=<your_allocation>
#SBATCH --nodes=1

echo "Running on $SLURM_JOB_NUM_NODES node(s): $SLURM_NODELIST"
srun python process_single_year_hrrr_pressure_levels.py $HRRR_YEAR
