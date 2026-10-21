#!/bin/bash
#SBATCH --job-name=clean_v1_nat
#SBATCH --account=<your_allocation>
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=32GB
#SBATCH --output=clean_v1_%j.log

module load conda
conda activate hrrr_met

echo "Starting native-level HDF5 cleaning..."
python -u v1_missing_variable_cleaning.py
echo "Job finished."
