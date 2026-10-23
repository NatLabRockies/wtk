#!/bin/bash
#SBATCH --job-name=YSU_hourly
#SBATCH --account=<your_allocation>
#SBATCH --partition=standard      # Added partition
#SBATCH --output=logs/ysu_hourly_%A_%a.out
#SBATCH --error=logs/ysu_hourly_%A_%a.err
#SBATCH --time=12:00:00           # Adjust time as needed
#SBATCH --array=0-25%9            # 26 total jobs, throttle to max 9 running at once

# Create a logs directory if it doesn't exist
mkdir -p logs

# Ensure the environment is loaded
module load conda
conda activate wtk

# Define the array of years
YEARS=({2000..2025})

# Get the specific year for this array task
TARGET_YEAR=${YEARS[$SLURM_ARRAY_TASK_ID]}

# Run the worker script with the target year
./h5_hourly.sh $TARGET_YEAR
