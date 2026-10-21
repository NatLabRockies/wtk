#!/bin/bash
# Step 6: WTK .nc -> monthly .h5, one SLURM array task per (scheme, year, month).
# Writes h5_task_list.txt and submits h5_worker.sbatch.

# =========================================================
# H5 Array Generator & Submitter
# =========================================================

# --- CONFIGURATION BLOCK ---
# Set to "VALIDATION" (Dec 2022 - Dec 2023 | Both YSU & MYNN) 
# Set to "PRODUCTION" (2000-2025 excluding Validation months | Single Scheme)
RUN_MODE="PRODUCTION"    

# If in PRODUCTION mode, which scheme is the winner?
PRODUCTION_SCHEME="YSU" 

TASK_FILE="h5_task_list.txt"

# --- AUTOMATIC MODE SETUP ---
if [[ "$RUN_MODE" == "VALIDATION" ]]; then
    SCHEMES=("MYNN" "YSU")
    START_YEAR=2022
    END_YEAR=2023
elif [[ "$RUN_MODE" == "PRODUCTION" ]]; then
    SCHEMES=("$PRODUCTION_SCHEME")
    START_YEAR=2000
    END_YEAR=2025
else
    echo "❌ Error: RUN_MODE must be VALIDATION or PRODUCTION."
    exit 1
fi

echo "========================================================"
echo "🚀 Generating H5 Task List: $RUN_MODE"
echo "📅 Range: $START_YEAR - $END_YEAR"
echo "========================================================"

# 1. Clear the old task file
> "$TASK_FILE"

# 2. Build the new task file based on exclusion logic
for SCHEME in "${SCHEMES[@]}"; do
    for YEAR in $(seq $START_YEAR $END_YEAR); do
        for MONTH in 01 02 03 04 05 06 07 08 09 10 11 12; do
            
            # --- SMART EXCLUSION LOGIC ---
            if [[ "$RUN_MODE" == "VALIDATION" ]]; then
                if [[ "$YEAR" -eq 2022 && "$MONTH" != "12" ]]; then continue; fi
            elif [[ "$RUN_MODE" == "PRODUCTION" ]]; then
                if [[ "$YEAR" -eq 2023 ]] || [[ "$YEAR" -eq 2022 && "$MONTH" == "12" ]]; then continue; fi
            fi

            # Write this valid combination to the list
            echo "$SCHEME $YEAR $MONTH" >> "$TASK_FILE"
            
        done
    done
done

# 3. Count total tasks and submit
NUM_TASKS=$(wc -l < "$TASK_FILE")

if [ "$NUM_TASKS" -eq 0 ]; then
    echo "❌ Error: No valid months found to process. Check your logic."
    exit 1
fi

# Ensure logs directory exists for Slurm outputs
mkdir -p logs

echo "✅ Generated $NUM_TASKS tasks."
echo "🚀 Submitting array job to Slurm..."

# Dynamically pass the array size to sbatch
sbatch --array=1-${NUM_TASKS} h5_worker.sbatch

echo "========================================================"
