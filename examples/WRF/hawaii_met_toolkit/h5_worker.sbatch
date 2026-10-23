#!/bin/bash
#SBATCH --job-name=h5_array
#SBATCH --time=08:30:00
#SBATCH --account=<your_allocation>
#SBATCH --partition=standard
#SBATCH --output=logs/h5_%A_%a.out
#SBATCH --error=logs/h5_%A_%a.err

# 1. Read parameters for this specific Array Task ID
# We use sed to grab the specific line corresponding to the task ID
TASK_INFO=$(sed -n "${SLURM_ARRAY_TASK_ID}p" h5_task_list.txt)

CASE=$(echo $TASK_INFO | awk '{print $1}')
YEAR=$(echo $TASK_INFO | awk '{print $2}')
MONTH_STR=$(echo $TASK_INFO | awk '{print $3}')

# Convert 01 -> 1 for the --month flag (base-10 forcing to prevent octal errors)
MONTH_INT=$((10#$MONTH_STR))

echo "------------------------------------------------"
echo "Job Started: $CASE | $YEAR-$MONTH_STR"
echo "Task ID: $SLURM_ARRAY_TASK_ID"
echo "------------------------------------------------"

# 2. Load environment
module load conda
conda activate wtk

# 3. Define paths
ROOT=${HAWAII_ROOT:-/projects/<allocation>/Hawaii}
NC_DIR="${ROOT}/wtk/${CASE}/${YEAR}/${MONTH_STR}/"
H5_DIR="${ROOT}/h5/${CASE}/${YEAR}/"
H5_FILE="${H5_DIR}Hawaii_MET_Toolkit_${YEAR}_${MONTH_STR}.h5"
META_CSV="${ROOT}/WRF/wtk_hawaii_h5_Meta_F.csv"
ATTRS="${ROOT}/WRF/h5_hawaii_attrs.json"

# Check if input directory exists before trying to convert
if [ ! -d "$NC_DIR" ]; then
    echo "❌ Error: WTK input directory $NC_DIR not found!"
    exit 1
fi

# 4. Execution
mkdir -p "$H5_DIR"

wtk convert-to-h5 \
  --h5_path "$H5_FILE" \
  --meta_path "$META_CSV" \
  --var_attr_path "$ATTRS" \
  --max_workers 36 \
  --clobber \
  wtk-to-h5 \
  nc-to-h5 \
  --nc_dir "$NC_DIR" \
  --month "$MONTH_INT"

echo "✅ H5 Conversion Complete for $CASE $YEAR-$MONTH_STR"
