#!/bin/bash
#SBATCH --job-name=wtk_array
#SBATCH --time=02:00:00
#SBATCH --account=<your_allocation>
#SBATCH --partition=short
#SBATCH --output=logs/wtk_%A_%a.out
#SBATCH --error=logs/wtk_%A_%a.err

# 1. Read parameters for this specific Array Task ID
# We use sed to grab the specific line corresponding to the task ID
TASK_INFO=$(sed -n "${SLURM_ARRAY_TASK_ID}p" wtk_task_list.txt)

CASE=$(echo $TASK_INFO | awk '{print $1}')
YEAR=$(echo $TASK_INFO | awk '{print $2}')
MONTH=$(echo $TASK_INFO | awk '{print $3}')

echo "------------------------------------------------"
echo "Job Started: $CASE | $YEAR-$MONTH"
echo "Task ID: $SLURM_ARRAY_TASK_ID"
echo "------------------------------------------------"

# 2. Load environment
module load conda
conda activate wtk

# 3. Define paths (HAWAII_ROOT holds WRF/, wtk/ and h5/ sub-directories)
ROOT=${HAWAII_ROOT:-/projects/<allocation>/Hawaii}
WRF_IN="${ROOT}/WRF/${CASE}/${YEAR}/${MONTH}/"
WTK_OUT="${ROOT}/wtk/${CASE}/${YEAR}/${MONTH}/"
ATTRS="${ROOT}/WRF/wtk_hawaii_attrs.json"
COORDS="${ROOT}/WRF/hawaii_d02_coords.nc"

# Check if input directory exists before trying to convert
if [ ! -d "$WRF_IN" ]; then
    echo "❌ Error: WRF input directory $WRF_IN not found!"
    exit 1
fi

# 4. Run the tool
mkdir -p $WTK_OUT

wtk run-wrf-to-wtk \
  --wrf_dir $WRF_IN \
  --wtk_dir $WTK_OUT \
  --wrf_file_size 0.002 \
  --file_prefix custom_wrfout_d02_ \
  --var_attr_path $ATTRS \
  --lat_lon $COORDS \
  --max_workers 36

echo "✅ WTK Conversion Complete for $CASE $YEAR-$MONTH"
