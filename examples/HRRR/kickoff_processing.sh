#!/bin/bash
# Submit one SLURM job per year. One year of HRRR (8760 hourly GRIB2 files,
# ~1 GB each) takes several days on a single node, mostly limited by
# download/decoding, so years are run in parallel as independent jobs.

export WTK_REGION=${WTK_REGION:-conus}

# CONUS: 2015-2025 (2015-2018 need the pressure-level gap filling, see README)
# Alaska: 2019-2025
for YEAR in 2019 2020 2021 2022 2023 2024 2025; do
    sbatch -J process_hrrr_${WTK_REGION}_${YEAR} \
           --export=ALL,HRRR_YEAR=${YEAR} launch_hrrr_processing.slurm
done
