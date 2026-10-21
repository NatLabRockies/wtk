#!/bin/bash
# One SLURM job per year for the pressure-level files (CONUS 2015-2018 only).
export WTK_OUT_DIR=${WTK_OUT_DIR:-$PWD/conus_met_toolkit}

for YEAR in 2015 2016 2017 2018; do
    sbatch -J process_hrrr_pres_${YEAR} --export=ALL,HRRR_YEAR=${YEAR} \
           launch_hrrr_processing_pressure_levels.slurm
done
