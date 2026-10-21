CONUS post-processing steps (HRRR MET Toolkit)
==============================================

Two extra steps were applied to the CONUS dataset after the main pipeline in
``..`` (not needed for Alaska, 2019+ only). Set ``WTK_OUT_DIR`` to the same
output directory used for the native-level run.

1. 2015–2018 pressure-level gap filling
---------------------------------------

The native-level (``wrfnat``) S3 archive has gaps in 2015–2018 that the
built-in f03–f06 fallback cannot cover; those hours are linearly interpolated
and flagged ``fill_flag = 1``. The pressure-level (``wrfprs``) archive is more
complete, so:

::

    ./kickoff_processing_pressure_levels.sh    # -> hrrr_pres_f02_conus_<year>.h5
    sbatch submit_fill.sh                      # overwrites fill_flag==1 hours
                                               #   of hrrr_nat_f02_conus_<year>.h5

``process_single_year_hrrr_pressure_levels.py`` differs from the native driver
only in ``suffix='.wrfprsf02.grib2'``, ``level_uv='isobaricInhPa'`` and the
output name. ``process_gap_filling.py`` modifies the native-level files in
place.

2. HRRR v1 missing-variable cleaning
------------------------------------

HRRR v1 (through 2016-08-23 17:00 UTC) lacks ``roughness_length``,
``boundary_layer_height``, ``friction_velocity_2m``, ``latent_heat_flux`` and
``sensible_heat_flux``. ``v1_missing_variable_cleaning.py`` converts those
five datasets in the 2015 and 2016 files to un-scaled float32 and sets all
v1 time steps to NaN::

    sbatch submit_clean_v1.sh
