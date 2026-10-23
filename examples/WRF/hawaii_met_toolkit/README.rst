Hawaii MET Toolkit (WRF post-processing example)
================================================

End-to-end configuration used to turn the 5-min WRF output of the NLR
**Hawaii MET Toolkit** (Bodini, N., 2026, NLR/TP-5000-99655) into
``reV``-compliant ``.h5`` files with the standard ``wtk`` WRF pipeline. No
code changes to ``wtk`` were needed; everything region-specific lives in the
two JSON attribute files and the meta table.

Files
-----

``wtk_hawaii_attrs.json``
    Variable attributes for step 2 (``wtk run-wrf-to-wtk``): which WRF
    variables to post-process, output names, heights, dtypes and the
    int16 scale/offset packing used in the intermediate WTK ``.nc`` files.
    Heights: 10–500 m (10, 20, 40, …, 300, 400, 500 m) for wind speed /
    direction / temperature, 0/100/200/300 m for pressure, plus 2-m RH,
    inverse Monin–Obukhov length, friction velocity, surface heat flux, skin
    temperature, SST, PBL height, precipitation and precipitation rate.
``h5_hawaii_attrs.json``
    Variable attributes for step 3 (``wtk convert-to-h5 ... wtk_to_h5``):
    heights, dtype and scale factor of each dataset in the final ``.h5``.
``create_meta_file.py``
    Builds the meta table (one row per WRF d02 grid cell, Fortran-flattened)
    with state/county labels from US Census TIGER/Line county polygons and a
    processing ``mask`` = land + Hawaii EEZ.
``verify_meta_file.py``
    Plots the mask categories and elevation of the meta table as a sanity
    check.
``make_wtk_attrs_json.py`` / ``make_h5_attrs_json.py``
    Generators for the two attribute JSONs (see step 2).
``step5_submit_wtk_array.sh`` / ``wtk_worker.sbatch``
    SLURM array: WRF → WTK .nc per (scheme, year, month).
``step6_submit_h5_array.sh`` / ``h5_worker.sbatch``
    SLURM array: WTK .nc → monthly 5-min .h5.
``step7_h5_hourly.sbatch`` / ``h5_hourly.sh``
    Monthly 5-min .h5 → annual hourly .h5 per year.

Workflow
--------

Directory layout assumed by the scripts (``HAWAII_ROOT``)::

    $HAWAII_ROOT/WRF/<SCHEME>/<YYYY>/<MM>/custom_wrfout_d02_*   WRF output (5 min)
    $HAWAII_ROOT/WRF/wtk_hawaii_attrs.json, h5_hawaii_attrs.json,
                     wtk_hawaii_h5_Meta_F.csv, hawaii_d02_coords.nc
    $HAWAII_ROOT/wtk/<SCHEME>/<YYYY>/<MM>/                      WTK .nc (step 5)
    $HAWAII_ROOT/h5/<SCHEME>/<YYYY>/Hawaii_MET_Toolkit_<YYYY>_<MM>.h5   step 6
    $HAWAII_ROOT/h5/<SCHEME>/Hawaii_MET_Toolkit_<YYYY>_hourly.h5        step 7

``<SCHEME>`` is the PBL scheme (``YSU`` for production; ``MYNN`` and ``YSU``
were both run for the Dec 2022 – Dec 2023 validation period).

1. **Extract the grid** from any WRF output file of the domain::

       wtk extract-lat-lons -wrf custom_wrfout_d02_2023-01-01_00_00_00 -out hawaii_d02_coords.nc

2. **Attribute JSONs and meta table** — ``make_wtk_attrs_json.py`` /
   ``make_h5_attrs_json.py`` generate starting points for the two JSONs
   (the committed JSONs are the final, hand-tuned versions);
   ``create_meta_file.py`` builds the meta table (needs the county polygons and
   an EEZ/study-area polygon). ``verify_meta_file.py`` plots it.

3. **WRF → WTK .nc** (``step5_submit_wtk_array.sh`` → ``wtk_worker.sbatch``;
   ~1 h per month)::

       wtk run-wrf-to-wtk --wrf_dir $WRF_IN --wtk_dir $WTK_OUT \
           --wrf_file_size 0.002 --file_prefix custom_wrfout_d02_ \
           --var_attr_path wtk_hawaii_attrs.json --lat_lon hawaii_d02_coords.nc \
           --max_workers 36

4. **WTK .nc → monthly 5-min .h5** (``step6_submit_h5_array.sh`` →
   ``h5_worker.sbatch``; 2–8 h per month, I/O bound)::

       wtk convert-to-h5 --h5_path Hawaii_MET_Toolkit_2023_01.h5 \
           --meta_path wtk_hawaii_h5_Meta_F.csv --var_attr_path h5_hawaii_attrs.json \
           --max_workers 36 --clobber wtk-to-h5 nc-to-h5 --nc_dir $NC_DIR --month 1

5. **Monthly 5-min → annual hourly .h5** (``step7_h5_hourly.sbatch`` →
   ``h5_hourly.sh``; ~3 h per year). Takes every 12th time step (top of the
   hour, no averaging) and concatenates the months of a year.

See ``examples/WRF/README.rst`` for the general description of the WRF
pipeline and the data formats.
