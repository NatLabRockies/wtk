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

Workflow
--------

1. **Extract the grid** from any WRF output / ``met_em`` file of the domain::

       wtk extract-lat-lons -wrf wrfout_d02_2023-01-01_00_00_00 -out hawaii_d02_coords.nc

2. **Build the meta table** (needs the county polygons and an EEZ/study-area
   polygon for the region; see the configuration block in the script)::

       python create_meta_file.py
       python verify_meta_file.py      # optional quick look

3. **WRF → WTK .nc** (one ``.nc`` per time step, run as an array job per
   month; ~1 h per month of 5-min output)::

       wtk run-wrf-to-wtk -wrf /path/to/wrfout/2023/01 -wtk /path/to/wtk_nc/2023/01 \
           -size <min_wrf_file_size_GB> -f wrfout_d02 -vap wtk_hawaii_attrs.json

4. **WTK .nc → .h5** (per month; I/O bound, 2–6 h per month)::

       wtk convert-to-h5 -h5 hawaii_2023_01.h5 -meta wtk_hawaii_h5_Meta_F.csv \
           -vap h5_hawaii_attrs.json wtk_to_h5 nc_to_h5 -nc /path/to/wtk_nc/2023/01

5. Optionally build annual files directly from a year of WTK ``.nc`` files
   (``wtk convert-to-h5 ... wtk_to_h5 year_to_h5 -wtk <wtk_root> -dt 5min``)
   and resample the 5-min files to **hourly** (``-dt h``; ~3 h per year).

See ``examples/WRF/README.rst`` for the general description of the WRF
pipeline and the data formats.
