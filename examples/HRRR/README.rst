HRRR Post-processing (HRRR MET Toolkit / Alaska MET Toolkit)
============================================================

``wtk`` can convert NOAA High-Resolution Rapid Refresh (HRRR) GRIB2 output,
read directly from the public `NODD S3 bucket
<https://registry.opendata.aws/noaa-hrrr-pds/>`_ (``s3://noaa-hrrr-bdp-pds/``),
into ``reV``-compliant annual time-series ``.h5`` files.

This workflow was used to produce two of the NLR National Wind Resource
Database (NWRDB) flagship datasets:

- **HRRR MET Toolkit** — 3-km HRRR CONUS domain regridded onto the 2-km
  WIND Toolkit (WTK-LED) grid. Bodini et al. (2026), *Wind Energ. Sci.*, 11,
  3919–3948, https://doi.org/10.5194/wes-11-3919-2026
- **Alaska MET Toolkit** — 3-km HRRR Alaska domain regridded onto the 2-km
  WTK-LED Alaska grid, 2019–2025. Dataset: https://doi.org/10.25984/3441605;
  Bodini, Buster & Turner (2026), *ESSD* preprint,
  https://doi.org/10.5194/essd-2026-680

Both use native-level (``wrfnat``) files at forecast hour 02 (``f02``): f00
carries data-assimilation artifacts, so f02 is used as the analysis hour.
Hours whose f02 file is missing on S3 are taken from the f03–f06 forecasts of
the preceding cycles; hours still missing are nearest-neighbour filled in time,
and both cases are flagged in the ``fill_flag`` dataset of the output file.


Which class to use
------------------

``wtk.to_h5.hrrr_to_h5.HRRRtoH5``
    Writes the ``.h5`` on the **native HRRR grid**, subset by the sites listed
    in the meta file. Also exposed on the command line as
    ``wtk convert-to-h5 ... hrrr_to_h5``.

``wtk.to_h5.regridded_hrrr_to_h5.RegriddedHRRRtoH5``
    Nearest-neighbour **regrids** every HRRR field onto an arbitrary target grid
    given by the meta file (used for the MET Toolkits so they share the WTK-LED
    grid). The regridding index is cached (``cache_pattern``) after the first
    time step.

Selecting the domain
--------------------

The daily HRRR directories on S3 are laid out as
``hrrr.YYYYMMDD/<region>/hrrr.tHHz.wrfnatfFF[.ak].grib2``. Pass:

================  ===========  ==========================
Dataset           ``region``   ``suffix``
================  ===========  ==========================
CONUS (default)   ``conus``    ``.wrfnatf02.grib2``
Alaska            ``alaska``   ``.wrfnatf02.ak.grib2``
================  ===========  ==========================

Command line::

    wtk convert-to-h5 -h5 hrrr_alaska_2021.h5 -meta wtk_meta.csv \
        hrrr_to_h5 --region alaska --suffix .wrfnatf02.ak.grib2 --tmp_dir $TMPDIR

Python (see ``process_single_year_hrrr.py``)::

    from wtk.to_h5.regridded_hrrr_to_h5 import RegriddedHRRRtoH5

    RegriddedHRRRtoH5.run("hrrr_nat_f02_alaska_2021.h5", "wtk_meta.csv",
                          year=2021, region="alaska",
                          suffix=".wrfnatf02.ak.grib2",
                          tmp_dir="/scratch/$USER",
                          cache_pattern="extra_data/{array_name}_2021.pkl")


Output variables
----------------

With ``var_attr_path=None`` the variables in
``wtk.variable_attributes.HRRR_WTK_GRID_VARS`` are written:

.. list-table::
    :widths: auto
    :header-rows: 1

    * - WTK variable
      - HRRR GRIB2 short name
      - Heights (m)
    * - windspeed_*m, winddirection_*m
      - u, v (hybrid levels, interpolated)
      - 10, 20, 40, 60, 80, 100, 120, 140, 160, 180, 200, 220, 240, 260, 280,
        300, 400, 500
    * - temperature_*m
      - t
      - same as wind
    * - pressure_*m
      - pres
      - 100, 200, 300
    * - pressure_0m
      - sp
      - surface
    * - temperature_2m
      - t2m
      - 2
    * - relativehumidity_2m
      - r2 (computed from d2m/t2m when r2 is absent)
      - 2
    * - specifichumidity_2m
      - sh2
      - 2
    * - precipitationrate_0m
      - prate
      - surface
    * - skin_temperature
      - skt (surface ``t``)
      - surface
    * - sensible_heat_flux, latent_heat_flux
      - ishf, slhtf
      - surface
    * - friction_velocity_2m
      - fricv
      - surface
    * - boundary_layer_height
      - blh
      - surface
    * - roughness_length
      - fsr
      - surface

Variables that do not exist in older HRRR versions are written as NaN rather
than aborting the run. A different variable set can be supplied as a JSON
file via ``var_attr_path`` (same structure as ``HRRR_WTK_GRID_VARS``).


Files in this directory
-----------------------

``extract_wtk_meta.py``
    Builds ``extra_data/wtk_meta.csv`` (the target grid) from an existing
    WTK-style ``.h5`` file.
``process_single_year_hrrr.py``
    Driver for one year; ``WTK_REGION=conus|alaska`` and ``WTK_OUT_DIR``
    select the dataset and output location.
``launch_hrrr_processing.slurm`` / ``kickoff_processing.sh``
    SLURM wrapper and submit-one-job-per-year helper. One year takes several
    days on one node (dominated by S3 download and GRIB decoding), so years
    are processed as independent jobs.

Dependencies beyond ``wtk``: ``cfgrib`` and ``eccodes`` (``conda install -c
conda-forge cfgrib``) for reading GRIB2, and ``s3fs``/``NREL-cloud_fs`` for
anonymous S3 access.
