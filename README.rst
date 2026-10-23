*******************************************************
Welcome to the WIND Toolkit post-processing (wtk) tool!
*******************************************************

.. image:: https://github.com/NatLabRockies/wtk/workflows/Lint%20Code%20Base/badge.svg
    :target: https://github.com/NatLabRockies/wtk/actions?query=workflow%3A%22Lint+Code+Base%22

.. image:: https://img.shields.io/badge/License-BSD_3--Clause-blue.svg
    :target: https://github.com/NatLabRockies/wtk/blob/main/LICENSE

.. inclusion-intro

``wtk`` is the post-processing toolset used at the National Laboratory of the
Rockies (NLR, formerly NREL) to convert numerical weather prediction output
into the standard NLR wind/weather resource data format: `reV
<https://github.com/NatLabRockies/reV>`_ / `rex
<https://github.com/NatLabRockies/rex>`_ compliant time-series HDF5 (``.h5``)
files, as served on the `National Wind Resource Database
<https://www.nrel.gov/grid/wind-toolkit.html>`_ (NWRDB) and on the
`Open Energy Data Initiative <https://data.openei.org>`_ (OEDI).

Supported inputs:

- **WRF** netCDF output (WIND Toolkit, WTK-LED, NOW-23, Hawaii MET Toolkit,
  ...) — two-step pipeline WRF → WTK ``.nc`` → ``.h5``
- **HRRR** GRIB2 files read directly from the NOAA Open Data S3 bucket, for
  the CONUS and Alaska domains (HRRR MET Toolkit, Alaska MET Toolkit)
- **ERA5** netCDF files

Datasets produced with ``wtk``
==============================

The three current NWRDB flagship datasets were produced with this code; the
exact configuration for each is in ``examples/``:

.. list-table::
    :widths: auto
    :header-rows: 1

    * - Dataset
      - Source model
      - ``wtk`` pathway
      - Reference
    * - HRRR MET Toolkit (CONUS)
      - HRRR 3 km, native levels, f02
      - ``RegriddedHRRRtoH5`` (`examples/HRRR <examples/HRRR>`_)
      - Bodini et al. (2026), Wind Energ. Sci., 11, 3919–3948,
        https://doi.org/10.5194/wes-11-3919-2026
    * - Alaska MET Toolkit
      - HRRR-Alaska 3 km, native levels, f02
      - ``RegriddedHRRRtoH5`` with ``region='alaska'``
        (`examples/HRRR <examples/HRRR>`_)
      - Bodini, Buster & Turner (2026), ESSD preprint,
        https://doi.org/10.5194/essd-2026-680; data
        https://doi.org/10.25984/3441605
    * - Hawaii MET Toolkit
      - WRF, 5 min
      - WRF pipeline (`examples/WRF/hawaii_met_toolkit
        <examples/WRF/hawaii_met_toolkit>`_)
      - Bodini (2026), NLR/TP-5000-99655

Installing wtk
==============

Option 1: Install from GitHub
-----------------------------
1. Create and activate a new environment:
    ``conda create -n wtk python=3.11 && conda activate wtk``

2. Optional but recommended for HRRR processing (GRIB2 decoding):
    ``conda install -c conda-forge xarray dask netCDF4 bottleneck cfgrib``

3. Install wtk:
    ``pip install git+https://github.com/NatLabRockies/wtk.git``

Option 2: Clone repo (recommended for developers)
-------------------------------------------------

1. ``git clone https://github.com/NatLabRockies/wtk.git``

2. Create the ``wtk`` environment as above, ``cd`` into the clone and run
   ``pip install -e .`` (add ``[dev]`` for linting/test extras).

3. Check that ``wtk`` was installed successfully: from any directory, ``wtk``
   should print the CLI help.

Running on HPC
--------------

``wtk`` is routinely run on NLR's Kestrel system with SLURM; example
submission scripts are in ``examples/HRRR``. The HRRR pathway streams GRIB2
files from ``s3://noaa-hrrr-bdp-pds/`` (anonymous access) into a scratch
directory (``--tmp_dir`` / ``tmp_dir``), so a node with network access and a
few hundred GB of local scratch is needed.

wtk command line tools
======================

All functionality is exposed through the ``wtk`` CLI (``wtk --help``) and the
underlying classes in ``wtk.to_h5``.

Post-processing WRF
-------------------

Using ``wtk`` to post-process WRF runs is a 2 step process:

1. Convert WRF outputs to WTK ``.nc`` files (one file per time step and
   variable set):
   ``wtk run-wrf-to-wtk -wrf <wrf_dir> -wtk <wtk_nc_dir> -size <GB> -vap <wtk_attrs.json>``

2. Combine WTK ``.nc`` files into a ``reV`` compliant time-series ``.h5``
   file:
   ``wtk convert-to-h5 -h5 <out.h5> -meta <meta.csv> -vap <h5_attrs.json> wtk_to_h5 nc_to_h5 -nc <wtk_nc_dir>``

See ``examples/WRF`` for the data formats and ``examples/WRF/hawaii_met_toolkit``
for a complete configuration.

Post-processing HRRR
--------------------

Combine HRRR ``.grib2`` files into a ``reV`` compliant annual time-series
``.h5`` file, on the native HRRR grid:

``wtk convert-to-h5 -h5 <out.h5> -meta <meta.csv> hrrr_to_h5 --region conus|alaska --suffix .wrfnatf02[.ak].grib2 --tmp_dir <scratch>``

or regridded onto an arbitrary target grid with
``wtk.to_h5.regridded_hrrr_to_h5.RegriddedHRRRtoH5`` (see ``examples/HRRR``).

Post-processing ERA5
--------------------

Combine ERA5 ``.nc`` files into a ``reV`` compliant time-series ``.h5`` file:
``wtk convert-to-h5 <options> era5_to_h5``

Citing wtk
==========

If you use ``wtk`` please cite this repository and the paper describing the
dataset you build on (see table above).

Acknowledgements
================

``wtk`` was originally developed by Michael Rossol (NREL) for the WIND
Toolkit and later extended by Grant Buster, Paul Pinchuk, Ethan Young and
Nicola Bodini (NLR). This work was authored by the National Laboratory of the
Rockies, operated by Alliance for Sustainable Energy, LLC, for the U.S.
Department of Energy (DOE) under Contract No. DE-AC36-08GO28308. Funding
provided by the U.S. Department of Energy Office of Energy Efficiency and
Renewable Energy Wind Energy Technologies Office. The views expressed in the
repository do not necessarily represent the views of the DOE or the U.S.
Government.
