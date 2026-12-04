********************************************************
wtk: wind and weather resource data post-processing tool
********************************************************

.. image:: https://github.com/NatLabRockies/wtk/workflows/Lint%20Code%20Base/badge.svg
    :target: https://github.com/NatLabRockies/wtk/actions?query=workflow%3A%22Lint+Code+Base%22

.. image:: https://img.shields.io/badge/License-BSD_3--Clause-blue.svg
    :target: https://github.com/NatLabRockies/wtk/blob/main/LICENSE

.. inclusion-intro

NLR Software Record SWR-27-022. Released under the BSD 3-Clause license
(see ``LICENSE``); see also ``DISCLAIMER.md``.

``wtk`` is the post-processing toolset the National Laboratory of the Rockies
(NLR) uses to turn numerical weather prediction output into the standard NLR
wind/weather resource data format: `rex <https://github.com/NatLabRockies/rex>`_
/ `reV <https://github.com/NatLabRockies/reV>`_ compliant time-series HDF5
(``.h5``) files, as distributed through the `Wind Resource Database
<https://wrdb.nlr.gov/>`_ (WRDB) and the `Open Energy Data Initiative
<https://data.openei.org>`_ (OEDI).

It is the pipeline behind the WRDB flagship datasets: the **WIND Toolkit**
(WTK and WTK-LED) and the **Meteorology, Energy, and Transmission (MET)
Toolkit** datasets for CONUS, Alaska and Hawaii.

Supported inputs
================

- **HRRR** GRIB2 files, read directly from the NOAA Open Data S3 bucket
  (``s3://noaa-hrrr-bdp-pds/``), for the CONUS and Alaska domains.
- **WRF** netCDF output — two-step pipeline WRF → WTK ``.nc`` → ``.h5``.
- **ERA5** netCDF files.

Datasets produced with ``wtk``
==============================

.. list-table::
    :widths: 18 22 22 38
    :header-rows: 1

    * - Dataset
      - Source / coverage
      - ``wtk`` pathway
      - Data & references
    * - **WIND Toolkit** (WTK / WTK-LED)
      - WRF, 2 km, 5-min output over CONUS (plus offshore and
        international extensions)
      - WRF pipeline — `examples/WRF <examples/WRF>`_
      - https://www.nlr.gov/grid/wind-toolkit.html ·
        Draxl et al. (2015), *Appl. Energy*, 151, 355–366,
        https://doi.org/10.1016/j.apenergy.2015.03.121
    * - **HRRR MET Toolkit** (CONUS)
      - NOAA HRRR, 3 km native levels (f02), regridded to the 2-km WIND
        Toolkit grid; hourly, 2015–present
      - ``RegriddedHRRRtoH5`` — `examples/HRRR <examples/HRRR>`_
      - `OEDI <https://data.openei.org/submissions/8636>`_ ·
        Bodini et al. (2026), *Wind Energ. Sci.*, 11, 3919–3948,
        https://doi.org/10.5194/wes-11-3919-2026
    * - **Alaska MET Toolkit**
      - NOAA HRRR-Alaska, 3 km native levels (f02), regridded to 2 km;
        hourly, 2019–2025
      - ``RegriddedHRRRtoH5`` with ``region='alaska'`` —
        `examples/HRRR <examples/HRRR>`_
      - https://doi.org/10.25984/3441605 ·
        Bodini, Buster & Turner (2026), *ESSD* (in review),
        https://doi.org/10.5194/essd-2026-680
    * - **Hawaii MET Toolkit**
      - WRF 4.2.1, 2 km, 5-min output, 2000–2025 (succeeds NOW-23 Hawaii)
      - WRF pipeline —
        `examples/WRF/hawaii_met_toolkit <examples/WRF/hawaii_met_toolkit>`_
      - `OEDI <https://data.openei.org/submissions/8686>`_ ·
        Bodini (2026), *The Hawaii MET Toolkit*, NLR/TP-5000-99655,
        https://doi.org/10.66816/tp2200437
        (`PDF <https://docs.nlr.gov/docs/fy26osti/99655.pdf>`_)

The NOW-23 offshore dataset and other regional WRF-based datasets were built
with the same WRF pipeline.

Installing wtk
==============

Option 1: Install from GitHub
-----------------------------

.. code-block:: bash

    conda create -n wtk python=3.11
    conda activate wtk
    # recommended for HRRR processing (GRIB2 decoding)
    conda install -c conda-forge xarray dask netCDF4 bottleneck cfgrib
    pip install git+https://github.com/NatLabRockies/wtk.git

Option 2: Clone repo (recommended for developers)
-------------------------------------------------

.. code-block:: bash

    git clone https://github.com/NatLabRockies/wtk.git
    cd wtk
    pip install -e .          # add [dev] for linting extras

Check the install with ``wtk --help``.

Running on HPC
--------------

``wtk`` is routinely run on NLR's Kestrel system with SLURM; example
submission scripts are in ``examples/``. The HRRR pathway streams GRIB2 files
from S3 (anonymous access) into a scratch directory (``--tmp_dir``), so a node
with network access and a few hundred GB of local scratch is needed. One year
of HRRR CONUS takes about 6 days on one node.

Usage
=====

All functionality is exposed through the ``wtk`` CLI (``wtk --help``) and the
classes in ``wtk.to_h5``.

Post-processing HRRR
--------------------

Annual ``reV`` compliant ``.h5`` on the native HRRR grid::

    wtk convert-to-h5 -h5 <out.h5> -meta <meta.csv> hrrr_to_h5 \
        --region conus|alaska --suffix .wrfnatf02[.ak].grib2 --tmp_dir <scratch>

or regridded onto an arbitrary target grid with
``wtk.to_h5.regridded_hrrr_to_h5.RegriddedHRRRtoH5`` — see ``examples/HRRR``
for the production drivers and the output variable list.

Post-processing WRF
-------------------

1. WRF output → WTK ``.nc`` (one file per time step)::

       wtk run-wrf-to-wtk -wrf <wrf_dir> -wtk <wtk_nc_dir> -size <GB> -vap <wtk_attrs.json>

2. WTK ``.nc`` → ``reV`` compliant ``.h5``::

       wtk convert-to-h5 -h5 <out.h5> -meta <meta.csv> -vap <h5_attrs.json> \
           wtk-to-h5 nc-to-h5 -nc <wtk_nc_dir>

See ``examples/WRF`` for the data formats and
``examples/WRF/hawaii_met_toolkit`` for a complete production configuration.

Post-processing ERA5
--------------------

``wtk convert-to-h5 <options> era5_to_h5``

Conventions
===========

``winddirection_*`` in all output files is earth-relative: degrees clockwise
from true (geographic) north at each grid point, meteorological convention
(direction the wind blows *from*; 0 = from N, 90 = from E). It is computed
from the U/V components after rotating them from the model's grid-relative
frame to true east/north, never from lon/lat degree differences. Line or
site azimuths compared against it should therefore be geodesic bearings
(e.g. ``pyproj.Geod.inv``), not angles taken in a projected CRS.

Citing wtk
==========

NLR Software Record SWR-27-022 (a DOI will be issued through DOE CODE).

Please cite this repository together with the paper or report describing the
dataset you build on (table above).

Acknowledgements
================

``wtk`` was originally developed by Michael Rossol for the WIND Toolkit and
later extended by Grant Buster, Paul Pinchuk, Ethan Young and Nicola Bodini.

This work was authored by the National Laboratory of the Rockies for the U.S.
Department of Energy (DOE), operated under Contract No. DE-AC36-08GO28308.
Funding provided by the U.S. Department of Energy Office of Critical Minerals
and Energy Innovation, Integrated Energy Systems Office. The views expressed
herein do not necessarily represent the views of the DOE or the U.S.
Government.
