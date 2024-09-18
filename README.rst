*******************************************************
Welcome to the WIND Toolkit post-processing (wtk) tool!
*******************************************************

.. image:: https://github.com/NREL/wtk/workflows/Documentation/badge.svg
    :target: https://nrel.github.io/wtk/

.. image:: https://github.com/NREL/wtk/workflows/Pytests/badge.svg
    :target: https://github.com/NREL/wtk/actions?query=workflow%3A%22Pytests%22

.. image:: https://github.com/NREL/wtk/workflows/Lint%20Code%20Base/badge.svg
    :target: https://github.com/NREL/wtk/actions?query=workflow%3A%22Lint+Code+Base%22

.. image:: https://img.shields.io/pypi/pyversions/NREL-wtk.svg
    :target: https://pypi.org/project/NREL-wtk/

.. image:: https://badge.fury.io/py/NREL-wtk.svg
    :target: https://badge.fury.io/py/NREL-wtk

.. image:: https://anaconda.org/nrel/nrel-wtk/badges/version.svg
    :target: https://anaconda.org/nrel/nrel-wtk

.. image:: https://anaconda.org/nrel/nrel-wtk/badges/license.svg
    :target: https://anaconda.org/nrel/nrel-wtk

.. image:: https://codecov.io/gh/nrel/wtk/branch/master/graph/badge.svg?token=WQ95L11SRS
    :target: https://codecov.io/gh/nrel/wtk

.. image:: https://mybinder.org/badge_logo.svg
    :target: https://mybinder.org/v2/gh/NREL/wtk/master

.. image:: https://zenodo.org/badge/253541811.svg
   :target: https://zenodo.org/badge/latestdoi/253541811

.. inclusion-intro

wtk is a post-processing toolset used to convert WRF outputs into
WIND Toolkit .nc and `reV <github.com/nrel/reV>`_ compliant .h5 files.

Installing wtk
==============

.. IF Repo is open-sourced...
.. Option 1: Install from PIP or Conda (recommended for analysts):
.. ---------------------------------------------------------------

.. 1. Create a new environment:
..     ``conda create --name wtk``

.. 2. Activate directory:
..     ``conda activate wtk``

.. 3. Install wtk:
..     1) ``pip install NREL-wtk`` or
..     2) ``conda install nrel-wtk --channel=nrel``

..        - NOTE: If you install using conda and want to use `HSDS <https://github.com/NREL/hsds-examples>`_
..          you will also need to install h5pyd manually: ``pip install h5pyd``

Option 1: Install from PIP:
---------------------------
1. Create a new environment:
    ``conda create --name wtk``

2. Activate directory:
    ``conda activate wtk``

3. Install wtk:
    1) ``pip install git+ssh://git@github.com/NREL/wtk.git``

Option 2: Clone repo (recommended for developers)
-------------------------------------------------

1. from home dir, ``git clone git@github.com:NREL/wtk.git``

2. Create ``wtk`` environment and install package
    1) Create a conda env: ``conda create -n wtk``
    2) Run the command: ``conda activate wtk``
    3) Optional (good for HRRR processing), install ``netcdf`` and ``cfgrib`` dependencies: ``conda install -c conda-forge xarray dask netCDF4 bottleneck cfgrib``
    4) cd into the repo cloned in 1.
    5) prior to running ``pip`` below, make sure the branch is correct (install
       from main!)
    6) Install ``wtk`` and its dependencies by running:
       ``pip install .`` (or ``pip install -e .`` if running a dev branch
       or working on the source code)

3. Check that ``wtk`` was installed successfully
    1) From any directory, run the following commands. This should return the
       help pages for the CLI's.

        - ``wtk``


Using Eagle Env
===============

If you would like to run `wtk` on Eagle (NREL's HPC) you can use a pre-compiled
conda env:

.. code-block:: bash

    conda activate /shared-projects/wtk-led/modulefiles/conda_env

or

.. code-block:: bash

    source activate /shared-projects/wtk-led/modulefiles/conda_env


wtk command line tools
======================

- `wtk <https://nrel.github.io/wtk/cli.html#wtk>`_

Running wtk
-----------

Post-processing WRF
^^^^^^^^^^^^^^^^^^^

Using `wtk` to post-process WRF runs is a 2 step process:

1. Convert WRF ouputs to wtk .nc files
  - `wtk run-wrf-to-wtk`

2. Combine wtk .nc files into a `reV` compliant time-series .h5 file
  - `wtk convert-to-h5 <options> wtk_to_h5`

Post-processing ERA5
^^^^^^^^^^^^^^^^^^^^

Using `wtk` to post-process ERA5 reanalysis data:

1. Combine ERA5 .nc files into a `reV` compliant time-series .h5 file
  - `wtk convert-to-h5 <options> era5_to_h5`

Post-processing HRRR
^^^^^^^^^^^^^^^^^^^^

Using `wtk` to post-process HRRR data:

1. Combine HRRR .grib2 files into a `reV` compliant time-series .h5 file
  - `wtk convert-to-h5 <options> hrrr_to_h5`
