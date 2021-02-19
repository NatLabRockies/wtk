***
WTK
***

WTK is a post-processing tool set used to convert WRF output into
WIND Toolkit output and `reV <github.com/nrel/reV>`_ compliant .h5 files.

.. inclusion-intro

WTK command line tools
======================

- `WTK <>`_

Using Eagle Module
==================

If you would like to run WTK on Eagle (NREL's HPC) you can use a pre-compiled
module:

.. code-block:: bash

    module use /shared-projects/wtk_5min/modulefiles
    module load WTK

Running WTK
-----------

WTK is a 2-3 step process depending on which output variables you want:

1) run-wrf-to-wtk: Convert WRF ouptut to WTK .nc files
2) precip-rate: Optional step to compute precipitation rate from precipitation
3) convert-to-h5: Combine WTK .nc files into a time-series .h5 file

Installing WTK
==============

Option 1: PIP Install (recommended for users):
-------------------------------------------------

1. Create a new environment:
    ``conda create --name wtk``
2. Activate directory:
    ``conda activate wtk``
3. Install WTK:
    ``pip install git+ssh://github.nrel.gov:wind-toolkit/WTK.git`` or
    ``pip install git+https://github.nrel.gov/wind-toolkit/WTK.git``

Option 2: Clone repo (recommended for developers)
-------------------------------------------------

1. from home dir, ``git clone https://github.nrel.gov/wind-toolkit/WTK.git``
    1) enter github username
    2) enter github password

2. Install WTK environment and modules (using conda)
    1) cd into WTK repo cloned above
    2) cd into ``bin/``
    3) run the command: ``conda env create -f wtk.yml``. If conda can't find
       any packages, try removing them from the yml file.
    4) run the command: ``conda activate wtk``
    5) prior to running ``pip`` below, make sure branch is correct (install
       from master!)
    6) cd back to the WTK repo (where setup.py is located)
    7) install pre-commit: ``pre-commit install``
    8) run ``pip install .`` (or ``pip install -e .`` if running a dev branch
       or working on the source code)

3. Check that WTK was installed successfully
    1) From any directory, run the following commands. This should return the
       help pages for the CLI's.
            - ``WTK``
