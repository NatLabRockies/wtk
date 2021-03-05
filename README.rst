***
wtk
***



.. inclusion-intro

wtk command line tools
======================

- `wtk <>`_

Using Eagle Module
==================

If you would like to run wtk on Eagle (NREL's HPC) you can use a pre-compiled
module:

.. code-block:: bash

    module use /shared-projects/wtk_5min/modulefiles
    module load wtk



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

wtk is a post-processing toolset used to convert WRF outputsinto
WIND Toolkit .nc and `reV <github.com/nrel/reV>`_ compliant .h5 files.

wtk command line tools
======================

- `wtk <https://nrel.github.io/wtk/cli.html#wtk>`_

Running wtk
-----------

`wtk` is a 2-3 step process depending on which output variables you want:

1. `wtk run-wrf-to-wtk`: Convert WRF ouptut to wtk .nc files
2. `wtk precip-rate`: Optional step to compute precipitation rate from
   precipitation
3. `wtk convert-to-h5`: Combine wtk .nc files into a time-series .h5 file

Using Eagle Env
===============

If you would like to run `wtk` on Eagle (NREL's HPC) you can use a pre-compiled
conda env:

.. code-block:: bash

    conda activate /shared-projects/wtk_5min/modulefiles/conda_env

or

.. code-block:: bash

    source activate /shared-projects/wtk_5min/modulefiles/conda_env

or module:

.. code-block:: bash

    module use /shared-projects/wtk_5min/modulefiles
    module load wtk

**NOTE: Loading the wtk module can take several minutes**

Installing wtk
==============

Option 1: Install from PIP or Conda (recommended for analysts):
---------------------------------------------------------------

1. Create a new environment:
    ``conda create --name wtk``

2. Activate directory:
    ``conda activate wtk``

3. Install wtk:
    1) ``pip install NREL-wtk`` or
    2) ``conda install nrel-wtk --channel=nrel``

       - NOTE: If you install using conda and want to use `HSDS <https://github.com/NREL/hsds-examples>`_
         you will also need to install h5pyd manually: ``pip install h5pyd``

Option 2: Clone repo (recommended for developers)
-------------------------------------------------

1. from home dir, ``git clone https://github.com/NREL/wtk.git``
    1) enter github username
    2) enter github password

2. Create ``wtk`` environment and install package
    1) Create a conda env: ``conda create -n wtk``
    2) Run the command: ``conda activate wtk``
    3) cd into the repo cloned in 1.
    4) prior to running ``pip`` below, make sure the branch is correct (install
       from master!)
    5) Install ``wtk`` and its dependencies by running:
       ``pip install .`` (or ``pip install -e .`` if running a dev branch
       or working on the source code)

3. Check that ``wtk`` was installed successfully
    1) From any directory, run the following commands. This should return the
       help pages for the CLI's.

        - ``wtk``
