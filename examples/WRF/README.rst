Weather Research and Forecasting Model (WRF) Post-processing
============================================================

The `wtk` provides post-processing tool to convert Weather Research and
Forecasting (WRF) outputs into wind resource data used by the System Advisor
Model (SAM) and the Renewable Energy Potential (reV) models. WRF
post-processing is a two step process:

1) Convert WRF outputs into WTK .nc files
2) Combine WTK .nc files into `reV` compliant time-series .h5 files

wtk CLI
-------

The `wtk` command line utility provides the following options and commands:

.. code-block:: bash

  Usage: wtk [OPTIONS] COMMAND [ARGS]...

    WTK command line interface

  Options:
    -v, --verbose  Flag to turn on debug logging.
    --help         Show this message and exit.

  Commands:
    check                Check WRF and WTK .nc files.
    combine              Combine two WTK domain .h5 files into a new .h5 file
    convert-to-h5        Create .h5 timeseries file from WTK .nc files
    extract-lat-lons     Extract Lat Lons from wrf .nc file
    format-wtk-dirs      Command line interface to copy WTK .nc files into...
    missing              Check for missing .nc files
    precip-rate          Command line interface to calculate precipitation...
    qa-qc-h5             QA/QC desired datasets in WTK .h5 file using given...
    remove-failed-files  Delete all failed check files in provided .json...
    run-wrf-to-wtk       Process WRF .nc files into WTK .nc files
    summarize-wrf        Scan WRF and WTK directories to determine how many...
    summarize-wtk        Summarize WTK files in wtk_root: - Number of
                        complete...

A typical post-processing run would use the following commands:

.. code-block:: bash

  Usage: wtk extract-lat-lons [OPTIONS]

    Extract Lat Lons from wrf .nc file

  Options:
    -wrf, --wrf_path PATH  path to WRF .nc file to extract lat, lons from
                          [required]
    -out, --out_path PATH  Path to .nc file to dump lat lon variables to
                          [required]
    -ts, --timestep INT    Timestep to extract, if None assumes a single
                          timestep exists in the .nc file
    --help                 Show this message and exit.

.. code-block:: bash

  Usage: wtk run-wrf-to-wtk [OPTIONS]

    Process WRF .nc files into WTK .nc files

  Options:
    -wrf, --wrf_dir PATH          Path to directory with WRF .nc files
                                  [required]
    -wtk, --wtk_dir PATH          Path to directory with WTK .nc files
                                  [required]
    -size, --wrf_file_size FLOAT  Minimum WRF file size in GB  [required]
    -f, --file_prefix TEXT        WRF output file prefix  [default:
                                  auxhist2_d04]
    -vap, --var_attr_path PATH    Path for WTK variable attributes
    -freq, --freq TEXT            Optional frequency at which to post-process
                                  files
    -w, --max_workers INTEGER     Number of workers use  [default: 1]
    -ts, --timesteps INTLIST      List of timesteps to extract from WRF .nc,
                                  None if all in file
    -d, --dims STRLIST            List of WRF dimensions that correspond to:
                                  ["time", "south_north", "west_east",
                                  "datelength"]
    -tf, --time_format TEXT       Format of timestamp in file name  [default:
                                  %Y-%m-%d_%H_%M_%S]
    -ll, --lat_lon PATH           If lat_lon not in wrf files, path to .nc file
                                  with lat and lon arrays
    -pd, --process_dir PATH       Temporary directory into which output files
                                  will be processed before moving to final
                                  location
    --help                        Show this message and exit.

.. code-block:: bash

  Usage: wtk convert-to-h5 [OPTIONS] COMMAND [ARGS]...

    Create .h5 time-series file from WTK .nc files

  Options:
    -h5, --h5_path PATH         Path at which to create .h5 file  [required]
    -meta, --meta_path PATH     Path to .csv meta data file  [required]
    -ll, --lat_lon_path PATH    Path to .nc file containing lat_lon arrays
                                [required]
    -vap, --var_attr_path PATH  Path to json file with variable meta data:(name,
                                dtype, scale_factor, units)This file defines
                                which variables to transfer to .h5 file
    -pd, --process_dir PATH     Temporary directory into which output files will
                                be processed before moving to final location
    -fo, --flatten_order TEXT   flatten order kwarg, default = 'F' (column
                                major), 'C' is row major  [default: F]
    -w, --max_workers INT       Number of workers to use in parallel, default is
                                all available
    -rm, --clobber              Delete file if it exists and re-create
    --help                      Show this message and exit.

  Commands:
    era5-to-h5  Create annual ERA5 .h5 time-series file from ERA5 .nc files
    hrrr-to-h5  Create annual HRRR .h5 time-series file from HRRR .GRIB files
    wtk-to-h5   Create WTK .h5 time-series file from WTK .nc files.

Data Format
-----------

WRF Output
++++++++++

`wtk` can post-process WRF netCDF4 formatted files. It is prefered that WRF is
configured to output a single file for every timestep desired, but can handle
files output with multiple timesteps if needed.

WTK .nc files
+++++++++++++

`wtk run-wrf-to-wtk`
