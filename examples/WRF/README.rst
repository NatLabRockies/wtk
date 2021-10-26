Weather Research and Forecasting Model (WRF) Post-processing
============================================================

The ``wtk`` provides a post-processing tool to convert Weather Research and
Forecasting (WRF) outputs into wind resource data used by the System Advisor
Model (SAM) and the Renewable Energy Potential (reV) models.


Data Format
-----------

Below are the standard formats of the data handles used in the ``wtk``
post-process pipeline.

WRF Output
++++++++++

``wtk`` can post-process WRF netCDF4 formatted files. It is preferred that WRF
is configured to output a single file for every timestep desired, but can handle
files output with multiple timesteps if needed.

WTK .nc files
+++++++++++++

The files produced by ``wtk run-wrf-to-wtk`` are in netCDF4 format and contain
the requested post-processed variables saved as a 2D array with dimensions
(latitude, longitude). Each file represents a single timestep and each variable
is for a single height above ground level (hub-height).

WTK .h5 files
+++++++++++++

The final products of the ``wtk`` post-processing pipeline are ``reV``
compliant time-series formatted .h5 files. These files contain all of the
desired variables in 2D time-series arrays with dimensions (time, site). The
length of the time-series is typically a year or a month with the temporal
resolution being either that of the WRF model or hourly. Each variable again
represents a single height above ground level (hub-height).

Monthly and hourly .h5 files typically contain all of the post-processed
variables. Annual .h5 files saved at 5min temporal resolution are most often
broken up into files containing variables at each hub-height. This is done to
keep each .h5 file at a reasonable size (< 5TB).


WTK variables
-------------

The ``wtk`` post-process pipeline is able to compute the following variables:

.. list-table:: WTK Computed Variables
    :widths: auto
    :header-rows: 1

    * - WTK Variable
      - WRF Variables Computed From
      - Height(s)
    * - pressure_*m
      - PHB, PH, HGT, P, PB
      - height > 20m
    * - pressure_0m
      - PSFC
      - 0m
    * - relativehumidity_2m
      - Q2, T2, PSFC
      - 2m
    * - temperature_*m
      - PHB, PH, HGT, P, PB, T
      - height > 20m
    * - temperature_2m
      - T2
      - 2m
    * - winddirection_*m
      - PHB, PH, HGT, U, V
      - height > 20m
    * - winddirection_10m
      - U10, V10
      - 10m
    * - windspeed_*m
      - PHB, PH, HGT, U, V
      - height > 20m
    * - windspeed_10m
      - U10, V10
      - 10m
    * - virtual_potential_temperature_*m
      - PHB, PH, HGT, T, QVAPOR
      - height > 20m
    * - virtual_potential_temperature_2m
      - T2, Q2
      - 2m

The ``wtk`` post-processing pipeline is also able to directly pass through
variables from WRF. These are some of the most common variables that are passed
through:

.. list-table:: WTK Pass Through Variable
    :widths: auto
    :header-rows: 1

    * - WTK Variable
      - WRF Variable
    * - inversemoninobukhovlength_2m
      - RMOL
    * - surface_sea_temperature
      - SST
    * - friction_velocity_2m
      - UST
    * - surface_heat_flux
      - HFX
    * - skin_temperature
      - TSK
    * - boundary_layer_height
      - PBLH
    * - roughness_length
      - Z0

Lastly, the ``wtk`` post-processing pipeline is able to interpolate a few 3D
pass-through variables:

.. list-table:: WTK Interpolated Pass Through Variables
    :widths: auto
    :header-rows: 1

    * - WTK Variable
      - WRF Variable
      - Heights
    * - turbulent_kinetic_energy_*m
      - TKE
      - heights > 20m
    * - vertical_windspeed_*m
      - W
      - heights > 20m
    * - water_vapor_mixing_ratio_*m
      - QVAPOR
      - heights > 20m


Post-processing pipeline
------------------------

WRF post-processing is a two step process:

1) Extract Lat Lons from WRF output file, WRF input file, or metem file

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

- This file is used to generate the meta data table/mask used to create the
  .h5 file
- If the WRF output files do not contain ``XLAT``, ``XLON``, or ``HGT`` this
  file must be supplied during WRF post-processing, this is not recommended and
  will be deprecated in the future!

2) Convert WRF outputs into WTK .nc files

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
    -w, --max_workers INTEGER     Number of workers use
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

- ``wrf_file_size`` is the expected size of "complete" WRF output files. Files
  with size < ``wrf_file_size`` are assumed to be either incomplete or corrupted
  and are not post-processed
- ``var_attr_path`` is a .json file containing the variables to post-process
  and their attributes. If not supplied the default variables will be
  post-processed. These are stored in ``wtk.variable_attributes.WTK_VARS``.
- ``freq`` can be used to post-process a subset of files at a lower temporal
  frequency than WRF was run (e.g., post-process only the hourly outputs from
  the complete set of 5-minute outputs)
- ``time_format`` is only needed if ``times`` is not in the WRF output file.
  ``time_format`` should match the format of the timestamp used in the file name.
- ``lat_lon_path`` is required if ``XLAT``, ``XLON``, and/or ``HGT`` are not
  in the WRF output files which is not preferred and will be deprecated in a
  future release.  If absolutely needed this should point to the file created
  in (1)
- ``max_workers`` defines the number of parallel workers to use during
  post-processing. It can be estimated as
  ``max_workers = (avail mem / wrf_file_size) * 2``. By default all available
  CPUs will be used.

1) Combine WTK .nc files into ``reV`` compliant time-series .h5 files

.. code-block:: bash

  Usage: wtk convert-to-h5 [OPTIONS] COMMAND [ARGS]...

    Create .h5 time-series file from WTK .nc files

  Options:
    -h5, --h5_path PATH         Path at which to create .h5 file  [required]
    -meta, --meta_path PATH     Path to .csv meta data file  [required]
    -vap, --var_attr_path PATH  Path to json file with variable meta data:
                                (name, dtype, scale_factor, units) This file
                                defines which variables to transfer to .h5 file
    -pd, --process_dir PATH     Temporary directory into which output files
                                will be processed before moving to final
                                location
    -fo, --flatten_order TEXT   flatten order kwarg, default = 'F' (column
                                major), 'C' is row major  [default: F]
    -w, --max_workers INT       Number of workers to use in parallel, default
                                is all available
    -rm, --clobber              Delete file if it exists and re-create
    --help                      Show this message and exit.

  Commands:
    wtk-to-h5   Create WTK .h5 time-series file from WTK .nc files.

  Options:
    -tf, --time_format TEXT  datetime timestamp format  [default:
                            %Y-%m-%d_%H_%M_%S]
    -ll, --lat_lon_path PATH    Path to .nc file containing lat_lon arrays,
                                required if latitude and longitude are not in
                                the WTK .nc files
    -spt, --spinup_time INT  hours of spin up time
    --version TEXT           Version number, added as file attribute  [default:
                            v1.0.0]

    --help                   Show this message and exit.

  Commands:
    nc-to-h5    Create .h5 time-series file from WTK .nc files, time-series...
    year-to-h5  Create annual WTK .h5 time-series file from WTK .nc files

- ``meta_path`` should point to a .csv file that contains the locational meta
  data for each site/pixel in the WRF domain. The latitude, and longitude
  coordinates in this table must match those in ``lat_lon_path`` flattened using
  the given ``flatten_order`` (default is 'F'). The meta data table typically
  contains the following columns

  * latitude (required)
  * longitude (required)
  * country
  * state
  * county
  * elevation (required for ``reV`` / ``SAM``)
  * timezone (required for ``reV`` / ``SAM``)
  * offshore
  * mask (required, indicates sites to transfer to .h5, typically all sites
    within the exclusive economic zone EEZ)

- ``var_attr_path`` is a .json file containing the variables to post-process
  and their attributes. If not supplied the default variables will be
  post-processed. These are stored in ``wtk.variable_attributes.H5_VARS``.
- ``time_format`` should match the format of the timestamp used in the WTK .nc
  file names.
- ``lat_lon_path`` points to the file created in (1), only needed for older runs
  that did not pass 'latitude' and 'longitude' through to WTK .nc files,
  this is not recommended and will be deprecated in the future!
- ``spinup_time`` is the number of hours of spinup time to drop from the
  beginning of each model directory (typically monthly runs). It is assumed
  that during this time the WRF model is equilibrating and the results are
  unreliable

The time-series .h5 file can be created in two ways

a) From a single model output / directory:

.. code-block:: bash

  Usage: wtk convert-to-h5 [OPTIONS] wtk-to-h5 [OPTIONS] nc-to-h5 [OPTIONS]

    Create .h5 time-series file from WTK .nc files, time-series length can
    cover the extent of all files in 'nc_dir', the given 't_extent', or for
    the given 'month'

  Options:
    -nc, --nc_dir PATH      Path to directory containing WTK .nc files
                            [required]

    -te, --t_extent STR...  time extent (s, e) to process into .h5 file
    -m, --month INT         Month to process in .h5 file
    --help                  Show this message and exit.

- The final time-series length can be defined by:

  * ``t_extent`` which defines the start and end time
  * ``month`` to define the month to extract data for
  * If neither of the above is provided all timesteps will be extracted from
    ``nc_dir``

b) From multiple models / directories to create an annual time-series:

.. code-block:: bash

  Usage: wtk convert-to-h5 [OPTIONS] wtk-to-h5 [OPTIONS] year-to-h5 [OPTIONS]

    Create annual WTK .h5 time-series file from WTK .nc files

  Options:
    -wtk, --wtk_root PATH  Path to WTK root directory  [required]
    -y, --year INT         Year to process, if None infer from .h5 file name
    -dt, --dt TEXT         time step for time_index  [default: h]
    -m, --merge            Merge duplicate files at seam
    -h, --hub_height INT   Hub height to process into a single file
    --help                 Show this message and exit.

- ``wtk_root`` must contain a series of {year}-{month} sub-directories that cover
  the year to be post-processed
- ``merge`` is used to run a weighted average at the seams between models
  (typically months) and is typically only used for high temporal resolution
  data, i.e. << hourly resolution.
- ``hub_height`` is typically supplied for high temporal resolution data to
  create manageably sized .h5 files for each hub-height

Variable Attributes
-------------------

wrf-to-wtk
++++++++++

By default the following variables and hub-heights will be post-processed from
WRF into WTK .nc format:

.. code-block:: python

  {'RMOL': {'name': 'inversemoninobukhovlength_2m',
                     'dimensions': ['time', 'south_north', 'west_east'],
                     'dtype': 'int16',
                     'long_name': 'inverse monin obukhov length',
                     'units': 'm-1',
                     'range_after_scale_and_offset': [-10.0, 10.0]},
   'pressure': {'name': 'pressure',
                'dimensions': ['time', 'south_north', 'west_east'],
                'dtype': 'int16',
                'long_name': 'pressure at',
                'units': 'Pa',
                'range_after_scale_and_offset': [50000.0, 110000.0],
                'heights': [0, 100, 200]},
   'temperature': {'name': 'temperature',
                   'dimensions': ['time', 'south_north', 'west_east'],
                   'dtype': 'int16',
                   'long_name': 'temperature at',
                   'units': 'K',
                   'range_after_scale_and_offset': [150.0, 350.0],
                   'heights': [2, 10, 20, 40, 60, 80, 100, 120, 140,
                               160, 180, 200]},
   'wind_dir': {'name': 'winddirection',
                'dimensions': ['time', 'south_north', 'west_east'],
                'dtype': 'int16',
                'long_name': 'wind direction at',
                'units': 'degree',
                'range_after_scale_and_offset': [0, 360.0],
                'heights': [10, 20, 40, 60, 80, 100, 120, 140, 160,
                            180, 200]},
   'wind_speed': {'name': 'windspeed',
                  'dimensions': ['time', 'south_north', 'west_east'],
                  'dtype': 'int16',
                  'long_name': 'wind speed at',
                  'units': 'm s-1',
                  'range_after_scale_and_offset': [0, 200.0],
                  'heights': [10, 20, 40, 60, 80, 100, 120, 140, 160,
                              180, 200]},
   'rh': {'name': 'relativehumidity_2m',
          'dimensions': ['time', 'south_north', 'west_east'],
          'dtype': 'int16',
          'long_name': 'relative humidity',
          'units': 'percent',
          'range_after_scale_and_offset': [0.0, 100.0]}}

If a diffent set of variables or additional variables are desired a JSON file
with the above format can be passed to ``run-wrf-to-wtk`` through the
``--var_attr_path`` option. Below is an example of how to add additional
variables and hub-heights to the default WTK variables shown above.

.. code-block:: python

  import os
  import wtk
  from rex.utilities.utilities import write_json

  # Define custom hub-heights
  ws_h = [10, 20, 100, 200, 300, 500, 1000]
  t_h = [2, 20, 100, 200, 300, 500, 1000]
  p_h = [0, 100, 200, 500]

  # Define additional variables to extract from WRF
  new_vars = {'friction_velocity': {'heights': [2],
                                    'dtype': 'uint16',
                                    'scale': 10000.0,
                                    'units': 'm s-1'},
              'sensible_heat_flux': {'dtype': 'float32',
                                     'scale': 1.0,
                                     'units': 'W m-2'},
              'latent_heat_flux': {'dtype': 'float32',
                                   'scale': 1.0,
                                   'units': 'W m-2'},
              'skin_temperature': {'dtype': 'int16',
                                   'units': 'C',
                                   'scale': 100.0},
              'boundary_layer_height': {'dtype': 'uint16',
                                        'units': 'm',
                                        'scale': 10.0},
              'virtual_potential_temperature': {'dtype': 'int16',
                                                'units': 'C',
                                                'scale': 100.0,
                                                'heights': t_h},
               'U': {'heights': ws_h,
                     'dtype': 'float32',
                     'scale': 1.0,
                     'units': 'm s-1'},
               'V': {'heights': ws_h,
                     'dtype': 'float32',
                     'scale': 1.0,
                     'units': 'm s-1'}}

  # Load the default WTK variables and their attributes
  wtk_vars = wtk.WTK_VARS.copy()
  # Add new variables to the dictionary
  wtk_vars.update(new_vars)
  # Modify the hub-heights of the default variables
  wtk_vars['pressure']['heights'] = p_h
  wtk_vars['temperature']['heights'] = t_h
  wtk_vars['wind_speed']['heights'] = ws_h
  wtk_vars['wind_dir']['heights'] = ws_h

  # Write to a .json file
  out_path = os.path.join(os.getcwd(), 'wtk_test_attrs.json')
  write_json(out_path, wtk_vars)

wtk-to-h5
+++++++++

By default the following variables and hub-heights will be post-processed from
WTK .nc  to WTK .h5 format:

.. code-block:: python

  {'inversemoninobukhovlength': {'heights': [2],
                                 'dtype': 'float32',
                                 'scale': 1,
                                 'units': 'm-1'},
   'relativehumidity': {'heights': [2],
                        'dtype': 'uint16',
                        'scale': 100.0,
                        'units': 'percent'},
   'pressure': {'heights': [0, 100, 200],
                'dtype': 'uint16',
                'scale': 0.1,
                'units': 'Pa'},
   'temperature': {'heights': [2, 10, 20, 40, 60, 80, 100, 120,
                               140, 160, 180, 200],
                   'dtype': 'int16',
                   'scale': 100.0,
                   'units': 'C'},
   'winddirection': {'heights': [10, 20, 40, 60, 80, 100, 120,
                                 140, 160, 180, 200],
                     'dtype': 'uint16',
                     'scale': 100.0,
                     'units': 'degree from N'},
   'windspeed': {'heights': [10, 20, 40, 60, 80, 100, 120,
                             140, 160, 180, 200],
                 'dtype': 'uint16',
                 'scale': 100.0,
                 'units': 'm s-1'}}

If a diffent set of variables or additional variables are desired a JSON file
with the above format can be passed to ``convert-to-h5`` through the
``--var_attr_path`` option. Below is an example of how to add additional
variables and hub-heights to the default H5 variables shown above.

.. code-block:: python

  import os
  import wtk
  from rex.utilities.utilities import write_json

  # Define custom hub-heights
  ws_h = [10, 20, 100, 200, 300, 500, 1000]
  t_h = [2, 20, 100, 200, 300, 500, 1000]
  p_h = [0, 100, 200, 500]

  # Define additional variables to convert from .nc to .h5 format
  new_vars = {'friction_velocity': {'heights': [2],
                                    'dtype': 'uint16',
                                    'scale': 10000.0,
                                    'units': 'm s-1'},
              'sensible_heat_flux': {'dtype': 'float32',
                                     'scale': 1.0,
                                     'units': 'W m-2'},
              'latent_heat_flux': {'dtype': 'float32',
                                   'scale': 1.0,
                                   'units': 'W m-2'},
              'skin_temperature': {'dtype': 'int16',
                                   'units': 'C',
                                   'scale': 100.0},
              'boundary_layer_height': {'dtype': 'uint16',
                                        'units': 'm',
                                        'scale': 10.0},
              'virtual_potential_temperature': {'dtype': 'int16',
                                                'units': 'C',
                                                'scale': 100.0,
                                                'heights': t_h},
               'U': {'heights': ws_h,
                     'dtype': 'float32',
                     'scale': 1.0,
                     'units': 'm s-1'},
               'V': {'heights': ws_h,
                     'dtype': 'float32',
                     'scale': 1.0,
                     'units': 'm s-1'}}

  # Load the default H5 variables and their attributes
  h5_vars = wtk.H5_VARS.copy()
  # Add new variables to the dictionary
  h5_vars.update(new_vars)
  # Modify the hub-heights of the default variables
  h5_vars['pressure']['heights'] = p_h
  h5_vars['temperature']['heights'] = t_h
  h5_vars['windspeed']['heights'] = ws_h
  h5_vars['winddirection']['heights'] = ws_h

  # Write to a .json file
  out_path = os.path.join(os.getcwd(), 'h5_test_attrs.json')
  write_json(out_path, h5_vars)

h5 Meta Data
------------

In order to convert the WTK .nc files into a reV compliant .h5 file a
"meta" data table must be created. This table is used:

1) To determine which pixels are transfered to the .h5 file
2) As the ``meta`` dataset in the .h5 file indicating the locational
   information for each site in the .h5 timeseries datasets.

A minimum this table must contain the
following columns for every pixel in the WTK .nc files:
- latitude
- longitude
- mask

where mask indicates whether that pixel will be transfered to the .h5 file or
not. Typically any pixel beyond the Exclusive Economic Zone (EEZ) is not
transfer to the .h5 file.

When WTK .nc data is converted to reV time-series format the variable arrays
in each WTK .nc file must be flattened into a vector and then masked
(if applicable) to remove unwanted sites. This is then inserted as a single row
(timestep) in the .h5 timeseries arrays. By default the variable arrays are
flattened using column major. NOTE: this is not the default method for
flattening data in python/numpy! In numpy you must use ``order='F'`` to
flatten by column.

If the output file is to be used in reV additional geospatial data is
needed.

Required data:
- timezone (integer offset from UTC)
- elevation (in meters)

Recommended data:
- offshore (flag indicating offshore pixels)
- country
- state
- county

When the above geospatial attributes are output from most GIS software there
are a couple of "artifacts" that should be fixed before writing running
``convert-to-h5``.

1) HDF5 "tables" can only have a single datatype per column
2) Many programs default to float64 precision which can lead to unneeded bytes
3) The "mask" column must be a boolean flag (True/False) not an integer (0/1)

(1) is by far the most important and can cause issues if sites do not have a
valid "country", "state", or "county" value. It is advised to replace any
"null" values in those columns with the string "None" to prevent the presence
of mixed dtypes (str and float).

Below is a code example that address the above issues:

.. code-block:: python

  import pandas as pd

  # load meta data .csv into pandas
  path = 'wtk_meta.csv'
  meta = pd.read_csv(path)

  # Fill nan values in country/state/county columns with "None"
  cols = ['country', 'state', 'county']
  meta[cols] = meta[cols].fillna('None')

  # Convert lat/lon columns to float32
  cols = ['latitude', 'longitude']
  meta[cols] = meta[cols].astype(np.float32)

  # rename GIS "include_mask" columns to "mask" and convert to boolean dtype
  meta = meta.rename(columns={'include_mask': 'mask'})
  meta['mask'] = meta['mask'].astype(bool)

  # Dump to a new .csv ignoring the index
  # NOTE: F is added to the end of the file name to indicate that column major
  out_path = 'wtk_h5_Meta_F.csv'
  meta.to_csv(out_path, index=False)

wtk CLI
-------

The ``wtk`` command line utility also provides additional commands:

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
