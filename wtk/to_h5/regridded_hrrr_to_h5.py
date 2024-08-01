# -*- coding: utf-8 -*-
"""
Module to convert regridded ERA5 .nc files to timeseries .h5 files
"""
import os
import time
import logging

import pandas as pd
import xarray as xr

from cloud_fs import FileSystem as FS
from rex.utilities.regridder import CachedRegridder

from wtk.hrrr import HRRR
from wtk.wrf import WRFHeights
from wtk.to_h5.hrrr_to_h5 import HRRRtoH5, HRRRDir
from wtk.variable_attributes import HRRR_WTK_GRID_VARS
from wtk.utilities import change_dtype, temp_K_to_C, calc_wind_spd_dir


logger = logging.getLogger(__name__)


class RegriddedHRRR(HRRR):
    """Regridded HRRR data extration and interpolation class"""

    def __init__(self, path_in, cache_pattern, flatten_order):
        """
        Parameters
        ----------
        path_in : str
            Path to HRRR .GRIB file
        cache_pattern : str
            Filepath pattern for cached distances and indices to load.
            Should be of the form ``'./{array_name}.pkl'`` where
            `array_name` will be replaced with either ``'distances'``
            or ``'indices'``.
        flatten_order : str, optional
            Flatten order, default = 'F' (column major), 'C' is row
            major, by default 'F'.
        """
        super().__init__(path_in)
        self.crg = CachedRegridder(cache_pattern)
        self.flatten_order = flatten_order

    def regrid_array(self, arr):
        """Regrid HRRR input array to new meta grid.

        Parameters
        ----------
        arr : ndarray
            2D HRRR array of shape (lat, lon).

        Return
        ------
        arr : ndarray
            2D array (lat, lon) regridded onto new meta grid.

        """
        starting_shape = arr.shape
        out = self.crg(arr.flatten(order=self.flatten_order)[:, None])
        return out[:, 0].reshape(starting_shape, order=self.flatten_order)

    def interp_var(self, var_name, heights):
        """
        Interpolate variables from pressure levels to height above ground
        level (hub-heights)

        Parameters
        ----------
        var_name : str
            HRRR variable name to extract
        heights : list | ndarray
            list or vector of height to interpolate too (in m)

        Return
        ------
        var_array : ndarray
            3D array (height, lat, lon) of desired variable
        """

        # TODO: test regrid before height interp
        var_array = super().interp_var(var_name, heights)
        for x_ind in var_array.shape[0]:
            var_array[x_ind] = self._regrid_array(var_array[x_ind])
        return var_array

    def calc_wspd_dir(self, heights):
        """
        Compute wind speed and direction

        Parameters
        ----------
        heights : list | ndarray
            List or vector of height to interpolate wind speed / direction too
            (in m)

        Returns
        -------
        wspd : ndarray
            3D array (height, lat, lon) of wind speed
        wdir : ndarray
            3D array (height, lat, lon) of wind direction
        """
        u, v = self.rotate_uv()
        u = WRFHeights.interp3D(u, self.height_arr, heights)
        v = WRFHeights.interp3D(v, self.height_arr, heights)

        for x_ind in u.shape[0]:
            u[x_ind] = self._regrid_array(u[x_ind])

        for x_ind in v.shape[0]:
            v[x_ind] = self._regrid_array(v[x_ind])

        return calc_wind_spd_dir(u, v)


class RegriddedHRRRDir(HRRRDir):
    """
    Class to processes of a single (day) ERA5 directory
    """

    def __init__(self, h5_path, hrrr_dir, var_attrs, meta_coords, mask, status,
                 source_files=None, fill_flag=None, suffix='.wrfprsf00.grib2',
                 tmp_dir=None, tmp_cleanup=True, flatten_order='F',
                 coords_atol=1e-3, cache_pattern="./{array_name}.pkl"):
        """
        Parameters
        ----------
        h5_path : str
            h5 file to write into
        hrrr_dir : str
            HRRR .grib directory to process
        var_attrs : pandas.Series
            Series of variable attributes
        meta_coords : ndarray
            (n, 2) array of meta (lat, lon) coordinates
        mask: ndarray
            Boolean mask
        status : pandas.DateFrame
            Timeseries status
        source_files : list
            List of strings that are full source s3 hrrr filepaths for the
            input date. This is optional but becomes required when there are
            missing files in hrrr_dir.
        fill_flag : np.ndarray
            1D array with same length as source_files indicating whether a
            file was filled (1) or not (0). Can be None if source_files is not
            input and hrrr_dir is complete.
        suffix : str, optional
            HRRR file suffix to look for, by default '.wrfprsf00.grib2' which
            is 3D pressure levels (prs) at forecast hour 00 (f00). The full
            filename will be something like hrrr.t08z.wrfprsf00.grib2 which
            means the model runtime was 08 hours with forecast hour f00 with 3D
            pressure levels (prs)
        tmp_dir : str, optional
            Temporarly directory root to save S3 files into, required if
            hrrr_dir is a s3 path, by default None
        tmp_cleanup : bool
            Flag to cleanup source hrrr files in tmp_dir. Setting this to False
            is useful for debugging (tmp_cleanup=False saves the files in
            tmp_dir so you dont have to redownload them)
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'
        coords_atol : float, optional
            Absolute threshold for comparing meta lat, lons and .nc lat, lons,
            by default 1e-3
        cache_pattern : str
            Filepath pattern for cached distances and indices to load.
            Should be of the form ``'./{array_name}.pkl'`` where
            `array_name` will be replaced with either ``'distances'``
            or ``'indices'``.
        """
        super().__init__(h5_path=h5_path, hrrr_dir=hrrr_dir,
                         var_attrs=var_attrs, meta_coords=meta_coords,
                         mask=mask, status=status, source_files=source_files,
                         fill_flag=fill_flag, suffix=suffix, tmp_dir=tmp_dir,
                         tmp_cleanup=tmp_cleanup, flatten_order=flatten_order,
                         coords_atol=coords_atol)

        self._compute_var_kwargs["cache_pattern"] = cache_pattern

    def _check_meta_coords(self, *__, **___):
        """Don't validate meta coords since we are regridding. """

    @staticmethod
    def _compute_var(hrrr_file, var_attr, mask, cache_pattern,
                     flatten_order='F'):
        """
        Compute variable from HRRR file

        Parameters
        ----------
        hrrr_file : str
            Path to HRRR .GRIB file to compute variables for
        var_attr : pandas.Series
            Attributes for variable to compute: e.g. dtype, scale, heights,
            name
        mask: ndarray
            Boolean mask
        cache_pattern : str
            Filepath pattern for cached distances and indices to load.
            Should be of the form ``'./{array_name}.pkl'`` where
            `array_name` will be replaced with either ``'distances'``
            or ``'indices'``.
        flatten_order : str, optional
            Order to flatten arrays too, by default 'F'

        Returns
        -------
        var_data : ndarray | dict
            computed variable data, if heights is None var_data is a vector,
            else a dict with vectors for each height
        """
        var_name = var_attr['source_name']
        ds_name = var_attr.name
        heights = var_attr['heights']
        scale = var_attr['scale']
        dtype = var_attr['dtype']

        with RegriddedHRRR(hrrr_file, cache_pattern, flatten_order) as f:
            if heights is not None:
                if 'wind' in ds_name:
                    wspd, wdir = f.calc_wspd_dir(heights)
                    if ds_name.startswith('windspeed'):
                        var_data = wspd
                    else:
                        var_data = wdir
                else:
                    var_data = f.interp_var(var_name, heights)

                if 'temperature' in ds_name:
                    var_data = temp_K_to_C(var_data)

                var_data *= scale
                var_data = change_dtype(var_data, dtype)
                var_data = {h: l.flatten(order=flatten_order)[mask]
                            for h, l in zip(heights, var_data)}
            else:
                var_data = f.regrid_array(f[var_name])
                var_data = var_data.flatten(order=flatten_order)[mask]
                if 'temperature' in ds_name:
                    var_data = temp_K_to_C(var_data)

                var_data *= scale
                var_data = change_dtype(var_data, dtype)

        return var_data


class RegriddedHRRRtoH5(HRRRtoH5):
    """
    Class to handle the extraction of HRRR data into time-series .h5 format
    for a single year, gridded onto the WTK grid
    """
    DEFAULT_ATTRS = HRRR_WTK_GRID_VARS

    def __init__(self, h5_path, meta_path, year=None,
                 var_attr_path=None, process_dir=None,
                 hrrr_root='s3://noaa-hrrr-bdp-pds/',
                 suffix='.wrfprsf00.grib2',
                 flatten_order='F', cache_pattern="./{array_name}.pkl"):
        """
        Parameters
        ----------
        h5_path : str
            Path to .h5 file
        meta_path : str
            Path to HRRR meta data/mask
        year : int, optional
            Year to process, needed if the year cannot be parsed from the h5
            file path, by default None
        var_attr_path : str, optional
            Path to json file with variable attribute data:
            (name, dtype, scale factor, units)
            This file defines which variables to transfer to .h5 file.
            If none use default attributes in ERA5.variable_attributes,
            by default None
        process_dir : str, optional
            Temporary directory to process .h5 file into before moving to
            h5_path, by default None
        hrrr_root : str
            Path to HRRR root directory containing daily sub-directories
        suffix : str, optional
            HRRR file suffix to look for, by default '.wrfprsf00.grib2' which
            is 3D pressure levels (prs) at forecast hour 00 (f00). The full
            filename will be something like hrrr.t08z.wrfprsf00.grib2 which
            means the model runtime was 08 hours with forecast hour f00 with 3D
            pressure levels (prs)
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'
        cache_pattern : str
            Filepath pattern for cached distances and indices to load.
            Should be of the form ``'./{array_name}.pkl'`` where
            `array_name` will be replaced with either ``'distances'``
            or ``'indices'``.
        """
        super().__init__(h5_path, meta_path, year=year,
                         var_attr_path=var_attr_path, process_dir=process_dir,
                         hrrr_root=hrrr_root, suffix=suffix,
                         flatten_order=flatten_order)
        self._cache_pattern = cache_pattern

    def _build_cache(self, tmp_dir):
        """Build the cache if it doesn't exist. """

        if os.path.exists(self._cache_pattern.format(array_name='distances')):
            return

        logger.info("Building regridding cache...")
        day_dir = os.path.join(self._hrrr_root, f'hrrr.{self.year}0101/conus')

        src = next(f for f in FS(day_dir, anon=True).ls()
                   if f.endswith(self._suffix))
        src = os.path.join(day_dir, src)
        dir_ = tmp_dir if tmp_dir is not None else "."
        f_destination = os.path.join(dir_, os.path.basename(src))

        logger.debug("Copying %s into %s...", src, f_destination)
        FS.copy(src, f_destination, anon=True)

        logger.debug("Building HRRR meta")
        xr_kwargs = {"engine": "cfgrib", "indexpath": '',
                     "filter_by_keys": {'typeOfLevel': 'isobaricInhPa'}}
        with xr.open_dataset(f_destination, **xr_kwargs) as dataset:
            latitude = dataset.latitude.values
            longitude = dataset.longitude.values

        longitude[longitude > 180] -= 360
        latitude = latitude.flatten(order=self._flatten_order)
        longitude = longitude.flatten(order=self._flatten_order)
        hrrr_meta = pd.DataFrame({'latitude': latitude,
                                  'longitude': longitude})

        logger.debug("Building cache...")
        CachedRegridder.build_cache(self._cache_pattern, source_meta=hrrr_meta,
                                    target_meta=pd.DataFrame(self._meta),
                                    k_neighbors=4)

        logger.debug("Removing %s...", f_destination)
        os.remove(f_destination)

    def process_dir(self, hrrr_dir, source_files, fill_flag,
                    suffix='.wrfprsf00.grib2', tmp_dir=None,
                    coords_atol=1e-3, max_workers=None):
        """
        Extract HRRR .grib2 files from directory and load into .h5 file

        Parameters
        ----------
        hrrr_dir : str
            Path to .grib directory to process
        source_files : list
            List of ordered strings that are source filepaths.
        fill_flag : np.ndarray
            1D array with same length as source_files indicating whether a
            file was filled (1) or not (0). Can be None if source_files is not
            input and hrrr_dir is complete.
        suffix : str, optional
            HRRR file suffix to look for, by default '.wrfprsf00.grib2' which
            is 3D pressure levels (prs) at forecast hour 00 (f00). The full
            filename will be something like hrrr.t08z.wrfprsf00.grib2 which
            means the model runtime was 08 hours with forecast hour f00 with 3D
            pressure levels (prs)
        tmp_dir : str, optional
            Temporarly directory root to save S3 files into, required if
            hrrr_dir is a s3 path, by default None
        coords_atol : float, optional
            Absolute threshold for comparing meta lat, lons and .nc lat, lons,
            by default 1e-3
        max_workers : int, optional
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial, by default None
        """
        logger.info('- Processing {}'.format(hrrr_dir))
        ts = time.time()
        self._build_cache()  # only builds if cache does not exist

        status = RegriddedHRRR.run(self._h5_path, hrrr_dir, self._var_attrs,
                                   self.coordinates, self.mask, self.status,
                                   source_files=source_files,
                                   fill_flag=fill_flag,
                                   suffix=suffix, tmp_dir=tmp_dir,
                                   flatten_order=self._flatten_order,
                                   coords_atol=coords_atol,
                                   max_workers=max_workers,
                                   cache_pattern=self.cache_pattern)

        tt = (time.time() - ts) / 3600
        logger.info('- {}, processed in {:.4f} hours'.format(hrrr_dir, tt))
        self.status = status  # this also writes the status to disk
