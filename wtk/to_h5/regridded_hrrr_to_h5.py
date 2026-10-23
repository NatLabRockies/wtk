# -*- coding: utf-8 -*-
"""
Module to convert regridded ERA5 .nc files to timeseries .h5 files
"""
import os
import time
import logging

import numpy as np
import pandas as pd
import xarray as xr

from cloud_fs import FileSystem as FS
from rex.utilities.regridder import CachedRegridder

from wtk.hrrr import HRRR
from wtk.wrf import WRFHeights
from wtk.to_h5.hrrr_to_h5 import (HRRRtoH5, HRRRDir, _finalized_results,
                                  _update_var_data_from_file)
from wtk.variable_attributes import HRRR_WTK_GRID_VARS
from wtk.utilities import calc_wind_spd_dir


logger = logging.getLogger(__name__)


class RegriddedHRRR(HRRR):
    """Regridded HRRR data extration and interpolation class"""

    def __init__(self, path_in, cache_pattern, flatten_order,
                 level_uv='hybrid', level_2m='heightAboveGround',
                 level_surf='surface'):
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
        flatten_order : str
            Flatten order, default = 'F' (column major), 'C' is row
            major.
        level_uv : str, default='hybrid'
            Name of level type in GRIB2 file that contains U/V data.
            If you are using equal pressure grib files, this should be
            'isobaricInhPa'.
        level_2m : str, default='heightAboveGround'
            Name of level type in GRIB2 file that 2m data.
        level_surf : str, default='surface'
            Name of level type in GRIB2 file that surface-level data.
        """
        super().__init__(path_in, level_uv=level_uv, level_2m=level_2m,
                         level_surf=level_surf)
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
        return self.crg(arr.flatten(order=self.flatten_order)[:, None])[:, 0]

    def interp_var(self, var_name, heights):
        """
        Interpolate variables from HRRR levels to height above ground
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
        var_array = super().interp_var(var_name, heights)
        return np.array([self.regrid_array(arr) for arr in var_array])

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

        u = np.array([self.regrid_array(arr) for arr in u])
        v = np.array([self.regrid_array(arr) for arr in v])

        return calc_wind_spd_dir(u, v)


class RegriddedHRRRDir(HRRRDir):
    """
    Class to processes of a single (day) ERA5 directory
    """

    def __init__(self, h5_path, hrrr_dir, var_attrs, meta_coords, mask, status,
                 source_files=None, fill_flag=None, suffix='.wrfnatf02.grib2',
                 tmp_dir=None, tmp_cleanup=True, flatten_order='F',
                 level_uv='hybrid', level_2m='heightAboveGround',
                 level_surf='surface', coords_atol=1e-3,
                 cache_pattern="./{array_name}.pkl"):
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
            HRRR file suffix to look for, by default '.wrfnatf02.grib2' which
            is native levels (nat) at forecast hour 02 (f02). The full
            filename will be something like hrrr.t08z.wrfnatf02.grib2 which
            means the model runtime was 08 hours with forecast hour f02 with
            native levels (nat). Note that f02 was recommended by NOAA and
            PNNL because f00 has artifacts from the data assimilation process.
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
        level_uv : str, default='hybrid'
            Name of level type in GRIB2 file that contains U/V data.
            If you are using equal pressure grib files, this should be
            'isobaricInhPa'.
        level_2m : str, default='heightAboveGround'
            Name of level type in GRIB2 file that 2m data.
        level_surf : str, default='surface'
            Name of level type in GRIB2 file that surface-level data.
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
                         level_uv=level_uv, level_2m=level_2m,
                         level_surf=level_surf, coords_atol=coords_atol)

        self._compute_var_kwargs["cache_pattern"] = cache_pattern

    def _check_meta_coords(self, *__, **___):
        """Don't validate meta coords since we are regridding. """

    @staticmethod
    def _compute_var(hrrr_file, var_attr, mask, cache_pattern,
                     flatten_order='F', level_uv='hybrid',
                     level_2m='heightAboveGround', level_surf='surface'):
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
        level_uv : str, default='hybrid'
            Name of level type in GRIB2 file that contains U/V data.
            If you are using equal pressure grib files, this should be
            'isobaricInhPa'.
        level_2m : str, default='heightAboveGround'
            Name of level type in GRIB2 file that 2m data.
        level_surf : str, default='surface'
            Name of level type in GRIB2 file that surface-level data.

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
        fo = flatten_order
        cp = cache_pattern

        var_data = None
        for file_info in hrrr_file:
            hrrr_file = file_info["dest_fn"]
            weight = file_info["weight"]
            extracted_data = _compute_var_single_file(hrrr_file=hrrr_file,
                                                      var_name=var_name,
                                                      ds_name=ds_name,
                                                      weight=weight,
                                                      mask=mask,
                                                      cache_pattern=cp,
                                                      heights=heights,
                                                      flatten_order=fo,
                                                      level_uv=level_uv,
                                                      level_2m=level_2m,
                                                      level_surf=level_surf)

            var_data = _update_var_data_from_file(var_data, extracted_data)

        return _finalized_results(var_data, scale, dtype, ds_name)


class RegriddedHRRRtoH5(HRRRtoH5):
    """
    Class to handle the extraction of HRRR data into time-series .h5 format
    for a single year, gridded onto the WTK grid
    """
    DEFAULT_ATTRS = HRRR_WTK_GRID_VARS

    def __init__(self, h5_path, meta_path, year=None, var_attr_path=None,
                 process_dir=None, hrrr_root='s3://noaa-hrrr-bdp-pds/',
                 region='conus', suffix='.wrfnatf02.grib2', flatten_order='F',
                 level_uv='hybrid', level_2m='heightAboveGround',
                 level_surf='surface', cache_pattern="./{array_name}.pkl"):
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
        region : str, optional
            HRRR model domain sub-directory to read from within each daily
            directory (``hrrr.YYYYMMDD/<region>/``). ``'conus'`` for the
            3-km CONUS domain (default) or ``'alaska'`` for the 3-km Alaska
            domain. Alaska files carry an extra ``.ak`` tag in the suffix,
            e.g. ``suffix='.wrfnatf02.ak.grib2'``, by default 'conus'
        suffix : str, optional
            HRRR file suffix to look for, by default '.wrfnatf02.grib2' which
            is native levels (nat) at forecast hour 02 (f02). The full
            filename will be something like hrrr.t08z.wrfnatf02.grib2 which
            means the model runtime was 08 hours with forecast hour f02 with
            native levels (nat). Note that f02 was recommended by NOAA and
            PNNL because f00 has artifacts from the data assimilation process.
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'
        level_uv : str, default='hybrid'
            Name of level type in GRIB2 file that contains U/V data.
            If you are using equal pressure grib files, this should be
            'isobaricInhPa'.
        level_2m : str, default='heightAboveGround'
            Name of level type in GRIB2 file that 2m data.
        level_surf : str, default='surface'
            Name of level type in GRIB2 file that surface-level data.
        cache_pattern : str
            Filepath pattern for cached distances and indices to load.
            Should be of the form ``'./{array_name}.pkl'`` where
            `array_name` will be replaced with either ``'distances'``
            or ``'indices'``.
        """
        super().__init__(h5_path, meta_path, year=year,
                         var_attr_path=var_attr_path, process_dir=process_dir,
                         hrrr_root=hrrr_root, region=region, suffix=suffix,
                         flatten_order=flatten_order, level_uv=level_uv,
                         level_2m=level_2m, level_surf=level_surf)
        self._cache_pattern = cache_pattern

    def _build_cache(self, tmp_dir):
        """Build the cache if it doesn't exist. """

        if os.path.exists(self._cache_pattern.format(array_name='distances')):
            return

        logger.info("Building regridding cache...")
        day_dir = os.path.join(self._hrrr_root,
                               f'hrrr.{self._year}0101/{self._region}')

        src = next(f for f in FS(day_dir, anon=True).ls()
                   if f.endswith(self._suffix))
        src = os.path.join(day_dir, src)
        dir_ = tmp_dir if tmp_dir is not None else "."
        f_destination = os.path.join(dir_, os.path.basename(src))

        logger.debug("Copying %s into %s...", src, f_destination)
        FS.copy(src, f_destination, anon=True)

        logger.debug("Building HRRR meta")
        xr_kwargs = {"engine": "cfgrib", "indexpath": '',
                     "filter_by_keys": {'typeOfLevel': self._level_uv}}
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
                    suffix='.wrfnatf02.grib2', tmp_dir=None,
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
            HRRR file suffix to look for, by default '.wrfnatf02.grib2' which
            is native levels (nat) at forecast hour 02 (f02). The full
            filename will be something like hrrr.t08z.wrfnatf02.grib2 which
            means the model runtime was 08 hours with forecast hour f02 with
            native levels (nat). Note that f02 was recommended by NOAA and
            PNNL because f00 has artifacts from the data assimilation process.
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
        self._build_cache(tmp_dir=tmp_dir)  # only builds if cache DNE

        status = RegriddedHRRRDir.run(self._h5_path, hrrr_dir, self._var_attrs,
                                      self.coordinates, self.mask, self.status,
                                      source_files=source_files,
                                      fill_flag=fill_flag,
                                      suffix=suffix, tmp_dir=tmp_dir,
                                      flatten_order=self._flatten_order,
                                      level_uv=self._level_uv,
                                      level_2m=self._level_2m,
                                      level_surf=self._level_surf,
                                      coords_atol=coords_atol,
                                      max_workers=max_workers,
                                      cache_pattern=self._cache_pattern)

        tt = (time.time() - ts) / 3600
        logger.info('- {}, processed in {:.4f} hours'.format(hrrr_dir, tt))
        self.status = status  # this also writes the status to disk


def _compute_var_single_file(hrrr_file, var_name, ds_name, weight, mask,
                             cache_pattern, heights=None, flatten_order='F',
                             level_uv='hybrid', level_2m='heightAboveGround',
                             level_surf='surface'):
    """Compute variable from HRRR file.

    Parameters
    ----------
    hrrr_file : str
        Path to HRRR .GRIB file to compute variables for
    var_name : str
        Name of variable being extracted (as given in the HRRR file).
    ds_name : str
        Name of dataset being saved to H5. Only used to determine if
        wind speed/direction are being extracted.
    weight : float
        Weight value (0-1) to apply to this data. This is useful for
        missing time steps that are linearly interpolated.
    mask: ndarray
        Boolean mask
    cache_pattern : str
        Filepath pattern for cached distances and indices to load.
        Should be of the form ``'./{array_name}.pkl'`` where
        `array_name` will be replaced with either ``'distances'``
        or ``'indices'``.
    heights : iterable of int
        Iterable of heights to extrapolate the data to. Useful for
        extracting wind speed and directions at different hub-heights,
        for example.
    flatten_order : str, optional
        Order to flatten arrays too, by default 'F'
    level_uv : str, default='hybrid'
        Name of level type in GRIB2 file that contains U/V data.
        If you are using equal pressure grib files, this should be
        'isobaricInhPa'.
    level_2m : str, default='heightAboveGround'
        Name of level type in GRIB2 file that 2m data.
    level_surf : str, default='surface'
        Name of level type in GRIB2 file that surface-level data.

    Returns
    -------
    var_data : ndarray | dict
        computed variable data, if heights is None var_data is a vector,
        else a dict with vectors for each height
    """
    kwargs = {'cache_pattern': cache_pattern, 'flatten_order': flatten_order,
              'level_uv': level_uv, 'level_2m': level_2m,
              'level_surf': level_surf}
    with RegriddedHRRR(hrrr_file, **kwargs) as f:
        if heights is not None:
            if 'wind' in ds_name:
                wspd, wdir = f.calc_wspd_dir(heights)
                var_data = wspd if ds_name.startswith('windspeed') else wdir
            else:
                var_data = f.interp_var(var_name, heights)

            var_data = {h: l[mask] * weight for h, l in zip(heights, var_data)}
        else:
            var_data = f.regrid_array(f[var_name])[mask] * weight

    return var_data
