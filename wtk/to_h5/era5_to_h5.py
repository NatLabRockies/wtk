# -*- coding: utf-8 -*-
"""
Module to convert ERA5 .nc files to timeseries .h5 files
"""
import h5py
import logging
import netCDF4 as nc
import numpy as np
import os
import pandas as pd
import time

from rex.utilities.loggers import log_mem
from rex.utilities.execution import SpawnProcessPool

from wtk.to_h5.to_h5 import BaseToH5, DirToH5
from wtk.utilities import (get_wtk_files, get_file_times, temp_K_to_C,
                           change_dtype, calc_wind_spd_dir)
from wtk.variable_attributes import ERA5_VARS
from wtk.wrf import WRF

logger = logging.getLogger(__name__)


class ERA5Dir(DirToH5):
    """
    Class to processes of a single (month) ERA5 directory
    """
    def __init__(self, h5_path, era5_dir, var_attrs, meta_coords, mask, status,
                 time_format='%Y_%m_%d', flatten_order='F', coords_atol=1e-6):
        """
        Parameters
        ----------
        h5_path : str
            h5 file to write into
        era5_dir : str
            ERA5 .nc directory to process
        var_attrs : pandas.Series
            Series of variable attributes
        meta_coords : ndarray
            (n, 2) array of meta (lat, lon) coordinates
        mask: ndarray
            Boolean mask
        status : pandas.DateFrame
            Timeseries status
        time_format : str, optional
            Time format in .nc filenames to parse out,
            by default '%Y_%m_%d
        """
        self._h5_path = h5_path
        self._nc_files, self._h5_slice = \
            self._files_to_process(era5_dir, status, time_format=time_format)

        self._var_attrs = var_attrs
        self._mask = mask
        self._status = status
        self._flatten_order = flatten_order
        self._check_meta_coords(meta_coords, coords_atol=coords_atol)

        dir_name = os.path.basename(era5_dir)
        logger.debug('\t - Processing {}'.format(dir_name))

    @staticmethod
    def _files_to_process(nc_dir, status, time_format='%Y_%m_%d'):
        """
        Find ERA5 .nc files in nc_dir and determine which files to merge with
        existing data in .h5 and which to transfer to .h5

        Parameters
        ----------
        nc_dir : str
            Path to ERA5 file directory
        status : pandas.DataFrame
            DataFrame with timeseries status
        time_format : str, optional
            Time format in .nc filenames to parse out,
            by default '%Y_%m_%d'

        Returns
        -------
        transfer_files : list
            List of file paths to transfer to .h5 timeseries
        transfer_slice : slice
            List slice in .h5 timeseries that correspond to transfer_files
        """
        transfer_files, file_times = get_file_times(get_wtk_files(nc_dir),
                                                    spinup_time=None,
                                                    time_format=time_format)
        s = file_times[0]
        e = file_times[-1] + pd.Timedelta('1d')
        file_times = pd.date_range(s, e, freq='h', inclusive='left')

        time_index = status.index

        transfer_pos = np.where(np.isin(time_index, file_times))[0]
        transfer_slice = slice(transfer_pos[0], transfer_pos[-1] + 1)

        return transfer_files, transfer_slice

    @staticmethod
    def _extract_nc_var(nc_path, var, mask, flatten_order='F'):
        """
        Extract variable from ERA5 .nc file

        Parameters
        ----------
        nc_path : str
            path to ERA5 netCDF file
        var : str
            ERA5 variable name
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'

        Returns
        -------
        var_data : ndarray
            Flattened array of masked variable data extracted from netCDF ERA5
            file. Values are scaled and converted to dtype
        """
        try:
            # pylint: disable=no-member
            with nc.Dataset(nc_path, "r") as nc_file:
                var_data = nc_file.variables[var][...]

            if isinstance(var_data, np.ma.MaskedArray):
                var_data = var_data.data

            if len(var_data.shape) == 2:
                var_data = np.expand_dims(var_data, axis=0)

            # Flatten each time-step in file
            var_data = np.array([t.flatten(order=flatten_order)[mask]
                                 for t in var_data])
        except Exception:
            logger.exception('Error extracting {} from {}'
                             .format(var, nc_path))
            raise

        return var_data

    @classmethod
    def _compute_wind(cls, nc_path, height, mask, flatten_order='F'):
        """
        Compute wind speed and direction at desired height from ERA5 u and v
        wind vectors

        Parameters
        ----------
        nc_path : str
            path to ERA5 netCDF file
        height : str | int
            Hub-height to compute wind speed and direction at, dictates the
            hub-height at which U and V are extracted from the ERA5 .nc file
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'

        Returns
        -------
        wspd : ndarray
            Gridded wind speed values at desired hub-height
        wdir : ndarray
            Gridded wind direction values at desired hub-height
        """
        u = cls._extract_nc_var(nc_path, f'u{height}', mask,
                                flatten_order=flatten_order)
        v = cls._extract_nc_var(nc_path, f'v{height}', mask,
                                flatten_order=flatten_order)

        wspd, wdir = calc_wind_spd_dir(u, v)

        return wspd, wdir

    @classmethod
    def _compute_temperature(cls, nc_path, mask, flatten_order='F'):
        """
        Extract surface (2m) temperature from ERA5 and convert from K to C

        Parameters
        ----------
        nc_path : str
            path to ERA5 netCDF file
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'

        Returns
        -------
        t2 : ndarray
            Gridded temperature in C at 2m
        """
        t2 = cls._extract_nc_var(nc_path, 't2m', mask,
                                 flatten_order=flatten_order)
        t2 = temp_K_to_C(t2)

        return t2

    @classmethod
    def _compute_pressure(cls, nc_path, mask, flatten_order='F'):
        """
        Extract surface pressure from ERA5

        Parameters
        ----------
        nc_path : str
            path to ERA5 netCDF file
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'

        Returns
        -------
        sp : ndarray
            Gridded surface pressure
        """
        sp = cls._extract_nc_var(nc_path, 'sp', mask,
                                 flatten_order=flatten_order)

        return sp

    @classmethod
    def _compute_era5_var(cls, nc_path, var, scale, dtype, mask,
                          flatten_order='F'):
        """
        Extract/compute the requested variable from ERA5 .nc file

        Parameters
        ----------
        nc_path : str
            path to ERA5 netCDF file
        var : str
            Output variable name to compute from ERA5 .nc values
        scale : float
            Scale factor by which to multiply ERA5 values prior to saving to h5
        dtype : np.dtype | str
            dtype to convert scaled values to
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'

        Returns
        -------
        var_data : ndarray
            2D time-series array (time, sites) of requested variable data
        """
        if var.startswith('temperature'):
            var_data = cls._compute_temperature(nc_path, mask,
                                                flatten_order=flatten_order)
        elif var.startswith('pressure'):
            var_data = cls._compute_pressure(nc_path, mask,
                                             flatten_order=flatten_order)
        elif var.startswith('wind'):
            height = var.split('_')[-1].strip('m')
            if not height:
                msg = ('Expecting either windspeed_<height>m or '
                       'winddirection_<height>m to extract wind from ERA5, '
                       'but recieved {}'.format(var))
                logger.error(msg)
                raise ValueError(msg)

            if var.startswith('windspeed'):
                idx = 0
            elif var.startswith('winddirection'):
                idx = 1
            else:
                msg = ('Expecting either windspeed_<height>m or '
                       'winddirection_<height>m to extract wind from ERA5, '
                       'but recieved {}'.format(var))
                logger.error(msg)
                raise ValueError(msg)

            var_data = cls._compute_wind(nc_path, height, mask,
                                         flatten_order=flatten_order)[idx]
        else:
            msg = ('Currently we can only extract "temperature", "pressure", '
                   '"windspeed", or "winddirection" from ERA5, but {} was '
                   'requested'.format(var))
            logger.error(msg)
            raise NotImplementedError(msg)

        var_data *= scale
        var_data = change_dtype(var_data, dtype)

        return var_data

    @staticmethod
    def extract_lat_lon(lat_lon_path, flatten_order='F'):
        """
        Extract, flatten, and combine lat lon coordinates

        Parameters
        ----------
        lat_lon_path : str
            Path to .nc file containing lat and lon arrays
        flatten_order : str
            flatten order kwarg, default = 'F' (column major), 'C' is row major

        Returns
        -------
        lat_lon : ndarray
            2d array of lat lon coordinates
        """
        # Extract lat, lon from .nc file
        with WRF(lat_lon_path) as wrf_data:
            lat, lon = wrf_data.get_lat_lon

        lon = np.where(lon > 180, lon - 360, lon)
        lon, lat = np.meshgrid(lon, lat)
        lat = lat.flatten(flatten_order)
        lon = lon.flatten(flatten_order)
        lat_lon = np.dstack((lat, lon))[0]

        return lat_lon

    def _check_meta_coords(self, meta_coords, coords_atol=1e-6):
        """
        Compare meta and wtk lat lons coordinates

        Parameters
        ----------
        meta_coords : ndarray
            (n, 2) coordinats from h5 meta data
        coords_atol : float, optional
            Absolute threshold for comparing meta lat, lons and .nc lat, lons,
            by default 1e-6
        """
        lat_lon = self.extract_lat_lon(self._nc_files[0],
                                       flatten_order=self._flatten_order)

        self.check_coords(meta_coords, lat_lon[self._mask], atol=coords_atol)

    def _extract_var_data(self, var, scale, dtype, max_workers=None):
        """
        Extract timeseries variable data from ERA5 .nc files

        Parameters
        ----------
        nc_files : list
            List of ERA5 .nc file paths to be extracted
        var : str
            Desired variable to compute from ERA5 data
        scale : float
            Scale factor by which to multiply ERA5 values prior to saving to h5
        dtype : np.dtype | str
            dtype to convert scaled values to
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'
        max_workers : int, optional
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial, by default None

        Returns
        -------
        var_data : ndarray
            variable data in timeseries format
        """
        if max_workers is None:
            max_workers = os.cpu_count()

        try:
            ts = time.time()
            if max_workers > 1:
                with SpawnProcessPool(max_workers=max_workers) as exe:
                    futures = [exe.submit(self._compute_era5_var, nc_path,
                                          var, scale, dtype, self._mask,
                                          flatten_order=self._flatten_order)
                               for nc_path in self._nc_files]

                    var_data = [future.result() for future in futures]
            else:
                var_data = [
                    self._compute_era5_var(nc_path, var, scale, dtype,
                                           self._mask,
                                           flatten_order=self._flatten_order)
                    for nc_path in self._nc_files]

            tt = (time.time() - ts) / 60
            logger.debug('\t - nc data from {} extracted in {:.4f} minutes'
                         .format(var, tt))

            return np.vstack(var_data)
        except Exception:
            logger.exception('Error extracting nc data for {}'.format(var))
            raise

    def transfer(self, max_workers=None):
        """
        Transfer timesteps in .nc files with to .h5 file

        Parameters
        ----------
        max_workers : int, optional
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial, by default None
        """
        var = self._var_attrs.name
        logger.debug('\t - {} files to be transfered'
                     .format(len(self._nc_files)))
        nc_data = self._extract_var_data(var,
                                         self._var_attrs['scale'],
                                         self._var_attrs['dtype'],
                                         max_workers=max_workers)
        transfer_size = self._h5_slice.stop - self._h5_slice.start
        if len(nc_data) != transfer_size:
            msg = ('nc data length {} does not match number of timesteps to be'
                   ' transfered {}!'.format(len(nc_data), transfer_size))
            logger.error(msg)
            raise RuntimeError(msg)

        with h5py.File(self._h5_path, 'a') as f:
            var_ts = f[var]
            var_ts[self._h5_slice] = nc_data

        self._status.iloc[self._h5_slice] = True

    @classmethod
    def run(cls, h5_path, era5_dir, var_attrs, meta_coords, mask, status,
            time_format='%Y_%m_%d', flatten_order='F', coords_atol=1e-6,
            max_workers=None):
        """
        Process .nc files in ERA5 directory and add to .h5

        Parameters
        ----------
        h5_path : str
            h5 file to write into
        era5_dir : str
            ERA5 .nc directory to process
        var_attrs : pandas.Series
            Series of variable attributes
        status : pandas.DateFrame
            Timeseries status
        time_format : str, optional
            Time format in .nc filenames to parse out,
            by default '%Y_%m_%d
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'
        max_workers : int, optional
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial, by default None

        Returns
        -------
        status : pandas.DataFrame
            Updated Timeseries status dataframe
        """
        dir_to_h5 = cls(h5_path, era5_dir, var_attrs, meta_coords, mask,
                        status, time_format=time_format,
                        flatten_order=flatten_order, coords_atol=coords_atol)
        dir_to_h5.transfer(max_workers=max_workers)

        return dir_to_h5._status


class ERA5toH5(BaseToH5):
    """
    Class to handle the extraction of ERA5 .nc data into time-series .h5 format
    for a single year
    """
    DEFAULT_ATTRS = ERA5_VARS

    def __init__(self, h5_path, meta_path, year=None, var_attr_path=None,
                 process_dir=None, flatten_order='F'):
        """
        Parameters
        ----------
        h5_path : str
            Path to .h5 file
        meta_path : str
            Path to ERA5 meta data/mask
        year : int, optional
            Year to process, needed if the year cannot be parsed from the h5
            file path, by default None
        var_attr_path : str, optional
            Path to json file with variable attribute data:
            (name, dtype, scale_factor, units)
            This file defines which variables to transfer to .h5 file.
            If none use default attributes in ERA5.variable_attributes,
            by default None
        process_dir : str, optional
            Temporary directory to process .h5 file into before moving to
            h5_path, by default None
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'
        """
        super().__init__(h5_path, meta_path,
                         year=year, dt='h',
                         var_attr_path=var_attr_path,
                         process_dir=process_dir,
                         flatten_order=flatten_order)

    def process_dir(self, nc_dir, time_format='%Y_%m_%d', max_workers=None):
        """
        Extract ERA5 .nc files from directory and load into .h5 file

        Parameters
        ----------
        nc_dir : str
            Path to .nc directory to process
        time_format : str, optional
            Time format in .nc filenames to parse out,
            by default '%Y-%m-%d_%H_%M_%S'
        max_workers : int, optional
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial, by default None
        """
        dir_name = os.path.basename(nc_dir)
        logger.info('- Processing {}'.format(dir_name))
        ts = time.time()
        for var, var_attrs in self._var_attrs.iterrows():
            tv = time.time()
            status = self.status
            logger.info('\t- Processing {}'.format(var))
            status = ERA5Dir.run(self._h5_path, nc_dir, var_attrs,
                                 self.coordinates, self.mask, status,
                                 time_format=time_format,
                                 flatten_order=self._flatten_order,
                                 max_workers=max_workers)
            tvt = (time.time() - tv) / 60
            logger.debug('\t- {} processed in {:.4f} minutes'
                         .format(var, tvt))
            log_mem(logger)

        tt = (time.time() - ts) / 3600
        logger.info('- {}, processed in {:.4f} hours'.format(dir_name, tt))
        self.status = status

    def to_h5(self, era5_root, time_format='%Y_%m_%d', max_workers=None,
              clobber=False):
        """
        Process ERA5 .nc files into annual .h5

        Parameters
        ----------
        era5_root : str
            Path to ERA5 root directory containing monthly sub-directories
        time_format : str, optional
            Time format in .nc filenames to parse out,
            by default '%Y-%m-%d_%H_%M_%S'
        max_workers : int, optional
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial, by default None
        clobber : bool, optional
            Delete .h5 file if it exists and re-create, by default False
        """
        self.create_h5(version=None, clobber=clobber)

        for m in list(range(1, 13)):
            month = '{:02d}'.format(m)
            month_dir = os.path.join(era5_root, month)
            try:
                self.process_dir(month_dir,
                                 time_format=time_format,
                                 max_workers=max_workers)
            except Exception:
                logger.exception('- Error processing {}'
                                 .format(month))
                raise

        self._clean_up()

    @classmethod
    def run(cls, h5_path, meta_path, lat_lon_path, era5_root,
            year=None, var_attr_path=None, process_dir=None,
            flatten_order='F', time_format='%Y_%m_%d',
            max_workers=None, clobber=False):
        """
        Create annual ERA5 .h5 file

        Parameters
        ----------
        h5_path : str
            Path to .h5 file
        meta_path : str
            Path to ERA5 meta data/mask
        lat_lon_path : str
            Path to .nc file containing ERA5 lat and lon arrays
        era5_root : str
            Path to ERA5 root directory containing monthly sub-directories
        year : int, optional
            Year to process, needed if the year cannot be parsed from the h5
            file path, by default None
        var_attr_path : str, optional
            Path to json file with variable attribute data:
            (name, dtype, scale_factor, units)
            This file defines which variables to transfer to .h5 file.
            If none use default attributes in ERA5.variable_attributes,
            by default None
        process_dir : str, optional
            Temporary directory to process .h5 file into before moving to
            h5_path, by default None
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'
        time_format : str, optional
            Time format in .nc filenames to parse out,
            by default '%Y-%m-%d_%H_%M_%S'
        max_workers : int, optional
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial, by default None
        clobber : bool, optional
            Delete .h5 file if it exists and re-create, by default False
        """
        logger.info('Processing {} to {}:'
                    .format(era5_root, h5_path))
        yeartoH5 = cls(h5_path, meta_path, lat_lon_path, year=year,
                       var_attr_path=var_attr_path, process_dir=process_dir,
                       flatten_order=flatten_order)

        ts = time.time()
        yeartoH5.to_h5(era5_root, time_format=time_format,
                       max_workers=max_workers, clobber=clobber)
        tt = (time.time() - ts) / 3600
        logger.info('- {} processed in {:.4f} hours'.format(h5_path, tt))
