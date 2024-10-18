# -*- coding: utf-8 -*-
"""
Module to convert .nc files to timeseries .h5 files
"""
from abc import ABC
import h5py
import logging
import netCDF4 as nc
import numpy as np
import os
import pandas as pd
import shutil
import time
from warnings import warn

from rex.rechunk_h5.chunk_size import TimeseriesChunkSize, ArrayChunkSize
from rex.utilities.execution import SpawnProcessPool
from rex.utilities.loggers import log_mem
from rex.utilities.utilities import parse_year, to_records_array

from wtk.wrf import WRF
from wtk.variable_attributes import load_h5_attrs, H5_VARS
from wtk.utilities import (get_wtk_files, get_file_times, temp_K_to_C,
                           change_dtype)

logger = logging.getLogger(__name__)


class BaseToH5(ABC):
    """
    Base class to handle the extraction of .nc data into time-series .h5 format
    for a single year
    """
    DEFAULT_ATTRS = H5_VARS
    DEFAULT_GENERATOR = "WTK"

    def __init__(self, h5_path, meta_path, year=None, var_attr_path=None,
                 dt='h', process_dir=None, flatten_order='F'):
        """
        Parameters
        ----------
        h5_path : str
            Path to .h5 file
        meta_path : str
            Path to WTK meta data/mask
        year : int, optional
            Year to process, needed if the year cannot be parsed from the h5
            file path, by default None
        var_attr_path : str, optional
            Path to json file with variable attribute data:
            (name, dtype, scale_factor, units)
            This file defines which variables to transfer to .h5 file.
            If none use default attributes in wtk.variable_attributes,
            by default None
        dt : str, optional
            Temporal resolution of data to process into .h5, by default 'h'
        process_dir : str, optional
            Temporary directory to process .h5 file into before moving to
            h5_path, by default None
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'
        """
        self._meta, self._mask = self.extract_meta(meta_path)
        if process_dir is not None:
            self._final_path = h5_path
            self._h5_path = os.path.join(process_dir,
                                         os.path.basename(h5_path))
        else:
            self._final_path = None
            self._h5_path = h5_path

        self._status = None
        self._process_dir = process_dir
        self._year = self._parse_year(os.path.basename(h5_path), year=year)
        self._time_index = self._create_time_index(self._year, dt=dt)
        self._var_attrs = load_h5_attrs(json_path=var_attr_path,
                                        default_attrs=self.DEFAULT_ATTRS,
                                        generator=self.DEFAULT_GENERATOR)
        self._flatten_order = flatten_order

    @property
    def meta(self):
        """
        Meta data

        Returns
        -------
        numpy.rec.array
            Locational meta data
        """
        return self._meta

    @property
    def mask(self):
        """
        Mask used to extract .nc arrays

        Returns
        -------
        ndarray
            Boolean mask of sites to extract from flattened .nc data
        """
        return self._mask

    @property
    def coordinates(self):
        """
        Latitude, longitude cooridinates of all sites

        Parameters
        ----------
        coords : ndarray
            (lat, lon) pairs for all sites in meta
        """
        coords = np.dstack((self._meta['latitude'],
                            self._meta['longitude']))[0]

        return coords

    @property
    def time_index(self):
        """
        Converted time_index to bit-string ndarray

        Returns
        -------
        ndarray
            Vector of bit-string datetime steps
        """
        # pylint: disable=no-member
        time_index = self._time_index.tz_localize('UTC').astype(str)
        dtype = "S{}".format(len(time_index[0]))

        return np.array(time_index, dtype=dtype)

    @property
    def var_shape(self):
        """
        Variable array shape

        Returns
        -------
        tuple
            Variable array shape == (time-steps, sites)
        """
        return (len(self._time_index), len(self._meta))

    @property
    def status(self):
        """
        Processing status

        Returns
        -------
        status : pandas.DataFrame
            Status DataFrame with index = time_index and
            boolean 'filled' column with current processing status
        """
        if self._status is None:
            status_path = self._h5_path.replace('.h5', '_status.csv')
            if os.path.exists(status_path):
                logger.info('Found previous jobs status: {}'
                            .format(status_path))
                self._status = pd.read_csv(status_path, index_col=0,
                                           parse_dates=True)
            else:
                self._status = pd.DataFrame(index=self._time_index)
                self._status['filled'] = False

        return self._status

    @status.setter
    def status(self, status):
        """
        Save status to disc

        Parameters
        ----------
        status : pandas.DataFrame
            Updated status DataFrame
        """
        self._status = status
        status_path = self._h5_path.replace('.h5', '_status.csv')
        status.to_csv(status_path)

    @classmethod
    def check_meta_coords(cls, meta_path, lat_lon_path, flatten_order='F',
                          atol=1e-6):
        """
        Check meta coordinates against WRF lat, lon array, ensure coordinates
        match and WRF variables are flattened using the proper order

        Parameters
        ----------
        meta_coords : ndarray
            (n, 2) array of (lat, lon) coordinates in h5 meta data
        lat_lon_path : str
            Path to .nc file containing lat and lon arrays
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'
        atol : float, optional
            Absolute threshold for comparing meta lat, lons and .nc lat, lons,
            by default 1e-6
        """
        meta, mask = cls.extract_meta(meta_path)
        meta_coords = np.dstack((meta['latitude'], meta['longitude']))[0]
        lat_lon = DirToH5.extract_lat_lon(lat_lon_path,
                                          flatten_order=flatten_order)[mask]

        DirToH5.check_coords(meta_coords, lat_lon, atol=atol)

        return meta, mask

    @classmethod
    def extract_meta(cls, meta_path):
        """
        Load meta data, mask and convert to records array for .h5 file

        Parameters
        ----------
        meta_path : str
            Path to .csv with meta data (lat, lon, elev, offshore, mask)

        Returns
        -------
        meta_out : numpy.rec.array
            Meta data for sites in .h5 as a records array
        mask : ndarray
            Boolean mask to apply to flattened .nc data
        """
        # pylint: disable=no-member
        meta = pd.read_csv(meta_path)

        if 'gid' in meta:
            meta = meta.sort_values('gid')
        else:
            meta.index.name = 'gid'
            meta = meta.reset_index()

        if "mask" not in meta:
            msg = "Did not find 'mask' in meta. Using all coordinates!"
            logger.warning(msg)
            warn(msg)
            meta['mask'] = True

        mask = meta['mask'].values
        meta = meta[mask].drop(['gid', 'mask'], axis=1)

        return to_records_array(meta), mask

    @staticmethod
    def _parse_year(fname, year=None):
        """
        Attempt to parse a year out of a file name

        Parameters
        ----------
        fname : str
            File name from which year is to be parsed
        year : int, optional
            Year to process, needed if the year cannot be parsed from the h5
            file path, by default None

        Returns
        -------
        year : int | NoneType
            Year if in file_name
        """
        if year is None:
            # char leading year cannot be 0-9
            # char trailing year can be end of str or not 0-9
            try:
                year = parse_year(fname)
            except RuntimeError as ex:
                msg = ('Cannot parse a year from {}, please supply one'
                       .format(fname))
                logger.error(msg)
                raise RuntimeError(msg) from ex
        else:
            year = int(year)

        return year

    @staticmethod
    def _create_time_index(year, dt='h'):
        """
        Create time_index for desired year w/ given resolution

        Parameters
        ----------
        year : int
            Year of interest
        dt : str, optional
            Temporal resolution, by default 'h'

        Returns
        -------
        pandas.DatetimeIndex
            DatetimeIndex for given year with desired resolution
        """
        start = '{:}'.format(year)
        end = '{:}'.format(year + 1)

        return pd.date_range(start, end, freq=dt, inclusive='left')

    @staticmethod
    def _get_fillvalue(dtype):
        """
        Get fillvalue as dtype.max

        Parameters
        ----------
        dtype : str | np.dtype
            Numpy dtype

        Returns
        -------
        fillvalue : int | float
            Maximum value for dtype
        """
        if np.issubdtype(dtype, np.integer):
            fillvalue = np.iinfo(dtype).max
        elif np.issubdtype(dtype, np.floating):
            fillvalue = np.finfo(dtype).max
        else:
            msg = '{} must be an integer or float dtype'.format(dtype)
            logger.error(msg)
            raise RuntimeError(msg)

        return fillvalue

    @staticmethod
    def _clobber(h5_path):
        """
        Remove existing .h5 and status file to allow for re-creation

        Parameters
        ----------
        h5_path : [type]
            [description]
        """
        logger.warning('{} already exists and will be deleted and '
                       're-created'.format(h5_path))
        os.remove(h5_path)

        status_file = h5_path.replace('.h5', '_status.csv')
        if os.path.isfile(status_file):
            os.remove(status_file)

    def get_var_attrs(self, var):
        """
        Attributes for variable being processed

        Parameters
        ----------
        var : str
            Variable name

        Returns
        -------
        var_attrs : pandas.Series
            Series of variable attributes (dtype, scale, units)
        """
        return self._var_attrs.loc[var]

    def create_h5_ti(self, h5_file):
        """Initialize the time_index dataset in the output h5 file

        Parameters
        ----------
        h5_file : h5py.File
            An open h5py File handler with write privlidges
        """
        time_index = self.time_index
        chunks = ArrayChunkSize.compute(time_index)
        h5_file.create_dataset('time_index',
                               shape=time_index.shape,
                               dtype=time_index.dtype,
                               chunks=chunks,
                               data=time_index)
        logger.info('- time_index created')
        logger.debug('\t- shape = {}, dtype={}, chunks={}'
                     .format(time_index.shape, time_index.dtype, chunks))

    def create_h5_meta(self, h5_file):
        """Initialize the meta dataset in the output h5 file

        Parameters
        ----------
        h5_file : h5py.File
            An open h5py File handler with write privlidges
        """
        chunks = ArrayChunkSize.compute(self.meta)
        h5_file.create_dataset('meta',
                               shape=self.meta.shape,
                               dtype=self.meta.dtype,
                               chunks=chunks,
                               data=self.meta)
        logger.info('- meta created')
        logger.debug('\t- shape = {}, dtype={}, chunks={}'
                     .format(self.meta.shape, self.meta.dtype, chunks))

    def create_h5_coords(self, h5_file):
        """Initialize the coordinates dataset in the output h5 file

        Parameters
        ----------
        h5_file : h5py.File
            An open h5py File handler with write privlidges
        """
        coords = self.coordinates
        chunks = ArrayChunkSize.compute(coords)
        h5_file.create_dataset('coordinates',
                               shape=coords.shape,
                               dtype=coords.dtype,
                               chunks=chunks,
                               data=coords)
        logger.info('- coordinates created')
        logger.debug('\t- shape = {}, dtype={}, chunks={}'
                     .format(coords.shape, coords.dtype, chunks))

    def create_h5(self, version=None, clobber=False):
        """
        Initialize .h5 file

        Parameters
        ----------
        version : str, optional
            Global version attribute, by default None
        """
        if os.path.exists(self._h5_path):
            if clobber:
                self._clobber(self._h5_path)
            else:
                msg = ('{} already exists! To re-create set "clobber=True"'
                       .format(self._h5_path))
                logger.error(msg)
                raise FileExistsError(msg)

        with h5py.File(self._h5_path, 'w-') as h5_file:
            logger.info('- Creating {}:'.format(self._h5_path))
            if version:
                h5_file.attrs['version'] = version

            self.create_h5_ti(h5_file)
            self.create_h5_meta(h5_file)
            self.create_h5_coords(h5_file)

            for var, var_attrs in self._var_attrs.iterrows():
                fill_value = self._get_fillvalue(var_attrs['dtype'])
                if 'chunks' in var_attrs:
                    chunks = var_attrs['chunks']
                else:
                    chunks = TimeseriesChunkSize.compute(self.var_shape,
                                                         var_attrs['dtype'])

                if ('force_name' in var_attrs
                        and isinstance(var_attrs['force_name'], str)):
                    # Use the forced name in the h5 file
                    # if one is provided by the user
                    var = var_attrs['force_name']

                var_set = h5_file.create_dataset(var, shape=self.var_shape,
                                                 dtype=var_attrs['dtype'],
                                                 fillvalue=fill_value,
                                                 chunks=chunks)

                var_set.attrs['scale_factor'] = var_attrs['scale']
                var_set.attrs['units'] = var_attrs['units']
                var_set.attrs['fill_value'] = fill_value
                if 'force_name' in var_attrs:
                    var_set.attrs['force_name'] = var_attrs['force_name']

                logger.info('- {} initialized'.format(var))
                logger.debug('\t- shape = {}, dtype={}, chunks={}'
                             .format(var_set.shape, var_set.dtype, chunks))

    def _clean_up(self):
        """
        Clean up files and ensure all time-steps have been filled!
        """
        if np.sum(~self.status['filled']) != 0:
            missing = self.status.index[~self.status['filled']]
            msg = ('Timeseries is incomplete:'
                   '\n\t-{} timesteps were not filled'
                   '\n\t-{}'.format(len(missing), missing))
            logger.error(msg)
            raise RuntimeError(msg)

        status_path = self._h5_path.replace('.h5', '_status.csv')
        os.remove(status_path)

        if self._final_path is not None:
            logger.debug('\t- Copying {} to {}'
                         .format(self._h5_path, self._final_path))
            shutil.copy(self._h5_path, self._final_path)
            os.remove(self._h5_path)
            self._h5_path, self._final_path = self._final_path, None


class DirToH5:
    """
    Process directory of .nc files to .h5 file
    """

    def __init__(self, h5_path, wtk_dir, var_attrs, meta_coords, mask, status,
                 spinup_time=24, time_format='%Y-%m-%d_%H_%M_%S',
                 flatten_order='F', coords_atol=1e-6, lat_lon_path=None):
        """
        Parameters
        ----------
        h5_path : str
            h5 file to write into
        wtk_dir : str
            year-month .nc directory to process
        var_attrs : pandas.Series
            Series of variable attributes
        meta_coords : ndarray
            (n, 2) array of meta (lat, lon) coordinates
        mask : ndarray
            Boolean masks for wtk_region after flattening of wtk_variable
        status : pandas.DateFrame
            Timeseries status
        spinup_time : int, optional
            hours of spin up time, by default 24
        time_format : str, optional
            Time format in .nc filenames to parse out,
            by default '%Y-%m-%d_%H_%M_%S'
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'
        coords_atol : float, optional
            Absolute threshold for comparing meta lat, lons and .nc lat, lons,
            by default 1e-6
        lat_lon_path : str, optional
            Path to optional .nc file containing lat and lon arrays,
            being depricated, by default None
        """
        self._h5_path = h5_path
        self._to_process = self._files_to_process(wtk_dir, status,
                                                  spinup_time=spinup_time,
                                                  time_format=time_format)

        self._var_attrs = var_attrs
        self._mask = mask
        self._status = status
        self._flatten_order = flatten_order
        self._check_meta_coords(meta_coords, coords_atol=coords_atol,
                                lat_lon_path=lat_lon_path)

        month = os.path.basename(wtk_dir)
        logger.debug('\t - Processing {m}'.format(m=month))

    @staticmethod
    def _files_to_process(nc_dir, status, spinup_time=24,
                          time_format='%Y-%m-%d_%H_%M_%S'):
        """
        Find WTK .nc files in nc_dir and determine which files to merge with
        existing data in .h5 and which to transfer to .h5

        Parameters
        ----------
        nc_dir : str
            Path to WTK file directory
        status : pandas.DataFrame
            DataFrame with timeseries status
        spinup_time : int, optional
            hours of spin up time, by default 24
        time_format : str, optional
            Time format in .nc filenames to parse out,
            by default '%Y-%m-%d_%H_%M_%S'

        Returns
        -------
        merge_files : list
            List of file paths to merge with .h5 timeseries data
        merge_slice : slice
            List slice in .h5 timeseries that correspond to merge_files
        transfer_files : list
            List of file paths to transfer to .h5 timeseries
        transfer_slice : slice
            List slice in .h5 timeseries that correspond to transfer_files
        """
        files, file_times = get_file_times(get_wtk_files(nc_dir),
                                           spinup_time=spinup_time,
                                           time_format=time_format)
        time_index = status.index
        filled = time_index[status['filled']]

        overlap = np.isin(file_times, time_index)
        file_times = file_times[overlap]
        files = files[overlap]
        overlap = np.isin(file_times, filled)

        merge_files = files[overlap]
        merge_pos = np.where(np.isin(time_index, file_times[overlap]))[0]
        if merge_pos.size:
            merge_slice = slice(merge_pos[0], merge_pos[-1] + 1)
            merge_size = merge_slice.stop - merge_slice.start
            if len(merge_files) != merge_size:
                bad = time_index[merge_slice].isin(time_index[merge_pos])
                bad = time_index[merge_slice][~bad]
                msg = ('Number of files to merge ({}) does not match number '
                       'of timesteps to be modified ({})!\nTimesteps {} are '
                       'missing!'
                       .format(len(merge_files), merge_size, bad))
                logger.error(msg)
                raise RuntimeError(msg)
        else:
            merge_slice = None

        transfer_files = files[~overlap]
        transfer_pos = np.where(np.isin(time_index, file_times[~overlap]))[0]
        if transfer_pos.size:
            transfer_slice = slice(transfer_pos[0], transfer_pos[-1] + 1)
            transfer_size = transfer_slice.stop - transfer_slice.start
            if len(transfer_files) != transfer_size:
                bad = time_index[transfer_slice].isin(time_index[transfer_pos])
                bad = time_index[transfer_slice][~bad]
                msg = ('Number of files to transfered ({}) does not match '
                       'number of timesteps to be loaded ({})!\nTimesteps {} '
                       'are missing!'
                       .format(len(transfer_files), transfer_size, bad))
                logger.error(msg)
                raise RuntimeError(msg)
        else:
            transfer_slice = None

        return merge_files, merge_slice, transfer_files, transfer_slice

    @staticmethod
    def extract_lat_lon(wtk_path, lat_lon_path=None, flatten_order='F'):
        """
        Extract, flatten, and combine lat lon coordinates

        Parameters
        ----------
        wtk_path : str
            Path to WTK .nc file
        lat_lon_path : str, optional
            Path to optional .nc file containing lat and lon arrays,
            being depricated, by default None
        flatten_order : str
            flatten order kwarg, default = 'F' (column major), 'C' is row major

        Returns
        -------
        lat_lon : ndarray
            2d array of lat lon coordinates
        """
        # Extract lat, lon from .nc file
        with WRF(wtk_path) as wrf_data:
            lat, lon = wrf_data._get_lat_lon(lat_lon=lat_lon_path)

        lat = lat.flatten(flatten_order)
        lon = lon.flatten(flatten_order)
        lat_lon = np.dstack((lat, lon))[0]

        return lat_lon

    @staticmethod
    def check_coords(meta_coords, lat_lon, atol=1e-6):
        """
        Compare meta and WTK lat lon

        Parameters
        ----------
        meta_coords : ndarray
            (n, 2) array of meta (lat, lon) coordinates
        lat_lon : ndarray
            (n, 2) array of flattened WTK (lat, lon) coordinates
        atol : float, optional
            Absolute threshold for comparing meta lat, lons and .nc lat, lons,
            by default 1e-6
        """
        if not np.allclose(lat_lon, meta_coords, rtol=0, atol=atol):
            diff = np.mean(np.abs(lat_lon - meta_coords))
            msg = ('.nc (lat, lon) and meta (lat, lon) do not match! '
                   'Values differ by {} on average'.format(diff))
            logger.error(msg)
            raise ValueError(msg)

    @staticmethod
    def _extract_nc_var(nc_path, var, mask, scale, dtype, flatten_order='F'):
        """
        Extract variable from WTK .nc file

        Parameters
        ----------
        nc_path : str
            path to WTK netCDF file
        var : str
            WTK variable name
        mask : ndarray
            boolean mask of lat,lon locations to extract from netCDF file
        scale : float
            Scale factor by which to multiply WTK values prior to saving to h5
        dtype : np.dtype | str
            dtype to convert scaled values to
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'

        Returns
        -------
        var_data : ndarray
            Flattened array of masked variable data extracted from netCDF WTK
            file. Values are scaled and converted to dtype
        """
        try:
            # pylint: disable=no-member
            with nc.Dataset(nc_path, "r") as nc_file:
                var_data = nc_file.variables[var][...]

            if isinstance(var_data, np.ma.MaskedArray):
                var_data = var_data.data

            if 'temperature' in var:
                var_data = temp_K_to_C(var_data)

            # Flatten, mask, and scale variable data
            var_data = var_data.flatten(order=flatten_order)[mask] * scale
            var_data = change_dtype(var_data, dtype)
        except Exception:
            logger.exception('Error extracting {} from {}'
                             .format(var, nc_path))
            raise

        return var_data

    @classmethod
    def _extract_var_data(cls, nc_files, var, mask, scale, dtype,
                          max_workers=None, flatten_order='F'):
        """
        Extract timeseries variable data from WTK .nc files

        Parameters
        ----------
        nc_files : list
            List of WTK .nc file paths to be extracted
        var : str
            WTK variable name
        mask : ndarray
            boolean mask of lat,lon locations to extract from netCDF file
        scale : float
            Scale factor by which to multiply WTK values prior to saving to h5
        dtype : np.dtype | str
            dtype to convert scaled values to
        max_workers : int, optional
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial, by default None
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'

        Returns
        -------
        var_data : ndarray
            variable data in timeseries format
        """
        f_order = flatten_order
        if max_workers is None:
            max_workers = os.cpu_count()

        try:
            ts = time.time()
            if max_workers > 1:
                with SpawnProcessPool(max_workers=max_workers) as exe:
                    futures = [exe.submit(cls._extract_nc_var,
                                          nc_path, var, mask, scale,
                                          dtype, flatten_order=f_order)
                               for nc_path in nc_files]

                    var_data = [future.result() for future in futures]
            else:
                var_data = [cls._extract_nc_var(nc_path, var, mask, scale,
                                                dtype, flatten_order=f_order)
                            for nc_path in nc_files]

            tt = (time.time() - ts) / 60
            logger.debug('\t - nc data from {v} extracted in {t:.4f} minutes'
                         .format(v=var, t=tt))

            return np.array(var_data, dtype=dtype)
        except Exception:
            logger.exception('Error extracting nc data for {:}'.format(var))
            raise

    def _check_meta_coords(self, meta_coords, coords_atol=1e-6,
                           lat_lon_path=None):
        """
        Compare meta and wtk lat lons coordinates

        Parameters
        ----------
        meta_coords : ndarray
            (n, 2) coordinats from h5 meta data
        coords_atol : float, optional
            Absolute threshold for comparing meta lat, lons and .nc lat, lons,
            by default 1e-6
        lat_lon_path : str, optional
            Path to optional .nc file with lat lon arrays, to be depricated,
            by default None
        """
        wtk_nc = self._to_process[2][0]
        lat_lon = self.extract_lat_lon(wtk_nc, lat_lon_path=lat_lon_path,
                                       flatten_order=self._flatten_order)

        self.check_coords(meta_coords, lat_lon[self._mask], atol=coords_atol)

    def merge(self, max_workers=None):
        """
        Merge timesteps in .nc files with existing data in .h5 file

        Parameters
        ----------
        max_workers : int
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial'
        """
        var = self._var_attrs.name
        dtype = self._var_attrs['dtype']
        merge_files, merge_slice = self._to_process[:2]
        if merge_files.size:
            logger.debug('\t - {:} files to be merged'
                         .format(len(merge_files)))
            nc_data = self._extract_var_data(merge_files, var, self._mask,
                                             self._var_attrs['scale'],
                                             dtype, max_workers=max_workers,
                                             flatten_order=self._flatten_order)
            merge_size = merge_slice.stop - merge_slice.start
            if len(nc_data) != merge_size:
                msg = ('nc data does not match number of timesteps to be '
                       'modified!')
                logger.error(msg)
                raise RuntimeError(msg)

            frac = 1 - np.arange(merge_size) / (merge_size - 1)

            # Merge existing variable data with nc_data
            frac = np.array([frac, ] * nc_data.shape[1]).T
            with h5py.File(self._h5_path, 'a') as f:
                var_ts = f[var]
                merge_data = var_ts[merge_slice] * frac + nc_data * (1 - frac)
                var_ts[merge_slice] = change_dtype(merge_data, dtype)

    def transfer(self, max_workers=None):
        """
        Transfer timesteps in .nc files with to .h5 file

        Parameters
        ----------
        max_workers : int
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial
        """
        var = self._var_attrs.name

        if (hasattr(self._var_attrs, 'force_name')
                and isinstance(self._var_attrs.force_name, str)):
            # Use the forced name in the h5 file if one is provided by the user
            h5_var_name = self._var_attrs.force_name
        else:
            h5_var_name = var

        dtype = self._var_attrs['dtype']
        transfer_files, transfer_slice = self._to_process[2:]
        if transfer_files.size:
            logger.debug('\t - {:} files to be transfered'
                         .format(len(transfer_files)))
            nc_data = self._extract_var_data(transfer_files, var,
                                             self._mask,
                                             self._var_attrs['scale'],
                                             dtype, max_workers=max_workers,
                                             flatten_order=self._flatten_order)
            transfer_size = transfer_slice.stop - transfer_slice.start
            if len(nc_data) != transfer_size:
                msg = ('nc data does not match number of timesteps to be '
                       'transfered!')
                logger.error(msg)
                raise RuntimeError(msg)

            with h5py.File(self._h5_path, 'a') as f:
                var_ts = f[h5_var_name]
                var_ts[transfer_slice] = nc_data

            locs = self._status.index[transfer_slice]
            self._status.loc[locs, 'filled'] = True

    def _run(self, merge_months=False, max_workers=None):
        """
        Process .nc files in year-month directory to .h5

        Parameters
        ----------
        merge_months : bool, optional
            If True, merge duplicate files using a weighted average across seam
            If False, retain files at the end of each run, by default False
        max_workers : int, optional
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial, by default None
        """
        try:
            ts = time.time()
            # Merge duplicate files at seam
            if merge_months:
                self.merge(max_workers=max_workers)
                log_mem(logger)

            # Transfer new data
            self.transfer(max_workers=max_workers)
            log_mem(logger)

            tt = (time.time() - ts) / 3600
            logger.debug('\t - processed in {:.4f} hours'
                         .format(tt))
        except Exception:
            logger.exception('- processing failed')
            raise

    @classmethod
    def run(cls, h5_path, wtk_dir, var_attrs, meta_coords, mask, status,
            spinup_time=24, time_format='%Y-%m-%d_%H_%M_%S',
            flatten_order='F', coords_atol=1e-6, lat_lon_path=None,
            merge_months=False, max_workers=None):
        """
        Process .nc files in year-month directory to .h5

        Parameters
        ----------
        h5_path : str
            h5 file to write into
        var : str
            Variable to process
        wtk_dir : str
            year-month .nc directory to process
        var_attrs : pandas.Series
            Series of variable attributes
        mask : ndarray
            Boolean masks for wtk_region after flattening of wtk_variable
        status : pandas.DateFrame
            Timeseries status
        spinup_time : int, optional
            hours of spin up time, by default 24
        time_format : str, optional
            Time format in .nc filenames to parse out,
            by default '%Y-%m-%d_%H_%M_%S'
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'
        coords_atol : float, optional
            Absolute threshold for comparing meta lat, lons and .nc lat, lons,
            by default 1e-6
        lat_lon_path : str, optional
            Path to optional .nc file containing lat and lon arrays,
            being depricated, by default None
        merge_months : bool, optional
            If True, merge duplicate files using a weighted average across seam
            If False, retain files at the end of each run, by default False
        max_workers : int, optional
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial, by default None

        Returns
        -------
        _status : pandas.DataFrame
            Updated Timeseries status dataframe
        """
        dir_to_h5 = cls(h5_path, wtk_dir, var_attrs, meta_coords, mask,
                        status, spinup_time=spinup_time,
                        time_format=time_format, flatten_order=flatten_order,
                        coords_atol=coords_atol, lat_lon_path=lat_lon_path)
        dir_to_h5._run(merge_months=merge_months, max_workers=max_workers)

        return dir_to_h5._status
