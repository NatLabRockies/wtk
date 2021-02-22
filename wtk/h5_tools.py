# -*- coding: utf-8 -*-
"""
Module to convert .nc WTK files to timeseries .h5 files
"""
from collections import OrderedDict
import h5py
import logging
import netCDF4 as nc
import numpy as np
import os
import pandas as pd
import shutil
import time

from rex.rechunk_h5.rechunk_h5 import to_records_array
from rex.utilities.loggers import log_mem
from rex.utilities.execution import SpawnProcessPool
from rex.utilities.utilities import parse_year

from wtk.wrf import WRF
from wtk.variable_attributes import default_h5_attrs
from wtk.utilities import get_file_times

logger = logging.getLogger(__name__)


class WTKtoH5:
    """
    Class to handle the extraction of WTK .nc data into time-series .h5 format
    for a single year
    """
    def __init__(self, h5_path, meta_path, lat_lon_path, year=None,
                 var_attr_path=None, dt='h', process_dir=None,
                 flatten_order='F'):
        """
        Parameters
        ----------
        h5_path : str
            Path to .h5 file
        meta_path : str
            Path to WTK meta data/mask
        lat_lon_path : str
            Path to .nc file containing WTK lat and lon arrays
        year : int
            Year to process
        var_attr_path : str
            Path to pickle file with variable attribute data:
            (name, dtype, scale_factor, units)
            This file defines which variables to transfer to .h5 file
        dt : str
            Temporal resolution of data to process into .h5
        process_dir : str
            Temporary directory to process .h5 file into before moving to
            h5_path
        flatten_order : str
            flatten order kwarg, default = 'F' (column major), 'C' is row major
        """
        self._meta, self._mask = self.extract_meta(lat_lon_path, meta_path,
                                                   flatten_order=flatten_order)
        if process_dir is not None:
            self._final_path = h5_path
            self._h5_path = os.path.join(process_dir,
                                         os.path.basename(h5_path))
        else:
            self._final_path = None
            self._h5_path = h5_path

        self._process_dir = process_dir
        self._year = self._parse_year(os.path.basename(h5_path), year=year)
        self._time_index = self.create_time_index(year, dt=dt)
        self._var_attrs = self._load_var_attrs(var_attr_path)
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
        status_path = self._h5_path.replace('.h5', '_status.csv')
        if os.path.exists(status_path):
            status = pd.read_csv(status_path, index_col=0, parse_dates=True)

        else:
            status = pd.DataFrame(index=self._time_index)
            status['filled'] = False

        return status

    @status.setter
    def status(self, status):
        """
        Save status to disc

        Parameters
        ----------
        status : pandas.DataFrame
            Updated status DataFrame
        """
        status_path = self._h5_path.replace('.h5', '_status.csv')
        status.to_csv(status_path)

    @staticmethod
    def extract_meta(lat_lon_path, meta_path, flatten_order='F',
                     threshold=10**(-5)):
        """
        Confirms meta data (lat,lon) order is the same as WTK (lat, lon) order
        Applies mask to (lat, lon) and elevation

        Parameters
        ----------
        lat_lon : str
            Path to .nc file containing lat and lon arrays
        meta_path : str
            Path to .csv with meta data (lat, lon, elev, offshore, mask)
        flatten_order : str
            flatten order kwarg, default = 'F' (column major), 'C' is row major
        threshold : float
            Threshold for difference between meta data lat,lons
            and .nc lat,lons

        Returns
        -------
        meta_out : numpy.rec.array
            Meta data for sites in .h5 as a records array
        mask : ndarray
            Boolean mask to apply to flattened .nc data
        """
        # Extract lat, lon from .nc file
        with WRF(lat_lon_path) as wrf_data:
            lat, lon = wrf_data.get_lat_lon

        lat = lat.flatten(flatten_order)
        lon = lon.flatten(flatten_order)
        lat_lon = np.dstack((lat, lon))[0]

        # Extract meta data and mask
        meta = pd.read_csv(meta_path)

        if 'gid' in meta:
            meta = meta.sort_values('gid')

        meta_lat_lon = meta[['latitude', 'longitude']].values
        mask = meta['mask'].values

        diff = np.abs(lat_lon[mask] - meta_lat_lon[mask])

        if not np.all(diff < threshold):
            ave_diff = np.mean(diff)
            msg = ('WTK (lat, lon) and meta (lat, lon) differ on average'
                   'by {:.6f}!'.format(ave_diff))
            logger.error(msg)
            raise ValueError(msg)

        meta_out = meta[mask].drop(['gid', 'mask'], axis=1)

        return to_records_array(meta_out), mask

    @staticmethod
    def _parse_year(fname, year=None):
        """
        Attempt to parse a year out of a file name

        Parameters
        ----------
        fname : str
            File name from which year is to be parsed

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
    def create_time_index(year, dt='h'):
        """
        Create time_index for desired year w/ given resolution

        Parameters
        ----------
        year : int
            Year of interest
        dt : str
            Temporal resolution

        Returns
        -------
        pandas.DatetimeIndex
            DatetimeIndex for given year with desired resolution
        """
        start = '{:}'.format(year)
        end = '{:}'.format(year + 1)

        return pd.date_range(start, end, freq=dt, closed='left')

    @staticmethod
    def _load_var_attrs(var_attr_path):
        """
        Load variable attributes from .json file

        Parameters
        ----------
        var_attr_path : str
            Path to .json containing variable attributes.
            If None, extract from defaults in ../Default_Variable_Attributes

        Returns
        -------
        var_attrs : pandas.DataFrame
            DataFrame of variable attributes:
            - dtype
            - scale_factor
            - units
        """
        if var_attr_path is None:
            # Path to default .h5 variable attributes
            var_attrs = default_h5_attrs()
        else:
            var_attrs = pd.read_json(var_attr_path)

        return var_attrs

    @staticmethod
    def _check_chunks(chunks, dset_shape):
        """
        Verify that chunks are in the proper format, replacing Nones as needed

        Parameters
        ----------
        chunks : tuple | NoneType
            Dataset chunks size
        dset_shape : tuple
            Dataset shape

        Returns
        -------
        Chunks : tuple | NoneType
            Dataset chunks size with None replaced with axis length as required
            by hdf5
        """
        if chunks is not None:
            if chunks[0] is None:
                chunk_0 = dset_shape[0]
            else:
                chunk_0 = chunks[0]

            if chunks[1] is None:
                chunk_1 = dset_shape[1]
            else:
                chunk_1 = chunks[1]

            chunks = chunk_0, chunk_1
        else:
            chunks = None

        return chunks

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

    def create_h5(self, chunks=(1344, 744), version='v1.0.0'):
        """
        Initialize .h5 file

        Parameters
        ----------
        chunks : tuple
            Variable dataset chunk size
        version : str
            Global version attribute
        """
        chunks = self._check_chunks(chunks, self.var_shape)

        with h5py.File(self._h5_path, 'w-') as h5_file:
            logger.info('- Creating {}:'.format(self._h5_path))
            if version:
                h5_file.attrs['version'] = version

            # Initialize time_index
            h5_file.create_dataset('time_index', shape=self.time_index.shape,
                                   dtype=self.time_index.dtype,
                                   data=self.time_index)
            logger.info('- time_index created')
            logger.debug('\t- shape = {}, dtype={}'
                         .format(self.time_index.shape, self.time_index.dtype))

            # Initialize meta
            h5_file.create_dataset('meta', shape=self.meta.shape,
                                   dtype=self.meta.dtype, data=self.meta)
            logger.info('- meta created')
            logger.debug('\t- shape = {}, dtype={}'
                         .format(self.meta.shape, self.meta.dtype))

            # Initialize coordinates
            coords = self.coordinates
            h5_file.create_dataset('coordinates', shape=coords.shape,
                                   dtype=coords.dtype, data=coords)
            logger.info('- coordinates created')
            logger.debug('\t- shape = {}, dtype={}'
                         .format(coords.shape, coords.dtype))

            for var, var_attrs in self._var_attrs.iterrows():
                fill_value = self._get_fillvalue(var_attrs['dtype'])
                var_set = h5_file.create_dataset(var, shape=self.var_shape,
                                                 dtype=var_attrs['dtype'],
                                                 fillvalue=fill_value,
                                                 chunks=chunks)

                var_set.attrs['scale_factor'] = var_attrs['scale']
                var_set.attrs['units'] = var_attrs['units']
                var_set.attrs['fill_value'] = fill_value

                logger.info('- {} initialized'.format(var))
                logger.debug('\t- shape = {}, dtype={}'
                             .format(var_set.shape, var_set.dtype))

    def process_dir(self, nc_dir, file_prefix='auxhist2_d04',
                    merge_months=False, spinup_time=24,
                    time_format='%Y-%m-%d_%H_%M_%S',
                    max_workers=None):
        """
        Extract .nc files from directory and load into .h5 file

        Parameters
        ----------
        nc_dir : str
            Path to .nc directory to process
        file_prefix : str
            .nc file prefix, used to find .nc files to process
        merge_months : bool
            If True, merge duplicate files using a weighted average across seam
            If False, retain files at the end of each run
        spinup_time : int
            hours of spin up time
        time_format : str
            Time format in .nc filenames to parse out
        max_workers : int
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial
        """
        dir_name = os.path.basename(nc_dir)
        logger.info('- Processing {}'.format(dir_name))
        ts = time.time()
        for var, var_attrs in self._var_attrs.iterrows():
            tv = time.time()
            status = self.status
            logger.info('\t- Processing {}'.format(var))
            status = DirToH5.run(self._h5_path, nc_dir,
                                 file_prefix, var_attrs,
                                 self.mask, status,
                                 merge_months=merge_months,
                                 flatten_order=self._flatten_order,
                                 spinup_time=spinup_time,
                                 time_format=time_format,
                                 max_workers=max_workers)
            tvt = (time.time() - tv) / 60
            logger.debug('\t- {} processed in {:.4f} minutes'
                         .format(var, tvt))

        tt = (time.time() - ts) / 3600
        logger.info('- {}, processed in {:.4f} hours'.format(dir_name, tt))
        self.status = status

    def to_h5(self, wtk_root, file_prefix='auxhist2_d04', merge_months=True,
              max_workers=None, clobber=False, chunks=(1344, 744),
              version='v1.0.0', spinup_time=24,
              time_format='%Y-%m-%d_%H_%M_%S',):
        """
        Process .nc files into .h5

        Parameters
        ----------
        wtk_root : str
            Path to wtk root directory containing year-month sub-directories
        file_prefix : str
            .nc file prefix, used to find .nc files to process
        merge_months : bool
            If True, merge duplicate files using a weighted average across seam
            If False, retain files at the end of each run
        max_workers : int
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial
        clobber : bool
            Delete file if it exists and re-create
        chunks : tuple
            Variable dataset chunk size
        version : str
            Global version attribute
        spinup_time : int
            hours of spin up time
        time_format : str
            Time format in .nc filenames to parse out
        """
        if os.path.isfile(self._h5_path):
            if clobber:
                logger.warning('{} already exists and will be deleted and '
                               're-created'.format(self._h5_path))
                os.remove(self._h5_path)

                status_file = self._h5_path.replace('.h5', '_status.csv')
                if os.path.isfile(status_file):
                    os.remove(status_file)
            else:
                msg = ('{} already exists, to re-create set "clobber=True"'
                       .format(self._h5_path))
                logger.error(msg)
                raise FileExistsError(msg)

        self.create_h5(chunks=chunks, version=version)

        for m in list(range(1, 13)):
            month = '{y}-{m:02d}'.format(y=self._year, m=m)
            month_dir = os.path.join(wtk_root, month)
            try:
                self.process_dir(month_dir, file_prefix=file_prefix,
                                 merge_months=merge_months,
                                 max_workers=max_workers,
                                 spinup_time=spinup_time,
                                 time_format=time_format)
            except Exception:
                logger.exception('- Error processing {}'
                                 .format(month))
                raise

        if np.sum(~self.status['filled']) != 0:
            missing = self.status.index[~self.status['filled']]
            msg = ('Timeseries is incomplete:'
                   '\n\t-{} timesteps were not filled'
                   '\n\t-{}'.format(len(missing), missing))
            logger.warning(msg)

        if self._final_path is not None:
            logger.debug('\t- Copying {} to {}'
                         .format(self._h5_path, self._final_path))
            shutil.copy(self._h5_path, self._final_path)
            os.remove(self._h5_path)
            self._h5_path, self._final_path = self._final_path, None

        status_path = self._h5_path.replace('.h5', '_status.csv')
        os.remove(status_path)

    @classmethod
    def run(cls, h5_path, meta_path, lat_lon_path, wtk_root,
            year=None, dt='h', var_attr_path=None, process_dir=None,
            flatten_order='F', chunks=(1344, 744), version='v1.0.0',
            file_prefix='auxhist2_d04', spinup_time=24,
            time_format='%Y-%m-%d_%H_%M_%S', merge_months=False,
            max_workers=None, clobber=False):
        """
        Create annual WTK .h5 file

        Parameters
        ----------
        h5_path : str
            Path to .h5 file
        meta_path : str
            Path to WTK meta data/mask
        lat_lon_path : str
            Path to .nc file containing WTK lat and lon arrays
        wtk_root : str
            Path to wtk root directory containing year-month sub-directories
        year : int
            Year to process
        dt : str
            Temporal resolution of data to process into .h5
        var_attr_path : str
            Path to pickle file with variable attribute data:
            (name, dtype, scale_factor, units)
            This file defines which variables to transfer to .h5 file
        process_dir : str
            Temporary directory to process .h5 file into before moving to
            h5_path
        flatten_order : str
            flatten order kwarg, default = 'F' (column major), 'C' is row major
        chunks : tuple
            Variable dataset chunk size
        version : str
            Global version attribute
        file_prefix : str
            .nc file prefix, used to find .nc files to process
        spinup_time : int
            hours of spin up time
        time_format : str
            Time format in .nc filenames to parse out
        merge_months : bool
            If True, merge duplicate files using a weighted average across seam
            If False, retain files at the end of each run
        max_workers : int
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial
        clobber : bool
            Delete file if it exists and re-create
        """
        logger.info('Processing {} to {}:'
                    .format(wtk_root, h5_path))
        yeartoH5 = cls(h5_path, meta_path, lat_lon_path, year=year,
                       var_attr_path=var_attr_path, dt=dt,
                       process_dir=process_dir, flatten_order=flatten_order)

        ts = time.time()
        yeartoH5.to_h5(wtk_root, chunks=chunks, version=version,
                       file_prefix=file_prefix, spinup_time=spinup_time,
                       time_format=time_format, merge_months=merge_months,
                       max_workers=max_workers, clobber=clobber)
        tt = (time.time() - ts) / 3600
        logger.info('- {} processed in {:.4f} hours'.format(h5_path, tt))


class NCtoH5(WTKtoH5):
    """
    Class to handle the extraction of WTK .nc data into time-series .h5 format
    """
    def __init__(self, h5_path, meta_path, lat_lon_path, nc_dir, t_extent=None,
                 month=None, file_prefix='auxhist2_d04', spinup_time=24,
                 time_format='%Y-%m-%d_%H_%M_%S', var_attr_path=None,
                 process_dir=None, flatten_order='F'):
        """
        Parameters
        ----------
        h5_path : str
            Path to .h5 file
        meta_path : str
            Path to WTK meta data/mask
        lat_lon_path : str
            Path to .nc file containing WTK lat and lon arrays
        nc_dir : str
            Path to directory contaiing .nc files to process
        t_extent : tuple
            Start, end timesteps
        month : int
            Month to process, will process the month with the most files in
            nc_dir
        file_prefix : str
            .nc file prefix, used to find .nc files to process
        spinup_time : int
            hours of spin up time
        time_format : str
            Time format in .nc filenames to parse out
        var_attr_path : str
            Path to pickle file with variable attribute data:
            (name, dtype, scale_factor, units)
            This file defines which variables to transfer to .h5 file
        process_dir : str
            Temporary directory to process .h5 file into before moving to
            h5_path
        flatten_order : str
            flatten order kwarg, default = 'F' (column major), 'C' is row major
        """
        self._meta, self._mask = self.extract_meta(lat_lon_path, meta_path,
                                                   flatten_order=flatten_order)
        if process_dir is not None:
            self._final_path = h5_path
            self._h5_path = os.path.join(process_dir,
                                         os.path.basename(h5_path))
        else:
            self._final_path = None
            self._h5_path = h5_path

        self._process_dir = process_dir
        self._flatten_order = flatten_order

        self._time_index = self.create_time_index(nc_dir, t_extent=t_extent,
                                                  month=month,
                                                  file_prefix=file_prefix,
                                                  spinup_time=spinup_time,
                                                  time_format=time_format)
        self._nc_dir = nc_dir
        self._file_prefix = file_prefix
        self._time_format = time_format
        self._var_attrs = self._load_var_attrs(var_attr_path)

    @staticmethod
    def create_time_index(nc_dir, t_extent=None, month=None,
                          file_prefix='auxhist2_d04', spinup_time=24,
                          time_format='%Y-%m-%d_%H_%M_%S'):
        """
        Parse time extent and resolution from .nc files in nc_dir

        Parameters
        ----------
        nc_dir : str
            Path to directory contaiing .nc files to process
        t_extent : tuple
            Start, end timesteps
        month : int
            Month to process, will process the month with the most files in
            nc_dir
        file_prefix : str
            .nc file prefix, used to find .nc files to process
        spinup_time : int
            hours of spin up time
        time_format : str
            Time format in .nc filenames to parse out

        Returns
        -------
        time_index : pandas.DatetimeIndex
            DatetimeIndex for the nc_files to extract
        """
        _, time_index = get_file_times(nc_dir, file_prefix,
                                       spinup_time=spinup_time,
                                       time_format=time_format)
        dt = pd.infer_freq(time_index)
        if t_extent is not None:
            mask = pd.date_range(t_extent[0], t_extent[1], freq=dt)
            mask = time_index.isin(mask)
            time_index = time_index[mask]

        if month:
            if isinstance(month, bool) and month:
                month = time_index.month.value_counts().idxmax()

            if not isinstance(month, int):
                msg = ('month must be a valid integer indicating the month '
                       'to extract, or True to extract the most prevelent '
                       'month, but {} was given'.format(month))
                logger.error(msg)
                raise ValueError(msg)

            mask = time_index.month == month
            time_index = time_index[mask]

        return time_index

    def to_h5(self, max_workers=None, clobber=False, chunks=(168, 5952),
              version='v1.0.0'):
        """
        Process .nc files into .h5

        Parameters
        ----------
        max_workers : int
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial
        clobber : bool
            Delete file if it exists and re-create
        chunks : tuple
            Variable dataset chunk size
        version : str
            Global version attribute
        """
        if os.path.isfile(self._h5_path):
            if clobber:
                logger.warning('{} already exists and will be deleted and '
                               're-created'.format(self._h5_path))
                os.remove(self._h5_path)

                status_file = self._h5_path.replace('.h5', '_status.csv')
                if os.path.isfile(status_file):
                    os.remove(status_file)
            else:
                msg = ('{} already exists, to re-create set "clobber=True"'
                       .format(self._h5_path))
                logger.error(msg)
                raise FileExistsError(msg)

        self.create_h5(chunks=chunks, version=version)

        try:
            self.process_dir(self._nc_dir, file_prefix=self._file_prefix,
                             time_format=self._time_format,
                             merge_months=False, spinup_time=None,
                             max_workers=max_workers)
        except Exception:
            logger.exception('- Error processing {}'
                             .format(self._nc_dir))
            raise

        if np.sum(~self.status['filled']) != 0:
            missing = self.status.index[~self.status['filled']]
            msg = ('Timeseries is incomplete:'
                   '\n\t-{} timesteps were not filled'
                   '\n\t-{}'.format(len(missing), missing))
            logger.warning(msg)

        if self._final_path is not None:
            logger.debug('\t- Copying {} to {}'
                         .format(self._h5_path, self._final_path))
            shutil.copy(self._h5_path, self._final_path)
            os.remove(self._h5_path)
            self._h5_path, self._final_path = self._final_path, None

        status_path = self._h5_path.replace('.h5', '_status.csv')
        os.remove(status_path)

    @classmethod
    def run(cls, h5_path, meta_path, lat_lon_path, nc_dir,
            t_extent=None, month=None, var_attr_path=None, process_dir=None,
            flatten_order='F', chunks=(168, 5952), version='v1.0.0',
            file_prefix='auxhist2_d04', spinup_time=24,
            time_format='%Y-%m-%d_%H_%M_%S', max_workers=None,
            clobber=False):
        """
        Create WTK .h5 file from given directory

        Parameters
        ----------
        h5_path : str
            Path to .h5 file
        meta_path : str
            Path to WTK meta data/mask
        lat_lon_path : str
            Path to .nc file containing WTK lat and lon arrays
        nc_dir : str
            Path to directory contaiing .nc files to process
        t_extent : tuple
            Start, end timesteps
        month : int
            Month to process, will process the month with the most files in
            nc_dir
        var_attr_path : str
            Path to pickle file with variable attribute data:
            (name, dtype, scale_factor, units)
            This file defines which variables to transfer to .h5 file
        process_dir : str
            Temporary directory to process .h5 file into before moving to
            h5_path
        flatten_order : str
            flatten order kwarg, default = 'F' (column major), 'C' is row major
        chunks : tuple
            Variable dataset chunk size
        version : str
            Global version attribute
        file_prefix : str
            .nc file prefix, used to find .nc files to process
        spinup_time : int
            hours of spin up time
        time_format : str
            Time format in .nc filenames to parse out
        merge_months : bool
            If True, merge duplicate files using a weighted average across seam
            If Flase, retain files at the end of each run
        max_workers : int
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial
        clobber : bool
            Delete file if it exists and re-create
        """
        logger.info('Processing {} to {}:'
                    .format(nc_dir, h5_path))
        toH5 = cls(h5_path, meta_path, lat_lon_path, nc_dir,
                   t_extent=t_extent, month=month, file_prefix=file_prefix,
                   spinup_time=spinup_time, time_format=time_format,
                   var_attr_path=var_attr_path, process_dir=process_dir,
                   flatten_order=flatten_order)

        ts = time.time()
        toH5.to_h5(chunks=chunks, version=version, max_workers=max_workers,
                   clobber=clobber)
        tt = (time.time() - ts) / 3600
        logger.info('- {} processed in {:.4f} hours'.format(h5_path, tt))


class DirToH5:
    """
    Process directory of .nc files to .h5 file
    """
    def __init__(self, h5_path, wtk_dir, file_prefix, var_attrs, mask, status,
                 spinup_time=24, time_format='%Y-%m-%d_%H_%M_%S'):
        """
        Parameters
        ----------
        h5_path : str
            h5 file to write into
        var : str
            Variable to process
        wtk_dir : str
            year-month .nc directory to process
        file_prefix : str
            WRF and WTK file prefix, normally 'wrfout_d0*' or 'auxhist2_d0*'
        var_attrs : pandas.Series
            Series of variable attributes
        mask : ndarray
            Boolean masks for wtk_region after flattening of wtk_variable
        status : pandas.DateFrame
            Timeseries status
        spinup_time : int
            hours of spin up time
        time_format : str
            Time format in .nc filenames to parse out
        """
        self._h5_path = h5_path
        self._to_process = self._files_to_process(wtk_dir, file_prefix,
                                                  status,
                                                  spinup_time=spinup_time,
                                                  time_format=time_format)

        self._var_attrs = var_attrs
        self._mask = mask
        self._status = status
        month = os.path.basename(wtk_dir)
        logger.debug('\t - Processing {m}'.format(m=month))

    @staticmethod
    def _files_to_process(nc_dir, file_prefix, status, spinup_time=24,
                          time_format='%Y-%m-%d_%H_%M_%S'):
        """
        Find WTK .nc files in nc_dir and determine which files to merge with
        existing data in .h5 and which to transfer to .h5

        Parameters
        ----------
        nc_dir : str
            Path to WTK file directory
        file_prefix : str
            WRF and WTK file prefix, normally 'wrfout_d0*' or 'auxhist2_d0*'
        status : pandas.DataFrame
            DataFrame with timeseries status
        spinup_time : int
            hours of spin up time
        time_format : str
            Time format in .nc filenames to parse out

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
        files, file_times = get_file_times(nc_dir, file_prefix,
                                           spinup_time=spinup_time,
                                           time_format=time_format)
        time_index = status.index
        filled = time_index[status['filled']]

        overlap = np.in1d(file_times, time_index)
        file_times = file_times[overlap]
        files = files[overlap]
        overlap = np.in1d(file_times, filled)

        merge_files = files[overlap]
        merge_pos = np.where(np.in1d(time_index, file_times[overlap]))[0]
        if merge_pos.size:
            merge_slice = slice(merge_pos[0], merge_pos[-1] + 1)
            merge_size = merge_slice.stop - merge_slice.start
            if len(merge_files) != merge_size:
                msg = ('Number of files to merge ({}) does not match number '
                       'of timesteps to be modified ({})!'
                       .format(len(merge_files), merge_size))
                logger.error(msg)
                raise RuntimeError(msg)
        else:
            merge_slice = None

        transfer_files = files[~overlap]
        transfer_pos = np.where(np.in1d(time_index, file_times[~overlap]))[0]
        if transfer_pos.size:
            transfer_slice = slice(transfer_pos[0], transfer_pos[-1] + 1)
            transfer_size = transfer_slice.stop - transfer_slice.start
            if len(transfer_files) != transfer_size:
                msg = ('Number of files to transfered ({}) does not match '
                       'number of timesteps to be loaded ({})!'
                       .format(len(transfer_files), transfer_size))
                logger.error(msg)
                raise RuntimeError(msg)
        else:
            transfer_slice = None

        return merge_files, merge_slice, transfer_files, transfer_slice

    @staticmethod
    def _temp_K_to_C(temp):
        """
        Convert temperature from K to C

        Parameters
        ----------
        temp : ndarray
            Array of temperature data in K

        Returns
        -------
        ndarray
            Temperature array converted to C
        """
        return temp - 273.15

    @staticmethod
    def _change_dtype(data, dtype):
        """
        Safely convert data to integer dtype by:
        - rounding
        - truncating values outside the byte range

        Parameters
        ----------
        data : ndarray
            Data array to be converted to integers (already scaled)
        dtype : str
            Integer dtype to convert to

        Returns
        -------
        data : ndarray
            Data in specified dtype
        """
        if np.issubdtype(dtype, np.integer):
            # Round data to nearest integer
            data = np.round(data)
            # Truncate values below the dtype byte range
            d_min = np.iinfo(dtype).min
            data[data < d_min] = d_min
            # Truncate values below the dtype byte range
            d_max = np.iinfo(dtype).max
            data[data > d_max] = d_max
            # Convert ndarray dtype
            data = data.astype(dtype)
        elif np.issubdtype(dtype, np.floating):
            data = data.astype(dtype)
        else:
            msg = '{} must be an integer or float dtype'.format(dtype)
            logger.error(msg)
            raise RuntimeError(msg)

        return data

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
        flatten_order : str
            flatten order kwarg, default = 'F' (column major), 'C' is row major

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
                var_data = DirToH5._temp_K_to_C(var_data)

            # Flatten, mask, and scale variable data
            var_data = var_data.flatten(order=flatten_order)[mask] * scale
            var_data = DirToH5._change_dtype(var_data, dtype)
        except Exception:
            logger.exception('Error extracting {} from {}'
                             .format(var, nc_path))
            raise

        return var_data

    @staticmethod
    def _extract_var_data(nc_files, var, mask, scale, dtype,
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
        max_workers : int
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial
        flatten_order : str
            flatten order kwarg, default = 'F' (column major), 'C' is row major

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
                    futures = [exe.submit(DirToH5._extract_nc_var,
                                          nc_path, var, mask, scale,
                                          dtype, flatten_order=f_order)
                               for nc_path in nc_files]

                    var_data = [future.result() for future in futures]
            else:
                var_data = [DirToH5._extract_nc_var(nc_path, var, mask, scale,
                                                    dtype,
                                                    flatten_order=f_order)
                            for nc_path in nc_files]

            tt = (time.time() - ts) / 60
            logger.debug('\t - nc data from {v} extracted in {t:.4f} minutes'
                         .format(v=var, t=tt))

            return np.array(var_data, dtype=dtype)
        except Exception:
            logger.exception('Error extracting nc data for {:}'.format(var))
            raise

    def merge(self, max_workers=None, flatten_order='F'):
        """
        Merge timesteps in .nc files with existing data in .h5 file

        Parameters
        ----------
        max_workers : int
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial
        flatten_order : str
            flatten order kwarg, default = 'F' (column major), 'C' is row major
        """
        var = self._var_attrs.name
        dtype = self._var_attrs['dtype']
        merge_files, merge_slice = self._to_process[:2]
        if merge_files.size:
            logger.debug('\t - {:} files to be merged'
                         .format(len(merge_files)))
            nc_data = DirToH5._extract_var_data(merge_files, var, self._mask,
                                                self._var_attrs['scale'],
                                                dtype, max_workers=max_workers,
                                                flatten_order=flatten_order)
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
                var_ts[merge_slice] = DirToH5._change_dtype(merge_data, dtype)

    def transfer(self, max_workers=None, flatten_order='F'):
        """
        Transfer timesteps in .nc files with to .h5 file

        Parameters
        ----------
        max_workers : int
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial
        flatten_order : str
            flatten order kwarg, default = 'F' (column major), 'C' is row major
        """
        var = self._var_attrs.name
        dtype = self._var_attrs['dtype']
        transfer_files, transfer_slice = self._to_process[2:]
        if transfer_files.size:
            logger.debug('\t - {:} files to be transfered'
                         .format(len(transfer_files)))
            nc_data = DirToH5._extract_var_data(transfer_files, var,
                                                self._mask,
                                                self._var_attrs['scale'],
                                                dtype, max_workers=max_workers,
                                                flatten_order=flatten_order)
            transfer_size = transfer_slice.stop - transfer_slice.start
            if len(nc_data) != transfer_size:
                msg = ('nc data does not match number of timesteps to be '
                       'transfered!')
                logger.error(msg)
                raise RuntimeError(msg)

            with h5py.File(self._h5_path, 'a') as f:
                var_ts = f[var]
                var_ts[transfer_slice] = nc_data

            self._status.iloc[transfer_slice] = True

    def _run(self, merge_months=False, max_workers=None, flatten_order='F'):
        """
        Process .nc files in year-month directory to .h5

        Parameters
        ----------
        merge_months : bool
            If True, merge duplicate files using a weighted average across seam
            If Flase, retain files at the end of each run
        flatten_order : str
            flatten order kwarg, default = 'F' (column major), 'C' is row major
        max_workers : int
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial
        """
        try:
            ts = time.time()
            # Merge duplicate files at seam
            if merge_months:
                self.merge(max_workers=max_workers,
                           flatten_order=flatten_order)
                log_mem(logger)

            # Transfer new data
            self.transfer(max_workers=max_workers, flatten_order=flatten_order)
            log_mem(logger)

            tt = (time.time() - ts) / 3600
            logger.debug('\t - processed in {:.4f} hours'
                         .format(tt))
        except Exception:
            logger.exception('- processing failed')
            raise

    @classmethod
    def run(cls, h5_path, wtk_dir, file_prefix, var_attrs, mask, status,
            spinup_time=24, time_format='%Y-%m-%d_%H_%M_%S',
            merge_months=False, max_workers=None, flatten_order='F'):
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
        file_prefix : str
            WRF and WTK file prefix, normally 'wrfout_d0*' or 'auxhist2_d0*'
        var_attrs : pandas.Series
            Series of variable attributes
        mask : ndarray
            Boolean masks for wtk_region after flattening of wtk_variable
        status : pandas.DateFrame
            Timeseries status
        spinup_time : int
            hours of spin up time
        time_format : str
            Time format in .nc filenames to parse out
        merge_months : bool
            If True, merge duplicate files using a weighted average across seam
            If Flase, retain files at the end of each run
        flatten_order : str
            flatten order kwarg, default = 'F' (column major), 'C' is row major
        max_workers : int
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial

        Returns
        -------
        _status : pandas.DataFrame
            Updated Timeseries status dataframe
        """
        dir_to_h5 = cls(h5_path, wtk_dir, file_prefix, var_attrs, mask,
                        status, spinup_time=spinup_time,
                        time_format=time_format)
        dir_to_h5._run(merge_months=merge_months, max_workers=max_workers,
                       flatten_order=flatten_order)

        return dir_to_h5._status


class CombineDomains:
    """
    Class to handle combination of Mexico and Canada domains
    """
    def __init__(self, upper_h5, lower_h5, out_h5, meta_paths=(None, None),
                 sources=None, process_dir=None):
        """
        Parameters
        ----------
        upper_h5 : str
            Path to .h5 file for upper part of domain
        lower_h5 : str
            Path to .h5 file for lower part of domain
        out_h5 : str
            Path to output .h5 file
        meta_paths : tuple
            Path to (upper, lower) domain meta data .csv files
        sources : tuple
            Sources for each part of domain
        process_dir : str
            Temporary directory to process .h5 file into before moving to
            h5_path
        chunks : tuple
            Dataset chunk size
        """
        logger.info('Combining {} and {} into {}'
                    .format(upper_h5, lower_h5, out_h5))
        self._upper_h5 = upper_h5
        self._lower_h5 = lower_h5
        self._out_file = os.path.basename(out_h5)
        if process_dir is not None:
            self._final_path = out_h5
            self._h5_path = os.path.join(process_dir, os.path.basename(out_h5))
        else:
            self._final_path = None
            self._h5_path = out_h5

        self._out_h5 = h5py.File(self._h5_path, 'w')
        self._metas = self._combine_meta(meta_paths=meta_paths,
                                         sources=sources)
        self._time_index = self._combine_time_index()
        self._dsets = None

    def __enter__(self):
        return self

    def __exit__(self, type, value, traceback):
        self.close()

        if type is not None:
            raise

    @property
    def domains(self):
        """
        (upper, lower) domain .h5 paths

        Returns
        -------
        domains : (tuple)
        """
        domains = (self._upper_h5, self._lower_h5)
        return domains

    @property
    def meta(self):
        """
        meta records array

        Returns
        -------
        meta : np.rec.array
            site meta data array
        """
        meta = pd.concat(self._metas)
        meta = to_records_array(meta)

        return meta

    @property
    def time_index(self):
        """
        datetime index

        Returns
        -------
        time_index : pandas.DatetimeIndex
            Datetime Index for dataset arrays
        """
        return self._time_index

    @property
    def shape(self):
        """
        Dataset shape

        Returns
        -------
        shape : tuple
            shape of dataset arrays -> (timesteps, sites)
        """
        time_index = self.time_index
        meta = self.meta
        if time_index is not None and meta is not None:
            shape = (len(time_index), len(meta))
        else:
            shape = None

        return shape

    @property
    def dsets(self):
        """
        Datasets to combine, must be present in both domains

        Returns
        -------
        vars : list
            Variable datasets to combine
        """
        skip = ('meta', 'time_index', 'coordinates')
        vars = None
        for h5_file in self.domains:
            with h5py.File(h5_file, 'r') as f:
                var_list = [var for var in list(f)
                            if var not in skip]
                if vars is None:
                    vars = var_list
                else:
                    vars = np.intersect1d(vars, var_list)

        return vars

    def close(self):
        """
        Close h5 instance
        """
        self._out_h5.close()
        if self._final_path is not None:
            logger.debug('\t- Copying {} to {}'
                         .format(self._h5_path, self._final_path))
            shutil.copy(self._h5_path, self._final_path)
            os.remove(self._h5_path)
            self._h5_path, self._final_path = self._final_path, None

    def _combine_meta(self, meta_paths=(None, None), sources=None):
        """
        Combine and write meta to disc

        Parameters
        ----------
        meta_paths : tuple
            Path to (upper, lower) domain meta data .csv files
        sources : tuple
            Sources for each part of domain
        """
        if sources is not None and len(sources) != 2:
            msg = ("A unique source value must be supplied for the Upper and "
                   "Lower domains")
            logger.error(msg)
            raise ValueError(msg)

        metas = []
        for i, (domain, meta_path) in enumerate(zip(self.domains, meta_paths)):
            with h5py.File(domain, 'r') as f:
                domain_meta = pd.DataFrame(f['meta'][...])

            if meta_path is None:
                meta = domain_meta
            else:
                meta = pd.read_csv(meta_path)
                if 'mask' in meta:
                    meta = meta.loc[meta['mask']].reset_index(drop=True)
                    meta = meta.drop(columns='mask')

                if len(domain_meta) != len(meta):
                    f_name = os.path.basename(domain)
                    msg = 'Meta for {} is not the right size!'.format(f_name)
                    logger.error(msg)
                    raise RuntimeError(msg)

            if sources is not None:
                meta['source'] = sources[i]

            mask_col = [c for c in meta.columns if '_comb' in c]
            if mask_col:
                assert len(mask_col) == 1, 'Multiple mask columns present'
                mask = meta[mask_col[0]].values
                meta = meta.drop(columns=mask_col)
                meta = meta.loc[mask]

            metas.append(meta)

        return metas

    def _combine_time_index(self):
        """
        Compare time_index between domain .h5 file and write to combined .h5
        """
        time_index = []
        for domain_h5 in self.domains:
            with h5py.File(domain_h5, 'r') as f:
                tx = f['time_index'][...]

            time_index.append(tx)

        if np.array_equal(time_index[0], time_index[1]):
            time_index = time_index[0]
        else:
            msg = ("'time_index' does not match between {} and {}"
                   .format(self._upper_h5, self._lower_h5))
            logger.error(msg)
            raise RuntimeError(msg)

        return time_index

    @staticmethod
    def _get_domain_chunks(chunk_groups):
        """
        Extract domain slice and chunk slice for each chunk in domain

        Parameters
        ----------
        chunk_groups : pandas.DataFrame.groups
            Pandas DataFrame groups mapping chunk # to chunk pos and domain gid

        Returns
        -------
        chunks_map : OrderedDict
            Ordered Dictionary with {chunk_numb: (chunk_slice, domain_slice)}
        """
        chunks_map = OrderedDict()
        for chunk, chunk_df in chunk_groups:
            chunk_slice = slice(chunk_df['chunk_id'].min(),
                                chunk_df['chunk_id'].max() + 1, None)
            d_s = chunk_df['gid'].min()
            d_e = chunk_df['gid'].max() + 1
            if len(chunk_df) < (d_e - d_s):
                domain_slice = chunk_df['gid'].values

            else:
                domain_slice = slice(d_s, d_e, None)

            chunks_map[chunk] = chunk_slice, domain_slice

        return chunks_map

    def _get_chunk_slices(self, chunk_size):
        """
        Determine domain to combined chunk mapping

        Parameters
        ----------
        chunk_size : int
            Size of data to extract in each iteration

        Returns
        -------
        chunks_u : OrderedDict
            Ordered Dictionary with {chunk_numb: (chunk_slice, domain_slice)}
        chunks_l : OrderedDict
            Ordered Dictionary with {chunk_numb: (chunk_slice, domain_slice)}
        """
        # pylint: disable=unbalanced-tuple-unpacking
        meta_u, meta_l = self._metas

        u_sites = len(meta_u)
        l_sites = len(meta_l)
        sites = u_sites + l_sites
        chunks = np.ceil(sites / chunk_size).astype(int)
        chunk_list = np.repeat(np.arange(chunks), chunk_size)[:sites]
        chunk_pos = np.arange(sites)

        # Upper domain chunks
        chunks_u = pd.DataFrame({'gid': meta_u.index,
                                 'chunk_id': chunk_pos[:u_sites],
                                 'chunk': chunk_list[:u_sites]})
        chunks_u = self._get_domain_chunks(chunks_u.groupby('chunk'))

        # Lower domain chunks
        l_sites = len(meta_l)
        chunks_l = pd.DataFrame({'gid': meta_l.index,
                                 'chunk_id': chunk_pos[-l_sites:],
                                 'chunk': chunk_list[-l_sites:]})
        chunks_l = self._get_domain_chunks(chunks_l.groupby('chunk'))

        return chunks_u, chunks_l

    def _check_dset(self, dset_name):
        """
        Check to ensure dataset is in both domains and extract
        dataset attributes

        Parameters
        ----------
        dset_name : str
            Dataset to check
        """
        attrs = None
        dtype = None
        chunks = None
        for domain_h5 in self.domains:
            with h5py.File(domain_h5, 'r') as f:
                if dset_name in f:
                    ds = f[dset_name]
                    dset_attrs = dict(ds.attrs.items())
                    dset_chunks = ds.chunks
                    dset_dtype = ds.dtype
                else:
                    msg = '{} not in {}'.format(dset_name, domain_h5)
                    logger.error(msg)
                    raise ValueError(msg)

            if attrs is None:
                attrs = dset_attrs
            else:
                if dset_attrs != attrs:
                    msg = ("{} attributes do not match between domains"
                           .format(dset_name))
                    logger.error(msg)
                    raise RuntimeError(msg)

            if chunks is None:
                chunks = dset_chunks
            else:
                if dset_chunks != chunks:
                    msg = ("{} chunks do not match between domains"
                           .format(dset_name))
                    logger.error(msg)
                    raise RuntimeError(msg)

            if dtype is None:
                dtype = dset_dtype
            else:
                if dset_dtype != dtype:
                    msg = ("{} dtypes do not match between domains"
                           .format(dset_name))
                    logger.error(msg)
                    raise RuntimeError(msg)

        return attrs, chunks, dtype

    @staticmethod
    def _extract_dset_chunk(ds, domain_slice):
        """
        Extract chunk from domain dataset

        Parameters
        ----------
        ds : h5py.File.dataset
            Open dataset instance
        domain_slice : slice | list

        Returns
        -------
        dset_chunk : ndarray
            Chunk of dataset from domain .h5 file
        """
        if isinstance(domain_slice, slice):
            dset_chunk = ds[:, domain_slice]
        else:
            sections = np.split(domain_slice,
                                np.where(np.diff(domain_slice) != 1)[0] + 1)
            shape = (ds.shape[0], len(domain_slice))
            dset_chunk = np.empty(shape, dtype=ds.dtype)
            s = 0
            for s_pos in sections:
                e = s + len(s_pos)
                s_slice = slice(s_pos.min(), s_pos.max() + 1)
                msg = ('Section slice does not match chunk slice:'
                       '\n\t- Section length = {}'
                       '\n\t- Slice length = {}'
                       '\n\t- Section (min, max) = ({}, {})'
                       .format(len(s_pos), (s_slice.stop - s_slice.start),
                               s_pos.min(), s_pos.max()))
                if (e - s) != (s_slice.stop - s_slice.start):
                    logger.error(msg)
                    raise RuntimeError(msg)
                try:
                    data = ds[:, s_slice]
                    dset_chunk[:, s:e] = data
                except Exception as ex:
                    msg += ('\n\t- ds.shape = {}'
                            '\n\t- dset_chunk.shape = {}'
                            '\n\t- ds[:, {}].shape = {}'
                            '\n\t- {}'
                            .format(ds.shape, dset_chunk.shape, s_slice,
                                    data.shape, ex))
                    logger.exception(msg)
                    raise

                s = e

        return dset_chunk

    def _transfer_domain_dset(self, domain_h5, dset_name, slice_map):
        """
        Transfer dataset from domain to combined .h5

        Parameters
        ----------
        domain_h5 : str
            Path to domain .h5 file
        dset_name : str
            Dataset to transfer
        slice_map : dict
            Dictionary mapping slices from the domain .h5 to the combined .h5
        """
        ds_out = self._out_h5[dset_name]
        with h5py.File(domain_h5, 'r') as f:
            ds_domain = f[dset_name]
            for chunk, (chunk_slice, domain_slice) in slice_map.items():
                data = self._extract_dset_chunk(ds_domain, domain_slice)
                ds_out[:, chunk_slice] = data

                logger.debug('\t- Chunk {} transfered'.format(chunk))

    def _combine_dset(self, dset_name, chunks_to_process=None):
        """
        Combine given dataset

        Parameters
        ----------
        dset_name : str
            Dataset to combine
        chunks_to_process : int
            Number of chunks to process at a time
        """
        ts = time.time()
        logger.info('- combining {}'.format(dset_name))
        dset_attrs, dset_chunks, dset_dtype = \
            self._check_dset(dset_name)
        dset_shape = self.shape
        if dset_shape is None:
            msg = "'time_index' and 'meta' have not been combined!"
            logger.error(msg)
            raise RuntimeError(msg)

        ds = self._out_h5.create_dataset(dset_name, shape=dset_shape,
                                         dtype=dset_dtype, chunks=dset_chunks)
        if dset_attrs:
            for attr, value in dset_attrs.items():
                ds.attrs[attr] = value

        process_chunk_size = dset_chunks[1]
        if chunks_to_process is not None:
            process_chunk_size *= chunks_to_process

        domain_slices = self._get_chunk_slices(process_chunk_size)
        for domain_h5, slice_map in zip(self.domains, domain_slices):
            logger.info('\t- Transfering data from {}'.format(domain_h5))
            self._transfer_domain_dset(domain_h5, dset_name, slice_map)

        tt = (time.time() - ts) / 60
        logger.info('\t - combined in {:.4f} minutes'.format(tt))

    def _combine(self, chunks_to_process=None):
        """
        Combine WTK .h5 files

        Parameters
        ----------
        chunks_to_process : int
            Number of chunks to process at a time
        """
        self._out_h5.create_dataset('meta', shape=self.meta.shape,
                                    dtype=self.meta.dtype, data=self.meta)
        logger.info('- meta combined')

        self._out_h5.create_dataset('time_index',
                                    shape=self.time_index.shape,
                                    dtype=self.time_index.dtype,
                                    data=self.time_index)
        logger.info('- time_index combined')

        for dset_name in self.dsets:
            self._combine_dset(dset_name, chunks_to_process=chunks_to_process)

        if self._final_path is not None:
            logger.debug('\t- Copying {} to {}'
                         .format(self._h5_path, self._final_path))
            shutil.copy2(self._h5_path, self._final_path)
            os.remove(self._h5_path)
            self._h5_path, self._final_path = self._final_path, None

    @classmethod
    def combine(cls, upper_h5, lower_h5, out_h5, meta_paths=(None, None),
                sources=None, process_dir=None, chunks_to_process=None):
        """
        Combine upper and lower .h5 files into combine output .h5 file

        Parameters
        ----------
        upper_h5 : str
            Path to .h5 file for upper part of domain
        lower_h5 : str
            Path to .h5 file for lower part of domain
        out_h5 : str
            Path to output .h5 file
        meta_paths : tuple
            Meta files for upper and lower domain
        sources : tuple
            Sources for each part of domain
        process_dir : str
            Temporary directory to process .h5 file into before moving to
            h5_path
        chunks_to_process : int
            Number of chunks to process at a time
        """
        with cls(upper_h5, lower_h5, out_h5, process_dir=process_dir,
                 meta_paths=meta_paths, sources=sources) as combine:
            combine._combine(chunks_to_process=chunks_to_process)

    @classmethod
    def combine_canada(cls, canada_h5, conus_h5, out_h5, canada_meta=None,
                       conus_meta=None, process_dir=None,
                       chunks_to_process=None):
        """
        Combine Canada and 3Tier WTK data

        Parameters
        ----------
        canada_h5 : str
            Path to .h5 file for canada domain (upper)
        conus_h5 : str
            Path to .h5 file for 3Teir domain (lower)
        out_h5 : str
            Path to output .h5 file
        canada_meta : str
            Path to Mexico meta data
        conus_meta : str
            Path to 3Teir (CONUS) meta data
        process_dir : str
            Temporary directory to process .h5 file into before moving to
            h5_path
        chunks : tuple
            Dataset chunk size
        chunks_to_process : int
            Number of chunks to process at a time
        """
        sources = ('WTK_Canada (NARIS)', 'WTK (3Tier)')
        cls.combine(canada_h5, conus_h5, out_h5, process_dir=process_dir,
                    meta_paths=(canada_meta, conus_meta), sources=sources,
                    chunks_to_process=chunks_to_process)

    @classmethod
    def combine_mexico(cls, mexico_h5, conus_h5, out_h5, mexico_meta=None,
                       conus_meta=None, process_dir=None,
                       chunks_to_process=None):
        """
        Combine Mexico and 3Teir WTK data

        Parameters
        ----------
        mexico_h5 : str
            Path to .h5 file for Mexico domain (lower)
        conus_h5 : str
            Path to .h5 file for 3Teir domain (upper)
        out_h5 : str
            Path to output .h5 file
        mexico_meta : str
            Path to Mexico meta data
        conus_meta : str
            Path to 3Teir (CONUS) meta data
        process_dir : str
            Temporary directory to process .h5 file into before moving to
            h5_path
        chunks : tuple
            Dataset chunk size
        chunks_to_process : int
            Number of chunks to process at a time
        """
        sources = ('WTK (3Tier)', 'WTK_Mexico (NARIS)')
        cls.combine(conus_h5, mexico_h5, out_h5, process_dir=process_dir,
                    meta_paths=(conus_meta, mexico_meta), sources=sources,
                    chunks_to_process=chunks_to_process)


class HubHeighttoH5(WTKtoH5):
    """
    Extract WTK 5min .nc files to multiple reV time-series .h5 files
    """

    def __init__(self, h5_path, meta_path, lat_lon_path, year=None,
                 var_attr_path=None, dt='5min', process_dir=None,
                 flatten_order='F'):
        """
        Parameters
        ----------
        h5_path : str
            Path to .h5 file
        meta_path : str
            Path to WTK meta data/mask
        lat_lon_path : str
            Path to .nc file containing WTK lat and lon arrays
        year : int
            Year to process
        var_attr_path : str
            Path to pickle file with variable attribute data:
            (name, dtype, scale_factor, units)
            This file defines which variables to transfer to .h5 file
        dt : str
            Temporal resolution of data to process into .h5
        process_dir : str
            Temporary directory to process .h5 file into before moving to
            h5_path
        flatten_order : str
            flatten order kwarg, default = 'F' (column major), 'C' is row major
        """
        super().__init__(h5_path, meta_path, lat_lon_path, year=year,
                         var_attr_path=var_attr_path, dt=dt,
                         process_dir=process_dir, flatten_order=flatten_order)
        self._get_file_vars()

    def _get_file_vars(self):
        """
        Extract the variables to be processed for the specific file:
        - 0m:
            - precipitationrate_0m
            - pressure_0m
        - 2m:
            - inversemoninobukhovlength_2m
            - relativehumidity_2m
            - temperature_2m
        - 100, 200m:
            - pressure_*m
            - temperature_*m
            - winddirection_*m
            - windspeed_*m
        - 10, 20, 40, 60, 80, 120, 140, 160, 180m:
            - temperature_*m
            - winddirection_*m
            - windspeed_*m
        """
        wrf_vars = self._var_attrs.index
        h = int(os.path.basename(self._h5_path).split('_')[-1].split('m')[0])
        h_flag = '_{}m'.format(h)
        file_vars = [v for v in wrf_vars if h_flag in v]
        if h_flag == '_0m':
            default_vars = ['time_index', 'meta', 'coordinates']
            for v in wrf_vars:
                if v not in default_vars and not v.endswith(('0m', '2m')):
                    file_vars.append(v)

        mask = wrf_vars.isin(file_vars)
        self._var_attrs = self._var_attrs.loc[mask]

    @classmethod
    def run(cls, h5_path, meta_path, lat_lon_path, wtk_root,
            year=None, dt='5min', var_attr_path=None, process_dir=None,
            flatten_order='F', chunks=(2016, 496), version='v1.0.0',
            file_prefix='auxhist2_d04', spinup_time=24,
            time_format='%Y-%m-%d_%H_%M_%S', merge_months=True,
            max_workers=None, clobber=False):
        """
        Create annual WTK .h5 file

        Parameters
        ----------
        h5_path : str
            Path to .h5 file
        meta_path : str
            Path to WTK meta data/mask
        lat_lon_path : str
            Path to .nc file containing WTK lat and lon arrays
        wtk_root : str
            Path to wtk root directory containing year-month sub-directories
        year : int
            Year to process
        dt : str
            Temporal resolution of data to process into .h5
        var_attr_path : str
            Path to pickle file with variable attribute data:
            (name, dtype, scale_factor, units)
            This file defines which variables to transfer to .h5 file
        process_dir : str
            Temporary directory to process .h5 file into before moving to
            h5_path
        flatten_order : str
            flatten order kwarg, default = 'F' (column major), 'C' is row major
        chunks : tuple
            Variable dataset chunk size
        version : str
            Global version attribute
        file_prefix : str
            .nc file prefix, used to find .nc files to process
        spinup_time : int
            hours of spin up time
        time_format : str
            Time format in .nc filenames to parse out
        merge_months : bool
            If True, merge duplicate files using a weighted average across seam
            If False, retain files at the end of each run
        max_workers : int
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial
        clobber : bool
            Delete file if it exists and re-create
        """
        super(HubHeighttoH5, cls).run(h5_path, meta_path, lat_lon_path,
                                      wtk_root,
                                      year=year, dt=dt,
                                      var_attr_path=var_attr_path,
                                      process_dir=process_dir,
                                      flatten_order=flatten_order,
                                      chunks=chunks, version=version,
                                      file_prefix=file_prefix,
                                      spinup_time=spinup_time,
                                      time_format=time_format,
                                      merge_months=merge_months,
                                      max_workers=max_workers,
                                      clobber=clobber)
