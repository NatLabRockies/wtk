# -*- coding: utf-8 -*-
"""
Module to convert WTK .nc files to timeseries .h5 files
"""
import h5py
import logging
import numpy as np
import os
import pandas as pd
import shutil
import time

from rex.rechunk_h5.rechunk_h5 import to_records_array
from rex.utilities.utilities import parse_year

from wtk.to_h5.dir_to_h5 import DirToH5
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
    def _get_chunks(chunks, dset_shape):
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
