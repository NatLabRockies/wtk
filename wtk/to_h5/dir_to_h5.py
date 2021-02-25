# -*- coding: utf-8 -*-
"""
Module to convert WTK .nc files to timeseries .h5 files
"""
import h5py
import logging
import netCDF4 as nc
import numpy as np
import os
import time

from rex.utilities.loggers import log_mem
from rex.utilities.execution import SpawnProcessPool

from wtk.utilities import get_file_times

logger = logging.getLogger(__name__)


def temp_K_to_C(temp):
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


def change_dtype(data, dtype):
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
            nc_data = self._extract_var_data(merge_files, var, self._mask,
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
                var_ts[merge_slice] = change_dtype(merge_data, dtype)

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
            nc_data = self._extract_var_data(transfer_files, var,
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
