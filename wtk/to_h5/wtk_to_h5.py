# -*- coding: utf-8 -*-
"""
Module to convert WTK .nc files to timeseries .h5 files
"""
import os
import time
import logging
from warnings import warn

import pandas as pd

from wtk.to_h5.to_h5 import BaseToH5, DirToH5
from wtk.variable_attributes import load_h5_attrs
from wtk.utilities import get_wtk_files, get_file_times

logger = logging.getLogger(__name__)


class WTKtoH5(BaseToH5):
    """
    Class to handle the extraction of WTK .nc data into time-series .h5 format
    for a single year
    """
    def process_dir(self, nc_dir, merge_months=False, spinup_time=24,
                    time_format='%Y-%m-%d_%H_%M_%S', max_workers=None,
                    coords_atol=1e-6, lat_lon_path=None):
        """
        Extract .nc files from directory and load into .h5 file

        Parameters
        ----------
        nc_dir : str
            Path to .nc directory to process
        merge_months : bool, optional
            If True, merge duplicate files using a weighted average across seam
            If False, retain files at the end of each run, by default False
        spinup_time : int, optional
            hours of spin up time, by default 24
        time_format : str, optional
            Time format in .nc filenames to parse out,
            by default '%Y-%m-%d_%H_%M_%S'
        max_workers : int, optional
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial, by default None
        coords_atol : float, optional
            Absolute threshold for comparing meta lat, lons and .nc lat, lons,
            by default 1e-6
        lat_lon_path : str, optional
            Path to optional .nc file containing lat and lon arrays,
            being depricated, by default None
        """
        dir_name = os.path.basename(nc_dir)
        logger.info('- Processing {}'.format(dir_name))
        ts = time.time()
        for var, var_attrs in self._var_attrs.iterrows():
            tv = time.time()
            logger.info('\t- Processing {}'.format(var))
            status = DirToH5.run(self._h5_path, nc_dir, var_attrs,
                                 self.coordinates, self.mask,
                                 self.status.copy(),
                                 merge_months=merge_months,
                                 flatten_order=self._flatten_order,
                                 spinup_time=spinup_time,
                                 time_format=time_format,
                                 max_workers=max_workers,
                                 coords_atol=coords_atol,
                                 lat_lon_path=lat_lon_path)
            tvt = (time.time() - tv) / 60
            logger.debug('\t- {} processed in {:.4f} minutes'
                         .format(var, tvt))

        tt = (time.time() - ts) / 3600
        logger.info('- {}, processed in {:.4f} hours'.format(dir_name, tt))
        self.status = status

    def to_h5(self, wtk_root, merge_months=False, max_workers=None,
              clobber=False, version='v1.0.0', spinup_time=24,
              time_format='%Y-%m-%d_%H_%M_%S', coords_atol=1e-6,
              lat_lon_path=None):
        """
        Process .nc files into .h5

        Parameters
        ----------
        wtk_root : str
            Path to wtk root directory containing year-month sub-directories
        merge_months : bool, optional
            If True, merge duplicate files using a weighted average across seam
            If False, retain files at the end of each run, by default False
        max_workers : int, optional
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial, by default None
        clobber : bool, optional
            Delete file if it exists and re-create, by default False
        version : str, optional
            Global version attribute, by default 'v1.0.0'
        spinup_time : int, optional
            hours of spin up time, by default 24
        time_format : str, optional
            Time format in .nc filenames to parse out,
            by default '%Y-%m-%d_%H_%M_%S'
        coords_atol : float, optional
            Absolute threshold for comparing meta lat, lons and .nc lat, lons,
            by default 1e-6
        lat_lon_path : str, optional
            Path to optional .nc file containing lat and lon arrays,
            being depricated, by default None
        """
        self.create_h5(version=version, clobber=clobber)

        for m in list(range(1, 13)):
            month = '{y}-{m:02d}'.format(y=self._year, m=m)
            month_dir = os.path.join(wtk_root, month)
            try:
                self.process_dir(month_dir,
                                 merge_months=merge_months,
                                 max_workers=max_workers,
                                 spinup_time=spinup_time,
                                 time_format=time_format,
                                 coords_atol=coords_atol,
                                 lat_lon_path=lat_lon_path)
            except Exception:
                logger.exception('- Error processing {}'
                                 .format(month))
                raise

        self._clean_up()

    @classmethod
    def run(cls, h5_path, meta_path, wtk_root,
            year=None, dt='h', var_attr_path=None, process_dir=None,
            flatten_order='F', version='v1.0.0', spinup_time=24,
            time_format='%Y-%m-%d_%H_%M_%S', coords_atol=1e-6,
            lat_lon_path=None, merge_months=False,
            max_workers=None, clobber=False):
        """
        Create annual WTK .h5 file

        Parameters
        ----------
        h5_path : str
            Path to .h5 file
        meta_path : str
            Path to WTK meta data/mask
        wtk_root : str
            Path to wtk root directory containing year-month sub-directories
        year : int, optional
            Year to process, needed if the year cannot be parsed from the h5
            file path, by default None
        dt : str, optional
            Temporal resolution of data to process into .h5, by default 'h'
        var_attr_path : str, optional
            Path to json file with variable attribute data:
            (name, dtype, scale_factor, units)
            This file defines which variables to transfer to .h5 file.
            If none use default attributes in wtk.variable_attributes,
            by default None
        process_dir : str, optional
            Temporary directory to process .h5 file into before moving to
            h5_path, by default None
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'
        version : str, optional
            Global version attribute, by default 'v1.0.0'
        spinup_time : int, optional
            hours of spin up time, by default 24
        time_format : str, optional
            Time format in .nc filenames to parse out,
            by default '%Y-%m-%d_%H_%M_%S'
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
        clobber : bool, optional
            Delete file if it exists and re-create, by default False
        """
        logger.info('Processing {} to {}:'
                    .format(wtk_root, h5_path))
        yeartoH5 = cls(h5_path, meta_path, year=year,
                       var_attr_path=var_attr_path, dt=dt,
                       process_dir=process_dir, flatten_order=flatten_order)

        ts = time.time()
        yeartoH5.to_h5(wtk_root, version=version, spinup_time=spinup_time,
                       time_format=time_format, coords_atol=coords_atol,
                       lat_lon_path=lat_lon_path, merge_months=merge_months,
                       max_workers=max_workers, clobber=clobber)
        tt = (time.time() - ts) / 3600
        logger.info('- {} processed in {:.4f} hours'.format(h5_path, tt))


class NCtoH5(WTKtoH5):
    """
    Class to handle the extraction of WTK .nc data into time-series .h5 format
    """
    def __init__(self, h5_path, meta_path, nc_dir, t_extent=None,
                 month=None, spinup_time=24, time_format='%Y-%m-%d_%H_%M_%S',
                 var_attr_path=None, process_dir=None, flatten_order='F'):
        """
        Parameters
        ----------
        h5_path : str
            Path to .h5 file
        meta_path : str
            Path to WTK meta data/mask
        nc_dir : str
            Path to directory contaiing .nc files to process
        t_extent : tuple, optional
            Optional start, end timesteps to force processing of a subset of
            the available time-steps, by default None
        month : int, optional
            Only process time-steps for given month, will process the month
            directory with the most files. By default None
        spinup_time : int, optional
            hours of spin up time, by default 24
        time_format : str, optional
            Time format in .nc filenames to parse out,
            by default '%Y-%m-%d_%H_%M_%S'
        var_attr_path : str, optional
            Path to json file with variable attribute data:
            (name, dtype, scale_factor, units)
            This file defines which variables to transfer to .h5 file.
            If none use default attributes in wtk.variable_attributes,
            by default None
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

        self._process_dir = process_dir
        self._flatten_order = flatten_order

        self._time_index = self.create_time_index(nc_dir,
                                                  t_extent=t_extent,
                                                  month=month,
                                                  spinup_time=spinup_time,
                                                  time_format=time_format)
        self._nc_dir = nc_dir
        self._time_format = time_format
        self._var_attrs = load_h5_attrs(json_path=var_attr_path)
        self._flatten_order = flatten_order
        self._status = None

    @staticmethod
    def create_time_index(nc_dir, t_extent=None, month=None, spinup_time=24,
                          time_format='%Y-%m-%d_%H_%M_%S'):
        """
        Parse time extent and resolution from .nc files in nc_dir

        Parameters
        ----------
        nc_dir : str
        t_extent : tuple, optional
            Optional start, end timesteps to force processing of a subset of
            the available time-steps, by default None
        month : int, optional
            Only process time-steps for given month, will process the month
            directory with the most files. By default None
        spinup_time : int, optional
            hours of spin up time, by default 24
        time_format : str, optional
            Time format in .nc filenames to parse out,
            by default '%Y-%m-%d_%H_%M_%S'

        Returns
        -------
        time_index : pandas.DatetimeIndex
            DatetimeIndex for the nc_files to extract
        """
        _, time_steps = get_file_times(get_wtk_files(nc_dir),
                                       spinup_time=spinup_time,
                                       time_format=time_format)
        mask = time_steps.month == time_steps.month.value_counts().idxmax()
        dt = pd.infer_freq(time_steps[mask])
        if month:
            year = time_steps.year.value_counts().idxmax()
            if isinstance(month, bool) and month:
                month = time_steps.month.value_counts().idxmax()

            if not isinstance(month, int):
                msg = ('month must be a valid integer indicating the month '
                       'to extract, or True to extract the most prevelent '
                       'month, but {} was given'.format(month))
                logger.error(msg)
                raise ValueError(msg)

            s = '{}-{:02d}'.format(year, month)
            if month == 12:
                e = '{}-{:02d}'.format(year + 1, 1)
            else:
                e = '{}-{:02d}'.format(year, month + 1)

            time_index = pd.date_range(s, e, freq=dt, inclusive='left')
        elif t_extent is not None:
            time_index = pd.date_range(t_extent[0], t_extent[1], freq=dt)
        else:
            if dt is None:
                msg = ('Failed to infer dt; calculating it as difference '
                       'between first two time_step outputs')
                logger.warning(msg)
                warn(msg)
                dt = time_steps[1] - time_steps[0]
            time_index = pd.date_range(time_steps[0], time_steps[-1], freq=dt)

        check = time_index.isin(time_steps)
        if not all(check):
            msg = ("A continuous time-series is not available! The "
                   "following timesteps are missing: {}"
                   .format(time_index[~check]))
            logger.error(msg)
            raise RuntimeError(msg)
        return time_index

    def to_h5(self, max_workers=None, clobber=False, version='v1.0.0',
              coords_atol=1e-6, lat_lon_path=None):
        """
        Process .nc files into .h5

        Parameters
        ----------
        max_workers : int, optional
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial, by default None
        clobber : bool, optional
            Delete file if it exists and re-create, by default False
        version : str, optional
            Global version attribute, by default 'v1.0.0'
        coords_atol : float, optional
            Absolute threshold for comparing meta lat, lons and .nc lat, lons,
            by default 1e-6
        lat_lon_path : str, optional
            Path to optional .nc file containing lat and lon arrays,
            being depricated, by default None
        """
        self.create_h5(version=version, clobber=clobber)

        try:
            self.process_dir(self._nc_dir,
                             time_format=self._time_format,
                             merge_months=False,
                             spinup_time=None,
                             max_workers=max_workers,
                             coords_atol=coords_atol,
                             lat_lon_path=lat_lon_path)
        except Exception:
            logger.exception('- Error processing {}'
                             .format(self._nc_dir))
            raise

        self._clean_up()

    @classmethod
    def run(cls, h5_path, meta_path, nc_dir,
            t_extent=None, month=None, var_attr_path=None, process_dir=None,
            flatten_order='F', version='v1.0.0', spinup_time=24,
            time_format='%Y-%m-%d_%H_%M_%S', coords_atol=1e-6,
            lat_lon_path=None, max_workers=None, clobber=False):
        """
        Create WTK .h5 file from given directory

        Parameters
        ----------
        h5_path : str
            Path to .h5 file
        meta_path : str
            Path to WTK meta data/mask
        nc_dir : str
            Path to directory contaiing .nc files to process
        t_extent : tuple, optional
            Optional start, end timesteps to force processing of a subset of
            the available time-steps, by default None
        month : int, optional
            Only process time-steps for given month, will process the month
            directory with the most files. By default None
        var_attr_path : str, optional
            Path to json file with variable attribute data:
            (name, dtype, scale_factor, units)
            This file defines which variables to transfer to .h5 file.
            If none use default attributes in wtk.variable_attributes,
            by default None
        process_dir : str, optional
            Temporary directory to process .h5 file into before moving to
            h5_path, by default None
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'
        version : str, optional
            Global version attribute, by default 'v1.0.0'
        spinup_time : int, optional
            hours of spin up time, by default 24
        time_format : str, optional
            Time format in .nc filenames to parse out,
            by default '%Y-%m-%d_%H_%M_%S'
        coords_atol : float, optional
            Absolute threshold for comparing meta lat, lons and .nc lat, lons,
            by default 1e-6
        lat_lon_path : str, optional
            Path to optional .nc file containing lat and lon arrays,
            being depricated, by default None
        max_workers : int, optional
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial, by default None
        clobber : bool, optional
            Delete file if it exists and re-create, by default False
        """
        logger.info('Processing {} to {}:'
                    .format(nc_dir, h5_path))
        toH5 = cls(h5_path, meta_path, nc_dir,
                   t_extent=t_extent, month=month, spinup_time=spinup_time,
                   time_format=time_format, var_attr_path=var_attr_path,
                   process_dir=process_dir, flatten_order=flatten_order)

        ts = time.time()
        toH5.to_h5(version=version, max_workers=max_workers,
                   clobber=clobber, coords_atol=coords_atol,
                   lat_lon_path=lat_lon_path)
        tt = (time.time() - ts) / 3600
        logger.info('- {} processed in {:.4f} hours'.format(h5_path, tt))


class HubHeighttoH5(WTKtoH5):
    """
    Extract WTK 5min .nc files to multiple reV time-series .h5 files
    """

    def __init__(self, h5_path, meta_path, year=None, var_attr_path=None,
                 dt='5min', process_dir=None, flatten_order='F'):
        """
        Parameters
        ----------
        h5_path : str
            Path to .h5 file
        meta_path : str
            Path to WTK meta data/mask
        lat_lon_path : str
            Path to .nc file containing WTK lat and lon arrays
        year : int, optional
            Year to process, needed if the year cannot be parsed from the h5
            file path, by default None
        dt : str, optional
            Temporal resolution of data to process into .h5, by default 'h'
        var_attr_path : str, optional
            Path to json file with variable attribute data:
            (name, dtype, scale_factor, units)
            This file defines which variables to transfer to .h5 file.
            If none use default attributes in wtk.variable_attributes,
            by default None
        process_dir : str, optional
            Temporary directory to process .h5 file into before moving to
            h5_path, by default None
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'
        """
        super().__init__(h5_path, meta_path, year=year,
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
    def run(cls, h5_path, meta_path, wtk_root,
            year=None, dt='5min', var_attr_path=None, process_dir=None,
            flatten_order='F', version='v1.0.0', spinup_time=24,
            time_format='%Y-%m-%d_%H_%M_%S', coords_atol=1e-6,
            lat_lon_path=None, merge_months=True,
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
        year : int, optional
            Year to process, needed if the year cannot be parsed from the h5
            file path, by default None
        dt : str, optional
            Temporal resolution of data to process into .h5, by default 'h'
        var_attr_path : str, optional
            Path to json file with variable attribute data:
            (name, dtype, scale_factor, units)
            This file defines which variables to transfer to .h5 file.
            If none use default attributes in wtk.variable_attributes,
            by default None
        process_dir : str, optional
            Temporary directory to process .h5 file into before moving to
            h5_path, by default None
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'
        version : str, optional
            Global version attribute, by default 'v1.0.0'
        spinup_time : int, optional
            hours of spin up time, by default 24
        time_format : str, optional
            Time format in .nc filenames to parse out,
            by default '%Y-%m-%d_%H_%M_%S'
        coords_atol : float, optional
            Absolute threshold for comparing meta lat, lons and .nc lat, lons,
            by default 1e-6
        lat_lon_path : str, optional
            Path to optional .nc file containing lat and lon arrays,
            being depricated, by default None
        merge_months : bool, optional
            If True, merge duplicate files using a weighted average across seam
            If False, retain files at the end of each run, by default True
        max_workers : int, optional
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial, by default None
        clobber : bool, optional
            Delete file if it exists and re-create, by default False
        """
        super(HubHeighttoH5, cls).run(h5_path, meta_path, wtk_root,
                                      year=year, dt=dt,
                                      var_attr_path=var_attr_path,
                                      process_dir=process_dir,
                                      flatten_order=flatten_order,
                                      version=version,
                                      spinup_time=spinup_time,
                                      time_format=time_format,
                                      coords_atol=coords_atol,
                                      lat_lon_path=lat_lon_path,
                                      merge_months=merge_months,
                                      max_workers=max_workers,
                                      clobber=clobber)
