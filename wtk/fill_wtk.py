# -*- coding: utf-8 -*-
"""
Module to fill in missing WTK .nc files
"""
import logging
import netCDF4 as nc
import numpy as np
import os
import pandas as pd
from scipy.stats import mode

from wtk.utilities import get_wtk_files, get_file_times
from rex.utilities.utilities import filename_timestamp

logger = logging.getLogger(__name__)


class BlendNC:
    """
    Created a blended .nc file
    """

    def __init__(self, blend_nc, src_nc, steps):
        """
        Parameters
        ----------
        blenc_nc : str
            Path for blended .nc file
        src_nc : list
            list of source .nc file paths
        steps : list
            List of number of timesteps between src files and blend file
        """
        if os.path.exists(blend_nc):
            msg = '{} already exists, cannot create!'
            logger.error(msg)
            raise FileExistsError(msg)

        logger.info('Blending {} from {} and {}'
                    .format(blend_nc, *src_nc))
        self._blend_nc = blend_nc
        self._srcs = src_nc
        self._steps = steps
        self._divisor = np.sum(self._steps)
        self._variables = self._init_nc(src_nc[0], blend_nc)

    @staticmethod
    def _init_nc(nc_src, nc_out):
        """
        Initialize outpur .nc files from source .nc file

        Parameters
        ----------
        nc_src : str
            Path to source .nc file
        nc_out : str
            Path to output .nc file

        Returns
        -------
        variables : list
            List of variables to blend
        """
        # pylint: disable=no-member
        with nc.Dataset(nc_src, 'r') as src:
            with nc.Dataset(nc_out, 'w', format='NETCDF4') as out:
                out.setncatts({k: src.getncattr(k) for k in src.ncattrs()})
                logger.info('Global Attributes transfered')

                logger.info('Transferring dimensions')
                for dname, the_dim in src.dimensions.items():
                    if not the_dim.isunlimited():
                        dim_size = len(the_dim)
                    else:
                        dim_size = None

                    out.createDimension(dname, dim_size)
                    logger.debug('\t- {:} transfered'.format(dname))

            variables = list(src.variables.keys())

        return variables

    @staticmethod
    def _create_times(nc_file, time_format='%Y-%m-%d_%H_%M_%S'):
        """
        Create times variable array from .nc file name

        Parameters
        ----------
        nc_file : str
            WTK .nc file path
        time_format : str
            Timeformat to search for in file name

        Returns
        -------
        times : ndarray
            Timestamp variable array
        """
        times = pd.to_datetime(filename_timestamp(nc_file,
                                                  time_format=time_format),
                               format=time_format)
        times = list(times.strftime('%Y-%m-%d_%H:%M:%S'))
        times = np.array([times], dtype='S1')

        return times

    @staticmethod
    def _extract_var_data(src_nc, variable, frac=0.5):
        """
        Extract and scale variable data from src .nc file

        Parameters
        ----------
        src_nc : str
            Path to source WTK .nc file
        variable : str
            variable to extract
        frac : float
            Fraction to apply to source data
        """
        # pylint: disable=no-member
        with nc.Dataset(src_nc, 'r') as src:
            var_data = src.variables[variable][...] * frac

        return var_data

    def _blend_variable(self, variable, time_format='%Y-%m-%d_%H_%M_%S'):
        """
        Blend variable together from source files using step length

        Parameters
        ----------
        variable : str
            Variable to blend
        time_format : str
            Timeformat to search for in file name
        """
        # pylint: disable=no-member
        logger.info('Creating {}'.format(variable))
        with nc.Dataset(self._blend_nc, 'a') as out:
            with nc.Dataset(self._srcs[0], 'r') as src:
                v_in = src.variables[variable]
                v_out = out.createVariable(variable, v_in.datatype,
                                           v_in.dimensions)
                logger.debug('\t- {} initialized'.format(variable))
                # Copy variable attributes
                v_out.setncatts({k: v_in.getncattr(k)
                                 for k in v_in.ncattrs()})
                logger.debug('\t- attrs transfered')

            if variable == 'times':
                v_data = self._create_times(self._blend_nc,
                                            time_format=time_format)
            else:
                v_data = np.zeros(v_out.shape, dtype='float32')
                for src, step in zip(self._srcs, self._steps):
                    frac = step / self._divisor
                    v_data += self._extract_var_data(src, variable, frac=frac)

            v_out[...] = v_data
            logger.debug('\t- data transfered')

    def blend_all(self, time_format='%Y-%m-%d_%H_%M_%S'):
        """
        Blend all variables

        Parameters
        ----------
        time_format : str
            Timeformat to search for in file name
        """
        for var in self._variables:
            try:
                self._blend_variable(var, time_format=time_format)
            except Exception:
                logger.exception('Error blending {}'.format(var))
                raise

    @classmethod
    def run(cls, blend_nc, src_nc, steps, time_format='%Y-%m-%d_%H_%M_%S'):
        """
        Create blended .nc file

        Parameters
        ----------
        blenc_nc : str
            Path for blended .nc file
        src_nc : list
            list of source .nc file paths
        steps : list
            List of number of timesteps between src files and blend file
        time_format : str
            Timeformat to search for in file name
        """
        try:
            blend = cls(blend_nc, src_nc, steps)
            blend.blend_all(time_format=time_format)
        except FileExistsError:
            raise
        except Exception:
            logger.exception('Error creating blended {}'.format(blend_nc))
            if os.path.exists(blend_nc):
                os.remove(blend_nc)

            raise


class FillWTK:
    """
    Class to fill in missing WTK .nc files from adjacent timesteps
    """
    def __init__(self, wtk_dir, file_prefix='auxhist2_d04',
                 time_format='%Y-%m-%d_%H_%M_%S',
                 year_month_day=True):
        """
        Parameters
        ----------
        wtk_dir : str
            Path to WTK file directory
        file_prefix : str
            WRF and WTK file prefix, normally 'wrfout_d0*' or 'auxhist2_d0*'
        time_format : str
            Time format in .nc filenames to parse out
        year_month_day : bool
            Use %Y_%M_%D/*.nc as the output format
        """
        self._wtk_dir = wtk_dir
        self._fill_map = self._check_dir(wtk_dir, file_prefix=file_prefix,
                                         time_format=time_format,
                                         year_month_day=year_month_day)
        self._time_format = time_format

    def __len__(self):
        return len(self._fill_map)

    @property
    def fill_map(self):
        """
        Mapping of missing files to the files to blend them from

        Returns
        -------
        _fill_map : dict
        """
        return self._fill_map

    @property
    def missing_files(self):
        """
        Missing .nc files in wtk_dir

        Returns
        -------
        list
        """
        return list(self._fill_map.keys())

    @staticmethod
    def _infer_timestep(file_times):
        """
        Infer timestep (freq) from list of file times

        Parameters
        ----------
        file_times : pd.DatetimeIndex
            List of file date-timestamps

        Returns
        -------
        dt : str
            Timestep (freq) in minutes between files
        """
        dt = pd.infer_freq(file_times)
        if dt is None:
            dt = mode(np.diff(file_times)).mode[0] / np.timedelta64(1, 'm')
            dt = '{}min'.format(dt)

        return dt

    @staticmethod
    def _get_fill(missing_pos, missing_idx, pos_limit, forward=True):
        """
        Determine fill timesteps to use

        Parameters
        ----------
        missing_pos : list | ndarray
            List or vector of missing timestep positions
        missing_idx : int
            Index for missing timestep of interest
        pos_limit : int
            Length of time_index
        forward : bool
            Get forward fill timestep, else get backwards fill timestep

        Returns
        -------
        fill_idx : int
            Index of fill timestep
        shift : int
            Amount of shift between fill_idx and missing_idx
        """
        if forward:
            step = 1
        else:
            step = -1

        fill_idx = missing_idx.copy()
        while True:
            fill_idx += step
            if not np.any(np.isin(fill_idx, missing_pos)):
                if fill_idx <= 0:
                    fill_idx = pos_limit

                if fill_idx >= pos_limit:
                    fill_idx = 0

                break

        shift = np.abs(fill_idx - missing_idx)
        return fill_idx, shift

    @classmethod
    def _find_missing(cls, file_times):
        """
        Find any missing timesteps in file_times

        Parameters
        ----------
        file_times : pd.DatetimeIndex
            List of file date-timestamps
        """
        freq = cls._infer_timestep(file_times)
        time_index = pd.date_range(file_times[0], file_times[-1], freq=freq)

        missing_pos = np.where(~time_index.isin(file_times))[0]
        missing_map = {}
        for pos in missing_pos:
            fill_s, s_shift = cls._get_fill(missing_pos, pos,
                                            len(time_index),
                                            forward=False)
            fill_e, e_shift = cls._get_fill(missing_pos, pos,
                                            len(time_index),
                                            forward=True)

            fill_map = {time_index[fill_s]: s_shift,
                        time_index[fill_e]: e_shift}
            missing_map[time_index[pos]] = fill_map

        return missing_map

    @staticmethod
    def _create_filepaths(wtk_dir, timestamp, file_prefix='auxhist2_d04',
                          time_format='%Y-%m-%d_%H_%M_%S',
                          year_month_day=True):
        """
        Generate file paths

        Parameters
        ----------
        wtk_dir : str
            Path to WTK file directory
        timestamp : pd.Timestamp
            Timestamp of interest
        file_prefix : str
            WRF and WTK file prefix, normally 'wrfout_d0*' or 'auxhist2_d0*'
        time_format : str
            Time format in .nc filenames to parse out
        year_month_day : bool
            Use %Y_%M_%D/*.nc as the output format
        """
        root = os.path.abspath(wtk_dir)
        file_name = '{}_{}.nc'.format(file_prefix,
                                      timestamp.strftime(time_format))
        if year_month_day:
            day_dir = timestamp.strftime('%Y-%m-%d')
            root = os.path.join(root, day_dir)

        file_path = os.path.join(root, file_name)

        return file_path

    @classmethod
    def _check_dir(cls, wtk_dir, file_prefix='auxhist2_d04',
                   time_format='%Y-%m-%d_%H_%M_%S', year_month_day=True):
        """
        Check wtk_dir for missing files

        Parameters
        ----------
        wtk_dir : str
            Path to WTK file directory
        file_prefix : str
            WRF and WTK file prefix, normally 'wrfout_d0*' or 'auxhist2_d0*'
        time_format : str
            Time format in .nc filenames to parse out
        year_month_day : bool
            Use %Y_%M_%D/*.nc as the output format
        """
        nc_files, file_times = get_file_times(get_wtk_files(wtk_dir),
                                              time_format=time_format)
        missing_map = cls._find_missing(file_times)
        ymd = year_month_day

        filling_map = {}
        for missing, fill in missing_map.items():
            missing_file = cls._create_filepaths(wtk_dir, missing,
                                                 file_prefix=file_prefix,
                                                 time_format=time_format,
                                                 year_month_day=ymd)
            fill_files = {}
            for f, shift in fill.items():
                file = cls._create_filepaths(wtk_dir, f,
                                             file_prefix=file_prefix,
                                             time_format=time_format,
                                             year_month_day=ymd)
                if file not in nc_files:
                    msg = ('Fill file {} does not exist!'.format(file))
                    logger.error(msg)
                    raise RuntimeError(msg)

                fill_files[file] = shift

            filling_map[missing_file] = fill_files

        return filling_map

    def fill(self):
        """
        Fill in missing .nc file by blending them from neighboring
        valid .nc files
        """
        if self._fill_map:
            logger.warning('Filling {} .nc files in {}'
                           .format(len(self), self._wtk_dir))
            for missing, fill in self._fill_map.items():
                fill_files = []
                steps = []
                for file, step in fill.items():
                    fill_files.append(file)
                    steps.append(step)

                BlendNC.run(missing, fill_files, steps,
                            time_format=self._time_format)
        else:
            logger.info('No files to fill in {}'.format(self._wtk_dir))

    @classmethod
    def missing(cls, wtk_dir, file_prefix='auxhist2_d04',
                time_format='%Y-%m-%d_%H_%M_%S', year_month_day=True):
        """
        Parameters
        ----------
        wtk_dir : str
            Path to WTK file directory
        file_prefix : str
            WRF and WTK file prefix, normally 'wrfout_d0*' or 'auxhist2_d0*'
        time_format : str
            Time format in .nc filenames to parse out
        year_month_day : bool
            Use %Y_%M_%D/*.nc as the output format
        """
        try:
            fill = cls(wtk_dir, file_prefix=file_prefix,
                       time_format=time_format,
                       year_month_day=year_month_day)
            return fill.missing_files
        except Exception:
            logger.exception('Error finding missing files in {}'
                             .format(wtk_dir))
            raise

    @classmethod
    def run(cls, wtk_dir, file_prefix='auxhist2_d04',
            time_format='%Y-%m-%d_%H_%M_%S', year_month_day=True):
        """
        Parameters
        ----------
        wtk_dir : str
            Path to WTK file directory
        file_prefix : str
            WRF and WTK file prefix, normally 'wrfout_d0*' or 'auxhist2_d0*'
        time_format : str
            Time format in .nc filenames to parse out
        year_month_day : bool
            Use %Y_%M_%D/*.nc as the output format
        """
        try:
            fill = cls(wtk_dir, file_prefix=file_prefix,
                       time_format=time_format,
                       year_month_day=year_month_day)
            fill.fill()
        except Exception:
            logger.exception('Error filling .nc files in {}'.format(wtk_dir))
            raise
