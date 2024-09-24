# -*- coding: utf-8 -*-
"""
Module to check WRF files
"""
import logging
import os
import traceback

from rex.utilities.loggers import create_dirs

from wtk.check_wtk import CheckWTK
from wtk.wrf import WRF
from wtk.utilities import get_dir_name, get_wrf_files

c_logger = logging.getLogger(__name__ + '.checked')
f_logger = logging.getLogger(__name__ + '.failed')


class CheckWRF(CheckWTK):
    """
    Class to check WRF .nc files
    """
    def __init__(self, wrf_dir, check_dir, file_prefix='auxhist2_d04'):
        """
        Parameters
        ----------
        wrf_dir : str
            Directory containing WRF .nc files to check
        check_dir : str
            Directory to save check log and .json files in
        file_prefix : str
            WRF .nc file prefix of files in wrf_dir to check
        """
        create_dirs(check_dir)

        self._check_path = os.path.join(check_dir, get_dir_name(wrf_dir))

        nc_files = get_wrf_files(wrf_dir, file_prefix,
                                 wrf_file_size=None)
        self._nc_files = self._get_files_to_check(nc_files)

    @staticmethod
    def _check_file(file, wrf_file_size):
        """
        Checks file for all variables needed to post-process WRF file

        Parameters
        ----------
        file : str
            Path to WRF file
        wrf_file_size : float
                Minimum size of WRF auxhist files in GB

        Returns
        -------
        error : str | list | NoneType
            Error from file check
        """
        # Open WRF NetCDF file
        error = None
        file_size = os.stat(file).st_size * 10**-9
        if file_size > wrf_file_size:
            try:
                with WRF(file) as wrf:
                    # Check variables
                    error = wrf.check_variables()
            except Exception:
                error = traceback.format_exc()
        else:
            error = ('is incomplete as it is {:.4f} GB instead of {:.4f} GB'
                     .format(file_size, wrf_file_size))

        return error

    @staticmethod
    def _log_file_error(file_name, error):
        """
        log and file warnings

        Parameters
        ----------
        file_name : str
            Name of file
        error : list | str
            Dictionary containing any warnings
            String containing error message if file could not be checked
        """
        # Log specific warnign or error
        if isinstance(error, list):
            f_logger.error("{} is missing input variables:\n{}"
                           .format(file_name, error))

        elif isinstance(error, str):
            f_logger.error('{f} {e}'
                           .format(f=file_name, e=error))

    @classmethod
    def _run_check(cls, nc_file, check_path, wrf_file_size=None):
        """
        Check the attributes, range, and for masked data array of WTK file

        Parameters
        ----------
        nc_file : str
            file path for .nc file to be checked
        check_path : str
            Root path for check files
        wrf_file_size : float
                Minimum size of WRF auxhist files in GB
        """
        try:
            if wrf_file_size is None:
                wrf_file_size = os.stat(nc_file).st_size * 10**-9

            error = cls._check_file(nc_file, wrf_file_size)
            cls._document_check_results(nc_file, check_path, error,
                                        cls._log_file_error)
        except Exception:
            file_name = os.path.basename(nc_file)
            c_logger.exception('Error checking {}!'.format(file_name))

    @classmethod
    def run(cls, wrf_dir, check_dir, wrf_file_size, file_prefix='auxhist2_d04',
            max_workers=None):
        """
        Check WTK .nc files and save results

        Parameters
        ----------
        wrf_dir : str
            Directory containing WRF .nc files to check
        check_dir : str
            Directory to save check log and .json files in
        wrf_file_size : float
                Minimum size of WRF auxhist files in GB
        file_prefix : str
            WTK .nc file prefix of files in wtk_dir to check
        max_workers : int | NoneType
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial
        """
        c_logger.info('Checking WRF .nc files in {} and saving results to {}'
                      .format(wrf_dir, check_dir))
        try:
            check = cls(wrf_dir, check_dir, file_prefix=file_prefix)
            check.check_files(max_workers=max_workers,
                              wrf_file_size=wrf_file_size)
        except Exception:
            c_logger.exception('Error while checking .nc files in {}!'
                               .format(wrf_dir))
            raise
