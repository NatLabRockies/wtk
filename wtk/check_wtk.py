"""
Module to check WTK files
"""
from collections import OrderedDict
import filelock
import json
import logging
import netCDF4 as nc
import numpy as np
import os
import pandas as pd
import shlex
from subprocess import Popen, PIPE
import traceback

from rex.utilities.execution import SpawnProcessPool
from rex.utilities.loggers import create_dirs

from wtk.variable_attributes import default_wtk_attrs
from wtk.utilities import get_dir_name, get_wtk_files

c_logger = logging.getLogger(__name__ + '.checked')
f_logger = logging.getLogger(__name__ + '.failed')

__all__ = ['CheckWTK']


class CheckWTK:
    """
    Class to check WTK .nc files
    """
    def __init__(self, wtk_dir, check_dir, file_prefix='auxhist2_d04'):
        """
        Parameters
        ----------
        wtk_dir : str
            Directory containing WTK .nc files to check
        check_dir : str
            Directory to save check log and .json files in
        file_prefix : str
            WTK .nc file prefix of files in wtk_dir to check
        """
        create_dirs(check_dir)

        self._check_path = os.path.join(check_dir, get_dir_name(wtk_dir))
        c_logger.debug('Saving check results to {}_*.log/json'
                       .format(self._check_path))

        nc_files = get_wtk_files(wtk_dir, file_prefix)
        self._nc_files = self._get_files_to_check(nc_files)

    @staticmethod
    def _get_skip_files(passed_path, failed_path):
        """
        Collect files that have already been checked from *_failed_check.json
        and *_passed_check.json

        Parameters
        ----------
        passed_path : str
            Path to .json containing .nc files that have already passed check
        failed_path : str
            Path to .json containing .nc files that have already failed check

        Returns
        -------
        skip_files : list
            List of files that have already been checked and should be skipped
        """
        if os.path.isfile(passed_path):
            skip_files = json.load(open(passed_path, "r"))
            if os.path.isfile(failed_path):
                skip_files.extend(json.load(open(failed_path, "r")))

            skip_files = sorted(skip_files)
        else:
            skip_files = None

        return skip_files

    def _get_files_to_check(self, nc_files):
        """
        Get list of .nc files to check after removing passed and failed files

        Parameters
        ----------
        nc_files : list
            List of all files to check

        Returns
        -------
        nc_files : list
            List of .nc files to check after removing passed and failed files
        """
        failed_path = self._check_path + '_failed_check.json'
        passed_path = self._check_path + '_passed_check.json'
        if nc_files:
            skip_files = CheckWTK._get_skip_files(passed_path, failed_path)
            if skip_files is not None:
                nc_files = [file for file in nc_files
                            if file not in skip_files]

        return nc_files

    @staticmethod
    def _check_var_range(variable, attrs):
        """
        Check the range of WTK variable

        Parameters
        ----------
        variable : netCDF4.variables
            Instance of WTK variable
        attrs : pandas.Series
            Series of default attributes for variable

        Returns
        -------
        out : list
            [default range, variable range]
        """
        default_range = attrs['range_after_scale_and_offset']
        array = variable[:]

        if array.min() < default_range[0] or array.max() > default_range[1]:
            var_range = variable.getncattr('range_after_scale_and_offset')
            out = [default_range, var_range]
        else:
            out = None

        return out

    @staticmethod
    def _test_file(nc_file):
        """
        Check to ensure the file is readable using h5ls

        Parameters
        ----------
        nc_file : str
            file path for WTK .nc file to be checked

        Returns
        -------
        error : str | NoneType
            Error that file can't be read, else None
        """
        cmd = shlex.split("h5ls {}".format(nc_file))
        # use subprocess to submit command and get piped o/e
        process = Popen(cmd, stdout=PIPE, stderr=PIPE)
        stdout, stderr = process.communicate()
        stderr = stderr.decode('ascii').rstrip()
        stdout = stdout.decode('ascii').rstrip()

        if process.returncode != 0:
            error = "Cannot read {} w/ h5ls!".format(nc_file)
        else:
            error = None

        return error

    @staticmethod
    def _check_file(nc_file, var_attrs, error_only):
        """
        Check the attributes, range, and for masked data array of WTK file

        Parameters
        ----------
        nc_file : str
            file path for WTK .nc file to be checked
        var_attrs : pandas.Series
            Default variable attributes
        error_only : bool
            Only check for errors openning file

        Returns
        -------
        warnings : dict | str
            Dictionary containing any warnings from check, or str
            containing check error
        """
        try:
            warnings = CheckWTK._test_file(nc_file)
            if warnings is None:
                # Extract NetCDF Dataset
                with nc.Dataset(nc_file, mode='r') as dataset:
                    # Extract variables from Dataset
                    variables = dataset.variables.keys()

                    var_names = var_attrs['names'].str.split('_').str[0]
                    var_attrs['variables'] = var_names
                    var_attrs = var_attrs.set_index('variables')

                    warnings = OrderedDict()
                    for var in variables:
                        try:
                            var_warnings = None
                            # Extract wtk variable
                            ds = dataset.variables[var]
                            data = ds[...]
                            if not error_only:
                                var_warnings = OrderedDict()
                                # Extract default attributes for variable
                                attrs = var_attrs.loc[var.split('_')[0]]

                                # For all variables except times/precipitation
                                if var not in ['precipitation_0m', 'times']:
                                    # Check variable range
                                    check = CheckWTK._check_var_range(ds,
                                                                      attrs)
                                else:
                                    check = None

                                # Note any bad ranges
                                if check is not None:
                                    var_warnings['Range'] = check

                                # Note if data array is masked
                                if isinstance(data, np.ma.MaskedArray):
                                    if data.mask.any():
                                        var_warnings['Masked'] = True

                                if not any(var_warnings.values()):
                                    # Return None if no warnings were found
                                    var_warnings = None
                        except Exception:
                            # Return exception traceback
                            var_warnings = traceback.format_exc()

                        warnings[var] = var_warnings

                if not any(warnings.values()):
                    # Return None if no warnings were found
                    warnings = None
        except Exception:
            # Return exception traceback
            warnings = traceback.format_exc()
        finally:
            return warnings

    @staticmethod
    def _log_file_warnings(file_name, warnings):
        """
        log and file warnings
        Parameters
        ----------
        file_name : str
            Name of file
        warnings : dict | str
            Dictionary containing any warnings
            String containing error message if file could not be checked
        """
        # Log specific warnign or error
        if isinstance(warnings, dict):
            msg = 'Check file {:}:'.format(file_name)
            for var, dic in warnings.items():
                if dic:
                    msg += '\n\t- In variable {:}:'.format(var)
                    if 'Range' in dic:
                        default_range, var_range = dic['Range']
                        msg += '\n\t-- Variable range changed from '
                        msg += '{} to {}'.format(default_range, var_range)
                    elif 'Masked' in dic:
                        msg += '\n\t-- Data array is masked'
                    else:
                        msg += '\n\t-- {}'.format(dic)

            f_logger.warning(msg)

        elif isinstance(warnings, str):
            f_logger.error('Could not check file {f}: {e}'
                           .format(f=file_name, e=warnings))

    @staticmethod
    def _document_check_results(nc_file, check_path, errors, log_func):
        """
        Log any warnings errors from check and save files to either
        *_passed_check.json or *_failed_check.json

        Parameters
        ----------
        nc_file : str
            file path for .nc file to be checked
        check_path : str
            Root path for check files
        errors : dict | str
            Dictionary containing any warnings from check, or str
            containing check error
        log_func : obj
            Function to use for logging warnings/errors
        """
        file_name = os.path.basename(nc_file)
        lock_file = check_path + '_check_lock'
        with filelock.FileLock(lock_file):
            if errors is None:
                passed_path = check_path + '_passed_check.json'
                if os.path.isfile(passed_path):
                    with open(passed_path, 'r') as f:
                        passed_files = sorted(json.load(f))

                    passed_files.append(nc_file)
                else:
                    passed_files = [nc_file, ]

                with open(passed_path, 'w') as f:
                    json.dump(passed_files, f, indent=2)

                c_logger.info('{:} passed check'.format(file_name))
            else:
                log_func(file_name, errors)
                failed_path = check_path + '_failed_check.json'
                if os.path.isfile(failed_path):
                    with open(failed_path, 'r') as f:
                        failed_files = sorted(json.load(f))

                    failed_files.append(nc_file)
                else:
                    failed_files = [nc_file, ]

                with open(failed_path, 'w') as f:
                    json.dump(failed_files, f, indent=2)

                c_logger.warning('{:} failed check'.format(file_name))

    @staticmethod
    def _run_check(nc_file, check_path, var_attr_path=None, error_only=False):
        """
        Check the attributes, range, and for masked data array of WTK file

        Parameters
        ----------
        nc_file : str
            file path for .nc file to be checked
        check_path : str
            Root path for check files
        var_attr_path : str
            Path to .json containing default WTK variable attributes
        error_only : bool
            Only check for errors openning file
        """
        try:
            if var_attr_path is None:
                var_attrs = default_wtk_attrs()
            else:
                var_attrs = pd.read_json(var_attr_path)

            errors = CheckWTK._check_file(nc_file, var_attrs,
                                          error_only=error_only)

            CheckWTK._document_check_results(nc_file, check_path, errors,
                                             CheckWTK._log_file_warnings)
        except Exception:
            file_name = os.path.basename(nc_file)
            c_logger.exception('Error checking {}!'.format(file_name))

    def check_files(self, max_workers=None, var_attr_path=None,
                    error_only=False):
        """
        Check WTK .nc files

        Parameters
        ----------
        max_workers : int | NoneType
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial
        var_attr_path : str
            Path to .json containing default WTK variable attributes
        error_only : bool
            Only check for errors openning file
        """
        kwargs = {"var_attr_path": var_attr_path,
                  "error_only": error_only}
        if max_workers is None:
            max_workers = os.cpu_count()

        # Check any WTK files wtk_dir
        if self._nc_files:
            c_logger.info('{:} files to be checked'
                          .format(len(self._nc_files)))
            if max_workers > 1:
                loggers = [__name__ + '.checked', __name__ + '.failed']
                with SpawnProcessPool(max_workers=max_workers,
                                      loggers=loggers) as ex:
                    # Check all files for warnings in parallel
                    for nc_file in self._nc_files:
                        ex.submit(CheckWTK._run_check, nc_file,
                                  self._check_path, **kwargs)
            else:
                # Check all files for warnings
                for nc_file in self._nc_files:
                    CheckWTK._run_check(nc_file, self._check_path,
                                        **kwargs)
        else:
            c_logger.info('No files to check')

    @classmethod
    def run(cls, wtk_dir, check_dir, file_prefix='auxhist2_d04',
            max_workers=None, var_attr_path=None, error_only=False):
        """
        Check WTK .nc files and save results

        Parameters
        ----------
        wtk_dir : str
            Directory containing WTK .nc files to check
        check_dir : str
            Directory to save check log and .json files in
        file_prefix : str
            WTK .nc file prefix of files in wtk_dir to check
        max_workers : int | NoneType
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial
        var_attr_path : str
            Path to .json containing default WTK variable attributes
        error_only : bool
            Only check for errors openning file
        """
        c_logger.info('Checking WTK .nc files in {} and saving results to {}'
                      .format(wtk_dir, check_dir))
        try:
            check = cls(wtk_dir, check_dir, file_prefix=file_prefix)
            check.check_files(max_workers=max_workers,
                              var_attr_path=var_attr_path,
                              error_only=error_only)
        except Exception:
            c_logger.exception('Error while checking .nc files in {}!'
                               .format(wtk_dir))
            raise
