# -*- coding: utf-8 -*-
"""
WRF and WTK utility functions
"""
from datetime import datetime, timedelta
import json
import logging
import numpy as np
import os
import pandas as pd
import shlex
import shutil
import subprocess
import tarfile

from rex.utilities.loggers import create_dirs
from rex.utilities.utilities import filename_timestamp

logger = logging.getLogger(__name__)


def get_wrf_files(wrf_dir, file_prefix, wrf_file_size=None):
    """
    Check for wrf files ready for post-processing in wrf_dir

    Parameters
    ----------
    wrf_dir : str
        Path to diretory of wrf files
    file_prefix : str
        WRF and WTK file prefix, normally 'wrfout_d0*' or 'auxhist2_d0*'
    wrf_file_size : float | NoneType
            Minimum size of WRF auxhist files in GB if None don't use
            to fine WRF .nc files

    Returns
    -------
    wrf_files : list
        List of paths for wrf .nc files ready for post-processing
    """
    # Extact files form wrf_dir
    wrf_dir = os.path.abspath(wrf_dir)
    wrf_files = [os.path.join(wrf_dir, file) for file in os.listdir(wrf_dir)
                 if (file.startswith(file_prefix)
                     and os.path.splitext(file)[-1] in ['', '.nc'])]

    if wrf_file_size is not None:
        # Check WRF files by size
        wrf_files = [file for file in wrf_files
                     if os.stat(file).st_size * 10**-9 > wrf_file_size]

    return sorted(wrf_files)


def get_dir_name(path, combine=True):
    """
    Extract the directory basename from path
    combined last two levels if basename is wrf

    Parameters
    ----------
    path : str
        Directory path

    Returns
    -------
    dir_name : str
        directory name
    """
    # Extract Directory Name
    dir_name = os.path.split(os.path.realpath(path))
    if dir_name[-1].startswith('wrf'):
        if combine:
            dir_name = os.path.basename(dir_name[0]) + '-' + dir_name[-1]
        else:
            dir_name = os.path.basename(dir_name[0]) + '/' + dir_name[-1]
    else:
        dir_name = dir_name[-1]

    return dir_name


def get_wtk_files(wtk_root):
    """
    Check for completed WTK files in wtk_dir

    Parameters
    ----------
    wtk_root : str
        Root directory storing WTK files

    Returns
    -------
    wtk_files : list
        List of paths for complete wtk files
    """
    # Extact files form wtk_dir
    nc_files = []
    progress_files = []

    wtk_root = os.path.abspath(wtk_root)
    for path, _, files in os.walk(wtk_root):
        for f_name in files:
            if f_name.endswith('.nc'):
                nc_files.append(os.path.join(path, f_name))
            elif f_name.endswith('.txt'):
                progress_files.append(os.path.join(path, f_name))

    wtk_files = [file for file in nc_files
                 if os.path.splitext(file)[0] + '.txt'
                 not in progress_files]

    return sorted(wtk_files)


def get_new_files(wrf_files, wtk_files):
    """
    Check for new files to post-process
    Parameters
    ----------
    wrf_files : list
        List of paths of WRF files
    wtk_files : list
        List of path of WTK files
    Returns
    -------
    new_files : list
        List of paths for new WRF files to be post-processed
    """
    # Extract file names from wtk_files
    wtk_names = [os.path.basename(file) for file in wtk_files]

    # Check for files in wrf_dir that are not in wtk_dir
    new_files = []
    for file in wrf_files:
        # If .nc file extension doesn't exist for WRF files add it
        if not file.endswith('.nc'):
            file_nc = file + '.nc'
        else:
            file_nc = file

        # Check to see if WRF file exists in WTK file list
        wrf_name = os.path.basename(file_nc).replace(':', '_')
        if wrf_name not in wtk_names:
            new_files.append(file)

    return sorted(new_files)


def get_file_times(files, spinup_time=None,
                   time_format='%Y-%m-%d_%H_%M_%S'):
    """
    Get file timestamps throw out files that are dt from the first time_stamp

    Parameters
    ----------
    files : list
        List of files to get times for
    spinup_time : int
        hours of spin up time
    time_format : str
        Time format in .nc filenames to parse out

    Returns
    -------
    files : ndarray
        array of file paths for files dt from t0
    file_times : pandas.DatetimeIndex
        list of time_stamps corresponding to each file in files
    """
    if isinstance(files, (list, tuple)):
        files = np.array(files)

    file_times = [filename_timestamp(file, time_format=time_format)
                  for file in files]
    if not file_times:
        msg = ("Could not find any files with timestamps of the format "
               "{}".format(time_format))
        logger.error(msg)
        raise RuntimeError(msg)

    file_times = pd.to_datetime(file_times, format=time_format)

    if spinup_time is not None:
        t0 = file_times[0]
        dt = timedelta(hours=spinup_time)
        t24 = t0 + dt

        files = files[file_times >= t24]
        file_times = file_times[file_times >= t24]

    if len(files) != len(file_times):
        msg = 'files and file_times are not the same length'
        logger.error(msg)
        raise RuntimeError(msg)

    return files, file_times


def summarize_wrf_dir(wrf_dir, wtk_dir, file_prefix, wrf_file_size):
    """
    Scan WRF and WTK directories to determine how many files need to be
    processed

    Parameters
    ----------
    wrf_root : str
        Path to WRF root directory
    wtk_root : str
        Path to WTK root directory
    file_prefix : str
        WRF and WTK file prefix, normally 'wrfout_d0*' or 'auxhist2_d0*'
    wrf_file_size : str
        Minimum WRF file size in GB
    """
    try:
        dir_name = get_dir_name(wrf_dir, combine=False)
        # Extract all WRF Files
        wrf_files = [os.path.join(wrf_dir, file)
                     for file in os.listdir(wrf_dir)
                     if (file.startswith(file_prefix)
                         and os.path.splitext(file)[-1] in ['', '.nc'])]
        if wrf_files:
            # Extract good WRF Files
            wrf_good = get_wrf_files(wrf_dir, file_prefix,
                                     wrf_file_size=wrf_file_size)
            # Extract bad WRF Files
            wrf_bad = [file for file in wrf_files
                       if file not in wrf_good]

            logger.info('{fp} WRF files in {d}:'
                        .format(fp=file_prefix, d=dir_name))

            if wrf_good:
                # Extract WTK Files
                if os.path.exists(wtk_dir):
                    wtk_files = get_wtk_files(wtk_dir)
                    # Check for New Files
                    new_files = get_new_files(wrf_good, wtk_files)
                else:
                    new_files = wrf_good

                logger.info('- {n} of {t} files need to be processed'
                            .format(n=len(new_files), t=len(wrf_good)))

            if wrf_bad:
                logger.warning('- Warning: {b} files cannot be processed'
                               .format(b=len(wrf_bad)))
    except FileNotFoundError as ex:
        logger.error(ex)
    except Exception:
        logger.exception('Error summarizing WRF files!')


def summarize_wrf_dirs(wrf_root, wtk_root, file_prefix, wrf_file_size,
                       months=None, append_wrf=False):
    """
    Scan WRF and WTK directories to determine how many files need to be
    processed

    Parameters
    ----------
    wrf_root : str
        Path to WRF root directory
    wtk_root : str
        Path to WTK root directory
    file_prefix : str
        WRF and WTK file prefix, normally 'wrfout_d0*' or 'auxhist2_d0*'
    wrf_file_size : str
        Minimum WRF file size in GB
    months : list
        Specific months to check
    append_wrf : bool
        Append wrf to month dirs
    """
    today = datetime.now()
    logger.info('At {:}:'.format(today))
    logger.info('Checking for {fp} WRF files in {d}:'
                .format(fp=file_prefix, d=wrf_root))
    try:
        if months is None:
            # Find all sub directorys in wrf_dir
            wrf_dirs = sorted([x[0] for x in os.walk(wrf_root)])
            wtk_dirs = [sub_dir.replace(wrf_root, wtk_root)
                        for sub_dir in wrf_dirs]
        else:
            wrf_dirs = []
            wtk_dirs = []
            for month in months:
                month = int(month)
                wrf_dir = os.path.join(wrf_root, '{:02d}'.format(month))
                wtk_dir = os.path.join(wtk_root, '{:02d}'.format(month))
                if append_wrf:
                    wrf_dir += '/wrf'
                    wtk_dir += '-wrf'

                wrf_dirs.append(wrf_dir)
                wtk_dirs.append(wtk_dir)

        for wrf_dir, wtk_dir in zip(wrf_dirs, wtk_dirs):
            summarize_wrf_dir(wrf_dir, wtk_dir, file_prefix, wrf_file_size)

    except Exception:
        logger.exception('Error summarizing WRF files!')
        raise


def get_check_files(check_root):
    """
    Get all .json files in check directory

    Parameters
    ----------
    check_root : str
        Path to root WTK check directory

    Results
    -------
    json_files : list
        List of .json files created during WTK checking
    json_names : list
        List of file basenames in json_files
    """
    json_files = []
    json_names = []
    for dirpath, _, filenames in os.walk(check_root):
        for filename in filenames:
            if filename.endswith('.json'):
                json_names.append(filename)
                json_files.append(os.path.join(dirpath, filename))
    return json_files, json_names


def summarize_wtk_dir(wtk_dir, check_dir=None):
    """
    Summarize WTK files in wtk_root:
    - Number of complete files
    - Number of files that failed check if applicable
    - Number of incomplete files

    Parameters
    ----------
    wtk_root : str
        Path to WTK root directory
    check_dir : str
        Path to directory with check files
    """
    today = datetime.now()
    logger.info('At {:}:'.format(today))

    try:
        # Search for any .nc files in Sub_dir
        wtk_files = [os.path.join(wtk_dir, file)
                     for file in os.listdir(wtk_dir)
                     if file.endswith('.nc')]
        if wtk_files:
            dir_name = get_dir_name(wtk_dir)

            logger.info('WTK files in {}:' .format(dir_name))
            # Find completed WTK files
            wtk_complete = get_wtk_files(wtk_dir)
            logger.info('- {:} files are complete'
                        .format(len(wtk_complete)))
            if check_dir is not None:
                json_files, json_names = get_check_files(check_dir)

                json_file = '{:}_failed_check.json'.format(dir_name)
                if json_file in json_names:
                    check_path = json_files[json_names.index(json_file)]
                    wtk_checked = json.load(open(check_path, "r"))
                    if wtk_checked:
                        logger.info('- Warning: {:} files failed check!'
                                    .format(len(wtk_checked)))

            # Find any incomplete WTK files
            wtk_incomplete = [file for file in sorted(wtk_files)
                              if file not in wtk_complete]
            if wtk_incomplete:
                logger.warning('- Warning: {:} files are incomplete!'
                               .format(len(wtk_incomplete)))
    except Exception:
        logger.exception('Error summarizing WTK files!')


def summarize_wtk_dirs(wtk_root, check_dir=None):
    """
    Summarize WTK files in wtk_root:
    - Number of complete files
    - Number of files that failed check if applicable
    - Number of incomplete files

    Parameters
    ----------
    wtk_root : str
        Path to WTK root directory
    file_prefix : str
        WRF and WTK file prefix, normally 'wrfout_d0*' or 'auxhist2_d0*'
    check_dir : str
        Path to directory with check files
    """
    today = datetime.now()
    logger.info('At {:}:'.format(today))
    logger.info('Checking for WTK .nc files in {}'
                .format(wtk_root))
    try:
        # Find all sub directorys in wrf_dir
        sub_dirs = [x[0] for x in os.walk(wtk_root)]

        for sub_dir in sorted(sub_dirs):
            summarize_wtk_dir(sub_dir, check_dir=check_dir)
    except Exception:
        logger.exception('Error summarizing WTK files!')
        raise


def to_wtk_dir_format(wtk_model_dir, year_month_dir,
                      time_format='%Y-%m-%d_%H_%M_%S'):
    """
    Copy files into y-m/y-m-d directory format

    Parameters
    ----------
    wtk_model_dir : str
        WTK model directorycontaining WTK .nc files
    year_month_dir : str
        Destination year-month directory to format y-m-d directories
    time_format : str
        Format of datetime stamp to use in filename
    """
    logger.info("Copying files from {} into {} with year-month-day "
                "sub-directories".format(wtk_model_dir, year_month_dir))
    files = np.array(get_wtk_files(wtk_model_dir))
    file_times = [filename_timestamp(file, time_format=time_format)
                  for file in files]
    file_times = pd.to_datetime(file_times, format=time_format)

    logger.info("Copying {} files".format(len(files)))

    for file, t_stamp in zip(files, file_times):
        y_m_d_dir = os.path.join(year_month_dir, t_stamp.strftime('%Y-%m-%d'))
        if not os.path.exists(y_m_d_dir):
            os.makedirs(y_m_d_dir)
            logger.info("Copying files in {}".format(y_m_d_dir))

        dst_path = os.path.join(y_m_d_dir, os.path.basename(file))
        if not os.path.isfile(dst_path):
            shutil.copy(file, dst_path)
            logger.debug('Copying {} to {}'.format(file, dst_path))


def get_file_dirs(root):
    """
    Get all sub directories in the root directory that contain files

    Parameters
    ----------
    root : str
        Root directory

    Returns
    -------
    file_dirs : list
        list of sub_dir paths that contain files
    """
    file_dirs = []
    for x in os.walk(root):
        if x[0] is not root:
            files = [f for f in x[2] if not f.startswith('.')]
            if files:
                file_dirs.append(x[0])

    return sorted(file_dirs)


def create_month_dirs(root_path):
    """
    Group Year-Month-Day directories into Year-Month directories

    Parameters
    ----------
    root_path : str
        Root path to directory with year-month-day directories
    """
    day_dirs = get_file_dirs(root_path)

    for d in day_dirs:
        root, day = os.path.split(d)
        month = '-'.join(day.split('-')[:-1])
        dst = os.path.join(root, month, day)
        shutil.move(d, dst)


def compress_wtk_dir(tar_file, wtk_dir):
    """
    Compress WTK directory into a .tar.gz file

    Parameters
    ----------
    tar_file : str
        File path for tar file
    wtk_dir : str
        WTK directory to be compressed
    """
    files = get_wtk_files(wtk_dir)

    if not tar_file.endswith('.tar.gz'):
        tar_file = tar_file.split('.')[0] + '.tar.gz'

    tar_dir = os.path.split(tar_file)[0]
    create_dirs(tar_dir)
    with tarfile.open(tar_file, 'x:gz') as tar:
        for file in files:
            tar.add(file, arcname=file.replace(wtk_dir, ''))


def get_sub_dirs(root):
    """
    Get all sub directories in the root directory

    Parameters
    ----------
    root : str
        Root directory

    Returns
    -------
    sub_dirs : list
        list of sub diretory paths
    """
    sub_dirs = []
    for d in os.listdir(root):
        sub_dir = os.path.join(root, d)
        if os.path.isdir(sub_dir) and not d.startswith('.'):
            sub_dirs.append(sub_dir)

    return sorted(sub_dirs)


def archive_day(day_dir, tar_dir, archive_dir, group='windtoolkit'):
    """
    Compress WTK .nc files in day_dir to .tar.gz and archive to archive dir

    Parameters
    ----------
    day_dir : str
        Path of directory to be compressed and archived
    tar_dir : str
        Directory in which to create .tar.gz file
    archive_dir : str
        Directory in which to save .tar.gz file
    group : str
        Group name to assign .tar.gz file before copying
    """
    dir_name = os.path.basename(day_dir)
    tar_file = dir_name + '.tar.gz'
    tar_path = os.path.join(tar_dir, tar_file)

    archive_path = os.path.join(archive_dir, tar_file)
    if not os.path.isfile(archive_path):
        try:
            compress_wtk_dir(tar_path, day_dir)

            if tar_path != archive_dir:
                if group is not None:
                    shutil.chown(tar_path, group=group)
                    logger.debug('\t - group changed to {}'.format(group))

                command = 'rsync -a {s} {d}'.format(s=tar_path, d=archive_path)
                process = subprocess.Popen(shlex.split(command))
                process.wait()
                os.remove(tar_path)

            logger.info('\t - {:} compressed and archived'
                        .format(dir_name))
        except Exception:
            logger.exception('Error archiving {:}'.format(dir_name))


def calc_wind_spd_dir(u_array, v_array):
    """
    Calculate wind speed and direction from U and V wind components

    Parameters
    ----------
    u_array : ndarray
        Array of U wind components
    v_array : ndarray
        Array of V wind components

    Returns
    -------
    wspd : ndarray
        Array of wind speed values
    wdir : ndarray
        Array of wind direction values
    """
    # Calculate wind speed from U and V components
    wspd = np.sqrt(u_array**2 + v_array**2)
    # ArcTan2 gives the properly signed direction of the wind
    # 180 degrees is added to shift the output to 1 - 360 degrees
    wdir = np.degrees(np.arctan2(u_array, v_array)) + 180
    # 0 == 360 degrees, 0 is used in the Wind ToolKit
    wdir[wdir == 360] = 0

    return wspd, wdir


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


def convert_precip_units(precip):
    """Convert precipitation rate of kg m^-2 s^-2 to mm/s.

    More info here: https://earthscience.stackexchange.com/a/26076

    Parameters
    ----------
    precip : ndarray
        Array of precipitation data in kg m^-2 s^-2

    Returns
    -------
    ndarray
        Precipitation array converted to C
    """
    return precip * 3600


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
