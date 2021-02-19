"""
Command Line Interface for WRF package
"""
import click
from datetime import datetime
import json
import os

from rex.utilities.loggers import init_logger

from WTK.check_WRF import CheckWRF
from WTK.check_WTK import CheckWTK
from WTK.fill_WTK import FillWTK
from WTK.HDF5_tools import WTKtoH5, NCtoH5, CombineDomains, HubHeighttoH5
from WTK.WRF_to_WTK import (ProcessWRFtoWTK, calc_precip_rate,
                            batch_precip_rate)
from WTK.utilities import (get_dir_name, summarize_WRF_dirs,
                           summarize_WTK_dirs, rsync_WTK, to_wtk_dir_format)


def sanitize_str(value, subs=('slice', '=', '(', ')', ' ')):
    """Sanitize characters from string."""
    for s in subs:
        value = value.replace(s, '')
    return value


class IntType(click.ParamType):
    """Integer click input argument type with option for None."""
    name = 'int'

    def convert(self, value, param, ctx):
        """Convert to int or return as None."""
        if isinstance(value, str):
            if 'None' in value:
                return None
            else:
                return int(value)
        elif isinstance(value, int):
            return value
        else:
            self.fail('Cannot recognize int type: {} {}'
                      .format(value, type(value)), param, ctx)


class ListType(click.ParamType):
    """Base list click input argument type with option for None."""
    name = 'list'

    @staticmethod
    def dtype(x):
        """Option to enforce a Homogeneous datatype."""
        return x

    def convert(self, value, param, ctx):
        """Convert string to list."""
        if isinstance(value, str):
            value = sanitize_str(value, subs=['=', '(', ')', ' ', '[', ']',
                                              '"', "'"])
            if value == 'None':
                return None
            list0 = value.split(',')
            return [self.dtype(x) for x in list0]
        elif isinstance(value, list):
            return value
        elif isinstance(value, type(None)):
            return value
        else:
            self.fail('Cannot recognize list type: {} {}'
                      .format(value, type(value)), param, ctx)


INT = IntType()
LIST = ListType()


@click.group()
@click.option('--file_prefix', '-f', default='auxhist2_d04',
              help='WRF output file prefix')
@click.option('--process_dir', '-pd', default=None,
              type=click.Path(exists=True),
              help=('Temporary directory into which WTK NetCDF files will '
                    'be processed'))
@click.option('--verbose', '-v', is_flag=True,
              help='Flag to turn on debug logging.')
@click.pass_context
def main(ctx, file_prefix, process_dir, verbose):
    """
    WTK command line interface
    """
    ctx.ensure_object(dict)
    ctx.obj['FILE_PREFIX'] = file_prefix
    ctx.obj['PROCESS_DIR'] = process_dir
    if verbose:
        log_level = 'DEBUG'
    else:
        log_level = 'INFO'

    ctx.obj['LOG_LEVEL'] = log_level


@main.command()
@click.argument('wrf_root', type=click.Path(exists=True))
@click.argument('wtk_root', type=click.Path())
@click.argument('wrf_file_size', type=float)
@click.argument('log_file', type=click.Path())
@click.option('--months', '-m', type=LIST,
              help='Check specified months instead of all sub-directories')
@click.option('--append_wrf', '-wrf', is_flag=True,
              help='Append wrf to month dirs')
@click.pass_context
def summarize_wrf(ctx, wrf_root, wtk_root, wrf_file_size, log_file,
                  months, append_wrf):
    """
    Scan WRF and WTK directories to determine how many files need to be
    processed

    \b
    Parameters
    ---------
    wrf_root : 'str'
        Path to WRF root directory'
    wtk_root : 'str'
        Path to WTK root directory'
    wrf_file_size : 'float'
        Minimum WRF file size in GB
    log_file : 'str'
        Path to .log file
    """
    logger = init_logger('WTK', log_file=log_file, log_format=None,
                         log_level=ctx.obj['LOG_LEVEL'])
    try:
        summarize_WRF_dirs(wrf_root, wtk_root, ctx.obj['FILE_PREFIX'],
                           wrf_file_size, months=months, append_wrf=append_wrf)
    except Exception:
        logger.exception('Summary of WRF files in {} failed!'
                         .format(wrf_root))
        raise


@main.command()
@click.argument('wrf_dir', type=click.Path(exists=True))
@click.argument('wtk_dir', type=click.Path())
@click.argument('wrf_file_size', type=float)
@click.option('--var_attr_path', '-vap', default=None,
              type=click.Path(exists=True),
              help='Path for WTK variable attributes')
@click.option('--max_workers', '-w', default=1, type=int,
              help='Number of workers use')
@click.option('--timesteps', '-ts', default=None, type=LIST,
              help=('List of timesteps to extract from WRF .nc, '
                    'None if all in file'))
@click.option('--dims', '-d', default=None, type=LIST,
              help=('List of WRF dimensions that correspond to: '
                    '["time", "south_north", "west_east", "datelength"]'))
@click.option('--time_format', '-tf', default='%Y-%m-%d_%H_%M_%S',
              help='Format of timestamp in file name')
@click.option('--lat_lon', '-ll', default=None, type=click.Path(exists=True),
              help=('If lat_lon not in wrf files, '
                    'path to .nc file with lat and lon arrays'))
@click.pass_context
def run_wrf_to_wtk(ctx, wrf_dir, wtk_dir, wrf_file_size, var_attr_path,
                   max_workers, timesteps, dims, time_format, lat_lon):
    """
    Process WRF .nc files into WTK .nc files

    \b
    Parameters
    ---------
    wrf_dir : 'str'
        Path to WTK directory
    wtk_dir : 'str'
        Path to WTK directory
    wrf_file_size : 'float'
        Minimum WRF file size in GB
    """
    if ctx.obj['LOG_LEVEL'] == 'DEBUG':
        log_nc = True
    else:
        log_nc = False

    if not os.path.exists(wtk_dir):
        os.makedirs(wtk_dir)

    dir_name = get_dir_name(wrf_dir)
    log_file = os.path.join(wtk_dir, dir_name + '.log')
    logger = init_logger("WTK", log_file=log_file,
                         log_level=ctx.obj['LOG_LEVEL'])
    try:
        ProcessWRFtoWTK.run(wrf_dir, wtk_dir, ctx.obj['FILE_PREFIX'],
                            wrf_file_size, attr_path=var_attr_path,
                            max_workers=max_workers,
                            timesteps=timesteps, dims=dims,
                            time_format=time_format, lat_lon=lat_lon,
                            process_dir=ctx.obj['PROCESS_DIR'], log=log_nc)
    except Exception:
        logger.exception('Processing of WRF .nc files in {} failed!'
                         .format(wrf_dir))
        raise


@main.command()
@click.argument('wtk_root', type=click.Path(exists=True))
@click.argument('log_file', type=click.Path())
@click.option('--check_dir', '-c', default=None, type=click.Path(),
              help='Path to directory for check files')
@click.pass_context
def summarize_wtk(ctx, wtk_root, log_file, check_dir):
    """
    Summarize WTK files in wtk_root:
    - Number of complete files
    - Number of files to reprocess if applicable
    - Number of files that failed check if applicable
    - Number of incomplete files

    \b
    Parameters
    ----------
    wtk_root : 'str'
        Path to WTK root directory
    log_file : 'str'
        Path to .log file
    """
    logger = init_logger('WTK', log_file=log_file, log_format=None,
                         log_level=ctx.obj['LOG_LEVEL'])
    try:
        summarize_WTK_dirs(wtk_root, ctx.obj['FILE_PREFIX'],
                           check_dir=check_dir)
    except Exception:
        logger.exception('Summary of WTK files in {} failed!'
                         .format(wtk_root))
        raise


@main.command()
@click.argument('wtk_root', type=click.Path(exists=True))
@click.argument('dst_root', type=click.Path())
@click.option('--log_dir', '-ld', default=None, type=click.Path(exists=True),
              help='Directory in which to save log file')
@click.option('--max_workers', '-w', default=1, type=int,
              help='Number of workers to kick off using msrsync')
@click.pass_context
def rsync_wtk(ctx, wtk_root, dst_root, log_dir, max_workers):
    """
    Command line interface to compress and archive WTK .nc files by month

    \b
    Parameters
    ----------
    wtk_root : 'str'
        Path to WTK root directory to be backed up
    dst_dir : 'str'
        Path to rsync WTK directory with
    """
    # Set up logger
    log_file = os.path.basename(wtk_root) + '_backup.log'
    if log_dir is None:
        log_file = os.path.join(wtk_root, log_file)
    else:
        log_file = os.path.join(log_dir, log_file)

    log_exists = os.path.isfile(log_file)
    logger = init_logger('WTK', log_file=log_file,
                         log_level=ctx.obj['LOG_LEVEL'], log_format=None)
    if not log_exists:
        logger.info('Backing up {:} to {:}'.format(wtk_root, dst_root))
    else:
        today = datetime.now()
        logger.info('At {:}:'.format(today))

    try:
        rsync_WTK(wtk_root, dst_root, ctx.obj['FILE_PREFIX'],
                  max_workers=max_workers)
    except Exception:
        logger.exception('Rsync of {} to {} failed!'
                         .format(wtk_root, dst_root))
        raise


@main.command()
@click.argument('wtk_model_dir', type=click.Path(exists=True))
@click.argument('year_month_dir', type=click.Path())
@click.option('--time_format', '-tf', default='%Y-%m-%d_%H_%M_%S',
              help='Format of timestamp in file name')
@click.pass_context
def format_wtk_dirs(ctx, wtk_model_dir, year_month_dir, time_format):
    """
    Command line interface to copy WTK .nc files into year-month-day directory
    format

    \b
    Parameters
    ----------
    wtk_model_dir : str
        WTK model directorycontaining WTK .nc files
    year_month_dir : str
        Destination year-month directory to format y-m-d directories
    """
    logger = init_logger('WTK', log_level=ctx.obj['LOG_LEVEL'],
                         log_format=None)

    try:
        to_wtk_dir_format(wtk_model_dir, year_month_dir,
                          ctx.obj['FILE_PREFIX'],
                          time_format=time_format)
    except Exception:
        logger.exception('Failed to copy .nc files from {} to {} in '
                         'year-month-day format!'
                         .format(wtk_model_dir, year_month_dir))
        raise


@main.command()
@click.argument('failed_check_json', type=click.Path(exists=True))
@click.option('--day', '-d', is_flag=True,
              help='Remove day file (*_00_00_00.nc) as well')
@click.option('--purge', '-p', is_flag=True,
              help='Flag to remove json file')
def remove_failed_files(failed_check_json, day, purge):
    """
    Delete all failed check files in provided .json
    Delete json to enable re-run and re-check of WRF->WTK pipeline

    \b
    Parameters
    ----------
    failed_check_json : str
        .json containing files that failed wtk-check
    """
    failed_files = json.load(open(failed_check_json, "r"))
    for file in failed_files:
        if os.path.exists(file):
            os.remove(file)
            click.echo('{} deleted!'.format(file))

        if day:
            file = file[:-11] + '00_00_00.nc'
            if os.path.exists(file):
                os.remove(file)
                click.echo('{} deleted!'.format(file))

    if purge:
        os.remove(failed_check_json)
        click.echo('{} deleted!'.format(failed_check_json))


@main.group(invoke_without_command=True)
@click.argument('wtk_dir', type=click.Path(exists=True))
@click.option('--log_dir', '-ld', default=None, type=click.Path(),
              help='Directory in which to save log file')
@click.option('--time_format', '-tf', default='%Y-%m-%d_%H_%M_%S',
              help='Format of timestamp in file name')
@click.option('--wrf_format', '-wf', is_flag=True,
              help='Assume WRF ouput format -> set year_month_day=False')
@click.pass_context
def missing(ctx, wtk_dir, log_dir, time_format, wrf_format):
    """
    Check for missing .nc files

    \b
    Parameters
    ----------
    wtk_dir : str
        Path to WTK model directory
    """
    if log_dir is None:
        log_file = None
    else:
        if not os.path.exists(log_dir):
            os.makedirs(log_dir)

        dir_name = get_dir_name(wtk_dir)
        log_file = os.path.join(log_dir, dir_name + '_missing.log')

    logger = init_logger('WTK', log_file=log_file,
                         log_level=ctx.obj['LOG_LEVEL'])

    if wrf_format:
        year_month_day = False
    else:
        year_month_day = True

    if ctx.invoked_subcommand is None:
        try:
            missing = FillWTK.missing(wtk_dir,
                                      file_prefix=ctx.obj['FILE_PREFIX'],
                                      time_format=time_format,
                                      year_month_day=year_month_day)
            if missing:
                logger.warning('{} files are missing from {}:\n{}'
                               .format(len(missing), wtk_dir,
                                       '\n'.join(missing)))
            else:
                logger.info('No files missing from {}'.format(wtk_dir))
        except Exception:
            logger.exception('Check for missing files in {} failed!'
                             .format(wtk_dir))
            raise
    else:
        ctx.obj['WTK_DIR'] = wtk_dir
        ctx.obj['TIME_FORMAT'] = time_format
        ctx.obj['LOGGER'] = logger
        ctx.obj['YMD'] = year_month_day


@missing.command()
@click.pass_context
def fill(ctx):
    """
    Fill missing files by blending neighboring valid files
    """
    try:
        FillWTK.run(ctx.obj['WTK_DIR'], file_prefix=ctx.obj['FILE_PREFIX'],
                    time_format=ctx.obj['TIME_FORMAT'],
                    year_month_day=ctx.obj['YMD'])
    except Exception:
        ctx.obj['LOGGER'].exception('Failed to fill missing files in {}!'
                                    .format(ctx.obj['WTK_DIR']))
        raise


@main.group()
@click.argument('nc_dir', type=click.Path(exists=True))
@click.argument('check_dir', type=click.Path())
@click.option('--max_workers', '-w', default=None, type=int,
              help='Number of workers use')
@click.pass_context
def check(ctx, nc_dir, check_dir, max_workers):
    """
    Check WRF and WTK .nc files.

    \b
    Parameters
    ----------
    nc_dir : 'str'
        Path to directory containing .nc files
    check_dir : 'str'
        Directory in which to save check files
    """
    ctx.obj['NC_DIR'] = nc_dir
    ctx.obj['CHECK_DIR'] = check_dir
    ctx.obj['MAX_WORKERS'] = max_workers

    if not os.path.exists(check_dir):
        os.makedirs(check_dir)


@check.command()
@click.argument('wrf_file_size', type=float)
@click.pass_context
def wrf_nc(ctx, wrf_file_size):
    """
    Check WRF .nc files.

    \b
    Parameters
    ----------
    wrf_file_size : 'float'
        Minimum WRF file size in GB
    """
    wrf_dir = ctx.obj['NC_DIR']
    check_dir = ctx.obj['CHECK_DIR']
    # Extract directory Name
    dir_name = get_dir_name(wrf_dir)
    log_path = os.path.join(check_dir, dir_name + '_check.log')
    log_exists = os.path.isfile(log_path)
    logger = init_logger('WTK', log_file=log_path,
                         log_level=ctx.obj['LOG_LEVEL'], log_format=None)
    if not log_exists:
        logger.info('Checking WRF files in {:}'.format(dir_name))

    try:
        CheckWRF.run(wrf_dir, check_dir, wrf_file_size,
                     file_prefix=ctx.obj['FILE_PREFIX'],
                     max_workers=ctx.obj['MAX_WORKERS'])
    except Exception:
        logger.exception('Check of WRF .nc files in {} failed!'
                         .format(wrf_dir))
        raise


@check.command()
@click.option('--var_attr_path', '-vap', default=None,
              type=click.Path(exists=True),
              help='Path for WTK variable attributes')
@click.option('--error_only', '-e', is_flag=True,
              help='Flag to only check for read errors.')
@click.pass_context
def wtk_nc(ctx, var_attr_path, error_only):
    """
    Check WTK .nc files
    """
    wtk_dir = ctx.obj['NC_DIR']
    check_dir = ctx.obj['CHECK_DIR']

    # Extract Directory Name
    dir_name = get_dir_name(wtk_dir)
    check_path = os.path.join(check_dir, dir_name)

    # Set up loggers
    log_path = check_path + '_checked.log'
    log_exists = os.path.isfile(log_path)
    c_logger = init_logger('WTK.check_WTK.checked', log_file=log_path,
                           log_level=ctx.obj['LOG_LEVEL'])
    if not log_exists:
        c_logger.info('Checking WTK files in {:}'.format(dir_name))

    log_path = check_path + '_failed_check.log'
    log_exists = os.path.isfile(log_path)
    f_logger = init_logger('WTK.check_WTK.failed', log_file=log_path,
                           log_level=ctx.obj['LOG_LEVEL'])
    if not log_exists:
        f_logger.info('Checking WTK files in {:}'.format(dir_name))

    try:
        CheckWTK.run(wtk_dir, check_dir, file_prefix=ctx.obj['FILE_PREFIX'],
                     max_workers=ctx.obj['MAX_WORKERS'],
                     var_attr_path=var_attr_path,
                     error_only=error_only)
    except Exception:
        raise


@main.group(invoke_without_command=True)
@click.argument('wtk_dir', type=click.Path(exists=True))
@click.argument('out_root', type=click.Path())
@click.option('--var_attr_path', '-vap', default=None,
              type=click.Path(exists=True),
              help='Path for WTK variable attributes')
@click.pass_context
def precip_rate(ctx, wtk_dir, out_root, var_attr_path):
    """
    Command line interface to calculate precipitation rate

    \b
    Parameters
    ----------
    wtk_dir : str
        Path to WTK file directory or root if running batch
    out_root : str
        Path to directory to save WTK files w/ precipitation rate
    """
    if not os.path.exists(out_root):
        os.makedirs(out_root)

    if ctx.obj['LOG_LEVEL'] == 'DEBUG':
        log_nc = True
    else:
        log_nc = False

    if ctx.invoked_subcommand is None:
        dir_name = get_dir_name(wtk_dir)
        log_file = os.path.join(out_root, dir_name + '_Precip_Rate.log')
        logger = init_logger('WTK', log_file=log_file,
                             log_level=ctx.obj['LOG_LEVEL'])
        try:
            calc_precip_rate(wtk_dir, out_root, ctx.obj['FILE_PREFIX'],
                             attr_path=var_attr_path,
                             process_dir=ctx.obj['PROCESS_DIR'], log=log_nc)
        except Exception:
            logger.exception('Computing precipiation rate for WTK .nc '
                             'files in {} failed!'.format(wtk_dir))
            raise
    else:
        ctx.obj['WTK_ROOT'] = wtk_dir
        ctx.obj['OUT_ROOT'] = out_root
        ctx.obj['VAR_ATTR_PATH'] = var_attr_path


@precip_rate.command()
@click.option('--models', '-m', default=None, type=LIST,
              help='List of models to process')
@click.option('--max_workers', '-w', default=None, type=int,
              help='Number of workers to use')
@click.pass_context
def run_batch_precip_rate(ctx, models, max_workers):
    """
    Batch compute precipitation rate for all sub directories in wtk_dir
    """
    if ctx.obj['LOG_LEVEL'] == 'DEBUG':
        log_nc = True
    else:
        log_nc = False
    try:
        batch_precip_rate(ctx.obj['WTK_ROOT'], ctx.obj['OUT_ROOT'],
                          ctx.obj['FILE_PREFIX'], models=models,
                          max_workers=max_workers, log=log_nc,
                          attr_path=ctx.obj['VAR_ATTR_PATH'],
                          process_dir=ctx.obj['PROCESS_DIR'])
    except Exception:
        raise


@main.group()
@click.argument('h5_path', type=click.Path())
@click.argument('meta_path', type=click.Path(exists=True))
@click.argument('lat_lon_path', type=click.Path(exists=True))
@click.option('--var_attr_path', '-vap', type=click.Path(exists=True),
              help=('Path to pickle file with variable meta data:'
                    '(name, dtype, scale_factor, units)'
                    'This file defines which variables to transfer '
                    'to .h5 file'))
@click.option('--time_format', '-tf', default='%Y-%m-%d_%H_%M_%S',
              help='datetime timestamp format')
@click.option('--flatten_order', '-fo', default='F',
              help=("flatten order kwarg, default = 'F' (column major), "
                    "'C' is row major"))
@click.option('--spinup_time', '-spt', default=None, type=int,
              help='hours of spin up time')
@click.option('--version', default='v1.0.0',
              help="Version number, added as file attribute")
@click.option('--max_workers', '-w', default=None, type=int,
              help=('Number of workers to use in parallel, '
                    'default is all available'))
@click.option('--clobber', '-rm', is_flag=True,
              help="Delete file if it exists and re-create")
@click.pass_context
def convert_to_h5(ctx, h5_path, meta_path, lat_lon_path, var_attr_path,
                  time_format, flatten_order, spinup_time, version,
                  max_workers, clobber):
    """
    Create .h5 timeseries file from WTK .nc files

    \b
    Parameters
    ----------
    h5_path : 'str'
        Path for .h5 file
    meta_path : 'str'
        Path to .csv meta data file
    lat_lon_path : 'str'
        Path to .nc file containing lat_lon arrays
    """
    ctx.obj['H5_PATH'] = h5_path
    dir_path = os.path.dirname(h5_path)
    if not os.path.exists(dir_path):
        os.mkdir(dir_path)

    log_file = h5_path.replace('.h5', '.log')
    logger = init_logger('WTK', log_file=log_file,
                         log_level=ctx.obj['LOG_LEVEL'])
    ctx.obj['LOGGER'] = logger

    ctx.obj['META_PATH'] = meta_path
    ctx.obj['LAT_LON_PATH'] = lat_lon_path
    ctx.obj['VAR_ATTR_PATH'] = var_attr_path
    ctx.obj['TIME_FORMAT'] = time_format
    ctx.obj['FLATTEN_ORDER'] = flatten_order

    if spinup_time == 0:
        spinup_time = None

    ctx.obj['SPINUP_TIME'] = spinup_time
    ctx.obj['VERSION'] = version
    ctx.obj['MAX_WORKERS'] = max_workers
    ctx.obj['CLOBBER'] = clobber


@convert_to_h5.command()
@click.argument('wtk_root', type=click.Path(exists=True))
@click.option('--year', '-y', default=None, type=int,
              help='Year to process, if None infer from .h5 file name')
@click.option('--dt', '-dt', default='h', help='time step for time_index')
@click.option('--merge', '-m', is_flag=True,
              help='Merge duplicate files at seam')
@click.option('--chunks', '-vc', default=(1344, 744), nargs=2, type=INT,
              help=('chunks kwarg for .h5 variable datasets '
                    '(time chunks, lat-lon chunks)'))
@click.option('--hub_height', '-h', type=int, default=None,
              help="Hub height to process into a single file")
@click.pass_context
def wtk_to_h5(ctx, wtk_root, year, dt, merge, chunks, hub_height):
    """
    Create annual WTK .h5 timeseries file from WTK .nc files

    \b
    Parameters
    ----------
    wtk_root : 'str'
        Path to WTK root directory'
    """
    chunks = tuple([c if c > 0 else None for c in chunks])
    try:
        if hub_height is not None:
            h_path = '_{}m.h5'.format(hub_height)
            h5_path = ctx.obj['H5_PATH']
            if not h5_path.endswith(h_path):
                h5_path = h5_path.replace('.h5', h_path)

            HubHeighttoH5.run(h5_path, ctx.obj['META_PATH'],
                              ctx.obj['LAT_LON_PATH'], wtk_root,
                              year=year, dt=dt,
                              var_attr_path=ctx.obj['VAR_ATTR_PATH'],
                              process_dir=ctx.obj['PROCESS_DIR'],
                              flatten_order=ctx.obj['FLATTEN_ORDER'],
                              chunks=chunks,
                              file_prefix=ctx.obj['FILE_PREFIX'],
                              spinup_time=ctx.obj['SPINUP_TIME'],
                              time_format=ctx.obj['TIME_FORMAT'],
                              merge_months=merge, version=ctx.obj['VERSION'],
                              max_workers=ctx.obj['MAX_WORKERS'],
                              clobber=ctx.obj['CLOBBER'])
        else:
            WTKtoH5.run(ctx.obj['H5_PATH'], ctx.obj['META_PATH'],
                        ctx.obj['LAT_LON_PATH'], wtk_root,
                        year=year, dt=dt,
                        var_attr_path=ctx.obj['VAR_ATTR_PATH'],
                        process_dir=ctx.obj['PROCESS_DIR'],
                        flatten_order=ctx.obj['FLATTEN_ORDER'],
                        chunks=chunks,
                        file_prefix=ctx.obj['FILE_PREFIX'],
                        spinup_time=ctx.obj['SPINUP_TIME'],
                        time_format=ctx.obj['TIME_FORMAT'],
                        merge_months=merge, version=ctx.obj['VERSION'],
                        max_workers=ctx.obj['MAX_WORKERS'],
                        clobber=ctx.obj['CLOBBER'])
    except Exception:
        ctx.obj['LOGGER'].exception('Convetion of {} to {} failed!'
                                    .format(wtk_root, ctx.obj['H5_PATH']))
        raise


@convert_to_h5.command()
@click.argument('nc_dir', type=click.Path(exists=True))
@click.option('--t_extent', '-te', default=None, nargs=2, type=str,
              help=('time extent (s, e) to process into .h5 file'))
@click.option('--month', '-m', default=None, type=int,
              help='Month to process in .h5 file')
@click.option('--chunks', '-vc', default=(168, 5952), nargs=2, type=INT,
              help=('chunks kwarg for .h5 variable datasets '
                    '(time chunks, lat-lon chunks)'))
@click.pass_context
def nc_to_h5(ctx, nc_dir, t_extent, month, chunks):
    """
    Create .h5 timeseries file from WTK .nc files

    \b
    Parameters
    ----------
    nc_dir : 'str'
        Path to directory containing WTK .nc files
    """
    chunks = tuple([c if c > 0 else None for c in chunks])
    try:
        if not t_extent:
            t_extent = None

        NCtoH5.run(ctx.obj['H5_PATH'], ctx.obj['META_PATH'],
                   ctx.obj['LAT_LON_PATH'], nc_dir,
                   t_extent=t_extent, month=month,
                   var_attr_path=ctx.obj['VAR_ATTR_PATH'],
                   process_dir=ctx.obj['PROCESS_DIR'],
                   flatten_order=ctx.obj['FLATTEN_ORDER'],
                   chunks=chunks, version=ctx.obj['VERSION'],
                   file_prefix=ctx.obj['FILE_PREFIX'],
                   spinup_time=ctx.obj['SPINUP_TIME'],
                   time_format=ctx.obj['TIME_FORMAT'],
                   max_workers=ctx.obj['MAX_WORKERS'],
                   clobber=ctx.obj['CLOBBER'])
    except Exception:
        ctx.obj['LOGGER'].exception('Convetion of {} to {} failed!'
                                    .format(nc_dir, ctx.obj['H5_PATH']))
        raise


@main.group()
@click.argument('combined_h5', type=click.Path())
@click.option('--chunks_to_process', '-cp', default=None, type=int,
              help='Number of chunks to process at a time')
@click.pass_context
def combine(ctx, combined_h5, chunks_to_process):
    """
    Combine two WTK domain .h5 files into a new .h5 file

    \b
    Parameters
    ----------
    combined_file : str
        Path to file for combined .h5
    """
    ctx.obj['COMBINED_H5'] = combined_h5

    log_file = combined_h5.replace('.h5', '.log')
    logger = init_logger('WTK', log_file=log_file,
                         log_level=ctx.obj['LOG_LEVEL'])
    ctx.obj['LOGGER'] = logger

    ctx.obj['CHUNKS_TO_PROCESS'] = chunks_to_process


@combine.command()
@click.argument('upper_h5', type=click.Path(exists=True))
@click.argument('lower_h5', type=click.Path(exists=True))
@click.option('--meta_paths', '-mp', default=None, nargs=2,
              type=click.Path(exists=True),
              help=('Paths to .csv meta files for domains to be combined'))
@click.option('--sources', '-s', default=None, nargs=2, type=str,
              help='Sources of the upper and lower .h5 data')
@click.pass_context
def country(ctx, upper_h5, lower_h5, meta_paths, sources):
    """
    Combine upper and lower .h5 files into combine output .h5 file

    \b
    Parameters
    ----------
    upper_h5 : str
        Path to .h5 file for upper part of domain
    lower_h5 : str
        Path to .h5 file for lower part of domain
    """
    try:
        CombineDomains.combine(upper_h5, lower_h5, ctx.obj['COMBINED_H5'],
                               meta_paths=meta_paths,
                               sources=sources,
                               process_dir=ctx.obj['PROCESS_DIR'],
                               chunks_to_process=ctx.obj['CHUNKS_TO_PROCESS'])
    except Exception:
        ctx.obj['LOGGER'].exception('Combining {} and {} into {} failed!'
                                    .format(upper_h5, lower_h5,
                                            ctx.obj['COMBINED_H5']))
        raise


@combine.command()
@click.argument('canada_h5', type=click.Path(exists=True))
@click.argument('conus_h5', type=click.Path(exists=True))
@click.option('--canada_meta', '-canm', default=None,
              type=click.Path(exists=True),
              help=('Paths to .csv meta files Canada .h5'))
@click.option('--conus_meta', '-conm', default=None,
              type=click.Path(exists=True),
              help=('Paths to .csv meta files CONUS .h5'))
@click.pass_context
def canada(ctx, canada_h5, conus_h5, canada_meta, conus_meta):
    """
    Combine Canada and 3Tier WTK data

    \b
    Parameters
    ----------
    canada_h5 : str
        Path to .h5 file for canada domain (upper)
    conus_h5 : str
        Path to .h5 file for 3Teir domain (lower)
    """
    try:
        c_to_p = ctx.obj['CHUNKS_TO_PROCESS']
        CombineDomains.combine_canada(canada_h5, conus_h5,
                                      ctx.obj['COMBINED_H5'],
                                      canada_meta=canada_meta,
                                      conus_meta=conus_meta,
                                      process_dir=ctx.obj['PROCESS_DIR'],
                                      chunks_to_process=c_to_p)
    except Exception:
        ctx.obj['LOGGER'].exception('Combining {} and {} into {} failed!'
                                    .format(canada_h5, conus_h5,
                                            ctx.obj['COMBINED_H5']))
        raise


@combine.command()
@click.argument('mexico_h5', type=click.Path(exists=True))
@click.argument('conus_h5', type=click.Path(exists=True))
@click.option('--mexico_meta', '-mexm', default=None,
              type=click.Path(exists=True),
              help=('Paths to .csv meta files Mexico .h5'))
@click.option('--conus_meta', '-conm', default=None,
              type=click.Path(exists=True),
              help=('Paths to .csv meta files CONUS .h5'))
@click.pass_context
def mexico(ctx, mexico_h5, conus_h5, mexico_meta, conus_meta):
    """
    Combine Mexico and 3Teir WTK data

    \b
    Parameters
    ----------
    mexico_h5 : str
        Path to .h5 file for mexico domain (lower)
    conus_h5 : str
        Path to .h5 file for 3Teir domain (upper)
    """
    try:
        c_to_p = ctx.obj['CHUNKS_TO_PROCESS']
        CombineDomains.combine_mexico(mexico_h5, conus_h5,
                                      ctx.obj['COMBINED_H5'],
                                      mexico_meta=mexico_meta,
                                      conus_meta=conus_meta,
                                      process_dir=ctx.obj['PROCESS_DIR'],
                                      chunks_to_process=c_to_p)
    except Exception:
        ctx.obj['LOGGER'].exception('Combining {} and {} into {} failed!'
                                    .format(mexico_h5, conus_h5,
                                            ctx.obj['COMBINED_H5']))
        raise


if __name__ == '__main__':
    main(obj={})
