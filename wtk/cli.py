# -*- coding: utf-8 -*-
"""
Command Line Interface to post process WRF files
"""
import click
import json
import os

from rex.utilities.cli_dtypes import INT, INTLIST, STRLIST, STR
from rex.utilities.loggers import init_logger, create_dirs

from wtk.check_wrf import CheckWRF
from wtk.check_wtk import CheckWTK
from wtk.fill_wtk import FillWTK
from wtk.to_h5 import (WTKtoH5, NCtoH5, CombineDomains, HubHeighttoH5,
                       ERA5toH5, QAQC, HRRRtoH5)
from wtk.wrf import WRFLatLons
from wtk.wrf_to_wtk import (ProcessWRFtoWTK, calc_precip_rate,
                            batch_precip_rate)
from wtk.utilities import (get_dir_name, summarize_wrf_dirs,
                           summarize_wtk_dirs, to_wtk_dir_format)


@click.group()
@click.option('--verbose', '-v', is_flag=True,
              help='Flag to turn on debug logging.')
@click.pass_context
def main(ctx, verbose):
    """
    WTK command line interface
    """
    ctx.ensure_object(dict)
    if verbose:
        log_level = 'DEBUG'
    else:
        log_level = 'INFO'

    ctx.obj['LOG_LEVEL'] = log_level


@main.command()
@click.option('--wrf_path', '-wrf', type=click.Path(exists=True),
              required=True,
              help="path to WRF .nc file to extract lat, lons from")
@click.option('--out_path', '-out', type=click.Path(), required=True,
              help="Path to .nc file to dump lat lon variables to")
@click.option('--timestep', '-ts', type=INT, default=None, show_default=True,
              help=("Timestep to extract, if None assumes a single timestep "
                    "exists in the .nc file"))
@click.pass_context
def extract_lat_lons(ctx, wrf_path, out_path, timestep):
    """
    Extract Lat Lons from wrf .nc file
    """
    logger = init_logger('wtk', log_level=ctx.obj['LOG_LEVEL'])
    try:
        WRFLatLons.extract(wrf_path, out_path, timestep=timestep)
    except Exception:
        logger.exception('Extracting lat, lons from {} failed!'
                         .format(wrf_path))
        raise


@main.command()
@click.option('--wrf_root', '-wrf', type=click.Path(exists=True),
              required=True, help="Path to WRF root directory")
@click.option('--wtk_root', '-wtk', type=click.Path(), required=True,
              help="Path to WTK root directory")
@click.option('--wrf_file_size', '-size', type=float, required=True,
              help="Minimum WRF file size in GB")
@click.option('--log_file', '-log', type=click.Path(), required=True,
              help="File to log wrf summary into")
@click.option('--months', '-m', type=INTLIST, default=None, show_default=True,
              help='Check specified months instead of all sub-directories')
@click.option('--append_wrf', '-append', is_flag=True,
              help='Append wrf to month dirs')
@click.pass_context
def summarize_wrf(ctx, wrf_root, wtk_root, wrf_file_size, log_file,
                  months, append_wrf):
    """
    Scan WRF and WTK directories to determine how many files need to be
    processed
    """
    logger = init_logger('wtk', log_file=log_file, log_format=None,
                         log_level=ctx.obj['LOG_LEVEL'])
    try:
        summarize_wrf_dirs(wrf_root, wtk_root, ctx.obj['FILE_PREFIX'],
                           wrf_file_size, months=months, append_wrf=append_wrf)
    except Exception:
        logger.exception('Summary of WRF files in {} failed!'
                         .format(wrf_root))
        raise


@main.command()
@click.option('--wrf_dir', '-wrf', type=click.Path(exists=True),
              required=True, help="Path to directory with WRF .nc files")
@click.option('--wtk_dir', '-wtk', type=click.Path(), required=True,
              help="Path to directory with WTK .nc files")
@click.option('--wrf_file_size', '-size', type=float, required=True,
              help="Minimum WRF file size in GB")
@click.option('--file_prefix', '-f', default='auxhist2_d04', show_default=True,
              help='WRF output file prefix')
@click.option('--var_attr_path', '-vap', default=None,
              type=click.Path(exists=True), show_default=True,
              help='Path for WTK variable attributes')
@click.option('--freq', '-freq', default=None, type=str,
              show_default=True,
              help='Optional frequency at which to post-process files')
@click.option('--max_workers', '-w', default=None, type=int, show_default=True,
              help='Number of workers use')
@click.option('--timesteps', '-ts', default=None, type=INTLIST,
              show_default=True,
              help=('List of timesteps to extract from WRF .nc, '
                    'None if all in file'))
@click.option('--dims', '-d', default=None, type=STRLIST, show_default=True,
              help=('List of WRF dimensions that correspond to: '
                    '["time", "south_north", "west_east", "datelength"]'))
@click.option('--time_format', '-tf', default='%Y-%m-%d_%H_%M_%S',
              show_default=True,
              help='Format of timestamp in file name')
@click.option('--lat_lon', '-ll', default=None, type=click.Path(exists=True),
              show_default=True,
              help=('If lat_lon not in wrf files, '
                    'path to .nc file with lat and lon arrays'))
@click.option('--process_dir', '-pd', default=None,
              type=click.Path(exists=True), show_default=True,
              help=('Temporary directory into which output files will '
                    'be processed before moving to final location'))
@click.pass_context
def run_wrf_to_wtk(ctx, wrf_dir, wtk_dir, wrf_file_size, file_prefix,
                   var_attr_path, freq, max_workers, timesteps, dims,
                   time_format, lat_lon, process_dir):
    """
    Process WRF .nc files into WTK .nc files
    """
    log_nc = ctx.obj['LOG_LEVEL'] == 'DEBUG'

    create_dirs(wtk_dir)

    dir_name = get_dir_name(wrf_dir)
    log_file = os.path.join(wtk_dir, dir_name + '.log')
    logger = init_logger('wtk', log_file=log_file,
                         log_level=ctx.obj['LOG_LEVEL'])
    try:
        ProcessWRFtoWTK.run(wrf_dir, wtk_dir, file_prefix,
                            wrf_file_size, freq=freq,
                            var_attrs_path=var_attr_path,
                            max_workers=max_workers,
                            timesteps=timesteps, dims=dims,
                            time_format=time_format, lat_lon=lat_lon,
                            process_dir=process_dir, log=log_nc)
    except Exception:
        logger.exception('Processing of WRF .nc files in {} failed!'
                         .format(wrf_dir))
        raise


@main.command()
@click.option('--wtk_root', '--wtk', type=click.Path(exists=True),
              required=True, help="Path to WTK root directory")
@click.option('--log_file', '-log', type=click.Path(), required=True,
              help="path to .log file to save WTK summary to")
@click.option('--check_dir', '-c', default=None, type=click.Path(),
              show_default=True,
              help='Path to directory for check files')
@click.pass_context
def summarize_wtk(ctx, wtk_root, log_file, check_dir):
    """
    Summarize WTK files in wtk_root:
    - Number of complete files
    - Number of files to reprocess if applicable
    - Number of files that failed check if applicable
    - Number of incomplete files
    """
    logger = init_logger('wtk', log_file=log_file, log_format=None,
                         log_level=ctx.obj['LOG_LEVEL'])
    try:
        summarize_wtk_dirs(wtk_root, check_dir=check_dir)
    except Exception:
        logger.exception('Summary of WTK files in {} failed!'
                         .format(wtk_root))
        raise


@main.command()
@click.option('--wtk_model_dir', '-wtk', type=click.Path(exists=True),
              required=True,
              help="WTK model directorycontaining WTK .nc files")
@click.option('--year_month_dir', '--year', type=click.Path(), required=True,
              help=("Destination year-month directory to format y-m-d "
                    "directories"))
@click.option('--file_prefix', '-f', default='auxhist2_d04', show_default=True,
              help='WRF output file prefix')
@click.option('--time_format', '-tf', default='%Y-%m-%d_%H_%M_%S',
              show_default=True,
              help='Format of timestamp in file name')
@click.pass_context
def format_wtk_dirs(ctx, wtk_model_dir, year_month_dir, file_prefix,
                    time_format):
    """
    Command line interface to copy WTK .nc files into year-month-day directory
    format
    """
    logger = init_logger('wtk', log_level=ctx.obj['LOG_LEVEL'],
                         log_format=None)

    try:
        to_wtk_dir_format(wtk_model_dir, year_month_dir, file_prefix,
                          time_format=time_format)
    except Exception:
        logger.exception('Failed to copy .nc files from {} to {} in '
                         'year-month-day format!'
                         .format(wtk_model_dir, year_month_dir))
        raise


@main.command()
@click.option('--failed_check_json', '-failed', type=click.Path(exists=True),
              required=True,
              help=".json containing files that failed wtk-check")
@click.option('--day', '-d', is_flag=True,
              help='Remove day file (*_00_00_00.nc) as well')
@click.option('--purge', '-p', is_flag=True,
              help='Flag to remove json file')
def remove_failed_files(failed_check_json, day, purge):
    """
    Delete all failed check files in provided .json
    Delete json to enable re-run and re-check of WRF->WTK pipeline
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
@click.option('--wtk_dir', '-wtk', type=click.Path(exists=True),
              required=True, help="Path to WTK model directory")
@click.option('--file_prefix', '-f', default='auxhist2_d04', show_default=True,
              help='WRF output file prefix')
@click.option('--log_dir', '-ld', default=None, type=click.Path(),
              show_default=True,
              help='Directory in which to save log file')
@click.option('--time_format', '-tf', default='%Y-%m-%d_%H_%M_%S',
              show_default=True,
              help='Format of timestamp in file name')
@click.option('--wrf_format', '-wf', is_flag=True,
              help='Assume WRF ouput format -> set year_month_day=False')
@click.pass_context
def missing(ctx, wtk_dir, file_prefix, log_dir, time_format, wrf_format):
    """
    Check for missing .nc files
    """
    if log_dir is None:
        log_file = None
    else:
        create_dirs(log_dir)

        dir_name = get_dir_name(wtk_dir)
        log_file = os.path.join(log_dir, dir_name + '_missing.log')

    logger = init_logger('wtk', log_file=log_file,
                         log_level=ctx.obj['LOG_LEVEL'])

    if wrf_format:
        year_month_day = False
    else:
        year_month_day = True

    if ctx.invoked_subcommand is None:
        try:
            missing = FillWTK.missing(wtk_dir,
                                      file_prefix=file_prefix,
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
        ctx.obj['FILE_PREFIX'] = file_prefix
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
@click.option('--nc_dir', '-nc', type=click.Path(exists=True),
              required=True, help="Path to directory containing .nc files")
@click.option('--check_dir', '-check', type=click.Path(), required=True,
              help="Directory in which to save check files")
@click.option('--file_prefix', '-f', default='auxhist2_d04', show_default=True,
              help='WRF output file prefix')
@click.option('--max_workers', '-w', default=None, type=INT, show_default=True,
              help='Number of workers use')
@click.pass_context
def check(ctx, nc_dir, check_dir, file_prefix, max_workers):
    """
    Check WRF and WTK .nc files.
    """
    ctx.obj['NC_DIR'] = nc_dir
    ctx.obj['FILE_PREFIX'] = file_prefix
    ctx.obj['CHECK_DIR'] = check_dir
    ctx.obj['MAX_WORKERS'] = max_workers

    create_dirs(check_dir)


@check.command()
@click.option('--wrf_file_size', '-size', type=float, required=True,
              help="Minimum WRF file size in GB")
@click.pass_context
def wrf_nc(ctx, wrf_file_size):
    """
    Check WRF .nc files.
    """
    wrf_dir = ctx.obj['NC_DIR']
    check_dir = ctx.obj['CHECK_DIR']
    # Extract directory Name
    dir_name = get_dir_name(wrf_dir)
    log_path = os.path.join(check_dir, dir_name + '_check.log')
    log_exists = os.path.isfile(log_path)
    logger = init_logger('wtk', log_file=log_path,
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
@click.option('--var_attr_path', '-vap', default=None, show_default=True,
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
    c_logger = init_logger('wtk.check_wtk.checked', log_file=log_path,
                           log_level=ctx.obj['LOG_LEVEL'])
    if not log_exists:
        c_logger.info('Checking WTK files in {:}'.format(dir_name))

    log_path = check_path + '_failed_check.log'
    log_exists = os.path.isfile(log_path)
    f_logger = init_logger('wtk.check_wtk.failed', log_file=log_path,
                           log_level=ctx.obj['LOG_LEVEL'])
    if not log_exists:
        f_logger.info('Checking WTK files in {:}'.format(dir_name))

    try:
        CheckWTK.run(wtk_dir, check_dir,
                     file_prefix=ctx.obj['FILE_PREFIX'],
                     max_workers=ctx.obj['MAX_WORKERS'],
                     var_attr_path=var_attr_path,
                     error_only=error_only)
    except Exception:
        raise


@main.group(invoke_without_command=True)
@click.option('--wtk_dir', '-wtk', type=click.Path(exists=True),
              required=True,
              help="Path to WTK file directory or root if running batch")
@click.option('--out_root', '-out', type=click.Path(), required=True,
              help="Path to directory to save WTK files w/ precipitation rate")
@click.option('--var_attr_path', '-vap', default=None,
              type=click.Path(exists=True), show_default=True,
              help='Path for WTK variable attributes')
@click.option('--process_dir', '-pd', default=None,
              type=click.Path(exists=True), show_default=True,
              help=('Temporary directory into which output files will '
                    'be processed before moving to final location'))
@click.pass_context
def precip_rate(ctx, wtk_dir, out_root, var_attr_path, process_dir):
    """
    Command line interface to calculate precipitation rate
    """
    create_dirs(out_root)

    log_nc = ctx.obj['LOG_LEVEL'] == 'DEBUG'

    if ctx.invoked_subcommand is None:
        dir_name = get_dir_name(wtk_dir)
        log_file = os.path.join(out_root, dir_name + '_Precip_Rate.log')
        logger = init_logger('wtk', log_file=log_file,
                             log_level=ctx.obj['LOG_LEVEL'])
        try:
            calc_precip_rate(wtk_dir, out_root,
                             var_attrs_path=var_attr_path,
                             process_dir=process_dir,
                             log=log_nc)
        except Exception:
            logger.exception('Computing precipiation rate for WTK .nc '
                             'files in {} failed!'.format(wtk_dir))
            raise
    else:
        ctx.obj['WTK_ROOT'] = wtk_dir
        ctx.obj['OUT_ROOT'] = out_root
        ctx.obj['VAR_ATTR_PATH'] = var_attr_path
        ctx.obj['PROCESS_DIR'] = process_dir


@precip_rate.command()
@click.option('--models', '-m', default=None, type=STRLIST, show_default=True,
              help='List of models to process')
@click.option('--max_workers', '-w', default=None, type=INT, show_default=True,
              help='Number of workers to use')
@click.pass_context
def run_batch_precip_rate(ctx, models, max_workers):
    """
    Batch compute precipitation rate for all sub directories in wtk_dir
    """
    log_nc = ctx.obj['LOG_LEVEL'] == 'DEBUG'

    try:
        batch_precip_rate(ctx.obj['WTK_ROOT'], ctx.obj['OUT_ROOT'],
                          models=models,
                          max_workers=max_workers,
                          log=log_nc,
                          var_attrs_path=ctx.obj['VAR_ATTR_PATH'],
                          process_dir=ctx.obj['PROCESS_DIR'])
    except Exception:
        raise


@main.group()
@click.option('--h5_path', '-h5', type=click.Path(), required=True,
              help="Path at which to create .h5 file")
@click.option('--meta_path', '-meta', type=click.Path(exists=True),
              required=True,
              help="Path to .csv meta data file")
@click.option('--var_attr_path', '-vap', type=click.Path(exists=True),
              default=None, show_default=True,
              help=('Path to json file with variable meta data:'
                    '(name, dtype, scale_factor, units)'
                    'This file defines which variables to transfer '
                    'to .h5 file'))
@click.option('--process_dir', '-pd', default=None,
              type=click.Path(exists=True), show_default=True,
              help=('Temporary directory into which output files will '
                    'be processed before moving to final location'))
@click.option('--flatten_order', '-fo', default='F',
              show_default=True,
              help=("flatten order kwarg, default = 'F' (column major), "
                    "'C' is row major"))
@click.option('--max_workers', '-w', default=None, type=INT,
              show_default=True,
              help=('Number of workers to use in parallel, '
                    'default is all available'))
@click.option('--clobber', '-rm', is_flag=True,
              help="Delete file if it exists and re-create")
@click.pass_context
def convert_to_h5(ctx, h5_path, meta_path, var_attr_path, process_dir,
                  flatten_order, max_workers, clobber):
    """
    Create .h5 time-series file from WTK .nc files
    """
    ctx.obj['H5_PATH'] = h5_path
    dir_path = os.path.dirname(h5_path)
    create_dirs(dir_path)

    log_file = h5_path.replace('.h5', '.log')
    logger = init_logger('wtk', log_file=log_file,
                         log_level=ctx.obj['LOG_LEVEL'])
    ctx.obj['LOGGER'] = logger

    ctx.obj['META_PATH'] = meta_path
    ctx.obj['VAR_ATTR_PATH'] = var_attr_path
    ctx.obj['PROCESS_DIR'] = process_dir
    ctx.obj['FLATTEN_ORDER'] = flatten_order
    ctx.obj['MAX_WORKERS'] = max_workers
    ctx.obj['CLOBBER'] = clobber


@convert_to_h5.group()
@click.option('--time_format', '-tf', default='%Y-%m-%d_%H_%M_%S',
              show_default=True,
              help='datetime timestamp format')
@click.option('--spinup_time', '-spt', default=None, type=INT,
              show_default=True,
              help='hours of spin up time')
@click.option('--lat_lon_path', '-ll', type=click.Path(exists=True),
              default=None, show_default=True,
              help=("Path to .nc file containing lat_lon arrays, required if "
                    "latitude and longitude are not in the WTK .nc files"))
@click.option('--version', default='v1.0.0', show_default=True,
              help="Version number, added as file attribute")
@click.pass_context
def wtk_to_h5(ctx, time_format, spinup_time, lat_lon_path, version):
    """
    Create WTK .h5 time-series file from WTK .nc files.
    """
    ctx.obj['TIME_FORMAT'] = time_format
    if spinup_time == 0:
        spinup_time = None

    ctx.obj['SPINUP_TIME'] = spinup_time
    ctx.obj['LAT_LON_PATH'] = lat_lon_path
    ctx.obj['VERSION'] = version


@wtk_to_h5.command()
@click.option('--wtk_root', '-wtk', type=click.Path(exists=True),
              required=True, help="Path to WTK root directory")
@click.option('--year', '-y', default=None, type=INT, show_default=True,
              help='Year to process, if None infer from .h5 file name')
@click.option('--dt', '-dt', default='h', show_default=True,
              help='time step for time_index')
@click.option('--merge', '-m', is_flag=True,
              help='Merge duplicate files at seam')
@click.option('--hub_height', '-h', type=INT, default=None, show_default=True,
              help="Hub height to process into a single file")
@click.pass_context
def year_to_h5(ctx, wtk_root, year, dt, merge, hub_height):
    """
    Create annual WTK .h5 time-series file from WTK .nc files
    """
    try:
        if hub_height is not None:
            h_path = '_{}m.h5'.format(hub_height)
            h5_path = ctx.obj['H5_PATH']
            if not h5_path.endswith(h_path):
                h5_path = h5_path.replace('.h5', h_path)

            HubHeighttoH5.run(h5_path, ctx.obj['META_PATH'], wtk_root,
                              year=year, dt=dt,
                              var_attr_path=ctx.obj['VAR_ATTR_PATH'],
                              process_dir=ctx.obj['PROCESS_DIR'],
                              flatten_order=ctx.obj['FLATTEN_ORDER'],
                              spinup_time=ctx.obj['SPINUP_TIME'],
                              time_format=ctx.obj['TIME_FORMAT'],
                              lat_lon_path=ctx.obj['LAT_LON_PATH'],
                              merge_months=merge,
                              version=ctx.obj['VERSION'],
                              max_workers=ctx.obj['MAX_WORKERS'],
                              clobber=ctx.obj['CLOBBER'])
        else:
            WTKtoH5.run(ctx.obj['H5_PATH'], ctx.obj['META_PATH'], wtk_root,
                        year=year, dt=dt,
                        var_attr_path=ctx.obj['VAR_ATTR_PATH'],
                        process_dir=ctx.obj['PROCESS_DIR'],
                        flatten_order=ctx.obj['FLATTEN_ORDER'],
                        spinup_time=ctx.obj['SPINUP_TIME'],
                        time_format=ctx.obj['TIME_FORMAT'],
                        lat_lon_path=ctx.obj['LAT_LON_PATH'],
                        merge_months=merge,
                        version=ctx.obj['VERSION'],
                        max_workers=ctx.obj['MAX_WORKERS'],
                        clobber=ctx.obj['CLOBBER'])
    except Exception:
        ctx.obj['LOGGER'].exception('Convetion of {} to {} failed!'
                                    .format(wtk_root, ctx.obj['H5_PATH']))
        raise


@wtk_to_h5.command()
@click.option('--nc_dir', '-nc', type=click.Path(exists=True), required=True,
              help="Path to directory containing WTK .nc files")
@click.option('--t_extent', '-te', default=None, nargs=2, type=STR,
              show_default=True,
              help='time extent (s, e) to process into .h5 file')
@click.option('--month', '-m', default=None, type=INT, show_default=True,
              help='Month to process in .h5 file')
@click.pass_context
def nc_to_h5(ctx, nc_dir, t_extent, month):
    """
    Create .h5 time-series file from WTK .nc files, time-series length can
    cover the extent of all files in 'nc_dir', the given 't_extent', or for the
    given 'month'
    """
    try:
        if not t_extent:
            t_extent = None

        NCtoH5.run(ctx.obj['H5_PATH'], ctx.obj['META_PATH'],
                   nc_dir, t_extent=t_extent, month=month,
                   var_attr_path=ctx.obj['VAR_ATTR_PATH'],
                   process_dir=ctx.obj['PROCESS_DIR'],
                   flatten_order=ctx.obj['FLATTEN_ORDER'],
                   version=ctx.obj['VERSION'],
                   spinup_time=ctx.obj['SPINUP_TIME'],
                   time_format=ctx.obj['TIME_FORMAT'],
                   lat_lon_path=ctx.obj['LAT_LON_PATH'],
                   max_workers=ctx.obj['MAX_WORKERS'],
                   clobber=ctx.obj['CLOBBER'])
    except Exception:
        ctx.obj['LOGGER'].exception('Convetion of {} to {} failed!'
                                    .format(nc_dir, ctx.obj['H5_PATH']))
        raise


@convert_to_h5.command()
@click.option('--era5_root', '-era5', type=click.Path(exists=True),
              required=True, help="Path to ERA5 root directory")
@click.option('--year', '-y', default=None, type=INT, show_default=True,
              help='Year to process, if None infer from .h5 file name')
@click.option('--time_format', '-tf', default='%Y_%m_%d',
              show_default=True,
              help='datetime timestamp format')
@click.pass_context
def era5_to_h5(ctx, era5_root, year, time_format):
    """
    Create annual ERA5 .h5 time-series file from ERA5 .nc files
    """
    try:
        ERA5toH5.run(ctx.obj['H5_PATH'], ctx.obj['META_PATH'], era5_root,
                     year=year,
                     var_attr_path=ctx.obj['VAR_ATTR_PATH'],
                     process_dir=ctx.obj['PROCESS_DIR'],
                     flatten_order=ctx.obj['FLATTEN_ORDER'],
                     time_format=time_format,
                     max_workers=ctx.obj['MAX_WORKERS'],
                     clobber=ctx.obj['CLOBBER'])
    except Exception:
        ctx.obj['LOGGER'].exception('Convetion of {} to {} failed!'
                                    .format(era5_root, ctx.obj['H5_PATH']))
        raise


@convert_to_h5.command()
@click.option('--hrrr_root', '-hrrr', type=click.Path(),
              default='s3://noaa-hrrr-bdp-pds/', show_default=True,
              required=True, help="Path to HRRR root directory")
@click.option('--year', '-y', default=None, type=INT, show_default=True,
              help='Year to process, if None infer from .h5 file name')
@click.option('--region', '-r', default='conus', show_default=True,
              type=click.Choice(['conus', 'alaska']),
              help=('HRRR model domain sub-directory within each daily '
                    'directory. Alaska files also need '
                    "--suffix '.wrfnatf02.ak.grib2'"))
@click.option('--suffix', '-sf', default='.wrfnatf02.grib2', show_default=True,
              help='HRRR file suffix to look for')
@click.option('--tmp_dir', '-tmp', default=None, show_default=True,
              help=('Temporarly directory root to save S3 files into, '
                    'required if hrrr_dir is a s3 path'))
@click.pass_context
def hrrr_to_h5(ctx, hrrr_root, year, region, suffix, tmp_dir):
    """
    Create annual HRRR .h5 time-series file from HRRR .GRIB files
    """
    try:
        HRRRtoH5.run(ctx.obj['H5_PATH'], ctx.obj['META_PATH'],
                     hrrr_root=hrrr_root,
                     region=region,
                     year=year,
                     var_attr_path=ctx.obj['VAR_ATTR_PATH'],
                     process_dir=ctx.obj['PROCESS_DIR'],
                     suffix=suffix,
                     tmp_dir=tmp_dir,
                     flatten_order=ctx.obj['FLATTEN_ORDER'],
                     max_workers=ctx.obj['MAX_WORKERS'],
                     clobber=ctx.obj['CLOBBER'])
    except Exception:
        ctx.obj['LOGGER'].exception('Convetion of {} to {} failed!'
                                    .format(hrrr_root, ctx.obj['H5_PATH']))
        raise


@main.group()
@click.option('--combined_h5', '-h5', type=click.Path(), required=True,
              help="Path to file for combined .h5")
@click.option('--chunks_to_process', '-cp', default=None, type=int,
              show_default=True,
              help='Number of chunks to process at a time')
@click.option('--process_dir', '-pd', default=None,
              type=click.Path(exists=True), show_default=True,
              help=('Temporary directory into which output files will '
                    'be processed before moving to final location'))
@click.pass_context
def combine(ctx, combined_h5, chunks_to_process, process_dir):
    """
    Combine two WTK domain .h5 files into a new .h5 file
    """
    ctx.obj['COMBINED_H5'] = combined_h5

    log_file = combined_h5.replace('.h5', '.log')
    logger = init_logger('wtk', log_file=log_file,
                         log_level=ctx.obj['LOG_LEVEL'])
    ctx.obj['LOGGER'] = logger

    ctx.obj['CHUNKS_TO_PROCESS'] = chunks_to_process
    ctx.obj['PROCESS_DIR'] = process_dir


@combine.command()
@click.option('--upper_h5', '-upper', type=click.Path(exists=True),
              required=True,
              help="Path to .h5 file for upper part of domain")
@click.option('--lower_h5', '-lower', type=click.Path(exists=True),
              required=True,
              help="Path to .h5 file for lower part of domain")
@click.option('--meta_paths', '-mp', default=None, nargs=2,
              type=click.Path(exists=True), show_default=True,
              help='Paths to .csv meta files for domains to be combined')
@click.option('--sources', '-s', default=None, nargs=2, type=STR,
              show_default=True,
              help='Sources of the upper and lower .h5 data')
@click.pass_context
def country(ctx, upper_h5, lower_h5, meta_paths, sources):
    """
    Combine upper and lower .h5 files into combine output .h5 file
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


@main.command()
@click.option('--wtk_h5', '-h5', required=True,
              type=click.Path(),
              help='Path to wtk .h5 file(s) to QA/QC')
@click.option('--out_dir', '-o', required=True, type=click.Path(),
              help='Directory to dump output file into')
@click.option('--datasets', '-dsets', default=None, type=STRLIST,
              show_default=True,
              help='Datasets to QA/QC')
@click.option('--max_workers', '-mw', type=INT, default=None,
              show_default=True,
              help=('Number of workers to use, if 1 run in serial, if None use'
                    ' all available cores'))
@click.option('--chunks_per_worker', '-cpw', default=5, type=int,
              show_default=True,
              help='Number of chunks to extract on each worker')
@click.pass_context
def qa_qc_h5(ctx, wtk_h5, out_dir, datasets, max_workers, chunks_per_worker):
    """
    QA/QC desired datasets in WTK .h5 file using given sites.
    If sites is None compute min/mean/max using all sites. Compute
    in parallel with given number of workers or in serial if max_workers=1.
    Save to out_fpath if desired.
    """
    logger = init_logger('wtk', log_level=ctx.obj['LOG_LEVEL'])
    try:
        create_dirs(out_dir)
        out_fpath = 'QA-QC_' + os.path.basename(wtk_h5)
        out_fpath = out_fpath.replace('.h5', '.csv').replace('*', '5min')
        out_fpath = os.path.join(out_dir, out_fpath)
        QAQC.run(wtk_h5, datasets=datasets, max_workers=max_workers,
                 chunks_per_worker=chunks_per_worker, out_fpath=out_fpath)
    except Exception:
        logger.exception('Running QA/QC on {} failed!'.format(wtk_h5))
        raise


if __name__ == '__main__':
    main(obj={})
