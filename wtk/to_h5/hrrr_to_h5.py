# -*- coding: utf-8 -*-
"""
Module to convert ERA5 .nc files to timeseries .h5 files
"""
from cloud_fs import FileSystem as FS
import h5py
import logging
import numpy as np
import os
import pandas as pd
import time
import json
from pathlib import Path
from functools import partial

from rex.rechunk_h5.chunk_size import TimeseriesChunkSize, ArrayChunkSize
from rex.utilities.loggers import log_mem
from rex.utilities.execution import SpawnProcessPool
from rex.utilities.utilities import parse_timestamp

from wtk.hrrr import HRRR
from wtk.to_h5.to_h5 import BaseToH5, DirToH5
from wtk.utilities import change_dtype, temp_K_to_C, convert_precip_units
from wtk.variable_attributes import HRRR_VARS


logger = logging.getLogger(__name__)
KNOWN_EMPTY_FILES = {
    # These files exist on S3 but don't actually contain data
    # They should be interpolated just like missing files
    "s3://noaa-hrrr-bdp-pds/hrrr.20160805/conus/hrrr.t10z.wrfnatf00.grib2",
    "s3://noaa-hrrr-bdp-pds/hrrr.20160805/conus/hrrr.t10z.wrfnatf01.grib2",
    "s3://noaa-hrrr-bdp-pds/hrrr.20160805/conus/hrrr.t10z.wrfnatf02.grib2",
    "s3://noaa-hrrr-bdp-pds/hrrr.20160805/conus/hrrr.t10z.wrfnatf03.grib2",
    "s3://noaa-hrrr-bdp-pds/hrrr.20160805/conus/hrrr.t12z.wrfnatf00.grib2",
    "s3://noaa-hrrr-bdp-pds/hrrr.20160805/conus/hrrr.t12z.wrfnatf01.grib2",
    "s3://noaa-hrrr-bdp-pds/hrrr.20160805/conus/hrrr.t12z.wrfnatf03.grib2",
    "s3://noaa-hrrr-bdp-pds/hrrr.20160805/conus/hrrr.t13z.wrfnatf04.grib2",
    "s3://noaa-hrrr-bdp-pds/hrrr.20160805/conus/hrrr.t14z.wrfnatf02.grib2",
    "s3://noaa-hrrr-bdp-pds/hrrr.20160805/conus/hrrr.t14z.wrfnatf03.grib2",
    "s3://noaa-hrrr-bdp-pds/hrrr.20160805/conus/hrrr.t14z.wrfnatf04.grib2",
    "s3://noaa-hrrr-bdp-pds/hrrr.20160805/conus/hrrr.t14z.wrfnatf05.grib2",
    "s3://noaa-hrrr-bdp-pds/hrrr.20160805/conus/hrrr.t14z.wrfnatf06.grib2",
}


class HRRRDir(DirToH5):
    """
    Class to processes of a single (day) ERA5 directory
    """

    def __init__(self, h5_path, hrrr_dir, var_attrs, meta_coords, mask, status,
                 source_files=None, fill_flag=None, suffix='.wrfnatf02.grib2',
                 tmp_dir=None, tmp_cleanup=True, flatten_order='F',
                 level_uv='hybrid', level_2m='heightAboveGround',
                 level_surf='surface', coords_atol=1e-3):
        """
        Parameters
        ----------
        h5_path : str
            h5 file to write into
        hrrr_dir : str
            HRRR .grib directory to process
        var_attrs : pandas.Series
            Series of variable attributes
        meta_coords : ndarray
            (n, 2) array of meta (lat, lon) coordinates
        mask: ndarray
            Boolean mask
        status : pandas.DateFrame
            Timeseries status
        source_files : list
            List of strings that are full source s3 hrrr filepaths for the
            input date. This is optional but becomes required when there are
            missing files in hrrr_dir.
        fill_flag : np.ndarray
            1D array with same length as source_files indicating whether a
            file was filled (1) or not (0). Can be None if source_files is not
            input and hrrr_dir is complete.
        suffix : str, optional
            HRRR file suffix to look for, by default '.wrfnatf02.grib2' which
            is native levels (nat) at forecast hour 02 (f02). The full
            filename will be something like hrrr.t08z.wrfnatf02.grib2 which
            means the model runtime was 08 hours with forecast hour f02 with
            native levels (nat). Note that f02 was recommended by NOAA and
            PNNL because f00 has artifacts from the data assimilation process.
        tmp_dir : str, optional
            Temporarly directory root to save S3 files into, required if
            hrrr_dir is a s3 path, by default None
        tmp_cleanup : bool
            Flag to cleanup source hrrr files in tmp_dir. Setting this to False
            is useful for debugging (tmp_cleanup=False saves the files in
            tmp_dir so you dont have to redownload them)
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'
        level_uv : str, default='hybrid'
            Name of level type in GRIB2 file that contains U/V data.
            If you are using equal pressure grib files, this should be
            'isobaricInhPa'.
        level_2m : str, default='heightAboveGround'
            Name of level type in GRIB2 file that 2m data.
        level_surf : str, default='surface'
            Name of level type in GRIB2 file that surface-level data.
        coords_atol : float, optional
            Absolute threshold for comparing meta lat, lons and .nc lat, lons,
            by default 1e-3
        """
        self._h5_path = h5_path
        self._hrrr_dir = hrrr_dir
        self._mask = mask
        self._tmp_cleanup = tmp_cleanup
        self._var_attrs = var_attrs
        self._status = status
        self._suffix = suffix
        self._source_files = source_files
        self._fill_flag = fill_flag

        if self._hrrr_dir.startswith('s3:') and tmp_dir is None:
            msg = "A 'tmp_dir' is needed to process files stored on S3!"
            logger.error(msg)
            raise ValueError(msg)

        if tmp_dir:
            # append the s3 path so the tmp dir is specific to the date stamp
            base_dir = self._hrrr_dir.lower().replace('s3:', '')
            self._tmp_dir = tmp_dir + '/' + base_dir
            if not os.path.exists(self._tmp_dir):
                os.makedirs(self._tmp_dir)
        else:
            self._tmp_dir = None

        if self._hrrr_dir.startswith('s3:'):
            msg = 'tmp_dir is needed to process files on S3!'
            assert tmp_dir, msg

        self._hrrr_files = self.copy_files()
        self._compute_var_kwargs = {"flatten_order": flatten_order,
                                    'level_uv': level_uv,
                                    'level_2m': level_2m,
                                    'level_surf': level_surf}
        self._check_meta_coords(meta_coords, coords_atol=coords_atol)

        logger.debug('\t - Processing {}'.format(self._hrrr_dir))

    def __enter__(self):
        """
        Enter method to allow use of with
        """
        return self

    def __exit__(self, type, value, traceback):
        """
        Closes dataset on exiting with
        """
        if self._tmp_dir is not None and self._tmp_cleanup:
            # do this manually, for some reason tempfile isnt working
            for fn in os.listdir(self._tmp_dir):
                os.remove(os.path.join(self._tmp_dir, fn))

    @property
    def source_files(self):
        """An ordered list of 24 dictionaries. Each dictionary contains
        source s3 hrrr filepaths for the input date as keys. The values
        are dictionaries containing a "weight" key and a "dest_fn" key
        that give the weight value and the destination filename for
        each source file for the current day. Missing source files are
        linearly interpolateed using the "weight" value from the
        dictionary.

        Returns
        -------
        list
        """

        if self._source_files is None:
            self._source_files = [{f: {"weight": 1,
                                       "dest_fn": os.path.basename(f)}}
                                  for f in FS(self._hrrr_dir, anon=True).ls()
                                  if f.endswith(self._suffix)]
        assert len(self._source_files) == 24
        return self._source_files

    @property
    def fill_flag(self):
        """1D array with same length as source_files indicating whether a file
        was filled (1) or not (0). Can be None if source_files is not input and
        hrrr_dir is complete.

        Returns
        -------
        np.ndarray
        """
        if self._fill_flag is None:
            self._fill_flag = np.zeros(len(self.source_files), dtype=np.uint8)
        assert len(self._source_files) == 24
        return self._fill_flag

    def copy_files(self):
        """
        Find HRRR .grib files in day_dir and copy to temp dir

        Returns
        -------
        local_files : list
            Ordered list of 24 lists. Each sub-list contains
            dictionaries containing a "weight" key that gives the weight
            value and a "dest_fn" key that gives the destination
            filename containing the hrrr file which has been transfered
            from s3 and is ready to be processed for the input date.
            Missing source files are linearly interpolateed using
            the "weight" value from the dictionary.
        fill_flag : ndarray
            Vector of fill_flag values to update
        """
        local_files = []
        for src in self.source_files:
            hour_files_info = []
            for src_fp, info in src.items():

                f_destination = os.path.join(self._tmp_dir, info["dest_fn"])
                fp_inf = info.copy()
                fp_inf["dest_fn"] = f_destination
                hour_files_info.append(fp_inf)

                if os.path.exists(f_destination):
                    logger.info('\t - Not transfering, exists: {}'
                                .format(f_destination))
                else:
                    logger.info('\t - Transfering from {} to: {}'
                                .format(src_fp, f_destination))
                    FS.copy(src_fp, f_destination, anon=True)

            local_files.append(hour_files_info)

        logger.debug("List of 24 local files:\n%r", local_files)
        assert len(local_files) == 24

        return local_files

    @property
    def transfer_slice(self):
        """Get the slice of hourly data from the 8760 being processed. For
        example, processing jan1 would return slice(0, 24).

        Returns
        -------
        slice
        """
        s = parse_timestamp(self._hrrr_dir, time_format='%Y%m%d')
        s = pd.to_datetime(s)
        e = s + pd.Timedelta('1d')
        file_times = pd.date_range(s, e, freq='h', inclusive='left')
        transfer_pos = np.where(np.isin(self._status.index, file_times))[0]
        return slice(transfer_pos[0], transfer_pos[-1] + 1)

    @staticmethod
    def extract_lat_lon(lat_lon_path, flatten_order='F', level_uv='hybrid',
                        level_2m='heightAboveGround', level_surf='surface'):
        """
        Extract, flatten, and combine lat lon coordinates

        Parameters
        ----------
        lat_lon_path : str
            Path to HRRR .grib file containing lat and lon arrays
        flatten_order : str
            flatten order kwarg, default = 'F' (column major), 'C' is row major
        level_uv : str, default='hybrid'
            Name of level type in GRIB2 file that contains U/V data.
            If you are using equal pressure grib files, this should be
            'isobaricInhPa'.
        level_2m : str, default='heightAboveGround'
            Name of level type in GRIB2 file that 2m data.
        level_surf : str, default='surface'
            Name of level type in GRIB2 file that surface-level data.

        Returns
        -------
        lat_lon : ndarray
            2d array of lat lon coordinates
        """
        # Extract lat, lon from .GRIB file
        kwargs = {'level_uv': level_uv, 'level_2m': level_2m,
                  'level_surf': level_surf}
        with HRRR(lat_lon_path, **kwargs) as f:
            lat, lon = f.get_lat_lon

        lat = lat.flatten(flatten_order)
        lon = lon.flatten(flatten_order)
        lat_lon = np.dstack((lat, lon))[0]

        return lat_lon

    def _check_meta_coords(self, meta_coords, coords_atol=1e-3):
        """
        Compare meta and wtk lat lons coordinates

        Parameters
        ----------
        meta_coords : ndarray
            (n, 2) coordinats from h5 meta data
        coords_atol : float, optional
            Absolute threshold for comparing meta lat, lons and .nc lat, lons,
            by default 1e-3
        """
        fo = self._compute_var_kwargs["flatten_order"]
        uv = self._compute_var_kwargs["level_uv"]
        m2 = self._compute_var_kwargs["level_2m"]
        surf = self._compute_var_kwargs["level_surf"]
        lat_lon = self.extract_lat_lon(self._hrrr_files[0][0]["dest_fn"],
                                       fo, uv, m2, surf)

        self.check_coords(meta_coords, lat_lon[self._mask], atol=coords_atol)

    @staticmethod
    def _compute_var(hrrr_file, var_attr, mask, flatten_order='F',
                     level_uv='hybrid', level_2m='heightAboveGround',
                     level_surf='surface'):
        """
        Compute variable from HRRR file

        Parameters
        ----------
        hrrr_file : list of dicts
            List that contains dictionaries with a "weight" key that
            gives the linear interpolation weight for this data and a
            "dest_fn" key that gives the destination filename containing
            the hrrr file which has been transfered from s3 and is ready
            to be processed.
        var_attr : pandas.Series
            Attributes for variable to compute: e.g. dtype, scale, heights,
            name
        mask: ndarray
            Boolean mask
        flatten_order : str, optional
            Order to flatten arrays too, by default 'F'
        level_uv : str, default='hybrid'
            Name of level type in GRIB2 file that contains U/V data.
            If you are using equal pressure grib files, this should be
            'isobaricInhPa'.
        level_2m : str, default='heightAboveGround'
            Name of level type in GRIB2 file that 2m data.
        level_surf : str, default='surface'
            Name of level type in GRIB2 file that surface-level data.

        Returns
        -------
        var_data : ndarray | dict
            computed variable data, if heights is None var_data is a vector,
            else a dict with vectors for each height
        """
        var_name = var_attr['source_name']
        ds_name = var_attr.name
        heights = var_attr['heights']
        scale = var_attr['scale']
        dtype = var_attr['dtype']
        fo = flatten_order

        var_data = None
        for file_info in hrrr_file:
            hrrr_file = file_info["dest_fn"]
            weight = file_info["weight"]
            extracted_data = _compute_var_single_file(hrrr_file=hrrr_file,
                                                      var_name=var_name,
                                                      ds_name=ds_name,
                                                      weight=weight,
                                                      mask=mask,
                                                      heights=heights,
                                                      flatten_order=fo,
                                                      level_uv=level_uv,
                                                      level_2m=level_2m,
                                                      level_surf=level_surf)

            var_data = _update_var_data_from_file(var_data, extracted_data)

        return _finalized_results(var_data, scale, dtype, ds_name)

    @staticmethod
    def _update_var_data(var_data, data):
        """
        Add new data to var_data. If data is a dict append each value to the
        associated key in var_data, else append to var_data

        Parameters
        ----------
        var_data : list | dict
            List of timestep values or dictionary of lists for each hub-height
        data : ndarray | dict
            Vector of variable data for a single time-step or dictionary
            of vectors at each hub-height

        Returns
        -------
        var_data : list | dict
            Updated var_data with data added
        """
        if isinstance(data, dict):
            for h, d in data.items():
                var_data[h].append(d)
        else:
            var_data.append(data)

        return var_data

    def _extract_var_data(self, var_attr, max_workers=None):
        """
        Extract timeseries variable data from ERA5 .nc files

        Parameters
        ----------
        var_attr : pandas.Series
            Attribures for variable to be transfered, includes:
            - HRRR variable name
            - heights to compute variable at
            - scale factor
            - dtype
        max_workers : int, optional
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial, by default None

        Returns
        -------
        var_data : ndarray | dict
            variable data in timeseries format or dictionary of time-series
            formatted data for each hub-height
        """
        if max_workers is None:
            max_workers = os.cpu_count()

        heights = var_attr['heights']
        if heights is not None:
            var_data = {h: [] for h in heights}
        else:
            var_data = []

        try:
            ts = time.time()
            if max_workers > 1:
                logger.debug('\t - Spinning up process pool for variable "{}"'
                             .format(var_attr.name))
                with SpawnProcessPool(max_workers=max_workers) as exe:
                    futures = [exe.submit(self._compute_var, hrrr_file,
                                          var_attr, self._mask,
                                          **self._compute_var_kwargs)
                               for hrrr_file in self._hrrr_files]

                    for i, future in enumerate(futures):
                        logger.debug('\t - Completed {} out of {} futures '
                                     'for "{}"'
                                     .format(i + 1, len(futures),
                                             var_attr.name))
                        data = future.result()
                        var_data = self._update_var_data(var_data, data)
            else:
                for hrrr_file in self._hrrr_files:
                    data = self._compute_var(hrrr_file, var_attr, self._mask,
                                             **self._compute_var_kwargs)
                    var_data = self._update_var_data(var_data, data)

            tt = (time.time() - ts) / 60
            logger.info('\t - Data for {} extracted in {:.4f} minutes'
                        .format(var_attr.name, tt))

            return var_data
        except Exception:
            logger.exception('Error extracting nc data for {}'
                             .format(var_attr.name))
            raise

    def _upload_var(self, var_name, var_data):
        """
        Upload variable data to h5 file

        Parameters
        ----------
        var_name : str
            Variable to upload data for
        var_data : ndarray
            Variable data to upload
        """
        transfer_size = self.transfer_slice.stop - self.transfer_slice.start
        if len(var_data) != transfer_size:
            msg = ('{} data length {} does not match number of timesteps to be'
                   ' transfered {}!'.format(var_name, len(var_data),
                                            transfer_size))
            logger.error(msg)
            raise RuntimeError(msg)

        with h5py.File(self._h5_path, 'a') as f:
            f[var_name][self.transfer_slice] = var_data

    def _transfer_var(self, var_attr, max_workers=None):
        """
        Transfer timesteps in HRRR files with to .h5 file

        Parameters
        ----------
        var_attr : pandas.Series
            Attribures for variable to be transfered, includes:
            - HRRR variable name
            - heights to compute variable at
            - scale factor
            - dtype
        max_workers : int, optional
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial, by default None
        """
        var_name = var_attr.name
        var_data = self._extract_var_data(var_attr, max_workers=max_workers)

        heights = var_attr['heights']
        if heights is None:
            self._upload_var(var_name, np.vstack(var_data))
        else:
            var_name = var_name.rstrip('_')
            for h in heights:
                h_name = "{}_{}m".format(var_name, h)
                self._upload_var(h_name, np.vstack(var_data[h]))

    def transfer(self, max_workers=None):
        """
        Transfer data for all variables to .h5 file

        Parameters
        ----------
        max_workers : int, optional
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial, by default None
        """
        for var_name, var_attr in self._var_attrs.iterrows():
            ts = time.time()
            logger.debug("\t - Transfering {} data to {}"
                         .format(var_name, self._h5_path))
            self._transfer_var(var_attr, max_workers=max_workers)
            tt = (time.time() - ts) / 60
            logger.debug('\t- {} processed in {:.4f} minutes'
                         .format(var_name, tt))
            log_mem(logger)

        with h5py.File(self._h5_path, 'a') as f:
            logger.debug('\t- fill_flag updated')
            f['fill_flag'][self.transfer_slice] = self.fill_flag

        locs = self._status.index[self.transfer_slice]
        self._status.loc[locs, 'filled'] = True

    @classmethod
    def run(cls, h5_path, hrrr_dir, var_attrs, meta_coords, mask, status,
            source_files=None, fill_flag=None, suffix='.wrfnatf02.grib2',
            tmp_dir=None, tmp_cleanup=True, flatten_order='F',
            level_uv='hybrid', level_2m='heightAboveGround',
            level_surf='surface', coords_atol=1e-3, max_workers=None,
            **kwargs):
        """
        Process .nc files in ERA5 directory and add to .h5

        Parameters
        ----------
        h5_path : str
            h5 file to write into
        hrrr_dir : str
            HRRR day directory with .GRIB files to process
        var_attrs : pandas.Series
            Series of variable attributes
        meta_coords : ndarray
            (n, 2) array of meta (lat, lon) coordinates
        mask: ndarray
            Boolean mask
        status : pandas.DateFrame
            Timeseries status
        source_files : list
            List of strings that are full source s3 hrrr filepaths for the
            input date. This is optional but becomes required when there are
            missing files in hrrr_dir.
        fill_flag : np.ndarray
            1D array with same length as source_files indicating whether a
            file was filled (1) or not (0). Can be None if source_files is not
            input and hrrr_dir is complete.
        suffix : str, optional
            HRRR file suffix to look for, by default '.wrfnatf02.grib2' which
            is native levels (nat) at forecast hour 02 (f02). The full
            filename will be something like hrrr.t08z.wrfnatf02.grib2 which
            means the model runtime was 08 hours with forecast hour f02 with
            native levels (nat). Note that f02 was recommended by NOAA and
            PNNL because f00 has artifacts from the data assimilation process.
        tmp_dir : str, optional
            Temporarly directory root to save S3 files into, required if
            hrrr_dir is a s3 path, by default None
        tmp_cleanup : bool
            Flag to cleanup source hrrr files in tmp_dir. Setting this to False
            is useful for debugging (tmp_cleanup=False saves the files in
            tmp_dir so you dont have to redownload them)
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'
        level_uv : str, default='hybrid'
            Name of level type in GRIB2 file that contains U/V data.
            If you are using equal pressure grib files, this should be
            'isobaricInhPa'.
        level_2m : str, default='heightAboveGround'
            Name of level type in GRIB2 file that 2m data.
        level_surf : str, default='surface'
            Name of level type in GRIB2 file that surface-level data.
        coords_atol : float, optional
            Absolute threshold for comparing meta lat, lons and .nc lat, lons,
            by default 1e-3
        max_workers : int, optional
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial, by default None
        **kwargs
            Any other keyword-argument pairs needed to initalize class
            instance.

        Returns
        -------
        status : pandas.DataFrame
            Updated Timeseries status dataframe
        """
        kwargs = {'source_files': source_files,
                  'fill_flag': fill_flag,
                  'suffix': suffix,
                  'tmp_dir': tmp_dir,
                  'tmp_cleanup': tmp_cleanup,
                  'flatten_order': flatten_order,
                  'coords_atol': coords_atol,
                  'level_uv': level_uv,
                  'level_2m': level_2m,
                  'level_surf': level_surf,
                  **kwargs}
        with cls(h5_path, hrrr_dir, var_attrs, meta_coords, mask, status,
                 **kwargs) as day_to_h5:
            day_to_h5.transfer(max_workers=max_workers)
            status = day_to_h5._status

        return status


class HRRRtoH5(BaseToH5):
    """
    Class to handle the extraction of HRRR data into time-series .h5 format
    for a single year
    """
    DEFAULT_ATTRS = HRRR_VARS
    DEFAULT_GENERATOR = "GRIB"

    def __init__(self, h5_path, meta_path, year=None, var_attr_path=None,
                 process_dir=None, hrrr_root='s3://noaa-hrrr-bdp-pds/',
                 region='conus', suffix='.wrfnatf02.grib2',
                 flatten_order='F', level_uv='hybrid',
                 level_2m='heightAboveGround', level_surf='surface'):
        """
        Parameters
        ----------
        h5_path : str
            Path to .h5 file
        meta_path : str
            Path to HRRR meta data/mask
        year : int, optional
            Year to process, needed if the year cannot be parsed from the h5
            file path, by default None
        var_attr_path : str, optional
            Path to json file with variable attribute data:
            (name, dtype, scale factor, units)
            This file defines which variables to transfer to .h5 file.
            If none use default attributes in ERA5.variable_attributes,
            by default None
        process_dir : str, optional
            Temporary directory to process .h5 file into before moving to
            h5_path, by default None
        hrrr_root : str
            Path to HRRR root directory containing daily sub-directories
        region : str, optional
            HRRR model domain sub-directory to read from within each daily
            directory (``hrrr.YYYYMMDD/<region>/``). ``'conus'`` for the
            3-km CONUS domain (default) or ``'alaska'`` for the 3-km Alaska
            domain. Alaska files carry an extra ``.ak`` tag in the suffix,
            e.g. ``suffix='.wrfnatf02.ak.grib2'``, by default 'conus'
        suffix : str, optional
            HRRR file suffix to look for, by default '.wrfnatf02.grib2' which
            is native levels (nat) at forecast hour 02 (f02). The full
            filename will be something like hrrr.t08z.wrfnatf02.grib2 which
            means the model runtime was 08 hours with forecast hour f02 with
            native levels (nat). Note that f02 was recommended by NOAA and
            PNNL because f00 has artifacts from the data assimilation process.
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'
        level_uv : str, default='hybrid'
            Name of level type in GRIB2 file that contains U/V data.
            If you are using equal pressure grib files, this should be
            'isobaricInhPa'.
        level_2m : str, default='heightAboveGround'
            Name of level type in GRIB2 file that 2m data.
        level_surf : str, default='surface'
            Name of level type in GRIB2 file that surface-level data.
        """
        super().__init__(h5_path, meta_path,
                         year=year, dt='h',
                         var_attr_path=var_attr_path,
                         process_dir=process_dir,
                         flatten_order=flatten_order)

        self._hrrr_root = hrrr_root
        self._region = region
        self._suffix = suffix
        self._level_uv = level_uv
        self._level_2m = level_2m
        self._level_surf = level_surf

        self._foffset = (self._suffix.replace('.wrfnatf', '')
                                     .replace('.wrfprsf', '')
                                     .replace('.ak', ''))
        self._foffset = int(self._foffset.replace('.grib2', ''))

        if 'source' in self.status and 'fill_flag' in self.status:
            self._file_map = self._status.copy()
        else:
            self._file_map = self.parse_file_map()
            self._status['source'] = self._file_map['source']
            self._status['fill_flag'] = self._file_map['fill_flag']
            self.status = self._status  # write to disk

    def parse_file_map(self):
        """Parse a timestep-to-source-file mapping  from the HRRR root dir.

        Returns
        -------
        file_map : pd.DataFrame
            DataFrame with hourly time index and 'source' column with full s3
            filepath to source file and 'fill_flag' column with missing (1)
            file indication. Hours with missing files will be gap filled from
            nearest.
        """

        file_map = pd.DataFrame(index=self._time_index)
        logger.info('Parsing file map for {}'.format(self._year))

        target = self._time_index - pd.Timedelta(hours=self._foffset)
        file_map['hrrr_ti'] = target
        file_map['source'] = np.nan

        for target_timestamp, row in file_map.iterrows():
            for forecast_offset in range(5):  # f02 - f06
                source = self._determine_source_file(row['hrrr_ti'],
                                                     forecast_offset)
                if source:
                    logger.debug('Found file for timestamp {}: {}'
                                 .format(row['hrrr_ti'], source))
                    file_map.at[target_timestamp, 'source'] = source
                    break

            else:
                logger.debug('Could not find target file for timestamp {}'
                             .format(row['hrrr_ti']))

        if pd.isna(file_map['source']).all():
            msg = (f'Could not find any files in {self._hrrr_root} with '
                   f'suffix {self._suffix}')
            logger.error(msg)
            raise FileNotFoundError(msg)

        file_map['fill_flag'] = pd.isna(file_map['source']).astype(np.uint8)
        file_map['source'] = _linear_interp_weights_for_source_files(file_map)

        logger.info('Finished parsing file map. {} out of {} files were '
                    'missing and will be filled via nearest neighbor.'
                    .format(file_map['fill_flag'].sum(), len(file_map)))

        return file_map

    def _determine_source_file(self, hrrr_ti, offset):
        """Detemine the source file path to pull for a time step"""
        time_index = hrrr_ti - pd.Timedelta(hours=offset)
        hr_year = str(time_index.year)
        hr_month = str(time_index.month).zfill(2)
        hr_day = str(time_index.day).zfill(2)
        hr_hour = str(time_index.hour).zfill(2)

        hr_dir = f'hrrr.{hr_year}{hr_month}{hr_day}/{self._region}/'
        hr_dir = os.path.join(self._hrrr_root, hr_dir)

        old_forecast_tag = f"{self._foffset}".zfill(2)
        new_forecast_tag = f"{self._foffset + offset}".zfill(2)
        new_suffix = self._suffix.replace(f"f{old_forecast_tag}",
                                          f"f{new_forecast_tag}")
        hr_fn = f'hrrr.t{hr_hour}z{new_suffix}'
        hr_fp = os.path.join(hr_dir, hr_fn)

        if hr_fp in KNOWN_EMPTY_FILES:
            return None

        if FS(hr_fp, anon=True).isfile():
            return hr_fp

        return None

    @classmethod
    def _init_var(cls, h5_file, var, shape, var_attrs):
        """
        Initialize variable dataset in h5_file

        Parameters
        ----------
        h5_file : h5py.File
            Open h5py File instance, must be writable
        var : str
            Name of variable/dataset
        shape : tuple
            Variable/dataset shape
        var_attrs : pandas.Series
            Variable attributes, dtype, scale, units, etc.
        """
        fill_value = cls._get_fillvalue(var_attrs['dtype'])
        if 'chunks' in var_attrs:
            chunks = var_attrs['chunks']
        else:
            chunks = TimeseriesChunkSize.compute(shape, var_attrs['dtype'])

        logger.debug("Creating %s dataset...", var)
        var_set = h5_file.create_dataset(var, shape=shape,
                                         dtype=var_attrs['dtype'],
                                         fillvalue=fill_value,
                                         chunks=chunks)

        var_set.attrs['scale_factor'] = var_attrs['scale']
        var_set.attrs['units'] = var_attrs['units']
        var_set.attrs['fill_value'] = fill_value
        logger.info('- {} initialized'.format(var))
        logger.debug('\t- shape = {}, dtype={}, chunks={}'
                     .format(var_set.shape, var_set.dtype, chunks))

    def is_day_complete(self, date):
        """Check the status whether the date has been successfully completed
        yet.

        Parameters
        ----------
        date : str
            HRRR datestamp in format YYYYMMDD

        Returns
        -------
        complete : bool
            Whether or not the day has been processed based on the status file
        """
        complete = False
        year = int(date[0:4])
        month = int(date[4:6])
        day = int(date[6:])
        mask = ((self.status.index.year == year)
                & (self.status.index.month == month)
                & (self.status.index.day == day))

        if self.status.loc[mask, 'filled'].all():
            complete = True

        return complete

    # pylint: disable=line-too-long
    def get_file_list(self, date):
        """Get an ordered list of source s3 filepaths for a given date.

        Parameters
        ----------
        date : str
            HRRR datestamp in format YYYYMMDD

        Returns
        -------
        files : list
            List of dictionaries. Each dictionary contains source s3
            hrrr filepaths for the input date as keys. The values are
            dictionaries containing a "weight" key and a "dest_fn" key
            that give the weight value and the destination filename for
            each source file. For example, the first dictionary for
            Jan 1, 2015 (i.e. the first hour), might look something
            like:

                {
                "s3://noaa-hrrr-bdp-pds/hrrr.20150101/conus/hrrr.t00z.wrfnatf02.grib2":
                    {"weight": 1, "dest_fn": "hrrr.t00z.wrfnatf02.0.grib2"}
                }

        fill_flag : np.ndarray
            1D array with same length as source_files indicating whether a
            file was filled (1) or not (0). Can be None if source_files is not
            input and hrrr_dir is complete.
        """
        year = int(date[0:4])
        month = int(date[4:6])
        day = int(date[6:])
        mask = ((self._file_map.index.year == year)
                & (self._file_map.index.month == month)
                & (self._file_map.index.day == day))
        files = [json.loads(src)
                 for src in self._file_map.loc[mask, 'source'].values]
        fill_flag = self._file_map.loc[mask, 'fill_flag'].values
        return files, fill_flag

    @property
    def days(self):
        """Get an ordered list of day strings in the HRRR format YYYYMMDD

        Returns
        -------
        list
        """
        unique_dates = np.unique(self._time_index.date)
        return [d.strftime('%Y%m%d') for d in unique_dates]

    @property
    def day_dirs(self):
        """Get an ordered list of daily HRRR directories for this year of
        processing

        Returns
        -------
        list
        """
        dirs = []
        for day in self.days:
            day_dir = 'hrrr.{}/{}'.format(day, self._region)
            day_dir = os.path.join(self._hrrr_root, day_dir)
            dirs.append(day_dir)
        return dirs

    def create_h5(self, version=None, clobber=False):
        """
        Initialize .h5 file

        Parameters
        ----------
        version : str, optional
            Global version attribute, by default None
        """
        if os.path.exists(self._h5_path):
            if not clobber:
                msg = ('Going to use pre existing file: {}'
                       .format(self._h5_path))
                logger.info(msg)
                return
            else:
                self._clobber(self._h5_path)

        with h5py.File(self._h5_path, 'w-') as h5_file:
            logger.info('- Creating {}:'.format(self._h5_path))
            if version:
                h5_file.attrs['version'] = version

            self.create_h5_ti(h5_file)
            self.create_h5_meta(h5_file)
            self.create_h5_coords(h5_file)

            fill_flag = np.zeros(len(self.time_index), dtype='uint8')
            chunks = ArrayChunkSize.compute(fill_flag)
            h5_file.create_dataset('fill_flag',
                                   shape=fill_flag.shape,
                                   dtype=fill_flag.dtype,
                                   chunks=chunks,
                                   data=fill_flag)
            logger.info('- fill_flag created')
            logger.debug('\t- shape = {}, dtype={}, chunks={}'
                         .format(fill_flag.shape, fill_flag.dtype, chunks))

            for var, var_attrs in self._var_attrs.iterrows():
                heights = var_attrs['heights']
                if heights is None:
                    self._init_var(h5_file, var, self.var_shape, var_attrs)
                else:
                    var_name = var.rstrip('_')
                    for h in heights:
                        h_name = "{}_{}m".format(var_name, h)
                        self._init_var(h5_file, h_name, self.var_shape,
                                       var_attrs)

    def process_dir(self, hrrr_dir, source_files, fill_flag,
                    suffix='.wrfnatf02.grib2', tmp_dir=None,
                    coords_atol=1e-3, max_workers=None):
        """
        Extract HRRR .grib2 files from directory and load into .h5 file

        Parameters
        ----------
        hrrr_dir : str
            Path to .grib directory to process
        source_files : list
            List of ordered strings that are source filepaths.
        fill_flag : np.ndarray
            1D array with same length as source_files indicating whether a
            file was filled (1) or not (0). Can be None if source_files is not
            input and hrrr_dir is complete.
        suffix : str, optional
            HRRR file suffix to look for, by default '.wrfnatf02.grib2' which
            is native levels (nat) at forecast hour 02 (f02). The full
            filename will be something like hrrr.t08z.wrfnatf02.grib2 which
            means the model runtime was 08 hours with forecast hour f02 with
            native levels (nat). Note that f02 was recommended by NOAA and
            PNNL because f00 has artifacts from the data assimilation process.
        tmp_dir : str, optional
            Temporarly directory root to save S3 files into, required if
            hrrr_dir is a s3 path, by default None
        coords_atol : float, optional
            Absolute threshold for comparing meta lat, lons and .nc lat, lons,
            by default 1e-3
        max_workers : int, optional
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial, by default None
        """
        logger.info('- Processing {}'.format(hrrr_dir))
        ts = time.time()

        status = HRRRDir.run(self._h5_path, hrrr_dir, self._var_attrs,
                             self.coordinates, self.mask, self.status,
                             source_files=source_files,
                             fill_flag=fill_flag,
                             suffix=suffix,
                             tmp_dir=tmp_dir,
                             flatten_order=self._flatten_order,
                             level_uv=self._level_uv,
                             level_2m=self._level_2m,
                             level_surf=self._level_surf,
                             coords_atol=coords_atol,
                             max_workers=max_workers)

        tt = (time.time() - ts) / 3600
        logger.info('- {}, processed in {:.4f} hours'.format(hrrr_dir, tt))
        self.status = status  # this also writes the status to disk

    def to_h5(self, tmp_dir=None, coords_atol=1e-3, max_workers=None,
              clobber=False):
        """
        Process ERA5 .nc files into annual .h5

        Parameters
        ----------
        tmp_dir : str, optional
            Temporarly directory root to save S3 files into, required if
            hrrr_dir is a s3 path, by default None
        coords_atol : float, optional
            Absolute threshold for comparing meta lat, lons and .nc lat, lons,
            by default 1e-3
        max_workers : int, optional
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial, by default None
        clobber : bool, optional
            Delete .h5 file if it exists and re-create, by default False
        """
        self.create_h5(version=None, clobber=clobber)
        # pylint: disable=no-member
        for date, day_dir in zip(self.days, self.day_dirs):
            if self.is_day_complete(date):
                logger.info('\t - Skipping, status file says we already '
                            'processed this: {}'.format(day_dir))
            else:
                try:
                    flist, fill_flag = self.get_file_list(date)
                    self.process_dir(day_dir, flist, fill_flag,
                                     suffix=self._suffix,
                                     tmp_dir=tmp_dir,
                                     coords_atol=coords_atol,
                                     max_workers=max_workers)
                except Exception as e:
                    msg = '- Error processing {}'.format(day_dir)
                    logger.exception(msg)
                    raise RuntimeError(msg) from e

        self._clean_up()

    @classmethod
    def run(cls, h5_path, meta_path, year=None, var_attr_path=None,
            process_dir=None, hrrr_root='s3://noaa-hrrr-bdp-pds/',
            region='conus', flatten_order='F', level_uv='hybrid',
            level_2m='heightAboveGround', level_surf='surface',
            suffix='.wrfnatf02.grib2', tmp_dir=None, coords_atol=1e-3,
            max_workers=None, clobber=False, **kwargs):
        """
        Create annual HRRR .h5 file

        Parameters
        ----------
        h5_path : str
            Path to .h5 file
        meta_path : str
            Path to HRRR meta data/mask
        year : int, optional
            Year to process, needed if the year cannot be parsed from the h5
            file path, by default None
        var_attr_path : str, optional
            Path to json file with variable attribute data:
            (name, dtype, scale factor, units)
            This file defines which variables to transfer to .h5 file.
            If none use default attributes in ERA5.variable_attributes,
            by default None
        process_dir : str, optional
            Temporary directory to process .h5 file into before moving to
            h5_path, by default None
        hrrr_root : str
            Path to HRRR root directory containing daily sub-directories
        region : str, optional
            HRRR model domain sub-directory to read from within each daily
            directory (``hrrr.YYYYMMDD/<region>/``). ``'conus'`` for the
            3-km CONUS domain (default) or ``'alaska'`` for the 3-km Alaska
            domain. Alaska files carry an extra ``.ak`` tag in the suffix,
            e.g. ``suffix='.wrfnatf02.ak.grib2'``, by default 'conus'
        flatten_order : str, optional
            flatten order kwarg, default = 'F' (column major), 'C' is row
            major, by default 'F'
        level_uv : str, default='hybrid'
            Name of level type in GRIB2 file that contains U/V data.
            If you are using equal pressure grib files, this should be
            'isobaricInhPa'.
        level_2m : str, default='heightAboveGround'
            Name of level type in GRIB2 file that 2m data.
        level_surf : str, default='surface'
            Name of level type in GRIB2 file that surface-level data.
        suffix : str, optional
            HRRR file suffix to look for, by default '.wrfnatf02.grib2' which
            is native levels (nat) at forecast hour 02 (f02). The full
            filename will be something like hrrr.t08z.wrfnatf02.grib2 which
            means the model runtime was 08 hours with forecast hour f02 with
            native levels (nat). Note that f02 was recommended by NOAA and
            PNNL because f00 has artifacts from the data assimilation process.
        tmp_dir : str, optional
            Temporarly directory root to save S3 files into, required if
            hrrr_dir is a s3 path, by default None
        coords_atol : float, optional
            Absolute threshold for comparing meta lat, lons and .nc lat, lons,
            by default 1e-3
        max_workers : int, optional
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial, by default None
        clobber : bool, optional
            Delete .h5 file if it exists and re-create, by default False
        **kwargs
            Other keyword-value argument pairs to intialize class
            instance.
        """
        logger.info('Processing {} to {}:'
                    .format(hrrr_root, h5_path))
        yeartoH5 = cls(h5_path, meta_path, year=year,
                       var_attr_path=var_attr_path, process_dir=process_dir,
                       flatten_order=flatten_order, level_uv=level_uv,
                       level_2m=level_2m, level_surf=level_surf,
                       hrrr_root=hrrr_root, region=region, suffix=suffix,
                       **kwargs)

        ts = time.time()
        yeartoH5.to_h5(tmp_dir=tmp_dir,
                       coords_atol=coords_atol, max_workers=max_workers,
                       clobber=clobber)
        tt = (time.time() - ts) / 3600
        logger.info('- {} processed in {:.4f} hours'.format(h5_path, tt))


def _desitnation_fn(fp, hour_index):
    """Compute unique file name to store s3 hrrr file locally."""
    fp = Path(fp)
    return f"{fp.stem}.{hour_index}{fp.suffix}"


def _weighted_source_files(row, source_files):
    """Assign linear interpolation weights to source files. """

    src_fs = source_files[row["start_hour"]]
    src_fe = source_files[row["end_hour"]]

    if row["start_hour"] == row["end_hour"]:
        return {src_fs: {"weight": 1,
                         "dest_fn": _desitnation_fn(src_fs, row["hour"])}}

    weight = ((row["end_hour"] - row["hour"])
              / (row["end_hour"] - row["start_hour"]))
    return {src_fs: {"weight": weight,
                     "dest_fn": _desitnation_fn(src_fs, row["hour"])},
            src_fe: {"weight": 1 - weight,
                     "dest_fn": _desitnation_fn(src_fe, row["hour"])}}


def _weighted_source_files_as_str(row, source_files):
    """Assign linear interpolation weights to source files; return as str. """
    out = _weighted_source_files(row, source_files)
    return json.dumps(out)


def _linear_interp_weights_for_source_files(file_map):
    """Find missing files and compute linear interpolation weight for them. """
    file_map = file_map.copy()
    file_map["hour"] = np.arange(len(file_map))
    temp = file_map["hour"].astype(float)
    temp[pd.isna(file_map['source'])] = np.nan

    file_map["start_hour"] = temp.ffill().bfill().astype(int)
    file_map["end_hour"] = temp.bfill().ffill().astype(int)
    weight_func = partial(_weighted_source_files_as_str,
                          source_files=file_map["source"].values)
    return file_map.apply(weight_func, axis=1)


def _compute_var_single_file(hrrr_file, var_name, ds_name, weight, mask,
                             heights=None, flatten_order='F',
                             level_uv='hybrid', level_2m='heightAboveGround',
                             level_surf='surface'):
    """
    Compute variable from HRRR file

    Parameters
    ----------
    hrrr_file : str
        Path to HRRR .GRIB file to compute variables for
    var_name : str
        Name of variable being extracted (as given in the HRRR file).
    ds_name : str
        Name of dataset being saved to H5. Only used to determine if
        wind speed/direction are being extracted.
    weight : float
        Weight value (0-1) to apply to this data. This is useful for
        missing time steps that are linearly interpolated.
    mask: ndarray
        Boolean mask
    heights : iterable of int
        Iterable of heights to extrapolate the data to. Useful for
        extracting wind speed and directions at different hub-heights,
        for example.
    flatten_order : str, optional
        Order to flatten arrays too, by default 'F'
    level_uv : str, default='hybrid'
        Name of level type in GRIB2 file that contains U/V data.
        If you are using equal pressure grib files, this should be
        'isobaricInhPa'.
    level_2m : str, default='heightAboveGround'
        Name of level type in GRIB2 file that 2m data.
    level_surf : str, default='surface'
        Name of level type in GRIB2 file that surface-level data.

    Returns
    -------
    var_data : ndarray | dict
        computed variable data, if heights is None var_data is a vector,
        else a dict with vectors for each height
    """
    kwargs = {'level_uv': level_uv, 'level_2m': level_2m,
              'level_surf': level_surf}
    with HRRR(hrrr_file, **kwargs) as f:
        if heights is not None:
            if 'wind' in ds_name:
                wspd, wdir = f.calc_wspd_dir(heights)
                var_data = wspd if ds_name.startswith('windspeed') else wdir
            else:
                var_data = f.interp_var(var_name, heights)

            var_data = {h: l.flatten(order=flatten_order)[mask] * weight
                        for h, l in zip(heights, var_data)}
        else:
            var_data = f[var_name].flatten(order=flatten_order)[mask] * weight

    return var_data


def _update_var_data_from_file(var_data, file_data):
    """Update var_data by adding results obtained from file. """
    if var_data is None:
        return file_data

    if isinstance(file_data, dict):
        for h, d in file_data.items():
            var_data[h] += d
    else:
        var_data += file_data
    return var_data


def _finalized_results(results, scale, dtype, ds_name):
    """Finalize var_data results by scaling them and changing dtype. """
    if isinstance(results, dict):
        for h, d in results.items():
            results[h] = _finalize_result_array(d, scale, dtype, ds_name)
    else:
        results = _finalize_result_array(results, scale, dtype, ds_name)
    return results


def _finalize_result_array(results, scale, dtype, ds_name):
    """Convert units, apply scale, and chage result array dtype."""
    if 'temperature' in ds_name:
        results = temp_K_to_C(results)
    if 'precipitation' in ds_name:
        results = convert_precip_units(results)
    results *= scale
    return change_dtype(results, dtype)
