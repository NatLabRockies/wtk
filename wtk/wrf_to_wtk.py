# -*- coding: utf-8 -*-
"""
Module to convert WRF to WTK like NetCDF files
"""
from collections import OrderedDict
import copy
from datetime import datetime
import gc
import logging
import netCDF4 as nc
import numpy as np
import os
import pandas as pd
import shutil
import time

from rex.utilities.execution import SpawnProcessPool
from rex.utilities.loggers import get_handler, create_dirs
from rex.utilities.utilities import filename_timestamp

from wtk.wrf import (WRF, Pressure, Temperature, WindSpeedDir,
                     VirticalWindSpeed, PotentialTemperature,
                     VirtualPotentialTemperature, TKE, QVAPOR)
from wtk.variable_attributes import (compute_scale_offset, load_wtk_attrs,
                                     generate_wtk_attrs)
from wtk.utilities import (get_dir_name, get_wrf_files, get_wtk_files,
                           get_new_files, get_file_dirs, get_file_times)

logger = logging.getLogger(__name__)

META_ATTRS = {'times': {'name': 'times',
                        'dimensions': ['time', 'datelength'],
                        'dtype': 'S1',
                        'long_name': 'Date-Time stamp',
                        'units': 'none',
                        'range_after_scale_and_offset': None},
              'lat': {'name': 'latitude',
                      'dimensions': ['time', 'south_north', 'west_east'],
                      'dtype': 'float32',
                      'long_name': 'LATITUDE, SOUTH IS NEGATIVE',
                      'units': 'degree_north',
                      'range_after_scale_and_offset': None},
              'lon': {'name': 'longitude',
                      'dimensions': ['time', 'south_north', 'west_east'],
                      'dtype': 'float32',
                      'long_name': 'LONGITUDE, WEST IS NEGATIVE',
                      'units': 'degree_east',
                      'range_after_scale_and_offset': None}}

META_ATTRS = generate_wtk_attrs(META_ATTRS)


class WRFtoWTK:
    """
    Class method to convert WRF .nc to WTK like .nc
    """
    def __init__(self, wrf_file, out_dir, timestep=None, var_attrs_path=None,
                 log=True, time_format='%Y-%m-%d_%H_%M_%S', process_dir=None,
                 lat_lon=None):
        """
        Parameters
        ----------
        wrf_file : str
            WRF .nc file to process
        out_dir : str
            Path to output directory to save WTK .nc file
        timestep : str
            Specific timestep to process if WRF file contains more than one
        var_attrs_path : str
            Path to WTK variable attribute path, if None use defaults
        log : bool
            Flag as to whether a log file should be saved during processing
        time_format : str
            Format of datetime stamp to use in filename
        process_dir : str
            Path to directory to temporarily process file into
        lat_lon : str | ndarray
            If string, path to .nc file with lat and lon arrays
            Else list or ndarray of lat and lon arrays
        """
        self._wrf_file = wrf_file
        self._timestep = timestep
        self._wrf_nc = WRF(self._wrf_file, timestep=self._timestep)

        self._time_format = time_format
        self._file_name = self.get_filename() + '.nc'
        if process_dir is not None:
            self._final_path = os.path.join(out_dir, self._file_name)
            self._out_path = os.path.join(process_dir, self._file_name)
        else:
            self._final_path = None
            self._out_path = os.path.join(out_dir, self._file_name)
        # pylint: disable=no-member
        self._out_nc = nc.Dataset(self._out_path, "w", format='NETCDF4',
                                  clobber=True)

        self.logger = logging.getLogger(self.__class__.__name__)
        self.logger.setLevel(logging.INFO)
        if log:
            logging.captureWarnings(True)
            log_file = os.path.join(out_dir,
                                    self._file_name.replace('.nc', '.log'))
            self.fileHandler = get_handler(log_file=log_file)
            self.logger.addHandler(self.fileHandler)
        else:
            self.fileHandler = None

        self._var_attrs = load_wtk_attrs(json_path=var_attrs_path)
        self._h = None
        self._lat_lon = lat_lon

    def __enter__(self):
        """
        Enter method to allow use of with
        """
        return self

    def __exit__(self, type, value, traceback):
        """
        Remove logger handler
        """
        self._wrf_nc.close()
        self._out_nc.close()
        if self.fileHandler:
            self.fileHandler.close()
            self.logger.removeHandler(self.fileHandler)
            self.logger.propagate = False

        if type is not None:
            os.remove(self._out_path)
            raise

        if self._final_path is not None:
            self.logger.debug('\t- Copying {} to {}'
                              .format(self._out_path, self._final_path))
            shutil.copy(self._out_path, self._final_path)
            os.remove(self._out_path)
            self._out_path, self._final_path = self._final_path, None

    @property
    def wrf_heights(self):
        """
        WRF heights array, used to extract hub-heights from pressure levels

        Returns
        -------
        _h : ndarray
            3D array mapping pressure levels to height above ground level
        """
        if self._h is None:
            try:
                # Calculate above ground height level
                h_array = \
                    np.float32(self._wrf_nc.calc_height(hgt_in=self._lat_lon))
                self._h = h_array
            except Exception:
                self.logger.exception('Error calculating height array')
                raise

        return self._h

    @property
    def wtk_vars(self):
        """
        Variables to process

        Returns
        -------
        'list'
            List of variables to process
        """
        return self.wtk_var_attrs.index

    @property
    def wtk_var_attrs(self):
        """
        Attributes of WTK variables to process

        Returns
        -------
        pd.DataFrame
        """
        return self._var_attrs

    @staticmethod
    def _wrf_heights(var, var_attrs):
        """
        Add WRF variables needed to compute given WTK variable at given heights

        Parameters
        ----------
        var : str
            WTK variable name
        var_attrs : pandas.Series
            WTK variable attributes

        Returns
        -------
        wrf_vars : list
            List of WRF variables needed to compute desired WTK variables
        """
        variable_map = {'wind_speed': {'h': ['U', 'V'],
                                       10: ['U10', 'V10']},
                        'wind_dir': {'h': ['U', 'V'],
                                     10: ['U10', 'V10']},
                        'pressure': {'h': ['P', 'PB'],
                                     0: ['PSFC']},
                        'temperature': {'h': ['T', 'P', 'PB'],
                                        2: ['T2'],
                                        10: ['T2']},
                        'potential_temperature': {'h': ['T'],
                                                  2: ['T2'],
                                                  10: ['T2']},
                        'virtual_potential_temperature': {'h': ['T', 'QVAPOR'],
                                                          2: ['T2', 'Q2'],
                                                          10: ['T2', 'Q2']},
                        'QVAPOR': {'h': ['QVAPOR'],
                                   2: ['Q2'],
                                   10: ['Q2']},
                        'TKE': {'h': []},
                        'U': {'h': ['U'],
                              10: ['U10']},
                        'V': {'h': ['V'],
                              10: ['V10']},
                        'W': {'h': ['W'],
                              10: ['W10']}}

        wrf_vars = ['PHB', 'PH', 'HGT']
        if var in variable_map:
            h_vars = variable_map[var]
            wrf_vars.extend(h_vars['h'])
            for h in var_attrs['heights']:
                if h in h_vars:
                    wrf_vars.extend(h_vars[h])
        else:
            msg = ("Variable {} is invalid, expecting one of {}"
                   .format(var, sorted(variable_map)))
            logger.error(msg)
            raise ValueError(msg)

        return wrf_vars

    @classmethod
    def wrf_variables(cls, wtk_var_attrs):
        """
        Post-process WRF data and save as WTK like NetCDF files

        Parameters
        ----------
        wtk_var_attrs: pd.DataFrame
            WTK variables to process and their attributes

        Returns
        -------
        wrf_vars: list
            list of required WRF variables to process wrf_to_wtk
        """
        variable_map = {'precip': ['RAINNC'],
                        'precip_rate': ['RAINNC'],
                        'rh': ['Q2', 'T2', 'PSFC'],
                        'DNI': ['SWDDNI', 'SWDDIF', 'SWDOWN'],
                        'DIF': ['SWDDNI', 'SWDDIF', 'SWDOWN'],
                        'GHI': ['SWDDNI', 'SWDDIF', 'SWDOWN']}

        wrf_vars = []
        for var, var_attrs in wtk_var_attrs.iterrows():
            if var != 'times':
                if var in variable_map:
                    wrf_vars.extend(variable_map[var])
                else:
                    if var_attrs.get('heights') is not None:
                        wrf_vars.extend(cls._wrf_heights(var, var_attrs))
                    else:
                        wrf_vars.append(var)

        return sorted(list(set(wrf_vars)))

    @staticmethod
    def _copy_var(wtk_out, var_name, var_in):
        """
        Copy variable to wtk_out

        Parameters
        ----------
        wtk_out : netCDF4.Dataset
            Output nc file instance to copy variable to
        var_name : str
            Output variable name
        var_in : netCDF4.Dataset.variables
            nc variable to be copied
        """
        outVar = wtk_out.createVariable(var_name,
                                        var_in.datatype, var_in.dimensions,
                                        zlib=True)
        # Copy variable attributes
        outVar.setncatts({k: var_in.getncattr(k)
                          for k in var_in.ncattrs()})
        # Copy variable data
        outVar[...] = var_in[...]

    @staticmethod
    def nc_attrs(attrs, height=None):
        """
        Process dictionary of netcdf variable attributes

        Parameters
        ----------
        attrs : pandas.Series
            Series of WTK variable attributes for a given variable
        height : int
            Hub-height, default is None

        Returns
        -------
        attr_out: dict
            Dictionary of ncatts for netCDF4 for variable being processed
        """
        # Extract the variable attributes from attrs DataFrame
        attr_list = ['long_name', 'units', 'range_after_scale_and_offset',
                     'scale_factor', 'add_offset', 'missing_value',
                     '_FillValue']
        attr_out = OrderedDict((k, attrs.loc[k]) for k in attr_list
                               if not np.all(pd.isnull(attrs.loc[k])))

        if height is not None:
            # Append long_name based on hub-height
            if height == 0:
                attr_out['long_name'] = 'surface ' + attr_out['long_name'][:-4]
            else:
                attr_out['long_name'] += '{:d}m AGL'.format(height)

        if 'range_after_scale_and_offset' in attr_out.keys():
            # Ensure range_after_scale_and_offset is a 32-bit float
            attr = 'range_after_scale_and_offset'
            attr_out[attr] = np.float32(attr_out[attr])

        if 'scale_factor' in attr_out.keys():
            # Ensure scale_factor is a 32-bit float
            attr_out['scale_factor'] = np.float32(attr_out['scale_factor'])

        if 'add_offset' in attr_out.keys():
            # Ensure missing_value is a 32-bit float
            attr_out['add_offset'] = np.float32(attr_out['add_offset'])

        if 'missing_value' in attr_out.keys():
            # Ensure missing_value is a 16-bit int
            attr_out['missing_value'] = np.int16(attr_out['missing_value'])

        if '_FillValue' in attr_out.keys():
            # Ensure _FillValue is a 16-bit int
            attr_out['_FillValue'] = np.int16(attr_out['_FillValue'])

        return attr_out

    def get_filename(self):
        """
        Extract WTK .nc filename

        Returns
        -------
        file_name : str
        """
        file_name = os.path.basename(self._wrf_file).split('.')[0]
        file_name = file_name.replace(':', '_')
        if self._timestep is not None:
            file_time = filename_timestamp(file_name,
                                           time_format=self._time_format)

            #file_time = file_time.strftime(self._time_format)
            #file_time = datetime.strptime(file_time, self._time_format)

            times = self._wrf_nc['Times']
            timestamp = times.astype(str)[0]
            timestamp[-2:] = '0'
            timestamp = ''.join(timestamp).replace(':', '_')

            file_name = file_name.replace(file_time, timestamp)

        return file_name

    def check_variables(self):
        """
        Check to ensure source variables needed to create desired variables
        are present in WRF output
        """
        wrf_vars = self.wrf_variables(self.wtk_var_attrs)

        var_check = self._wrf_nc.check_variables(check_vars=wrf_vars,
                                                 hgt_in=self._lat_lon)

        if isinstance(var_check, list):
            msg = ("Cannot process {}, {} variables are missing!"
                   .format(self._file_name, var_check))
            self.logger.error(msg)

            raise RuntimeError(msg)

    def _process_dimensions(self, dims=None):
        """
        Create variable dimensions in WTK .nc file

        Parameters
        ----------
        wtk_out : str
            Path to WTK .nc file
        dims : list
            List of dimensions, if None infer from WRF output
        """
        try:
            nc_dims = self._wrf_nc.get_dim_attrs(dims=dims)

            # Process dimensions
            for dname in nc_dims.index:
                self._out_nc.createDimension(dname,
                                             nc_dims.loc[dname, 'size']
                                             if not
                                             nc_dims.loc[dname, 'isunlimited']
                                             else None)
        except Exception:
            self.logger.exception('Error processing dimensions')
            raise

    def check_range(self, var, array, attrs):
        """
        Check variable range and update attributes if values exceed range

        Parameters
        ----------
        var: str
            variable name
        array: ndarray
            array of variable values from WRF
        attrs: pandas.Series
            Series of default WTK attributes for var

        Returns
        -------
        attrs: pandas.DataFrame
            Updated DataFrame of WTK variable attributes
        """
        # Extract range_after_scale_and_offset
        var_range = attrs.loc['range_after_scale_and_offset']

        if np.all(pd.isnull(var_range)):
            # If var_range not specified calculate
            new_range = np.array([np.floor(array.min()), np.ceil(array.max())],
                                 dtype='float32')
            self.logger.info('{v} range set to {r}'.format(v=var, r=new_range))
            attrs.at['range_after_scale_and_offset'] = new_range
            # Calculate and save scale and offset
            scale, offset = compute_scale_offset(new_range)
            attrs.at['scale_factor'] = scale
            attrs.at['add_offset'] = offset
            msg = ('{} offset and scale set to:'
                   '\n\toffset = {}'
                   '\n\tscale = {}'.format(var, offset, scale))
            self.logger.info(msg)
        else:
            # Process copy for possible updating
            new_range = copy.copy(var_range)

            if array.min() < var_range[0]:
                # If values exceed default minimum update range min
                msg = ('{} minimum is less than default value of {}'
                       .format(var, var_range[0]))
                self.logger.warning(msg)
                new_range[0] = np.floor(array.min())
                self.logger.info('{} minimum changed to {}'
                                 .format(var, new_range[0]))

            if array.max() > var_range[1]:
                # If values exceed default maximum update range max
                msg = ('{} maximum is greater than default value of {}'
                       .format(var, var_range[1]))
                self.logger.warning(msg)
                new_range[1] = np.ceil(array.max())
                self.logger.info('{} maximum changed to {}'
                                 .format(var, new_range[1]))

            if not np.array_equal(new_range, var_range):
                # Calculate new scale_factor and add_offset
                attrs.at['range_after_scale_and_offset'] = new_range
                scale, offset = compute_scale_offset(new_range)
                # Save new scale_factor and add_offset
                attrs.at['scale_factor'] = scale
                attrs.at['add_offset'] = offset

                msg = ('{} offset and scale updated to:'
                       '\n\toffset = {}'
                       '\n\tscale = {}'.format(var, offset, scale))
                self.logger.info(msg)

        return attrs

    def create_variable(self, var, data, heights=None, attrs=None):
        """
        Process netCDF4 variable, add attributes, and save data

        Parameters
        ----------
        dataset: netCDF4.Dataset
            WTK netCDF4 dataset
        var: str
            Variable name
        data: ndarray
            Variable data array
        heights: int
            Hub-heights, default is None
        """
        if attrs is None:
            attrs = self.wtk_var_attrs.loc[var].copy()

        var_range = attrs.loc['range_after_scale_and_offset']
        if var_range:
            attrs = self.check_range(var, data, attrs)

        # Extract dtype and dimensions for variable
        dtype = attrs.loc['dtype']
        dims = attrs.loc['dimensions']

        if heights is not None:
            # Process variables for all heights
            v_name = [attrs.loc['name'].rstrip('_') + '_{:d}m'.format(h)
                      for h in heights]
            for i, name in enumerate(v_name):
                outVar = self._out_nc.createVariable(name, dtype, dims,
                                                     zlib=True)
                # Add attributes
                outVar.setncatts(self.nc_attrs(attrs, height=heights[i]))
                # Add data
                outVar[:] = np.expand_dims(data[i], axis=0)
        else:
            # Process variable
            v_name = attrs.loc['name']
            outVar = self._out_nc.createVariable(v_name, dtype, dims,
                                                 zlib=True)
            # Add attributes
            outVar.setncatts(self.nc_attrs(attrs))
            # Add data
            outVar[:] = data

    def _transfer_wrf_variable(self, wrf_variable):
        """
        Transfer WRF variable from WRF .nc to WTK .nc

        Parameters
        ----------
        wrf_variable : str
            WRF variable name
        """
        try:
            wrf_var = np.float32(self._wrf_nc[wrf_variable])

            self.create_variable(wrf_variable, wrf_var)
            self.logger.info('{} variable processed'.format(wrf_variable))
            del wrf_var
            gc.collect()
        except Exception:
            self.logger.exception('Error processing {} variable'
                                  .format(wrf_variable))
            raise

    def _process_time(self):
        """
        Tranfer timestep variable to WTK .nc
        """
        try:
            wrf_time = self._wrf_nc.get_time(time_format=self._time_format)

            self.create_variable('times', wrf_time,
                                 attrs=META_ATTRS.loc['times'])
            del wrf_time
            self.logger.info('Time variable processed')
        except Exception:
            self.logger.exception('Error processing times variable')
            raise

    def _process_lat_lon(self):
        """
        Tranfer latitude variable to WTK .nc
        """
        try:
            lat, lon = self._wrf_nc._get_lat_lon(lat_lon=self._lat_lon)

            self.create_variable('latitude', lat, attrs=META_ATTRS.loc['lat'])
            del lat
            self.logger.info('latitude variable processed')

            self.create_variable('longitude', lon, attrs=META_ATTRS.loc['lon'])
            del lon
            self.logger.info('longitude variable processed')
        except Exception:
            self.logger.exception('Error processing latitude and longitude '
                                  'variables')
            raise

    def _process_pressure(self):
        """
        Compute and write pressure variables to WTK .nc
        """
        try:
            logger.debug('')
            heights = self.wtk_var_attrs.loc['pressure', 'heights']
            heights = sorted([int(h) for h in heights])
            # Process Pressure variables
            P = Pressure.calculate(self._wrf_nc._dataset, heights,
                                   timestep=self._timestep,
                                   height_arr=self.wrf_heights,
                                   hgt_in=self._lat_lon)

            self.create_variable('pressure', P, heights=heights)
            self.logger.info('Pressure variables processed')
            del P
            gc.collect()
        except Exception:
            self.logger.exception('Error processing pressure variables')
            raise

    def _process_temperature(self):
        """
        Compute and write temperature variables to WTK .nc
        """
        try:
            heights = self.wtk_var_attrs.loc['temperature', 'heights']
            heights = sorted([int(h) for h in heights])
            # Process Temperature variables
            T = Temperature.calculate(self._wrf_nc._dataset, heights,
                                      timestep=self._timestep,
                                      height_arr=self.wrf_heights,
                                      hgt_in=self._lat_lon)

            self.create_variable('temperature', T, heights=heights)
            self.logger.info('Temperature variables processed')
            del T
            gc.collect()
        except Exception:
            msg = 'Error processing temperature variables'
            self.logger.exception(msg)
            raise

    def _process_potential_temperature(self):
        """
        Compute and write potential temperature variables to WTK .nc
        """
        try:
            heights = \
                self.wtk_var_attrs.loc['potential_temperature', 'heights']
            heights = sorted([int(h) for h in heights])
            # Process Temperature variables
            T = PotentialTemperature.calculate(self._wrf_nc._dataset, heights,
                                               timestep=self._timestep,
                                               height_arr=self.wrf_heights,
                                               hgt_in=self._lat_lon)

            self.create_variable('potential_temperature', T, heights=heights)
            self.logger.info('Potential temperature variables processed')
            del T
            gc.collect()
        except Exception:
            msg = 'Error processing potential temperature variables'
            self.logger.exception(msg)
            raise

    def _process_virtual_potential_temperature(self):
        """
        Compute and write virtual potential temperature variables to WTK .nc
        """
        try:
            heights = \
                self.wtk_var_attrs.loc['virtual_potential_temperature',
                                       'heights']
            heights = sorted([int(h) for h in heights])
            # Process Temperature variables
            T = VirtualPotentialTemperature.calculate(
                self._wrf_nc._dataset, heights,
                timestep=self._timestep,
                height_arr=self.wrf_heights,
                hgt_in=self._lat_lon)

            self.create_variable('virtual_potential_temperature', T,
                                 heights=heights)
            self.logger.info('Virtual potential temperature variables '
                             'processed')
            del T
            gc.collect()
        except Exception:
            msg = 'Error processing virtual potential temperature variables'
            self.logger.exception(msg)
            raise

    def _process_wind(self):
        """
        Compute and write wind speed and direction variables to WTK .nc
        """
        try:
            heights = self.wtk_var_attrs.loc['wind_speed', 'heights']
            heights = sorted([int(h) for h in heights])
            # Process wind speed and direction variables
            wspd, wdir = WindSpeedDir.calculate(self._wrf_nc._dataset, heights,
                                                timestep=self._timestep,
                                                height_arr=self.wrf_heights,
                                                lat_lon=self._lat_lon)
            if 'wind_dir' in self.wtk_vars:
                self.create_variable('wind_dir', wdir, heights=heights)
                self.logger.info('Wind direction variables processed')

            del wdir

            if 'wind_speed' in self.wtk_vars:
                self.create_variable('wind_speed', wspd, heights=heights)
                self.logger.info('Wind speed variables processed')

            del wspd
            gc.collect()
        except Exception:
            msg = ('Error processing wind speed and direction '
                   'variables')
            self.logger.exception(msg)
            raise

    def _process_UV(self):
        """
        Compute and write U and V wind variables to WTK .nc
        """
        try:
            heights = self.wtk_var_attrs.loc['U', 'heights']
            heights = sorted([int(h) for h in heights])
            # Process wind speed and direction variables
            wind = WindSpeedDir(self._wrf_nc._dataset, heights,
                                timestep=self._timestep,
                                height_arr=self.wrf_heights,
                                lat_lon=self._lat_lon)
            wind.calc()
            U, V = wind.uv_rotated(wind.U, wind.V)
            if 'U' in self.wtk_vars:
                self.create_variable('U', U, heights=heights)
                self.logger.info('U variables processed')

            del U

            if 'V' in self.wtk_vars:
                self.create_variable('V', V, heights=heights)
                self.logger.info('V variables processed')

            del V
            gc.collect()
        except Exception:
            msg = ('Error processing wind speed and direction '
                   'variables')
            self.logger.exception(msg)
            raise

    def _process_W(self):
        """
        Compute and write W (vertical wind vectorl) to WTK .nc
        """
        try:
            heights = self.wtk_var_attrs.loc['W', 'heights']
            heights = sorted([int(h) for h in heights])
            # Process wind speed and direction variables
            W = VirticalWindSpeed.calculate(self._wrf_nc._dataset, heights,
                                            timestep=self._timestep,
                                            height_arr=self.wrf_heights,
                                            hgt_in=self._lat_lon)

            self.create_variable('W', W, heights=heights)
            self.logger.info('W variables processed')
            del W
            gc.collect()
        except Exception:
            msg = ('Error processing W variables')
            self.logger.exception(msg)
            raise

    def _process_QVAPOR(self):
        """
        Compute and write water vapor mixing ratio to WTK .nc
        """
        try:
            heights = \
                self.wtk_var_attrs.loc['QVAPOR',
                                       'heights']
            heights = sorted([int(h) for h in heights])
            # Process Temperature variables
            Q = QVAPOR.calculate(
                self._wrf_nc._dataset, heights,
                timestep=self._timestep,
                height_arr=self.wrf_heights,
                hgt_in=self._lat_lon)

            self.create_variable('QVAPOR', Q,
                                 heights=heights)
            self.logger.info('Mixing vapor mixing ratio variables processed')
            del Q
            gc.collect()
        except Exception:
            msg = 'Error processing water vapor mixing ratio variables'
            self.logger.exception(msg)
            raise

    def _process_precipitation(self):
        """
        Compute and write cumulative precipitation to WTK .nc
        """
        try:
            # Process Precipitaion variable
            precip = np.float32(self._wrf_nc.precip)

            self.create_variable('precip', precip)
            self.logger.info('Precipitation variable processed')
            del precip
            gc.collect()
        except Exception:
            msg = 'Error processing precipitation variable'
            self.logger.exception(msg)
            raise

    def _process_irradiance(self):
        """
        Transfer irradiance variables to WTK .nc
        """
        try:
            # Process DIF variable
            DNI, DIF, GHI = map(np.float32,
                                self._wrf_nc.irradiance)

            self.create_variable('DIF', DIF)
            del DIF
            self.create_variable('DNI', DNI)
            del DNI
            self.create_variable('GHI', GHI)
            del GHI
            msg = 'Irradiance variables (DNI, DIF, GHI) processed'
            self.logger.info(msg)
            gc.collect()
        except Exception:
            msg = ('Error processing Irradiance variables',
                   '(DNI, DIF, GHI)')
            self.logger.exception(msg)
            raise

    def _process_relative_humidity(self):
        """
        Compute and write relative humidity to WTK .nc
        """
        try:
            # Process Relative humidity variable
            rh = np.float32(self._wrf_nc.rh)

            self.create_variable('rh', rh)
            self.logger.info('Relative humidity variable processed')
            del rh
            gc.collect()
        except Exception:
            msg = 'Error processing relative humidity variable'
            self.logger.exception(msg)
            raise

    def _process_TKE(self):
        """
        Compute and write turbulent kinetic energy to WTK .nc
        """
        try:
            heights = self.wtk_var_attrs.loc['TKE', 'heights']
            heights = sorted([int(h) for h in heights])
            # Process TKE variables
            tke = TKE.calculate(self._wrf_nc._dataset, heights,
                                timestep=self._timestep,
                                height_arr=self.wrf_heights,
                                hgt_in=self._lat_lon)

            self.create_variable('TKE', tke, heights=heights)
            self.logger.info('TKE variables processed')
            del tke
            gc.collect()
        except Exception:
            msg = 'Error processing TKE variables'
            self.logger.exception(msg)
            raise

    def _process_height_vars(self):
        """
        Process WTK variables with heights:
        - pressure
        - temperature
        - potential_temperature
        - virtual_potential_temperature
        - wind_speed / wind_dir
        - turbulant_kinetic_energy (TKE)
        - vertical_wind_speed (W)

        Returns
        -------
        vars_to_process : list
            Variables that are left to be processed
        """
        height_funcs = {
            'pressure': self._process_pressure,
            'temperature': self._process_temperature,
            'potential_temperature': self._process_potential_temperature,
            'virtual_potential_temperature':
            self._process_virtual_potential_temperature,
            'TKE': self._process_TKE,
            'W': self._process_W,
            'QVAPOR': self._process_QVAPOR
        }
        vars_to_process = list(self.wtk_vars)
        if np.any(np.in1d(['wind_dir', 'wind_speed'], self.wtk_vars)):
            self._process_wind()
            for v in ['wind_dir', 'wind_speed']:
                if v in vars_to_process:
                    vars_to_process.remove(v)

        if np.any(np.in1d(['U', 'V'], self.wtk_vars)):
            self._process_UV()
            for v in ['U', 'V']:
                if v in vars_to_process:
                    vars_to_process.remove(v)

        for var, func in height_funcs.items():
            if var in self.wtk_vars:
                func()
                vars_to_process.remove(var)

        self._h = None
        gc.collect()

        return vars_to_process

    def _process_power(self, variable):
        """
        Transfer POWER from wtk .nc after converting to MW under given
        variable name

        Parameters
        ----------
        variable : str
            Variable to save power as
        """
        try:
            power = np.float32(self._wrf_nc.power)

            self.create_variable(variable, power)
            self.logger.info('{} variable processed'.format(variable))
            del power
            gc.collect()
        except Exception:
            self.logger.exception('Error processing {} variable'
                                  .format(variable))
            raise

    def wrf_to_wtk(self, dims=None):
        """
        Process WRF output into WTK .nc variables

        Parameters
        ----------
        dims : list
            List of variable dimensions
        """
        process_funcs = {
            'precip': self._process_precipitation,
            'rh': self._process_relative_humidity,
        }
        self.check_variables()
        ts = time.time()
        self.logger.info('Extracting WTK variables from {:}'
                         .format(self._file_name))

        self._process_dimensions(dims=dims)
        self._process_time()
        self._process_lat_lon()

        vars_to_process = self._process_height_vars()

        for var, func in process_funcs.items():
            if var in self.wtk_vars:
                func()
                vars_to_process.remove(var)
                if var == 'precip' and 'precip_rate' in vars_to_process:
                    vars_to_process.remove('precip_rate')

        if np.any(np.in1d(['DNI', 'DIF', 'GHI'], self.wtk_vars)):
            self._process_irradiance()
            for v in ['DNI', 'DIF', 'GHI']:
                if v in vars_to_process:
                    vars_to_process.remove(v)

        for v in vars_to_process:
            if 'power' in v.lower():
                self._process_power(v)
            else:
                self._transfer_wrf_variable(v)

        self.logger.info('- Processing time = {:.2f} minutes'
                         .format(((time.time() - ts) / 60)))

    def precip_to_precip_rate(self, precip_rate):
        """
        Rewrite precipitation_0m variable to precipitationrate_0m

        Parameters
        ----------
        precip_rate : ndarray
            Array of precipitation rate values
        """
        try:
            msg = ('Converting precipitation to'
                   'precipitation rate for {}'.format(self._file_name))
            self.logger.info(msg)
            # Copy dimensions
            for dim_name, dim in self._wrf_nc._dataset.dimensions.items():
                self._out_nc.createDimension(dim_name,
                                             len(dim)
                                             if not dim.isunlimited()
                                             else None)
            self.logger.info('- Dimensions transfered')

            # Copy variables
            for var_name, var_in in self._wrf_nc._dataset.variables.items():
                try:
                    if var_name == "precipitation_0m":
                        self.create_variable('precip_rate', precip_rate)
                        msg = '- Precipitation rate processed'
                        self.logger.info(msg)
                    else:
                        self._copy_var(self._out_nc, var_name, var_in)
                        self.logger.info('-{} transfered'
                                         .format(var_name))
                except Exception:
                    msg = ('Error processing variable: {}'.format(var_name))
                    self.logger.exception(msg)
                    raise
        except Exception:
            self.logger.exception('- Error processing file!')
            raise

    @classmethod
    def run_wrf_to_wtk(cls, wrf_file, out_dir, timestep=None,
                       var_attrs_path=None, log=True,
                       time_format='%Y-%m-%d_%H_%M_%S', process_dir=None,
                       dims=None, lat_lon=None):
        """
        Process WRF output from wrf_file to WTK .nc in out_dir

        Parameters
        ----------
        wrf_file : str
            WRF .nc file to process
        out_dir : str
            Path to output directory to save WTK .nc file
        timestep : str
            Specific timestep to process if WRF file contains more than one
        var_attrs_path : str
            Path to WTK variable attribute path, if None use defaults
        log : bool
            Flag as to whether a log file should be saved during processing
        time_format : str
            Format of datetime stamp to use in filename
        process_dir : str
            Path to directory to temporarily process file into
        dims : list
            List of variable dimensions
        lat_lon : str | ndarray
            If string, path to .nc file with lat and lon arrays
            Else list or ndarray of lat and lon arrays
        """
        cls_kwargs = {'timestep': timestep, 'var_attrs_path': var_attrs_path,
                      'log': log, 'time_format': time_format,
                      'process_dir': process_dir,
                      'lat_lon': lat_lon}
        with cls(wrf_file, out_dir, **cls_kwargs) as wtk:
            wtk.wrf_to_wtk(dims=dims)

    @classmethod
    def run_precip_rate(cls, wtk_file, out_dir, precip_rate,
                        var_attrs_path=None, log=True,
                        time_format='%Y-%m-%d_%H_%M_%S', process_dir=None):
        """
        Convert precipitation to precipitation rate for WTK .nc file

        Parameters
        ----------
        wtk_file : str
            WTK .nc file to process
        out_dir : str
            Path to output directory to save WTK .nc file w/ precip-rate
        precip_rate : ndarray
            Precipiation rate to add to WTK .nc file
        var_attrs_path : str
            Path to WTK variable attribute path, if None use defaults
        log : bool
            Flag as to whether a log file should be saved during processing
        time_format : str
            Format of datetime stamp to use in filename
        process_dir : str
            Path to directory to temporarily process file into
        """
        cls_kwargs = {'var_attrs_path': var_attrs_path,
                      'log': log, 'time_format': time_format,
                      'process_dir': process_dir}
        with cls(wtk_file, out_dir, **cls_kwargs) as wtk:
            wtk.precip_to_precip_rate(precip_rate)


class ProcessWRFtoWTK:
    """
    Class object to handle parallel processing of WRF .nc to WTK .nc
    for an entire model (directory)
    """
    def __init__(self, wrf_dir, wtk_dir, file_prefix, wrf_file_size,
                 freq=None, time_format='%Y-%m-%d_%H_%M_%S'):
        """
        Parameters
        ----------
        wrf_dir : str
            Root directory containing WRF .nc files to process
        wtk_dir : str
            Root directory into which WTK .nc files should be saved
        file_prefix : str
            WRF .nc file name prefix
        wrf_file_size : float
            Size of complete WRF .nc files in GB
        freq : str, optional
            Optional frequency at which to post-process files, by default None
        time_format : str, optional
            Time format in .nc filenames to parse out,
            by default '%Y-%m-%d_%H_%M_%S'
        """
        # Create WTK directory if it does not exist
        self._wtk_dir = wtk_dir
        create_dirs(wtk_dir)

        self._wrf_files = self.files_to_process(wrf_dir, wtk_dir,
                                                file_prefix, wrf_file_size,
                                                freq=freq,
                                                time_format=time_format)
        # Set up logger
        self._dir_name = get_dir_name(wrf_dir)

    @staticmethod
    def files_to_process(wrf_dir, wtk_dir, file_prefix, wrf_file_size,
                         freq=None, time_format='%Y-%m-%d_%H_%M_%S'):
        """
        Determine which files need to be processed

        Parameters
        ----------
        wrf_dir : str
            Root directory containing WRF .nc files to process
        wtk_dir : str
            Root directory into which WTK .nc files should be saved
        file_prefix : str
            WRF .nc file name prefix
        wrf_file_size : float
            Size of complete WRF .nc files in GB
        freq : str, optional
            Optional frequency at which to post-process files, by default None
        time_format : str, optional
            Time format in .nc filenames to parse out,
            by default '%Y-%m-%d_%H_%M_%S'

        Returns
        -------
        new_files : list
            List of files to process
        """
        wtk_files = get_wtk_files(wtk_dir)
        wrf_files = get_wrf_files(wrf_dir, file_prefix,
                                  wrf_file_size=wrf_file_size)
        if freq is not None:
            _, file_times = get_file_times(wrf_files, time_format=time_format)
            ti = pd.date_range(file_times[0], file_times[-1], freq=freq)
            mask = file_times.isin(ti)
            wrf_files = np.array(wrf_files)[mask]

        new_files = get_new_files(wrf_files, wtk_files)

        return new_files

    @staticmethod
    def _get_dirname(out_root, wrf_file, time_format='%Y-%m-%d_%H_%M_%S'):
        """
        Update output directory to end in Year_month_day
        sub-directories

        Parameters
        ----------
        out_root : str
            Root output directory to save WTK .nc file
        wrf_file : str
            WRF .nc file to process
        timestep : str
            Specific timestep to process if WRF file contains more than one

        Returns
        -------
        out_dir : str
            out_put directory for WTK file with year-month-day
            directory structure
        """
        file_time = os.path.basename(wrf_file).split('.')[0]
        file_time = filename_timestamp(file_time, time_format=time_format)
        file_time = pd.to_datetime(file_time, format=time_format)

        wtk_dir = file_time.strftime('%Y-%m-%d')
        if not out_root.endswith(wtk_dir):
            out_dir = os.path.join(out_root, wtk_dir)

        return out_dir

    @classmethod
    def process_wrf_file(cls, wrf_file, wtk_dir, timesteps=None,
                         var_attrs_path=None, log=True,
                         time_format='%Y-%m-%d_%H_%M_%S', process_dir=None,
                         dims=None, lat_lon=None):
        """
        Process WRF file to WTK

        Parameters
        ----------
        file : str
            WRF file path
        wtk_dir : str
            Directory into which WTK file will be saved
        timesteps : list
            Timesteps to extract. If None infer from file
        var_attrs_path : str
            Path to WTK variable attribute path, if None use defaults
        log : bool
            Flag as to whether a log file should be saved during processing
        time_format : str
            Format of datetime stamp to use in filename
        process_dir : str
            Path to directory to temporarily process file into
        dims : list
            List of variable dimensions
        lat_lon : str | ndarray
            If string, path to .nc file with lat and lon arrays
            Else list or ndarray of lat and lon arrays
        """
        file_name = os.path.basename(wrf_file).split('.')[0].replace(':', '_')
        wtk_dir = cls._get_dirname(wtk_dir, file_name, time_format=time_format)
        create_dirs(wtk_dir)

        try:
            kwargs = {"var_attrs_path": var_attrs_path,
                      "log": log,
                      "time_format": time_format,
                      "process_dir": process_dir,
                      "dims": dims,
                      "lat_lon": lat_lon}
            # Create temporary progress file
            progress_file = os.path.join(wtk_dir, file_name + '.txt')
            with open(progress_file, 'w') as in_progress:
                in_progress.write('File: {:} is being processed'
                                  .format(file_name))

            if timesteps is None:
                with WRF(wrf_file) as wrf_data:
                    timesteps = \
                        wrf_data.get_time(time_format=time_format).shape[0]

                if timesteps > 1:
                    timesteps = range(timesteps)
                else:
                    timesteps = None

            if timesteps is None:
                ts = time.time()
                timestep = None
                WRFtoWTK.run_wrf_to_wtk(wrf_file, wtk_dir, timestep=timestep,
                                        **kwargs)

                logger.info('{f} processed in {t:.2f} min'
                            .format(f=file_name, t=((time.time() - ts) / 60)))
            else:
                for t in timesteps:
                    ts = time.time()
                    timestep = t
                    WRFtoWTK.run_wrf_to_wtk(wrf_file, wtk_dir,
                                            timestep=timestep, **kwargs)

                    logger.info('{f}, timestep {s} processed in {t:.2f} min'
                                .format(f=file_name, s=t,
                                        t=((time.time() - ts) / 60)))

            # Delete progress file to indicate process is complete
            os.remove(progress_file)
        except Exception as ex:
            msg = 'Error processing {:}'.format(file_name)
            logger.exception(msg)
            raise RuntimeError(msg) from ex

    def process_model(self, max_workers=None, timesteps=None,
                      var_attrs_path=None, log=True,
                      time_format='%Y-%m-%d_%H_%M_%S', process_dir=None,
                      dims=None, lat_lon=None):
        """
        Process WRF files

        Parameters
        ----------
        max_workers : int | NoneType
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial
        timesteps : list
            Timesteps to extract. If None infer from file
        var_attrs_path : str
            Path to WTK variable attribute path, if None use defaults
        log : bool
            Flag as to whether a log file should be saved during processing
        time_format : str
            Format of datetime stamp to use in filename
        process_dir : str
            Path to directory to temporarily process file into
        dims : list
            List of variable dimensions
        lat_lon : str | ndarray
            If string, path to .nc file with lat and lon arrays
            Else list or ndarray of lat and lon arrays
        """
        try:
            kwargs = {"timesteps": timesteps,
                      "var_attrs_path": var_attrs_path,
                      "log": log,
                      "time_format": time_format,
                      "process_dir": process_dir,
                      "dims": dims,
                      "lat_lon": lat_lon}

            if max_workers is None:
                max_workers = os.cpu_count()

            if self._wrf_files:
                logger.info('{n} files to be processed in {d}'
                            .format(n=len(self._wrf_files), d=self._dir_name))
                if max_workers > 1:
                    if len(self._wrf_files) < max_workers:
                        max_workers = len(self._wrf_files)

                    EXECUTOR = SpawnProcessPool
                    with EXECUTOR(max_workers=max_workers,
                                  loggers=__name__) as executor:
                        for file in self._wrf_files:
                            executor.submit(self.process_wrf_file, file,
                                            self._wtk_dir, **kwargs)
                else:
                    for file in self._wrf_files:
                        ts = time.time()
                        self.process_wrf_file(file, self._wtk_dir, **kwargs)
                        tt = (time.time() - ts) / 60
                        logger.info('{f} processed in {t:.2f} min'
                                    .format(f=os.path.basename(file), t=tt))
            else:
                logger.info('No new files to process!')
        except Exception:
            logger.exception('Error processing files in {:}'
                             .format(self._dir_name))
            raise

    @classmethod
    def run(cls, wrf_dir, wtk_dir, file_prefix, wrf_file_size, freq=None,
            max_workers=None, timesteps=None, var_attrs_path=None, log=True,
            time_format='%Y-%m-%d_%H_%M_%S', process_dir=None, dims=None,
            lat_lon=None):
        """
        Run WRFtoWTK

        Parameters
        ----------
        wrf_dir : str
            Root directory containing WRF .nc files to process
        wtk_dir : str
            Root directory into which WTK .nc files should be saved
        file_prefix : str
            WRF .nc file name prefix
        wrf_file_size : float
            Size of complete WRF .nc files in GB
        freq : str, optional
            Optional frequency at which to post-process files, by default None
        max_workers : int | NoneType
            Number of workers to run in parallel, if None use number of
            available cores, if one run in serial
        timesteps : list
            Timesteps to extract. If None infer from file
        var_attrs_path : str
            Path to WTK variable attribute path, if None use defaults
        log : bool
            Flag as to whether a log file should be saved during processing
        time_format : str
            Format of datetime stamp to use in filename
        process_dir : str
            Path to directory to temporarily process file into
        dims : list
            List of variable dimensions
        lat_lon : str | ndarray
            If string, path to .nc file with lat and lon arrays
            Else list or ndarray of lat and lon arrays
        """
        process = cls(wrf_dir, wtk_dir, file_prefix, wrf_file_size,
                      freq=freq, time_format=time_format)
        process.process_model(max_workers=max_workers, timesteps=timesteps,
                              var_attrs_path=var_attrs_path, log=log,
                              time_format=time_format, process_dir=process_dir,
                              dims=dims, lat_lon=lat_lon)


def get_precip_info(wtk_file):
    """
    Extract cumulative precipitation and timestamp from wtk_file

    Parameters
    ----------
    wtk_file : str
        WTK like .nc file

    Returns
    -------
    precip : ndarray
        lat x lon array of cumulative precipitation for given timestamp
    timestamp : datetime.datetime
        datetime timestamp for file of interest in UTC
    """
    # pylint: disable=no-member
    with nc.Dataset(wtk_file, mode='r') as wtk_ds:
        # Extract Total Precipitation
        precip = wtk_ds.variables['precipitation_0m'][...]

        # Extract times variable
        timestamp = wtk_ds.variables['times'][:]
        # Combine list into string of format time_format
        timestamp = b''.join(timestamp[0].tolist()).decode('utf-8')
        # Convert to datetime timestamp
        timestamp = datetime.strptime(timestamp, '%Y-%m-%d_%H:%M:%S')

    return precip, timestamp


def calc_precip_rate(wtk_dir, out_root, var_attrs_path=None,
                     log=True, time_format='%Y-%m-%d_%H_%M_%S',
                     process_dir=None):
    """
    Convert precipitation to precipitation rate for all files in wtk_dir
    directory

    Parameters
    ----------
    wtk_dir : str
        Path to directory of WTK files with precipitation
    out_root : str
        Output path to directory for WTK files with precipitation rate
    var_attrs_path : str
        Path to WTK variable attribute path, if None use defaults
    log : bool
        Flag as to whether a log file should be saved during processing
    time_format : str
        Format of datetime stamp to use in filename
    process_dir : str
        Path to directory to temporarily process file into
    """
    create_dirs(out_root)
    try:
        # Find precipitation files
        precip_files = get_wtk_files(wtk_dir)
        precip_fnames = [os.path.basename(file)
                         for file in precip_files]
        # Find any precipitation rate files that have already been processed
        precip_rate_files = get_wtk_files(out_root)
        precip_rate_fnames = [os.path.basename(file)
                              for file in precip_rate_files
                              if os.path.basename(file) in precip_fnames]
        # Final all precipitation files that still need to be processed
        convert_files = [(i - 1, file)
                         for i, file in enumerate(precip_files)
                         if os.path.basename(file)
                         not in precip_rate_fnames]

        if convert_files:
            # Start time
            ts = time.time()
            s_time = None
            logger.info('Calculating precipitationrate_0m for {n} files in {d}'
                        .format(n=len(convert_files),
                                d=os.path.basename(wtk_dir)))

            for i, file in convert_files:
                file_name = os.path.basename(file)
                logger.info('Processing file: {:}'.format(file_name))

                total_precip, timestamp = get_precip_info(file)
                if i < 0:
                    precip_rate = np.zeros(total_precip.shape)
                else:
                    if s_time is None:
                        # Extract starting precipitation and timestamp
                        s_file = precip_files[i]
                        s_precip, s_time = get_precip_info(s_file)

                    # Calculate precipiration rate during timestep
                    dt = (timestamp - s_time).total_seconds() / 3600
                    precip_rate = (total_precip - s_precip) / dt
                    precip_rate[precip_rate < 0] = 0

                # Create new file with precip_rate instead of precip
                out_dir = timestamp.strftime('%Y-%m-%d')
                if not out_root.endswith(out_dir):
                    out_dir = os.path.join(out_root, out_dir)
                else:
                    out_dir = out_root

                create_dirs(out_dir)
                WRFtoWTK.run_precip_rate(file, out_dir, precip_rate,
                                         var_attrs_path=var_attrs_path,
                                         log=log,
                                         time_format=time_format,
                                         process_dir=process_dir)

                if precip_rate_fnames:
                    s_time = None
                else:
                    s_precip = total_precip
                    s_time = timestamp

            logger.info('- Total time to process files = {:.2f} hours'
                        .format(((time.time() - ts) / 3600)))
        else:
            logger.info('Precipitation rate calculated for all files')
    except Exception:
        logger.exception('Error calculating precipiation rates!')
        raise


def batch_precip_rate(wtk_root, out_root, models=None,
                      max_workers=None, var_attrs_path=None,
                      log=True, time_format='%Y-%m-%d_%H_%M_%S',
                      process_dir=None):
    """
    Convert precipitation to precipitation rate for all files in wtk_dir
    directory

    Parameters
    ----------
    wtk_root : str
        Root directory for WTK files
    out_root : str
        Root output directory
    models : list
        List of models to process
    max_workers : int | NoneType
        Number of workers to run in parallel, if None use number of
        available cores, if one run in serial
    var_attrs_path : str
        Path to WTK variable attribute path, if None use defaults
    log : bool
        Flag as to whether a log file should be saved during processing
    time_format : str
        Format of datetime stamp to use in filename
    process_dir : str
        Path to directory to temporarily process file into
    """
    kwargs = {"var_attrs_path": var_attrs_path,
              "log": log,
              "time_format": time_format,
              "process_dir": process_dir}

    if max_workers is None:
        max_workers = os.cpu_count()

    if models is None:
        models = get_file_dirs(wtk_root)
    else:
        models = [os.path.join(wtk_root, model) for model in models]

    create_dirs(out_root)

    if len(models) < 2:
        max_workers = 1

    if max_workers > 1:
        if len(models) < max_workers:
            max_workers = len(models)

        EXECUTOR = SpawnProcessPool
        with EXECUTOR(max_workers=max_workers, loggers=__name__) as executor:
            for wtk_dir in models:
                out_dir = os.path.join(out_root, os.path.basename(wtk_dir))
                executor.submit(calc_precip_rate, wtk_dir, out_dir, **kwargs)
    else:
        for wtk_dir in models:
            out_dir = os.path.join(out_root, os.path.basename(wtk_dir))
            calc_precip_rate(wtk_dir, out_dir, **kwargs)
