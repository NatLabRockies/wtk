# -*- coding: utf-8 -*-
"""
Module to process WRF output files
"""
import gc
import logging
import netCDF4 as nc
import numpy as np
import os
import pandas as pd
from warnings import warn

from rex.utilities.utilities import filename_timestamp
from wtk.utilities import calc_wind_spd_dir

logger = logging.getLogger(__name__)


def forward_average(array_in):
    """
    Average neighboring values in an array.
    Used to unstagger WRF variable values.

    Parameters
    ----------
    array_in : ndarray
        Input array, or array axis

    Returns
    -------
    ndarray
        Array of average values, length will be 1 less than array_in
    """
    return (array_in[:-1] + array_in[1:]) * 0.5


class WRF:
    """
    Class object to investigate WRF output files and extract WTK variables
    """

    def __init__(self, path_in, timestep=None):
        """
        Producess new class instance and imports netCDF dataset.

        Parameters
        ----------
        path_in : str
            Path to WRF netCDF file.
        timestep : int, optional
            Timestep to extract, if None assumes a single timestep exists in
            the .nc file, by default None
        """
        # pylint: disable=no-member
        self._dataset = nc.Dataset(path_in, mode='r')
        self._variables = None
        self._dimensions = None
        self._file_name = os.path.basename(path_in)
        if isinstance(timestep, int):
            timestep = [timestep]

        self._timestep = timestep

    def __repr__(self):
        return '{} for {}' .format(self.__class__.__name__,
                                   self._file_name)

    def __enter__(self):
        """
        Enter method to allow use of with
        """
        return self

    def __exit__(self, type, value, traceback):
        """
        Closes dataset on exiting with
        """
        self.close()

        if type is not None:
            raise

    def __getitem__(self, variable_name):
        """
        Exract variable 'variable_name' from dataset.

        Parameters
        ----------
        variable_name : str
            Variable key

        Returns
        -------
        out : ndarray
            2D array of variables values for a single time-step
        """
        if variable_name not in self:
            raise KeyError('{:} is not a valid variable'
                           .format(variable_name))

        if self._timestep is None:
            out = self._dataset.variables[variable_name][...]
        else:
            out = self._dataset.variables[variable_name][self._timestep]

        if isinstance(out, np.ma.MaskedArray):
            out = out.data

        return out

    def __contains__(self, variable_name):
        return variable_name in self.variables

    @property
    def variables(self):
        """
        List of variables available in WRF file

        Returns
        -------
        list
        """
        if self._variables is None:
            self._variables = sorted(self._dataset.variables)

        return self._variables

    @property
    def dimensions(self):
        """
        List of dimensions available in WRF file

        Returns
        -------
        list
        """
        if self._dimensions is None:
            self._dimensions = sorted(self._dataset.dimensions)

        return self._dimensions

    @property
    def get_lat_lon(self):
        """
        Extract lat and lon arrays

        Returns
        -------
        lat : ndarray
            Array of latitudes
        lon : ndarray
            Array of longitudes
        """
        lat = None
        for var in self.variables:
            if 'lat' in var.lower():
                lat = self[var]
                break

        if lat is None:
            raise ValueError("Latitude not in {:}".format(self._file_name))

        lon = None
        for var in self.variables:
            if 'lon' in var.lower():
                lon = self[var]
                break
        else:
            raise ValueError("Longitude not in {:}".format(self._file_name))

        return lat, lon

    @property
    def precip(self):
        """
        Calculate the surface precipitation rate

        Parameters
        ----------
        dt : float
            length of time step between wrf outputs in minutes

        Returns
        -------
        precip_rate : ndarray
            Array  of precipitation rates  in (mm/hr)
        """
        # Extract total accumulated Grid Scale Precipitation (mm)
        precip = self['RAINNC']

        if 'RAINC' in self:
            # Extract total accumulated Cumulus Precipitation (mm)
            precip += self['RAINC']

        return precip

    @property
    def rh(self):
        """
        Calculate the relative humidity at the surface in percent
        Fitting parameters taken from NCL WRF_RH/DCOMPUTERH subroutine

        Parameters
        ----------
        Q2 : ndarray
            Array of vapor pressue (QVAPOR) at 2m in kg/kg
        T2 : ndarray
            Array of temperature at 2m in K
        Psfc : ndarray
            Array of surface pressure in Pa

        Returns
        -------
        rh : ndarray
            Array of relative humidity at the surface in percent
        """
        # Extract the vapor pressue (QVAPOR) at 2m in kg/kg
        Q2 = self['Q2']
        # Extract temperature at 2m in K
        T2 = self['T2']
        # Extract the surface pressure in Pa
        Psfc = self['PSFC']

        rh = self.relative_humid(Q2, T2, Psfc)
        return rh

    @property
    def irradiance(self):
        """
        Extract irradiance variables

        Returns
        -------
        DNI : ndarray
            Array of Direct Normal Irradiance (W/m^2)
        DIF : ndarray
            Array of Diffuse Irradiance (W/m^2)
        GHI : ndarray
            Array of Global horizontal Irradiance, shortwave only (W/m^2)
        """
        # Extract Direct Normal Irriance (W/m^2)
        DNI = self['SWDDNI']
        # Extract Diffuse Irradiance (W/m^2)
        DIF = self['SWDDIF']
        # Extract Global Horizontal Irradiance, shortwave only (W/m^2)
        GHI = self['SWDOWN']

        # Check for anomolous DIF values
        if DIF.min() < 0:
            pos = np.where(DIF < 0)
            DNI[pos] = 0
            DIF[pos] = GHI[pos]

        return DNI, DIF, GHI

    @property
    def pressure(self):
        """
        Extract Pressure

        Returns
        -------
        ndarray
        """
        # Extract the perturbation pressure
        P = self['P']
        # Extract the base-state pressure
        PB = self['PB']

        return P + PB

    @property
    def potential_temperature(self):
        """
        Extract potential temperature

        Returns
        -------
        ndarray
        """
        return self['T'] + 300

    @property
    def temperature(self):
        """
        Compute Temperature Array in K at all pressure levels

        Returns
        -------
        ndarray
        """
        return self.potential_temperature * (self.pressure / 100000)**0.286

    @property
    def power(self):
        """
        Extract and convert POWER from W to MW

        Returns
        -------
        ndarray
        """
        return self['POWER'] / 1e6

    @staticmethod
    def _expand_dims(var_arr):
        """
        Expand dimesions of variable array if needed

        Parameters
        ----------
        var_arr : ndarray
            WRF variable array, if its 2D an axis will be added to make it 3D

        Returns
        -------
        var_arr : ndarray
            3D WRF variable array of shape (1, lat, lon)
        """
        if len(var_arr.shape) == 2:
            var_arr = np.expand_dims(var_arr, axis=0)

        return var_arr

    @staticmethod
    def relative_humid(Q2, T2, Psfc):
        """
        Calculate the relative humidity at the surface in percent
        Fitting parameters taken from NCL WRF_RH/DCOMPUTERH subroutine

        Parameters
        ----------
        Q2 : ndarray
            Array of vapor pressue (QVAPOR) at 2m in kg/kg
        T2 : ndarray
            Array of temperature at 2m in K
        Psfc : ndarray
            Array of surface pressure in Pa

        Returns
        -------
        rh : ndarray
            Array of relative humidity at the surface in percent
        """
        # Calculate the saturation vapor pressure (es) in Pa
        es = 611.2 * np.exp(17.27 * (T2 - 273.15) / (T2 - 29.65))
        # Calculate the mix ratio (ws) at the surface
        ws = (0.622 * es) / (Psfc - es)

        # Set any negative vapor pressures to 0
        Q2[Q2 < 0] = 0

        # Calculate relative humidity
        rh = Q2 / ws

        # Restrict range of relative humidity from 0 to 1
        rh[rh < 0] = 0
        rh[rh > 1] = 1

        return rh * 100

    @staticmethod
    def array_unstagger(array_in, axis):
        """
        Vectorized function to average neighboring values in an array along a
        given axis.

        Parameters
        ----------
        array_in : ndarray
            input array
        axis : int
            axis along which unstaggering (averaging) will be performed

        Returns
        -------
        ndarray
            Array of unstaggered values. Length along axis will be 1 less than
            array_in.
        """
        return np.apply_along_axis(forward_average, axis, array_in)

    @staticmethod
    def _calc_height(phb, hgt, ph):
        """
        Calculate array of WRF height values

        Parameters
        ----------
        phb : ndarray
            Array of base-state geopotentials (m^2/s^2)
        hgt : ndarray
            Array of terrain heights (m)
        ph : ndarray
            Array of perturbation geopotentials (m^2/s^2)

        Returns
        -------
        ndarray
            Array of height values in meters
        """

        if phb.shape != hgt.shape:
            # Make sure HGT array is the same shape and PHB and PH
            hgt = np.repeat(hgt, phb.shape[-3], axis=0)
            if len(phb.shape) == 4:
                hgt = np.expand_dims(hgt, axis=0)

        # Gravity (m/s^2)
        return (ph + phb) / 9.81 - hgt

    def calc_height(self, hgt_in=None):
        """
        Calculate height from the ground

        Parameters
        ----------
        hgt_in : str | ndarray, optional
            If string, path to .nc file with HGT array else ndarray of HGT
            data, by default None

        Returns
        ---------
        height_arr : ndarray
            4D array of heights above ground
        """
        # Base-state Geopotential(m^2/s^2)
        phb = self.array_unstagger(self['PHB'], axis=-3)
        # Perturbation Geopotential (m^2/s^2)
        ph = self.array_unstagger(self['PH'], axis=-3)
        # Terrain Height (m)
        if 'HGT' in self:
            hgt = self['HGT']
        elif hgt_in is not None:
            if isinstance(hgt_in, str):
                with WRF(hgt_in) as wrf_data:
                    hgt = wrf_data['HGT']
            else:
                hgt = hgt_in
        else:
            msg = ('"HGT" is needed to map pressure levels to height above'
                   'ground level!')
            logger.error(msg)
            raise RuntimeError(msg)

        return self._calc_height(phb, hgt, ph)

    def check_variables(self, check_vars=None, hgt_in=None):
        """
        Check variables against check_vars

        Parameters
        ----------
        check_vars : list
            List of expected variables.
            Default is variables needed for wrf_to_wtk
        hgt_in : str
            If string, path to .nc file with HGT array

        Returns
        -------
        missing_vars : list | NoneType
            List of missing variable names.
        """
        if check_vars is None:
            check_vars = ['Times', 'U', 'V', 'U10', 'V10', 'PH', 'PHB', 'HGT',
                          'T', 'P', 'PB', 'T2', 'PSFC', 'Q2', 'RAINNC',
                          'SWDOWN', 'SWDDNI', 'SWDDIF', 'RMOL']

        # If all check_vars are in self.variables
        available_vars = self.variables.copy()
        if hgt_in is not None:
            with WRF(hgt_in) as f:
                available_vars.extend(f.variables)

        vars_bool = np.in1d(check_vars, available_vars)
        if np.all(vars_bool):
            missing_vars = None
        else:
            missing_vars = [var for var in check_vars
                            if var not in available_vars]

        return missing_vars

    def get_dim_attrs(self, dims=None):
        """
        Extract dimension attributes from WRF output.

        Parameters
        ----------
        dims : list
            List of dimension names to extract that will produce:
            ['time', 'south_north', 'west_east', 'datelength']

        Returns
        -------
        dim_attrs: pandas.DataFrame
            Pandas dataframe of dimension attributes {name, size, isunlimited}
        """

        if dims is None:
            dims = ['Time', 'south_north', 'west_east', 'DateStrLen']
            names = ['time', 'south_north', 'west_east', 'datelength']
        else:
            names = ['time', 'south_north', 'west_east', 'datelength']

        if 'Times' in self:
            size = [self._dataset.dimensions[key].size for key in dims]
            unlimited = [self._dataset.dimensions[key].isunlimited()
                         for key in dims]
            df_data = {'size': size,
                       'isunlimited': unlimited}
        else:
            size = [1, ]
            size.extend([self._dataset.dimensions[dim].size
                         for dim in dims if dim not in ['Time', 'DateStrLen']])
            size.append(19)

            unlimited = [True, ]
            unlimited.extend([self._dataset.dimensions[dim].isunlimited()
                              for dim in dims
                              if dim not in ['Time', 'DateStrLen']])
            unlimited.append(False)

            df_data = {'size': size,
                       'isunlimited': unlimited}

        dim_attrs = pd.DataFrame(df_data, columns=['size', 'isunlimited'],
                                 index=names)
        return dim_attrs

    def get_time(self, time_format='%Y-%m-%d_%H_%M_%S'):
        """
        Extract time stamp string

        Parameters
        ----------
        time_format : str
            datetime timestamp format

        Returns
        -------
        times : ndarray
            Array of date time string entries
        """
        if 'Times' in self:
            # Extract date/time
            wrf_time = self['Times']
        else:
            if self._timestep is None:
                wrf_time = filename_timestamp(self._file_name,
                                              time_format=time_format)
                wrf_time = list(wrf_time.strftime('%Y-%m-%d_%H:%M:%S'))
                wrf_time = np.array([wrf_time], dtype='S1')
            else:
                raise RuntimeError('Could not extract timestamp for timestep')

        return wrf_time

    def close(self):
        """
        Close netCDF Dataset
        """
        if self._dataset.isopen():
            self._dataset.close()


class WRFLatLons(WRF):
    """
    Extract WRF Lat Lons and other static variables
    """

    def __init__(self, path_in, path_out, timestep=None):
        """
        Producess new class instance and imports netCDF dataset.

        Parameters
        ----------
        path_in : str
            Path to WRF netCDF file.
        out_path : str
            Path to .nc file to dump lat lon variables to
        timestep : int, optional
            Timestep to extract, if None assumes a single timestep exists in
            the .nc file, by default None
        """
        super().__init__(path_in, timestep=timestep)
        # pylint: disable=no-member
        self._nc_out = nc.Dataset(path_out, "w", format='NETCDF4',
                                  clobber=True)

    def close(self):
        """
        Close netCDF Dataset
        """
        if self._dataset.isopen():
            self._dataset.close()

        if self._nc_out.isopen():
            self._nc_out.close()

    def _transfer_global_attrs(self):
        """
        Transfer global / file attributes
        """
        self._nc_out.setncatts({k: self._dataset.getncattr(k)
                                for k in self._dataset.ncattrs()})
        logger.info('Global Attributes transfered')

    def _map_lat_lon(self):
        """
        Map latitude and longitude to variables and dimensions in nc file

        Returns
        -------
        variables : dict
            Mapping of output variables names to wrf variable names
        dimension : list
            List of dimensions to transfer
        """
        variables = {}
        dimensions = []
        for v in self._dataset.variables:
            dims = False
            v_name = v.lower()
            lat_lon_check = 'lat' in v_name or 'lon' in v_name
            if lat_lon_check and v_name.startswith(('x', 'l')):
                if '_' in v_name:
                    if v_name.endswith('m'):
                        variables[v] = v.split('_')[0]
                else:
                    variables[v] = v

                dims = True
            elif v in ['Z0', 'HGT']:
                variables[v] = v
                dims = True
            elif v == 'HGT_M':
                variables[v] = 'HGT'

            if dims:
                dimensions.extend(self._dataset.variables[v].dimensions)

        return variables, list(set(dimensions))

    def _transfer_dimensions(self, dimensions):
        """
        Transfer desired dimensions from WRF .nc file to output .nc file

        Parameters
        ----------
        dimension : list
            List of dimensions to transfer
        """
        for dname in dimensions:
            the_dim = self._dataset.dimensions[dname]
            size = None
            if dname != 'Time' or not the_dim.isunlimited():
                size = the_dim.size

            self._nc_out.createDimension(dname, size)
            logger.info('Dimension {} transfered'.format(dname))

    def _transfer_variables(self, variables):
        """
        Transfer desired variables from WRF .nc file to output .nc file

        Parameters
        ----------
        variables : dict
            Mapping of output variables names to wrf variable names
        """
        for v_name, out_name in variables.items():
            varin = self._dataset.variables[v_name]
            outVar = self._nc_out.createVariable(out_name,
                                                 varin.datatype,
                                                 varin.dimensions,
                                                 zlib=True)

            outVar.setncatts({k: varin.getncattr(k)
                              for k in varin.ncattrs()})
            outVar[:] = self[v_name]
            logger.info('{} transfered to {}'.format(v_name, out_name))

    @classmethod
    def extract(cls, wrf_path, out_path, timestep=None):
        """
        Producess new class instance and imports netCDF dataset.

        Parameters
        ----------
        wrf_path : str
            Path to WRF netCDF file
        out_path : str
            Path to .nc file to dump lat lon variables to
        timestep : int
            Timestep to extract
        """
        with cls(wrf_path, out_path, timestep=timestep) as wrf:
            logger.info('Transfering lat and lon variables from {} to {}'
                        .format(wrf_path, out_path))

            variables, dimensions = wrf._map_lat_lon()
            wrf._transfer_dimensions(dimensions)
            wrf._transfer_variables(variables)


class WRFHeights(WRF):
    """
    Base Class to compute variables and multiple heights
    """
    MIN_HEIGHT = 2

    def __init__(self, dataset, heights, timestep=None, height_arr=None,
                 hgt_in=None):
        """
        Parameters
        ----------
        dataset : str | netCDF4.Dataset
            Path to WRF netCDF file or Open .nc Dataset object for WRF .nc
            file to compute variables from
        heights : list
            List of hub-heights to compute variables at
        timestep : int, optional
            Timestep to extract, if None assumes a single timestep exists in
            the .nc file, by default None
        height_arr : ndarray, optional
            4D array mapping pressure levels to height above ground level,
            if None compute it, by default None
        hgt_in : str | ndarray, optional
            If string, path to .nc file with HGT array else ndarray of HGT
            data, by default None
        """
        if isinstance(dataset, str):
            super().__init__(dataset, timestep=timestep)
        else:
            self._dataset = dataset
            self._variables = None
            self._dimensions = None
            if isinstance(timestep, int):
                timestep = [timestep]

            self._timestep = timestep

        self._heights = self._check_heights(heights)
        if height_arr is None:
            self._height_arr = self.calc_height(hgt_in=hgt_in)
        else:
            self._height_arr = height_arr

        if len(self.height_arr.shape) == 4:
            self._min_h = np.ceil(self.height_arr[0, 0].max())
        elif len(self.height_arr.shape) == 3:
            self._min_h = np.ceil(self.height_arr[0].max())
        else:
            msg = ("'height_arr' must have 3 or 4 dimensions but has {} "
                   "dimensions!".format(len(self.height_arr.shape)))
            logger.error(msg)
            raise ValueError(msg)

        self._arr = None

    def __repr__(self):
        return '{} for {}' .format(self.__class__.__name__,
                                   self._dataset)

    @property
    def heights(self):
        """
        Hub-heights at which to compute desired variable

        Returns
        -------
        list
        """
        return self._heights

    @property
    def interp_heights(self):
        """
        Hub-heights at which to interp variables

        Returns
        -------
        list
        """
        return [h for h in self.heights if h != self.MIN_HEIGHT]

    @property
    def sub_heights(self):
        """
        Hub-heights below the minimum pressure level height above ground level

        Returns
        -------
        list
        """
        sub_heights = [h for h in self.heights
                       if self.MIN_HEIGHT < h < self._min_h]
        if all(h in sub_heights for h in self.heights):
            msg = ('The height above ground level at the lowest pressure '
                   'level ({}) is > all requested heights: {}!'
                   .format(self._min_h, self.heights))
            logger.error(msg)
            raise RuntimeError(msg)

        return sub_heights

    @property
    def height_arr(self):
        """
        4D array mapping pressure levels to height above ground level

        Returns
        -------
        ndarray
        """
        return self._height_arr

    @property
    def arr(self):
        """
        3D array of desired variable and desired hub-heights. Format should be:
        (height, lat, lon)

        Returns
        -------
        ndarray
        """
        return self._arr

    @arr.setter
    def arr(self, *h_arrays):
        """
        Update 3D array, should be of format: (height, lat, lon)

        Parameters
        ----------
        h_arrays : ndarray
            3D array of format (height, lat, lon) to combine with self._arr
        """
        self._arr = self.combine_levels(self._arr, *h_arrays)

    @classmethod
    def _check_heights(cls, heights):
        """
        Check desired hub-heights to ensure they are all above the minimum
        available height, provided as the class variable MIN_HEIGHT

        Parameters
        ----------
        heights : list
            List of heights to compute variables at

        Returns
        -------
        heights : list
            Sorted list of heights to compute variables at
        """
        heights = sorted(heights)
        for h in heights:
            if h < cls.MIN_HEIGHT:
                msg = ('{} is less than the minimum available hub-height {}m'
                       .format(h, cls.MIN_HEIGHT))
                logger.error(msg)
                raise ValueError(msg)

        return heights

    @classmethod
    def combine_levels(cls, base_array, *levels):
        """
        Add levels arrays to base_array.  All arrays must be (l, lat, lon)

        Parameters
        ----------
        base_array : ndarray
            Array to which levels should be added.
            base_array is an (l, lat, lon) array.
            If base_array is none, base_array is initialized from levels.

        Returns
        -------
        base_array : ndarray
            Updated array of dimensions (j, lat, lon) after adding levels
            to base_array
        """
        if base_array is None:
            base_array = np.vstack([*levels])
        else:
            base_array = np.vstack([base_array, *levels])

        return cls._expand_dims(base_array).astype(np.float32)

    @staticmethod
    def interp3D(var_array, h_array, heights):
        """
        Interpolate var_array to given level(s) based on h_array.
        Interpolation is linear and done for every 'z' column of [var, h] data.

        Parameters
        ----------
        var_array : ndarray
            Array of variable values
        h_array : ndarray
            Array of heigh values
        heights : float | list
            level or levels at which to interpolate

        Returns
        -------
        out_array : ndarray
            Array of interpolated values.
        """
        msg = 'Input arrays must be the same shape'
        assert var_array.shape == h_array.shape, msg

        h_min = h_array.min()
        h_max = h_array.max()
        height_check = (h_min < min(heights) and max(heights) < h_max)
        if not height_check:
            msg = ('Heights {} exceed the bounds of the pressure levels: '
                   '({}, {})'.format(heights, h_min, h_max))
            logger.error(msg)
            raise RuntimeError(msg)

        array_shape = var_array.shape

        # Reduce h_array and var_array shape to accomodate interpolation
        if len(array_shape) == 4:
            h_array = h_array[0]
            var_array = var_array[0]

        # Flatten h_array and var_array along lat, long axis
        h_array = h_array.reshape((array_shape[-3],
                                   np.product(array_shape[-2:]))).T
        var_array = var_array.reshape((array_shape[-3],
                                       np.product(array_shape[-2:]))).T

        # Interpolate each column of height and var to specified levels
        out_array = np.array([np.interp(heights, h, var)
                              for h, var in zip(h_array, var_array)])
        # Reshape out_array
        if isinstance(heights, (float, int)):
            out_array = out_array.T.reshape((1, array_shape[-2],
                                             array_shape[-1]))
        else:
            out_array = out_array.T.reshape((len(heights), array_shape[-2],
                                             array_shape[-1]))

        return out_array

    @classmethod
    def two_point_interp(cls, var_points, h_points, heights):
        """
        Linearly interpolate between two height levels

        Parameters
        ----------
        var_points : list
            List of variable arrays at h1 and h2
        h_points : list
            List of two height levels. Height levels can be floats or ndarrays
        heights : list
            List of height values at which to interpolate

        Returns
        -------
        ndarray
            Array of interpolated variable values
        """
        # Extract variable arrays from list
        v1, v2 = var_points

        if len(v1.shape) == 3:
            assert v1.shape[0] == 1, 'Array 1 cannot be reduced to 2D'
            v1 = v1[0]

        if len(v2.shape) == 3:
            assert v2.shape[0] == 1, 'Array 2 cannot be reduced to 2D'
            v2 = v2[0]

        # Extract height points from list
        h1, h2 = h_points

        # Calculate slope for every posiiton in variable arrays
        m = (v2 - v1) / (h2 - h1)
        # Calculate intercept for every position in variable arrays
        b = v1 - m * h1

        # Interpolate to prescribed levels
        return cls._expand_dims(np.array([m * h + b for h in heights]))

    def unstagger_var(self, var):
        """
        Extract and unstagger WRF variable values

        Parameters
        ----------
        var : str
            Name of variable to be unstaggered

        Returns
        -------
        ndarray
            Unstaggered array of variable values.
        """

        # Import Variable values from nc database instance
        array_in = self[var]

        # Determine axis to unstagger
        if "U" in var:
            axis = -1
        elif "V" in var:
            axis = -2
        else:  # PH, PHB, and W are staggered in the "z" direction
            axis = -3

        return self.array_unstagger(array_in, axis)

    def calc(self):
        """
        Calculate variable at desired hub-heights
        """

    @classmethod
    def calculate(cls, dataset, heights, timestep=None, height_arr=None,
                  hgt_in=None):
        """
        Calculate variable at desired hub-heights

        Parameters
        ----------
        dataset : netCDF4.Dataset
            Open .nc Dataset object for WRF .nc file to compute variables from
        heights : list
            List of hub-heights to compute variables at
        timestep : int, optional
            Timestep to extract, if None assumes a single timestep exists in
            the .nc file, by default None
        height_arr : ndarray, optional
            4D array mapping pressure levels to height above ground level,
            if None compute it, by default None
        hgt_in : str | ndarray, optional
            If string, path to .nc file with HGT array else ndarray of HGT
            data, by default None

        Returns
        -------
        ndarray
            3D array of shape (height, lat, lon)
        """
        wrf = cls(dataset, heights, timestep=timestep, height_arr=height_arr,
                  hgt_in=hgt_in)
        wrf.calc()

        return wrf.arr


class Pressure(WRFHeights):
    """
    Compute pressure in Pa at desired hub-heights
    """
    MIN_HEIGHT = 0

    def _get_surface_pressure(self):
        """
        Extract 2m Temperature
        """
        if 0 in self.heights:
            pressure = self._expand_dims(self['PSFC'])

            self.arr = pressure

    def _interp_pressure(self):
        """
        Calculate pressure in Pa at desired hub-heights (m)
        """
        heights = self.interp_heights.copy()
        # Calculate pressure (Pa)
        P_h = self.pressure

        # Check for levels outisde of h_array value range
        sub_heights = self.sub_heights.copy()
        if sub_heights:
            try:
                psfc = self['PSFC']
            except Exception as ex:
                msg = ('Surface pressure is required to interpolate'
                       'below minumum height level {}'.format(self._min_h))
                logger.error(msg)
                raise ValueError(msg) from ex

            for h in sub_heights:
                heights.remove(h)

            # Add in lowest valid height level
            heights = [self._min_h, ] + heights
            # Interpolate to valid height levels
            P_h = self.interp3D(P_h, self.height_arr, heights)

            P_sub_heights = self.two_point_interp([psfc, P_h[0]],
                                                  [0., heights[0]],
                                                  sub_heights)
            del psfc

            self.arr = (P_sub_heights, P_h[1:])
            del P_sub_heights
            del P_h
            gc.collect()
        else:
            self.arr = self.interp3D(P_h, self.height_arr, heights)

    def calc(self):
        """
        Calculate pressure in Pa at desired hub-heights (m)
        """
        self._get_surface_pressure()
        self._interp_pressure()


class Temperature(WRFHeights):
    """
    Compute Temperature in K at desired hub-heights
    """
    @property
    def temperature_2m(self):
        """
        Compute 2m tempearture

        Returns
        -------
        ndarray
        """
        return self['T2']

    def _get_temp_2m(self):
        """
        Extract 2m Temperature
        """
        if 2 in self.heights:
            temperature = self._expand_dims(self.temperature_2m)

            self.arr = temperature

    def _interp_temp(self):
        """
        Calculate temperature in K at desired hub-heights (m)
        """
        heights = self.interp_heights.copy()
        # Calculate temperature (K)
        T_h = self.temperature

        # Check for levels outisde of h_array value range
        sub_heights = self.sub_heights.copy()
        if sub_heights:
            try:
                T2 = self.temperature_2m
            except Exception as ex:
                msg = ('Temperature at 2m is required to interpolate'
                       'below minumum height level {}'.format(self._min_h))
                logger.error(msg)
                raise ValueError(msg) from ex

            for h in sub_heights:
                heights.remove(h)

            # Add in lowest valid height level
            heights = [self._min_h, ] + heights
            # Interpolate to valid height levels
            T_h = self.interp3D(T_h, self.height_arr, heights)

            T_sub_heights = self.two_point_interp([T2, T_h[0]],
                                                  [2., heights[0]],
                                                  sub_heights)
            del T2

            self.arr = (T_sub_heights, T_h[1:])
            del T_sub_heights
            del T_h
            gc.collect()
        else:
            self.arr = self.interp3D(T_h, self.height_arr, heights)

    def calc(self):
        """
        Calculate temperature in K at desired hub-heights (m)
        """
        self._get_temp_2m()
        self._interp_temp()


class PotentialTemperature(Temperature):
    """
    Compute Potential Temperature in K at desired hub-heights
    """
    @property
    def temperature(self):
        """
        Compute Temperature Array in K at all pressure levels

        Returns
        -------
        ndarray
        """
        return self.potential_temperature


class VirtualPotentialTemperature(Temperature):
    """
    Compute Virtual Potential Temperature in K at desired hub-heights
    """
    @staticmethod
    def virtual_potential_temperature(theta, rv, e=0.622):
        """
        Compute virtual potential temperature

        Parameters
        ----------
        theta : ndarray
            Potential Temperature (WRF T + 300)
        rv : ndarray
            Mixing ratio of water vapor (QVAPOR)
        e : float, optional
            The ratio of the gas constants of air and water vapor,
            by default 0.622

        Returns
        -------
        vpt : ndarray
            Virtual potential temperature
        """
        vpt = theta * (1 + rv / e) / (1 + rv)

        return vpt

    @property
    def temperature_2m(self):
        """
        Compute 2m virtual potential tempearture in K

        Returns
        -------
        ndarray
        """
        return self.virtual_potential_temperature(self['T2'], self['Q2'])

    @property
    def temperature(self):
        """
        Compute virtual potential temperature Array in K at all pressure levels

        Returns
        -------
        ndarray
        """
        T = self.virtual_potential_temperature(self.potential_temperature,
                                               self['QVAPOR'])

        return T


class WindSpeedDir(WRFHeights):
    """
    Compute wind speed (m/s) and direction (degree) at desired hub-heights (m)
    """
    MIN_HEIGHT = 10

    def __init__(self, dataset, heights, timestep=None, height_arr=None,
                 lat_lon=None):
        """
        Parameters
        ----------
        dataset : str | netCDF4.Dataset
            Path to WRF netCDF file or Open .nc Dataset object for WRF .nc
            file to compute variables from
        heights : list
            List of hub-heights to compute variables at
        timestep : int, optional
            Timestep to extract, if None assumes a single timestep exists in
            the .nc file, by default None
        height_arr : ndarray, optional
            4D array mapping pressure levels to height above ground level,
            if None compute it, by default None
        lat_lon : str, optional
            Path to .nc file with lat, lon and HGT arrays,
            by default None
        """
        if isinstance(dataset, str):
            super().__init__(dataset, timestep=timestep)
        else:
            self._dataset = dataset
            self._variables = None
            self._dimensions = None
            if isinstance(timestep, int):
                timestep = [timestep]

            self._timestep = timestep

        self._heights = self._check_heights(heights)
        if height_arr is None:
            self._height_arr = self.calc_height(hgt_in=lat_lon)
        else:
            self._height_arr = height_arr

        if len(self.height_arr.shape) == 4:
            self._min_h = np.ceil(self.height_arr[0, 0].max())
        elif len(self.height_arr.shape) == 3:
            self._min_h = np.ceil(self.height_arr[0].max())
        else:
            msg = ("'height_arr' must have 3 or 4 dimensions but has {} "
                   "dimensions!".format(len(self.height_arr.shape)))
            logger.error(msg)
            raise ValueError(msg)

        self._lat_lons = self._get_lat_lon(lat_lon=lat_lon)

        self._U = None
        self._V = None

    @property
    def U(self):
        """
        3D array of U wind vector at desired hub-heights. Format should be:
        (height, lat, lon)

        Returns
        -------
        ndarray
        """
        return self._U

    @U.setter
    def U(self, *U_arrays):
        """
        Update 3D U array, should be of format: (height, lat, lon)

        Parameters
        ----------
        h_arrays : ndarray
            3D array of format (height, lat, lon) to combine with self._arr
        """
        self._U = self.combine_levels(self._U, *U_arrays)

    @property
    def V(self):
        """
        3D array of V wind vector at desired hub-heights. Format should be:
        (height, lat, lon)

        Returns
        -------
        ndarray
        """
        return self._V

    @V.setter
    def V(self, *V_arrays):
        """
        Update 3D V array, should be of format: (height, lat, lon)

        Parameters
        ----------
        V_arrays : ndarray
            3D array of format (height, lat, lon) to combine with self._arr
        """
        self._V = self.combine_levels(self._V, *V_arrays)

    @property
    def get_cone(self):
        """
        Gets cone projection constant

        Returns
        -------
        cone : float
            Projection constant for rotation of U and V
        """
        map_proj = self._dataset.getncattr('MAP_PROJ')
        if map_proj == 1:
            try:
                true_lat1 = self._dataset.getncattr('TRUELAT1')
                true_lat2 = self._dataset.getncattr('TRUELAT2')
            except AttributeError:
                raise

            cone = self.calc_cone(true_lat1, true_lat2)
        else:
            cone = 1
        return cone

    @property
    def wind_speed_dir(self):
        """
        Compute wind speed and wind directions from U and V vectors at
        desired hub-heights

        Returns
        -------
        wind_speed : ndarray
            Wind speeds in m/s at desired hub-heights
        wind_directions : ndarray
            Wind direction in degree at desired hub-heights
        """
        wspd, wdir = calc_wind_spd_dir(self.U, self.V)

        return wspd, wdir

    @staticmethod
    def rotate_uv(u, v, lat, lon, cen_lon, cone):
        """
        Rotate U and V from projected grid to earth coordinates

        Parameters
        ----------
        u : ndarray
            Array of U values
        v : ndarray
            Array ov V values
        lat : ndarray
            Array of latitude values
        lon : ndarray
            Array of longitude values
        cen_lon : float
            The standard longitude around which the domain is projected
        cone : float
            Cone factor used in the projection

        Returns
        -------
        u_rot : ndarray
            Array of rotated U values
        v_rot : ndarray
            Array of rotated V values
        """
        lon_ca = lon - cen_lon
        # Ensure lon_ca sits between -180 and 180
        pos = lon_ca > 180
        lon_ca[pos] = lon_ca[pos] - 360
        pos = lon_ca < -180
        lon_ca[pos] = lon_ca[pos] + 360

        lon_cb = np.radians(lon_ca * cone)
        # correct between hemispheres
        pos = lat < 0
        lon_cb[pos] = -1 * lon_cb[pos]

        lon_ca = np.cos(lon_cb)
        lon_cb = np.sin(lon_cb)

        u_rot = v * lon_cb + u * lon_ca
        v_rot = v * lon_ca - u * lon_cb

        return u_rot, v_rot

    @staticmethod
    def calc_cone(true_lat1, true_lat2):
        """
        calculate cone projection constant from TRUELAT1 and TRUELAT2

        Parameters
        ----------
        true_lat1 : float
            First extra latitude used to define projection
        true_lat2 : float
            Second extra latitude used to define projection

        Returns
        -------
        cone : float
            Projection constant for rotation of U and V
        """
        bool_1 = (np.abs(true_lat1 - true_lat2) > 0.1)
        bool_2 = (np.abs(true_lat2 - 90) > 0.1)
        if bool_1 and bool_2:
            lat1 = np.log(np.cos(np.radians(true_lat1)))
            lat2 = np.log(np.cos(np.radians(true_lat2)))

            cone = lat1 - lat2
            lat1 = np.log(np.tan(np.radians(45 - np.abs(true_lat1 / 2))))
            lat2 = np.log(np.tan(np.radians(45 - np.abs(true_lat2 / 2))))

            cone = cone / (lat1 - lat2)
        else:
            cone = np.sin(np.radians(np.abs(true_lat1)))

        return cone

    def _get_lat_lon(self, lat_lon=None):
        """
        Extract lat and lon arrays, either from the given .nc file, or the
        WRF output .nc

        Parameters
        ----------
        lat_lon : str, optional
            Path to .nc file with lat, lon and HGT arrays,
            by default None

        Returns
        -------
        lat : ndarray
            2D array of latitudes
        lon : ndarray
            2D array of longitude
        """
        if lat_lon is not None:
            with WRF(lat_lon) as wrf_data:
                lat, lon = wrf_data.get_lat_lon
        else:
            lat, lon = self.get_lat_lon

        return lat, lon

    def uv_rotated(self, U, V):
        """
        Rotate U and V to earth coordinates

        Parameters
        ----------
        ten_meter : bool
            Extract and rotate U10 and V10
        lat_lon : str | ndarray
            If string, path to .nc file with lat and lon arrays
            Else list or ndarray of lat and lon arrays

        Returns
        -------
        U : ndarray
            Rotated U array, if not U10 array has been unstaggered
        V : ndarray
            Rotated V array, if not V10 array has been unstaggeredd
        """
        # 0 - Cylindrical Equidistant
        # 1 - Lambert
        # 2 - Polar Stereographic
        # 3 - Mercator
        # 4 - Gaussian
        # 5 - Polar-stereographic
        # 6 - Lat/Lon
        map_proj = self._dataset.getncattr('MAP_PROJ')

        if map_proj in (0, 3, 6):
            return U, V
        elif map_proj in (1, 2, 5):
            try:
                cen_lon = self._dataset.getncattr('STAND_LON')
            except AttributeError:
                try:
                    cen_lon = self._dataset.getncattr('CEN_LON')
                except AttributeError as ex:
                    raise ValueError('longitude attributes not found in {:}'
                                     .format(self._file_name)) from ex

            cone = self.get_cone
            lat, lon = self._lat_lons

            return self.rotate_uv(U, V, lat, lon, cen_lon, cone)
        else:
            raise RuntimeError('Cannot process map projection: {:}'
                               .format(map_proj))

    def _get_wind_10m(self):
        """
        Extract wind vectors (U and V) at 10m
        """
        if 10 in self.heights:
            U10 = self['U10']
            V10 = self['V10']

            U10, V10 = self.uv_rotated(U10, V10)

            self.U = self._expand_dims(U10)
            self.V = self._expand_dims(V10)

    def _interp_wind(self):
        """
        Interpolate wind vectors (U and V)to desired hub-heights
        """
        heights = self.interp_heights.copy()

        U_h = self.array_unstagger(self['U'], axis=-1)
        V_h = self.array_unstagger(self['V'], axis=-2)
        U_h, V_h = self.uv_rotated(U_h, V_h)

        sub_heights = self.sub_heights.copy()
        if sub_heights:
            try:
                U10 = self['U10']
                V10 = self['V10']
                U10, V10 = self.uv_rotated(U10, V10)
            except Exception as ex:
                msg = ('10 meter wind is required to interpolate below'
                       'minumum height level {}'.format(self._min_h))
                logger.error(msg)
                raise ValueError(msg) from ex

            for h in sub_heights:
                heights.remove(h)

            # Add in lowest valid height level
            heights = [self._min_h, ] + heights

            # Interpolate to valid height levels
            U_h = self.interp3D(U_h, self.height_arr, heights)
            U_sub_heights = self.two_point_interp([U10, U_h[0]],
                                                  [10., heights[0]],
                                                  sub_heights)
            del U10
            self.U = (U_sub_heights, U_h[1:])
            del U_sub_heights
            del U_h

            # Interpolate to valid height levels
            V_h = self.interp3D(U_h, self.height_arr, heights)
            V_sub_heights = self.two_point_interp([V10, V_h[0]],
                                                  [10., heights[0]],
                                                  sub_heights)
            del V10
            self.V = (V_sub_heights, V_h[1:])
            del V_sub_heights
            del V_h
            gc.collect()
        else:
            # Interpolate U and V to desired hub-heights
            self.U = self.interp3D(U_h, self.height_arr, heights)
            self.V = self.interp3D(V_h, self.height_arr, heights)

    def calc(self):
        """
        Calculate wind vectors (U and V) at desired hub-heights (m)
        """
        self._get_wind_10m()
        self._interp_wind()

    @classmethod
    def calculate(cls, dataset, heights, timestep=None, height_arr=None,
                  lat_lon=None):
        """
        Calculate variable at desired hub-heights

        Parameters
        ----------
        dataset : netCDF4.Dataset
            Open .nc Dataset object for WRF .nc file to compute variables from
        heights : list
            List of hub-heights to compute variables at
        timestep : int, optional
            Timestep to extract, if None assumes a single timestep exists in
            the .nc file, by default None
        height_arr : ndarray, optional
            4D array mapping pressure levels to height above ground level,
            if None compute it, by default None
        lat_lon : str, optional
            Path to .nc file with lat, lon and HGT arrays,
            by default None

        Returns
        -------
        wspd : ndarray
            3D array of wind speed of shape (height, lat, lon)
        wdir : ndarray
            3D array of wind direction of shape (height, lat, lon)
        """
        wrf = cls(dataset, heights, timestep=timestep, height_arr=height_arr,
                  lat_lon=lat_lon)
        wrf.calc()

        return wrf.wind_speed_dir


class VirticalWindSpeed(WRFHeights):
    """
    Compute water vapor mixing ration in kg/kg at desired hub-heights
    """
    MIN_HEIGHT = 10

    def _get_W10(self):
        """
        Extract 10m water vapor mixing ration in kg/kg
        """
        if 10 in self.heights:
            W10 = self['W10']
            if len(W10.shape) == 2:
                W10 = np.expand_dims(W10, axis=0)

            self.arr = W10

    def _interp_W(self):
        """
        Calculate water vapor mixing ration in kg/kg at desired hub-heights (m)
        """
        heights = self.interp_heights.copy()
        # Extract W
        W_h = self.array_unstagger(self['W'], axis=-3)

        # Check for levels outisde of h_array value range
        sub_heights = self.sub_heights.copy()
        if sub_heights:
            try:
                W10 = self['W10']
            except Exception as ex:
                msg = ('10m W is required to interpolate'
                       'below minumum height level {}'.format(self._min_h))
                logger.error(msg)
                raise ValueError(msg) from ex

            for h in sub_heights:
                heights.remove(h)

            # Add in lowest valid height level
            heights = [self._min_h, ] + heights
            # Interpolate to valid height levels
            W_h = self.interp3D(W_h, self.height_arr, heights)

            W_sub_heights = self.two_point_interp([W10, W_h[0]],
                                                  [0., heights[0]],
                                                  sub_heights)
            del W10

            self.arr = (W_sub_heights, W_h[1:])
            del W_sub_heights
            del W_h
            gc.collect()
        else:
            self.arr = self.interp3D(W_h, self.height_arr, heights)

    def calc(self):
        """
        Calculate water vapor mixing ration in kg/kg at desired hub-heights (m)
        """
        self._get_W10()
        self._interp_W()


class TKE(WRFHeights):
    """
    Compute turbulent kinetic energy at desired hub-heights
    """
    MIN_HEIGHT = 20

    def _interp_TKE(self):
        """
        Calculate the turbulent kinetic energy as QKE / 2
        at desired hub-heights (m)
        """
        # Check for levels outisde of h_array value range
        sub_heights = self.sub_heights.copy()
        if sub_heights:
            msg = ("Desired levels ({}) are below the minimum height"
                   " level: {} and will be extrapolated!"
                   .format(sub_heights, self._min_h))
            logger.warning(msg)
            warn(msg)

        # Calculate TKE at desired heights
        if 'QKE' in self:
            src = self['QKE']
        elif 'Q_SQ' in self:
            src = self.array_unstagger(self['Q_SQ'], axis=-3)
        else:
            msg = 'To compute TKE either QKE or Q_SQ must be output from WRF!'
            logger.error(msg)
            raise RuntimeError(msg)

        self.arr = self.interp3D(src / 2,
                                 self.height_arr,
                                 self.heights)
        del src
        gc.collect()

    def calc(self):
        """
        Calculate turbulent kinetic energy at desired hub-heights (m)
        """
        self._interp_TKE()


class QVAPOR(WRFHeights):
    """
    Compute water vapor mixing ration (QVAPOR) in kg/kg at desired hub-heights
    """
    MIN_HEIGHT = 2

    def _get_Q2(self):
        """
        Extract 10m water vapor mixing ration in kg/kg
        """
        if 2 in self.heights:
            Q2 = self['Q2']
            if len(Q2.shape) == 2:
                Q2 = np.expand_dims(Q2, axis=0)

            self.arr = Q2

    def _interp_QVAPOR(self):
        """
        Calculate water vapor mixing ration in kg/kg at desired hub-heights (m)
        """
        heights = self.interp_heights.copy()
        # Extract QVAPOR
        Q_h = self['QVAPOR']

        # Check for levels outisde of h_array value range
        sub_heights = self.sub_heights.copy()
        if sub_heights:
            try:
                Q2 = self['Q2']
            except Exception as ex:
                msg = ('2m QVAPOR (Q2) is required to interpolate'
                       'below minumum height level {}'.format(self._min_h))
                logger.error(msg)
                raise ValueError(msg) from ex

            for h in sub_heights:
                heights.remove(h)

            # Add in lowest valid height level
            heights = [self._min_h, ] + heights
            # Interpolate to valid height levels
            Q_h = self.interp3D(Q_h, self.height_arr, heights)

            Q_sub_heights = self.two_point_interp([Q2, Q_h[0]],
                                                  [0., heights[0]],
                                                  sub_heights)
            del Q2

            self.arr = (Q_sub_heights, Q_h[1:])
            del Q_sub_heights
            del Q_h
            gc.collect()
        else:
            self.arr = self.interp3D(Q_h, self.height_arr, heights)

    def calc(self):
        """
        Calculate water vapor mixing ration in kg/kg at desired hub-heights (m)
        """
        self._get_Q2()
        self._interp_QVAPOR()
