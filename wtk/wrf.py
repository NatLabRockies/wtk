"""
Module to process WRF output files
"""
import logging
import netCDF4 as nc
import numpy as np
import os
import pandas as pd

from rex.utilities.utilities import filename_timestamp

__all__ = ['forward_average', 'WRF']
logger = logging.getLogger(__name__)


def forward_average(array_in):
    """
    Average neighboring values in an array.
    Used to unstagger WRF variable values.

    Parameters
    ----------
    array_in : 'ndarray'
        Input array, or array axis

    Returns
    -------
    'ndarray'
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
        path_in : 'str'
            Path to WRF netCDF file.
        timestep : int
            Timestep to extract
        """
        # pylint: disable=no-member
        self._dataset = nc.Dataset(path_in, mode='r')
        self.variables = sorted(list(self._dataset.variables.keys()))
        self.dimensions = sorted(list(self._dataset.dimensions.keys()))
        self._file_name = os.path.basename(path_in)
        if timestep is None:
            self._timestep = None
        else:
            self._timestep = [timestep]

    def __repr__(self):
        return '{n} for {f}' .format(n=self.__class__.__name__,
                                     f=self._file_name)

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
        variable_name : 'str'
            Variable key

        Returns
        -------
        'netCDF4.Dataset.variables'
            variable instance from dataset, to get values call [:]
        """
        if variable_name not in self.variables:
            raise KeyError('{:} is not a valid variable'
                           .format(variable_name))

        if self._timestep is None:
            out = self._dataset.variables[variable_name][...]
        else:
            out = self._dataset.variables[variable_name][self._timestep]

        if isinstance(out, np.ma.MaskedArray):
            out = out.data

        return out

    @property
    def get_cone(self):
        """
        Gets cone projection constant

        Returns
        -------
        cone : 'float'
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
    def get_lat_lon(self):
        """
        Extract lat and lon arrays

        Returns
        -------
        lat : 'ndarray'
            Array of latitudes
        lon : 'ndarray'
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
    def calc_precip(self):
        """
        Calculate the surface precipitation rate

        Parameters
        ----------
        dt : 'float'
            length of time step between wrf outputs in minutes

        Returns
        -------
        precip_rate : 'ndarray'
            Array  of precipitation rates  in (mm/hr)
        """
        # Extract total accumulated Grid Scale Precipitation (mm)
        precip = self['RAINNC']

        if 'RAINC' in self.variables:
            # Extract total accumulated Cumulus Precipitation (mm)
            precip += self['RAINC']

        return precip

    @property
    def calc_rh(self):
        """
        Calculate the relative humidity at the surface in percent
        Fitting parameters taken from NCL WRF_RH/DCOMPUTERH subroutine

        Parameters
        ----------
        Q2 : 'ndarray'
            Array of vapor pressue (QVAPOR) at 2m in kg/kg
        T2 : 'ndarray'
            Array of temperature at 2m in K
        Psfc : 'ndarray'
            Array of surface pressure in Pa

        Returns
        -------
        rh : 'ndarray'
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
    def get_irradiance(self):
        """
        Extract irradiance variables

        Returns
        -------
        DNI : 'ndarray'
            Array of Direct Normal Irradiance (W/m^2)
        DIF : 'ndarray'
            Array of Diffuse Irradiance (W/m^2)
        GHI : 'ndarray'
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

    @staticmethod
    def get_height(phb, hgt, ph):
        """
        Calculate array of WRF height values

        Parameters
        ----------
        phb : 'ndarray'
            Array of base-state geopotentials (m^2/s^2)
        hgt : 'ndarray'
            Array of terrain heights (m)
        ph : 'ndarray'
            Array of perturbation geopotentials (m^2/s^2)

        Returns
        -------
        'ndarray'
            Array of height values in meters
        """

        if phb.shape != hgt.shape:
            # Make sure HGT array is the same shape and PHB and PH
            hgt = np.repeat(hgt, phb.shape[-3], axis=0)
            if len(phb.shape) == 4:
                hgt = np.expand_dims(hgt, axis=0)

        # Gravity (m/s^2)
        return (ph + phb) / 9.81 - hgt

    @staticmethod
    def relative_humid(Q2, T2, Psfc):
        """
        Calculate the relative humidity at the surface in percent
        Fitting parameters taken from NCL WRF_RH/DCOMPUTERH subroutine

        Parameters
        ----------
        Q2 : 'ndarray'
            Array of vapor pressue (QVAPOR) at 2m in kg/kg
        T2 : 'ndarray'
            Array of temperature at 2m in K
        Psfc : 'ndarray'
            Array of surface pressure in Pa

        Returns
        -------
        rh : 'ndarray'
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
    def combine_levels(base_array, *levels):
        """
        Add levels arrays to base_array.  All arrays must be (l, lat, lon)

        Parameters
        ----------
        base_array : 'ndarray'
            Array to which levels should be added.
            base_array is an (l, lat, lon) array.
            If base_array is none, base_array is initialized from levels.

        Returns
        -------
        base_array : 'ndarray'
            Updated array of dimensions (j, lat, lon) after adding levels
            to base_array
        """
        if base_array is None:
            base_array = np.vstack([*levels])
        else:
            base_array = np.vstack([base_array, *levels])

        return base_array

    @staticmethod
    def wind_spd_dir(u_array, v_array):
        """
        Calculate wind speed and direction from U and V wind components

        Parameters
        ----------
        u_array : 'ndarray'
            Array of U wind components
        v_array : 'ndarray'
            Array of V wind components

        Returns
        -------
        wspd : 'ndarray'
            Array of wind speed values
        wdir : 'ndarray'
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

    @staticmethod
    def calc_cone(true_lat1, true_lat2):
        """
        calculate cone projection constant from TRUELAT1 and TRUELAT2

        Parameters
        ----------
        true_lat1 : 'float'
            First extra latitude used to define projection
        true_lat2 : 'float'
            Second extra latitude used to define projection

        Returns
        -------
        cone : 'float'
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

    @staticmethod
    def array_unstagger(array_in, axis):
        """
        Vectorized function to average neighboring values in an array along a
        given axis.

        Parameters
        ----------
        array_in : 'ndarray'
            input array
        axis : 'int'
            axis along which unstaggering (averaging) will be performed

        Returns
        -------
        'ndarray'
            Array of unstaggered values. Length along axis will be 1 less than
            array_in.
        """
        return np.apply_along_axis(forward_average, axis, array_in)

    @staticmethod
    def interp3D(var_array, h_array, levels):
        """
        Interpolate var_array to given level(s) based on h_array.
        Interpolation is linear and done for every 'z' column of [var, h] data.

        Parameters
        ----------
        var_array : 'ndarray'
            Array of variable values
        h_array : 'ndarray'
            Array of heigh values
        levels : 'float' | 'list'
            level or levels at which to interpolate

        Returns
        -------
        out_array : 'ndarray'
            Array of interpolated values.
        """
        msg = 'Input arrays must be the same shape'
        assert var_array.shape == h_array.shape, msg

        msg = ('level in levels is outside the',
               'height range in h_array')
        assert (h_array.min() < min(levels)
                and max(levels) < h_array.max()), ' '.join(msg)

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
        out_array = np.array([np.interp(levels, h, var)
                              for h, var in zip(h_array, var_array)])
        # Reshape out_array
        if isinstance(levels, (float, int)):
            out_array = out_array.T.reshape((1, array_shape[-2],
                                             array_shape[-1]))
        else:
            out_array = out_array.T.reshape((len(levels), array_shape[-2],
                                             array_shape[-1]))

        return out_array

    @staticmethod
    def two_point_interp(var_points, h_points, levels):
        """
        Linearly interpolate between two height levels

        Parameters
        ----------
        var_points : 'list'
            List of variable arrays at h1 and h2
        h_points : 'list'
            List of two height levels. Height levels can be floats or ndarrays
        levels : 'list'
            List of height values at which to interpolate

        Returns
        -------
        'ndarray'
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
        return np.array([m * level + b for level in levels])

    @staticmethod
    def rotate_uv(u, v, lat, lon, cen_lon, cone):
        """
        Rotate U and V from projected grid to earth coordinates

        Parameters
        ----------
        u : 'ndarray'
            Array of U values
        v : 'ndarray'
            Array ov V values
        lat : 'ndarray'
            Array of latitude values
        lon : 'ndarray'
            Array of longitude values
        cen_lon : 'float'
            The standard longitude around which the domain is projected
        cone : 'float'
            Cone factor used in the projection

        Returns
        -------
        u_rot : 'ndarray'
            Array of rotated U values
        v_rot : 'ndarray'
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

    def unstagger_var(self, var):
        """
        Extract and unstagger WRF variable values

        Parameters
        ----------
        var : 'str'
            Name of variable to be unstaggered

        Returns
        -------
        'ndarray'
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

    def check_variables(self, check_vars=None, hgt_in=None):
        """
        Check variables against check_vars

        Parameters
        ----------
        check_vars : 'list'
            List of expected variables.
            Default is variables needed for wrf_to_wtk
        hgt_in : 'str'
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
        dims : 'list'
            List of dimension names to extract that will produce:
            ['time', 'south_north', 'west_east', 'datelength']

        Returns
        -------
        dim_attrs: 'Pandas.DataFrame'
            Pandas dataframe of dimension attributes {name, size, isunlimited}
        """

        if dims is None:
            dims = ['Time', 'south_north', 'west_east', 'DateStrLen']
            names = ['time', 'south_north', 'west_east', 'datelength']
        else:
            names = ['time', 'south_north', 'west_east', 'datelength']

        if 'Times' in self.variables:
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
        time_format : 'str'
            datetime timestamp format

        Returns
        -------
        times : 'ndarray'
            Array of date time string entries
        """
        if 'Times' in self.variables:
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

    def calc_height(self, hgt_in=None):
        """
        Calculate height from the ground

        Parameters
        ----------
        hgt_in : 'str' | 'ndarray'
            If string, path to .nc file with HGT array
            Else ndarray of HGT data

        Returns
        ---------
        height : 'ndarray'
            4D array of heights above ground
        """
        # Base-state Geopotential(m^2/s^2)
        phb = self.array_unstagger(self['PHB'], axis=-3)
        # Perturbation Geopotential (m^2/s^2)
        ph = self.array_unstagger(self['PH'], axis=-3)
        # Terrain Height (m)
        if 'HGT' in self.variables:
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

        height = self.get_height(phb, hgt, ph)
        return height

    def uv_rotated(self, ten_meter=False, lat_lon=None):
        """
        Rotate U and V to earth coordinates

        Parameters
        ----------
        ten_meter : 'bool'
            Extract and rotate U10 and V10
        lat_lon : 'str' | 'ndarray'
            If string, path to .nc file with lat and lon arrays
            Else list or ndarray of lat and lon arrays

        Returns
        -------
        U : 'ndarray'
            Rotated U array, if not U10 array has been unstaggered
        V : 'ndarray'
            Rotated V array, if not V10 array has been unstaggeredd
        """
        if ten_meter:
            U = self['U10']
            V = self['V10']
        else:
            U = self.array_unstagger(self['U'], axis=-1)
            V = self.array_unstagger(self['V'], axis=-2)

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
            if lat_lon is not None:
                if isinstance(lat_lon, str):
                    with WRF(lat_lon) as wrf_data:
                        lat, lon = wrf_data.get_lat_lon
                else:
                    lat, lon = lat_lon
            else:
                lat, lon = self.get_lat_lon

            try:
                cen_lon = self._dataset.getncattr('STAND_LON')
            except AttributeError:
                try:
                    cen_lon = self._dataset.getncattr('CEN_LON')
                except AttributeError:
                    raise ValueError('longitude attributes not found in {:}'
                                     .format(self._file_name))

            cone = self.get_cone

            return self.rotate_uv(U, V, lat, lon, cen_lon, cone)
        else:
            raise RuntimeError('Cannot process map projection: {:}'
                               .format(map_proj))

    def calc_wind_spd_dir(self, levels, h_array=None, rotate=True,
                          lat_lon=None):
        """
        Calculate wind speed and direction at the prescribed height levels (m)

        Parameters
        ----------
        levels : 'list'
            height levels at which to calculate wind speed and direction
        h_array : 'ndarray'
            4D array of heights above ground
        rotate : 'bool'
            Rotate U and V prior to calculation of wind speed and direction
        lat_lon : 'str' | 'ndarray'
            If string, path to .nc file with lat and lon arrays
            Else list or ndarray of lat and lon arrays

        Returns
        -------
        wspd : 'ndarray'
            4D array of wind speeds (m/s) at desired levels (m)
        wdir : 'ndarray'
            4D array of wind directions (m/s) at desired levels (m)
        """
        levels = sorted(levels)
        for level in levels:
            if level < 10:
                msg = ('{:} is less than 10m,'.format(level),
                       'the minimum hub height for wind')
                raise ValueError(' '.join(msg))

        # 10 meters is below first level in WRF height array
        if 10 in levels:
            # Extract U and V at 10m
            if rotate:
                U, V = self.uv_rotated(ten_meter=True, lat_lon=lat_lon)
            else:
                U = self['U10']
                V = self['V10']

            if len(U.shape) == 2:
                U = np.expand_dims(U, axis=0)

            if len(V.shape) == 2:
                V = np.expand_dims(V, axis=0)

            # Remove 10 from levels before interpolation
            levels = [level for level in levels if level != 10]
        else:
            U = None
            V = None

        if levels:
            if rotate:
                U_h, V_h = self.uv_rotated(ten_meter=False, lat_lon=lat_lon)
            else:
                # Extract and unstagger U and V
                U_h = self.array_unstagger(self['U'], axis=-1)
                V_h = self.array_unstagger(self['V'], axis=-2)

            # Calculate height array if needed
            if h_array is None:
                h_array = self.calc_height(hgt_in=lat_lon)

            # Check for levels outisde of h_array value range
            sub_levels = [level for level in levels if level < h_array.min()]
            if sub_levels:
                try:
                    if rotate:
                        U10, V10 = self.uv_rotated(ten_meter=True,
                                                   lat_lon=lat_lon)
                    else:
                        U10 = self['U10']
                        V10 = self['V10']
                except Exception:
                    msg = ('10 meter wind is required to interpolate below',
                           'minumum height level {:}'.format(h_array.min()))
                    raise ValueError(' '.join(msg))

                for level in sub_levels:
                    levels.remove(level)

                # Add in lowest valid height level
                levels = [np.ceil(h_array[0, 0].max()), ] + levels

                # Interpolate to valid height levels
                U_h = self.interp3D(U_h, h_array, levels)
                U_sub_levels = self.two_point_interp([U10, U_h[0]],
                                                     [10., levels[0]],
                                                     sub_levels)
                del U10
                U = self.combine_levels(U, U_sub_levels, U_h[1:])
                del U_sub_levels
                del U_h

                # Interpolate to valid height levels
                V_h = self.interp3D(V_h, h_array, levels)
                V_sub_levels = self.two_point_interp([V10, V_h[0]],
                                                     [10., levels[0]],
                                                     sub_levels)
                del V10
                V = self.combine_levels(V, V_sub_levels, V_h[1:])
                del V_sub_levels
                del V_h
            else:
                # Interpolate U and V to prescribed height levels
                U_h = self.interp3D(U_h, h_array, levels)
                U = self.combine_levels(U, U_h)
                del U_h

                V_h = self.interp3D(V_h, h_array, levels)
                V = self.combine_levels(V, V_h)
                del V_h

        # Calculate wind speed and direction
        wind_speed, wind_dir = self.wind_spd_dir(U, V)

        return wind_speed, wind_dir

    def calc_P(self, levels, h_array=None, hgt_in=None):
        """
        Calculate pressure (Pa) at prescribed height levels (m)

        Parameters
        ----------
        levels : 'list'
            height levels at which to extract/interpolate pressure
        h_array : 'ndarray'
            4D array of heights above ground
        hgt_in : 'str' | 'ndarray'
            If string, path to .nc file with HGT array
            Else ndarray of HGT data

        Returns
        -------
        pressure: 'ndarray'
            4D array of pressures (Pa) at desired levels (m)
        """
        levels = sorted(levels)
        # Surface pressure is saved as PSFC
        if 0 in levels:
            # Extract surface pressure
            pressure = self['PSFC']
            if len(pressure.shape) == 2:
                pressure = np.expand_dims(pressure, axis=0)
            # Remove 0 from levels before interpolation
            levels = [level for level in levels if level != 0]
        else:
            pressure = None

        if levels:
            P_h = self.pressure

            # Calculate height array if needed
            if h_array is None:
                h_array = self.calc_height(hgt_in=hgt_in)

            # Check for levels outisde of h_array value range
            sub_levels = [level for level in levels if level < h_array.min()]
            if sub_levels:
                try:
                    Psfc = self['PSFC']
                except Exception:
                    msg = ('Surface pressure is required to interpolate below',
                           'minumum height level {:}'.format(h_array.min()))
                    raise ValueError(' '.join(msg))

                for level in sub_levels:
                    levels.remove(level)

                # Add in lowest valid height level
                levels = [np.ceil(h_array[0, 0].max()), ] + levels
                # Interpolate to valid height levels
                P_h = self.interp3D(P_h, h_array, levels)

                P_sub_levels = self.two_point_interp([Psfc, P_h[0]],
                                                     [0., levels[0]],
                                                     sub_levels)
                del Psfc

                pressure = self.combine_levels(pressure, P_sub_levels, P_h[1:])
                del P_sub_levels
                del P_h
            else:
                P_h = self.interp3D(P_h, h_array, levels)
                pressure = self.combine_levels(pressure, P_h)
                del P_h

        return pressure

    def calc_T(self, levels, h_array=None, hgt_in=None):
        """
        Calculate temperature in K at prescribed height levels (m)

        Parameters
        ----------
        levels : 'list'
            height levels at which to calculate temperatures
        h_array : 'ndarray'
            4D array of heights above ground
        hgt_in : 'str' | 'ndarray'
            If string, path to .nc file with HGT array
            Else ndarray of HGT data

        Returns
        -------
        temperature: 'ndarray'
            4D array of temperature at desired levels (K)
        """
        levels = sorted(levels)
        for level in levels:
            if level < 2:
                msg = ('{:} is less than 2m, the minimum'.format(level),
                       'height for temperature')
                raise ValueError(' '.join(msg))

        # Surface (2m) temperature is saved seperately
        if 2 in levels:
            # Extract temperature at 2m
            temperature = self['T2']
            if len(temperature.shape) == 2:
                temperature = np.expand_dims(temperature, axis=0)

            # Remove 2 from levels before interpolation
            levels = [level for level in levels if level != 2]
        else:
            temperature = None

        if levels:
            # Calculate temperature (K)
            T_h = self.potential_temperature * (self.pressure / 100000)**0.286

            # Calculate height array if needed
            if h_array is None:
                h_array = self.calc_height(hgt_in=hgt_in)

            # Check for levels outisde of h_array value range
            sub_levels = [level for level in levels if level < h_array.min()]
            if sub_levels:
                try:
                    T2 = self['T2']
                except Exception:
                    msg = ('Temperature at 2m is required to interpolate',
                           'below minumum height level',
                           '{:}'.format(h_array.min()))
                    raise ValueError(' '.join(msg))

                for level in sub_levels:
                    levels.remove(level)

                # Add in lowest valid height level
                levels = [np.ceil(h_array[0, 0].max()), ] + levels
                # Interpolate to valid height levels
                T_h = self.interp3D(T_h, h_array, levels)

                T_sub_levels = self.two_point_interp([T2, T_h[0]],
                                                     [2., levels[0]],
                                                     sub_levels)
                del T2

                temperature = self.combine_levels(temperature, T_sub_levels,
                                                  T_h[1:])
                del T_sub_levels
                del T_h
            else:
                T_h = self.interp3D(T_h, h_array, levels)
                temperature = self.combine_levels(temperature, T_h)
                del T_h

        return temperature

    def calc_potential_temperature(self, levels, h_array=None, hgt_in=None):
        """
        Calculate potential temperature at prescribed height levels (m)

        Parameters
        ----------
        levels : list
            height levels at which to calculate potential temperatures
        h_array : ndarray
            4D array of heights above ground
        hgt_in : str | ndarray
            If string, path to .nc file with HGT array
            Else ndarray of HGT data

        Returns
        -------
        pot_temp: ndarray
            4D array of potential temperature at desired levels
        """
        levels = sorted(levels)
        for level in levels:
            if level < 2:
                msg = ('{:} is less than 2m, the minimum'.format(level),
                       'height for potential temperature')
                raise ValueError(' '.join(msg))

        # Surface (2m) temperature is saved seperately
        if 2 in levels:
            # Extract temperature at 2m
            pot_temp = self['T2']
            if len(pot_temp.shape) == 2:
                pot_temp = np.expand_dims(pot_temp, axis=0)

            # Remove 2 from levels before interpolation
            levels = [level for level in levels if level != 2]
        else:
            pot_temp = None

        if levels:
            temp_h = self.potential_temperature

            # Calculate height array if needed
            if h_array is None:
                h_array = self.calc_height(hgt_in=hgt_in)

            # Check for levels outisde of h_array value range
            sub_levels = [level for level in levels if level < h_array.min()]
            if sub_levels:
                try:
                    T2 = self['T2']
                except Exception as ex:
                    msg = ('Temperature at 2m is required to interpolate',
                           'below minumum height level',
                           '{:}'.format(h_array.min()))
                    raise ValueError(' '.join(msg)) from ex

                for level in sub_levels:
                    levels.remove(level)

                # Add in lowest valid height level
                levels = [np.ceil(h_array[0, 0].max()), ] + levels
                # Interpolate to valid height levels
                temp_h = self.interp3D(temp_h, h_array, levels)

                temp_sub_levels = self.two_point_interp([T2, temp_h[0]],
                                                        [2., levels[0]],
                                                        sub_levels)
                del T2

                pot_temp = self.combine_levels(pot_temp, temp_sub_levels,
                                               temp_h[1:])
                del temp_sub_levels
                del temp_h
            else:
                temp_h = self.interp3D(temp_h, h_array, levels)
                pot_temp = self.combine_levels(pot_temp, temp_h)
                del temp_h

        return pot_temp

    def calc_virtual_potential_temperature(self, levels, h_array=None,
                                           hgt_in=None):
        """
        Calculate virtual potential temperature at prescribed height levels (m)

        Parameters
        ----------
        levels : list
            height levels at which to calculate potential temperatures
        h_array : ndarray
            4D array of heights above ground
        hgt_in : str | ndarray
            If string, path to .nc file with HGT array
            Else ndarray of HGT data

        Returns
        -------
        pot_temp: ndarray
            4D array of virutal potential temperature at desired levels
        """
        levels = sorted(levels)
        for level in levels:
            if level < 2:
                msg = ('{:} is less than 2m, the minimum'.format(level),
                       'height for virtual potential temperature')
                raise ValueError(' '.join(msg))

        # Surface (2m) temperature is saved seperately
        if 2 in levels:
            vp_temp = self.virtual_potential_temperature(
                self['T2'], self['Q2'])
            if len(vp_temp.shape) == 2:
                vp_temp = np.expand_dims(vp_temp, axis=0)

            # Remove 2 from levels before interpolation
            levels = [level for level in levels if level != 2]
        else:
            vp_temp = None

        if levels:
            temp_h = self.potential_temperature
            rv = self['QVAPOR']
            vp_temp_h = self.virtual_potential_temperature(temp_h, rv)
            del temp_h
            del rv

            # Calculate height array if needed
            if h_array is None:
                h_array = self.calc_height(hgt_in=hgt_in)

            # Check for levels outisde of h_array value range
            sub_levels = [level for level in levels if level < h_array.min()]
            if sub_levels:
                try:
                    vp_temp2 = self.virtual_potential_temperature(
                        self['T2'], self['Q2'])
                except Exception as ex:
                    msg = ('Temperature and QVAPOR at 2m is required to '
                           'interpolate below minumum height level {:}'
                           .format(h_array.min()))
                    raise ValueError(msg) from ex

                for level in sub_levels:
                    levels.remove(level)

                # Add in lowest valid height level
                levels = [np.ceil(h_array[0, 0].max()), ] + levels
                # Interpolate to valid height levels
                vp_temp_h = self.interp3D(vp_temp_h, h_array, levels)

                vp_temp_sub_levels = self.two_point_interp(
                    [vp_temp2, vp_temp_h[0]],
                    [2., levels[0]],
                    sub_levels)
                del vp_temp2

                vp_temp = self.combine_levels(vp_temp, vp_temp_sub_levels,
                                              vp_temp_h[1:])
                del vp_temp_sub_levels
                del vp_temp_h
            else:
                vp_temp_h = self.interp3D(vp_temp_h, h_array, levels)
                vp_temp = self.combine_levels(vp_temp, vp_temp_h)
                del vp_temp_h

        return vp_temp

    def extract_W(self, levels, h_array=None, hgt_in=None):
        """
        Extract W (vertical wind vector) at prescribed height levels (m)

        Parameters
        ----------
        levels : 'list'
            height levels at which to calculate temperatures
        h_array : 'ndarray'
            4D array of heights above ground
        hgt_in : 'str' | 'ndarray'
            If string, path to .nc file with HGT array
            Else ndarray of HGT data

        Returns
        -------
        W : 'ndarray'
            4D array of W at desired levels
        """
        levels = sorted(levels)

        # Calculate height array if needed
        if h_array is None:
            h_array = self.calc_height(hgt_in=hgt_in)

        # Check for levels outisde of h_array value range
        sub_levels = [level for level in levels if level < h_array.min()]
        if sub_levels:
            msg = ("Desired levels ({}) are below the minimum height"
                   " level: {} and thus cannot be extracted!"
                   .format(sub_levels, h_array.min()))
            logger.error(msg)
            raise ValueError(msg)

        W = self.array_unstagger(self['W'], axis=-3)
        W = self.interp3D(W, h_array, levels)

        return W

    def calc_TKE(self, levels, h_array=None, hgt_in=None):
        """
        Calculate the turbulent kinetic energy as QKE / 2
        at prescribed height levels (m)

        Parameters
        ----------
        levels : list
            height levels at which to extract/interpolate pressure
        h_array : ndarray
            4D array of heights above ground
        hgt_in : str | ndarray
            If string, path to .nc file with HGT array
            Else ndarray of HGT data

        Returns
        -------
        tke : ndarray
            4D array of turbulent kinetic energy (Pa) at desired levels (m)
        """
        levels = sorted(levels)
        # Extract the QKE
        tke = self['QKE'] / 2

        # Calculate height array if needed
        if h_array is None:
            h_array = self.calc_height(hgt_in=hgt_in)

        tke = self.interp3D(tke, h_array, levels)

        return tke

    def close(self):
        """
        Close netCDF Dataset
        """
        if self._dataset.isopen():
            self._dataset.close()

    @classmethod
    def extract_lat_lon(cls, wrf_path, out_path, timestep=None):
        """
        Producess new class instance and imports netCDF dataset.

        Parameters
        ----------
        wrf_path : 'str'
            Path to WRF netCDF file
        out_path : str
            Path to .nc file to dump lat lon variables to
        timestep : int
            Timestep to extract
        """
        with cls(wrf_path, timestep=timestep) as wrf:
            # pylint: disable=no-member
            with nc.Dataset(out_path, "w", format='NETCDF4',
                            clobber=True) as nc_out:
                logger.info('Transfering lat and lon variables from {} to {}'
                            .format(wrf_path, out_path))
                nc_out.setncatts({k: wrf._dataset.getncattr(k)
                                  for k in wrf._dataset.ncattrs()})
                logger.info('Global Attributes transfered')

                variables = {}
                dimensions = []
                for v in wrf.variables:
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
                        dimensions.extend(wrf._dataset.variables[v].dimensions)

                for dname in set(dimensions):
                    the_dim = wrf._dataset.dimensions[dname]
                    size = None
                    if dname != 'Time' or not the_dim.isunlimited():
                        size = the_dim.size

                    nc_out.createDimension(dname, size)
                    logger.info('Dimension {:} transfered'.format(dname))

                for v_name, out_name in variables.items():
                    varin = wrf._dataset.variables[v_name]
                    outVar = nc_out.createVariable(out_name,
                                                   varin.datatype,
                                                   varin.dimensions,
                                                   zlib=True)

                    outVar.setncatts({k: varin.getncattr(k)
                                     for k in varin.ncattrs()})
                    outVar[:] = wrf[v_name]
                    logger.info('{} transfered to {}'.format(v_name, out_name))
