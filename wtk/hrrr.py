# -*- coding: utf-8 -*-
"""
Module to process WRF output files
"""
import numpy as np
import os
import xarray as xr
from scipy import ndimage as nd
import logging
from warnings import warn

from wtk.wrf import WRFHeights
from wtk.utilities import calc_wind_spd_dir, temp_K_to_C

logger = logging.getLogger(__name__)


class MissingHRRRDatasetError(KeyError):
    """Error thrown if a HRRR dataset is missing form the GRIB file. """


class HRRR:
    """
    HRRR data extration and interpolate class.
    This also renames surface-file 't' to 'skt' (skin temperature)
    to prevent collision with hybrid-file 't'.
    """
    def __init__(self, path_in, level_uv='hybrid',
                 level_2m='heightAboveGround', level_surf='surface'):
        """
        Parameters
        ----------
        path_in : str
            Path to HRRR .GRIB file
        level_uv : str, default='hybrid'
            Name of level type in GRIB2 file that contains U/V data.
            If you are using equal pressure grib files, this should be
            'isobaricInhPa'.
        level_2m : str, default='heightAboveGround'
            Name of level type in GRIB2 file that 2m data.
        level_surf : str, default='surface'
            Name of level type in GRIB2 file that surface-level data.
        """
        self._dataset_uv = xr.open_dataset(
            path_in, engine="cfgrib", indexpath='',
            filter_by_keys={'typeOfLevel': level_uv})

        self._dataset_2m = xr.open_dataset(
            path_in, engine="cfgrib", indexpath='',
            filter_by_keys={'typeOfLevel': level_2m,
                            'level': 2})

        self._dataset_surf = xr.open_dataset(
            path_in, engine="cfgrib", indexpath='',
            filter_by_keys={'typeOfLevel': level_surf,
                            'stepType': 'instant'})

        if 't' in self._dataset_surf:
            self._dataset_surf = self._dataset_surf.rename({'t': 'skt'})

        self._path_in = path_in
        self._elev = None
        self._variables = None
        self._file_name = os.path.basename(path_in)
        self._h_arr = None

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

        self._dataset_uv.close()
        self._dataset_2m.close()
        self._dataset_surf.close()

        if type is not None:
            raise

    def __getitem__(self, var_name):
        """
        Exract variable 'var_name' from dataset.

        Parameters
        ----------
        var_name : str
            Variable key

        Returns
        -------
        out : ndarray
            3D array of variables values for a single time-step
        """
        try:
            return self.__get_from_file(var_name)
        except MissingHRRRDatasetError:
            # 1. Relative humidity fallback
            if var_name == "r2":
                msg = ("'r2' (relative humidity at 2m) not found in data file "
                       f"({self._path_in!r})! Extracting relative humidity "
                       "from dew point and ambient temperature instead.")
                logger.warning(msg)
                warn(msg)
                dew_point_temp = self.__get_from_file("d2m")
                ambient_temp = self.__get_from_file("t2m")
                return _compute_relative_humidity(
                    dew_point_temp, ambient_temp
                )
            # 2. Pressure reconstruction for pressure-level files
            elif (var_name == "pres"
                  and "isobaricInhPa" in self._dataset_uv.coords):
                msg = ("'pres' variable not found, but isobaricInhPa "
                       "coordinate exists. Reconstructing 3D pressure "
                       "array from Z-axis.")
                logger.debug(msg)
                p_levels = self._dataset_uv['isobaricInhPa'].values
                lat, _ = self.get_lat_lon
                # Broadcast the 1D pressure levels to match the 3D grid
                # and multiply by 100 to convert from hPa to Pascals (Pa)
                pres_shape = (len(p_levels), lat.shape[0], lat.shape[1])
                pres_3d = np.ones(pres_shape) * p_levels[:, None, None]
                return pres_3d * 100.0
            # 3. Safe extract (HRRR v1 years do not include some
            # variables that were added in recent years)
            else:
                msg = (f"Variable '{var_name}' not found in "
                       f"{self._file_name}. Returning array of NaNs "
                       "to prevent pipeline crash.")
                logger.warning(msg)
                warn(msg)
                lat, _ = self.get_lat_lon
                return np.full(lat.shape, np.nan)

    def __get_from_file(self, var_name):
        """Extract data directly from the file. """
        # prioritize isobaric 3D data
        if var_name in self.variables_uv:
            return self._dataset_uv[var_name].values

        elif var_name in self.variables_2m:
            return self._dataset_2m[var_name].values

        elif var_name in self.variables_surf:
            return self._dataset_surf[var_name].values

        else:
            raise MissingHRRRDatasetError('{:} is not a valid variable, '
                                          'but be one of:\n{}'
                                          .format(var_name, self.variables))

    def __contains__(self, var_name):
        if var_name == "r2":
            has_rh = "r2" in self.variables
            has_dew_point_and_ambient_temp = ("t2m" in self.variables
                                              and "d2m" in self.variables)
            return has_rh or has_dew_point_and_ambient_temp
        return var_name in self.variables

    @property
    def variables(self):
        """
        List of variables available in WRF file

        Returns
        -------
        list
        """
        if self._variables is None:
            self._variables = sorted(list(self._dataset_uv)
                                     + list(self._dataset_2m)
                                     + list(self._dataset_surf))

        return self._variables

    @property
    def variables_uv(self):
        """Get a list of variables available at U/V levels.

        Returns
        -------
        list
        """
        return sorted(list(self._dataset_uv))

    @property
    def variables_2m(self):
        """Get a list of variables available at the 2m height.

        Returns
        -------
        list
        """
        return sorted(list(self._dataset_2m))

    @property
    def variables_surf(self):
        """Get a list of variables available at the surface level.

        Returns
        -------
        list
        """
        return sorted(list(self._dataset_surf))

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
        lat = self._dataset_uv.latitude.values
        lon = self._dataset_uv.longitude.values

        # make sure lon values are negative for western hemisphere
        if (lon > 180).all():
            lon -= 360

        return lat, lon

    @property
    def surface_elev(self):
        """Get the surface elevation dataset - a 2D raster in meters.

        Returns
        -------
        ndarray
        """
        if self._elev is None:
            self._elev = self['orog']

        return self._elev

    @property
    def height_arr(self):
        """
        Calculate array of height values for each HRRR level, relative to
        the surface elevation.

        Returns
        -------
        ndarray
            Array of height values in meters
        """
        if self._h_arr is None:
            self._h_arr = self['gh'] - self.surface_elev

            nan_mask = np.isnan(self._h_arr)
            nan_frac = nan_mask.sum() / self._h_arr.size

            if nan_mask.any():
                # simple NN fill
                indices = nd.distance_transform_edt(nan_mask,
                                                    return_distances=False,
                                                    return_indices=True)
                self._h_arr = self._h_arr[tuple(indices)]

            if nan_frac > 0.25:
                msg = ('HRRR file "{}" has {:.2f}% NaN values in the '
                       '3D height matrix!'
                       .format(self._file_name, 100 * nan_frac))
                logger.warning(msg)
                warn(msg)

        return self._h_arr

    def interp_var(self, var_name, heights):
        """
        Interpolate variables from HRRR levels to height above ground
        level (hub-heights)

        Parameters
        ----------
        var_name : str
            HRRR variable name to extract
        heights : list | ndarray
            list or vector of height to interpolate too (in m)

        Return
        ------
        var_array : ndarray
            3D array (height, lat, lon) of desired variable
        """

        var_array = self[var_name]
        try:
            var_array = WRFHeights.interp3D(var_array, self.height_arr,
                                            heights)
        except Exception as e:
            msg = ('Could not process "{}" for file: {}'
                   .format(var_name, self._file_name))
            logger.error(msg)
            raise RuntimeError(msg) from e

        return var_array

    def rotate_uv(self):
        """
        Rotate U and V vectors from HRRR grid to lat, lon grid

        Returns
        -------
        u_rot : ndarray
            Array of rotated U values
        v_rot : ndarray
            Array of rotated V values
        """
        u = self['u']
        v = self['v']

        lat, lon = self.get_lat_lon

        # get the dy/dx to the nearest vertical neighbor
        dy = lat - np.roll(lat, 1, axis=0)
        dx = lon - np.roll(lon, 1, axis=0)

        # calculate the angle from the vertical
        theta = (np.pi / 2) - np.arctan2(dy, dx)
        theta[0] = theta[1]  # fix the roll row

        sin2 = np.sin(theta)
        cos2 = np.cos(theta)

        u_rot = v * sin2 + u * cos2
        v_rot = v * cos2 - u * sin2

        return u_rot, v_rot

    def calc_wspd_dir(self, heights):
        """
        Compute wind speed and direction

        Parameters
        ----------
        heights : list | ndarray
            List or vector of height to interpolate wind speed / direction too
            (in m)

        Returns
        -------
        wspd : ndarray
            3D array (height, lat, lon) of wind speed
        wdir : ndarray
            3D array (height, lat, lon) of wind direction
        """
        u, v = self.rotate_uv()
        u = WRFHeights.interp3D(u, self.height_arr, heights)
        v = WRFHeights.interp3D(v, self.height_arr, heights)

        wspd, wdir = calc_wind_spd_dir(u, v)

        return wspd, wdir


def _compute_relative_humidity(dew_point_temp, ambient_temp):
    """Compute relative humidity from dew point + ambient temperatures (K).

    Formula derived using approximation for water vapour saturation
    pressure over water. Valid for temperature range -20...+50°C.

    Main source: https://www.hatchability.com/Vaisala.pdf (Eqation 12).

    See this SE answer for a lot more resources:
        https://earthscience.stackexchange.com/a/16575
    """
    m, Tn = 7.591386, 240.7263
    dew_point_temp = temp_K_to_C(dew_point_temp)
    ambient_temp = temp_K_to_C(ambient_temp)
    exponent = m * ((dew_point_temp / (dew_point_temp + Tn))
                    - (ambient_temp / (ambient_temp + Tn)))
    return np.clip(100 * 10 ** exponent, 0, 100)
