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
from wtk.utilities import calc_wind_spd_dir

logger = logging.getLogger(__name__)


class HRRR:
    """
    HRRR data extration and interpolate class
    """
    def __init__(self, path_in):
        """
        Parameters
        ----------
        path_in : str
            Path to HRRR .GRIB file
        """

        self._dataset_iso = xr.open_dataset(
            path_in, engine="cfgrib", indexpath='',
            filter_by_keys={'typeOfLevel': 'isobaricInhPa'})

        self._dataset_2m = xr.open_dataset(
            path_in, engine="cfgrib", indexpath='',
            filter_by_keys={'typeOfLevel': 'heightAboveGround',
                            'level': 2})

        self._dataset_surf = xr.open_dataset(
            path_in, engine="cfgrib", indexpath='',
            filter_by_keys={'typeOfLevel': 'surface',
                            'stepType': 'instant'})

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

        self._dataset_iso.close()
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

        # prioritize isobaric 3D data
        if var_name in self.variables_iso:
            return self._dataset_iso[var_name].values

        elif var_name in self.variables_2m:
            return self._dataset_2m[var_name].values

        elif var_name in self.variables_surf:
            return self._dataset_surf[var_name].values

        else:
            raise KeyError('{:} is not a valid variable, but be one of:\n{}'
                           .format(var_name, self.variables))

    def __contains__(self, var_name):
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
            self._variables = sorted(list(self._dataset_iso)
                                     + list(self._dataset_2m)
                                     + list(self._dataset_surf))

        return self._variables

    @property
    def variables_iso(self):
        """Get a list of variables available at 3D isobaric levels.

        Returns
        -------
        list
        """
        return sorted(list(self._dataset_iso))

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
        lat = self._dataset_iso.latitude.values
        lon = self._dataset_iso.longitude.values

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
        Calculate array of height values for each pressure level, relative to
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
        Interpolate variables from pressure levels to height above ground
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
