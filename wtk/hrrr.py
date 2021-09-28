# -*- coding: utf-8 -*-
"""
Module to process WRF output files
"""
import numpy as np
import os
import xarray as xr

from wtk.wrf import WRFHeights
from wtk.utilities import calc_wind_spd_dir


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
        self._dataset = xr.open_dataset(path_in, engine="pynio")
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
        self._dataset.close()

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
            2D array of variables values for a single time-step
        """
        if var_name not in self:
            raise KeyError('{:} is not a valid variable, but be one of:\n{}'
                           .format(var_name, self.variables))

        return self._dataset[var_name].values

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
            self._variables = sorted(self._dataset)

        return self._variables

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
        lat = self._dataset.coords.get('gridlat_0').values
        lon = self._dataset.coords.get('gridlon_0').values

        return lat, lon

    @property
    def height_arr(self):
        """
        Calculate array of height values for each pressure level

        Returns
        -------
        ndarray
            Array of height values in meters
        """
        if self._h_arr is None:
            self._h_arr = self['HGT_P0_L100_GLC0']
            self._h_arr += self['HGT_P0_L1_GLC0']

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
        msg = ('Elevation must be supplied to HRRR to interpolate variables '
               'to desired heights!')
        assert self._h_arr is not None, msg

        var_array = self[var_name]
        var_array = WRFHeights.interp3D(var_array, self.height_arr, heights)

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
        u = self['UGRD_P0_L100_GLC0']
        v = self['VGRD_P0_L100_GLC0']
        angle2 = self['gridrot_0']

        sin2 = np.sin(angle2)
        cos2 = np.cos(angle2)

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
