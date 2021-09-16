# -*- coding: utf-8 -*-
"""
Module to process WRF output files
"""
import logging
import numpy as np
import os
import pandas as pd
from warnings import warn
import xarray as xr

from wtk.utilities import calc_wind_spd_dir, temp_K_to_C

logger = logging.getLogger(__name__)


class HRRR:
    """
    HRRR data extration and interpolate class
    """
    def __init__(self, hrrr_file):
        """
        Parameters
        ----------
        hrrr_file : str
            Path to HRRR .GRIB file
        """
