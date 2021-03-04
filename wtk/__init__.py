# -*- coding: utf-8 -*-
"""
Python tools to post process WRF files and convert them to WTK like NetCDFs
and reV compliant .h5 files
"""
from __future__ import print_function, division, absolute_import
import os

from wtk.check_wrf import CheckWRF
from wtk.check_wtk import CheckWTK
from wtk.to_h5 import WTKtoH5, NCtoH5, CombineDomains, ERA5toH5
from wtk.wrf import WRF, WRFLatLons
from wtk.wrf_to_wtk import (WRFtoWTK, ProcessWRFtoWTK, compute_scale_offset,
                            calc_precip_rate, batch_precip_rate)
from wtk.variable_attributes import (WTK_VARS, H5_VARS, generate_h5_attrs,
                                     generate_wtk_attrs, default_h5_attrs,
                                     default_wtk_attrs)
from wtk.utilities import (get_wrf_files, get_wtk_files, get_dir_name,
                           summarize_wrf_dirs, summarize_wtk_dirs,
                           get_new_files)

__author__ = """Michael Rossol"""
__email__ = "michael.rossol@nrel.gov"

WTKDIR = os.path.dirname(os.path.realpath(__file__))
TESTDATADIR = os.path.join(os.path.dirname(WTKDIR), 'tests', 'data')
