# -*- coding: utf-8 -*-
"""
WTK and H5 default Variables and Attributes
"""
import logging
from copy import deepcopy
from warnings import warn

import numpy as np
import pandas as pd

from rex import safe_json_load


logger = logging.getLogger(__name__)


WTK_VARS = {'RMOL': {'name': 'inversemoninobukhovlength_2m',
                     'dimensions': ['time', 'south_north', 'west_east'],
                     'dtype': 'int16',
                     'long_name': 'inverse monin obukhov length',
                     'units': 'm-1',
                     'range_after_scale_and_offset': [-10.0, 10.0]},
            'pressure': {'name': 'pressure',
                         'dimensions': ['time', 'south_north', 'west_east'],
                         'dtype': 'int16',
                         'long_name': 'pressure at',
                         'units': 'Pa',
                         'range_after_scale_and_offset': [50000.0, 110000.0],
                         'heights': [0, 100, 200]},
            'temperature': {'name': 'temperature',
                            'dimensions': ['time', 'south_north', 'west_east'],
                            'dtype': 'int16',
                            'long_name': 'temperature at',
                            'units': 'K',
                            'range_after_scale_and_offset': [150.0, 350.0],
                            'heights': [2, 10, 20, 40, 60, 80, 100, 120, 140,
                                        160, 180, 200]},
            'wind_dir': {'name': 'winddirection',
                         'dimensions': ['time', 'south_north', 'west_east'],
                         'dtype': 'int16',
                         'long_name': 'wind direction at',
                         'units': 'degree',
                         'range_after_scale_and_offset': [0, 360.0],
                         'heights': [10, 20, 40, 60, 80, 100, 120, 140, 160,
                                     180, 200]},
            'wind_speed': {'name': 'windspeed',
                           'dimensions': ['time', 'south_north', 'west_east'],
                           'dtype': 'int16',
                           'long_name': 'wind speed at',
                           'units': 'm s-1',
                           'range_after_scale_and_offset': [0, 200.0],
                           'heights': [10, 20, 40, 60, 80, 100, 120, 140, 160,
                                       180, 200]},
            'rh': {'name': 'relativehumidity_2m',
                   'dimensions': ['time', 'south_north', 'west_east'],
                   'dtype': 'int16',
                   'long_name': 'relative humidity',
                   'units': 'percent',
                   'range_after_scale_and_offset': [0.0, 100.0]}}

LEGACY_WTK_VARS = WTK_VARS.copy()
LEGACY_WTK_VARS.update(
    {'DIF': {'name': 'DIF',
             'dimensions': ['time', 'south_north', 'west_east'],
             'dtype': 'int16',
             'long_name': 'diffuse irradiance',
             'units': 'W m-2',
             'range_after_scale_and_offset': [0.0, 1500.0]},
     'DNI': {'name': 'DNI',
             'dimensions': ['time', 'south_north', 'west_east'],
             'dtype': 'int16',
             'long_name': 'direct normal irradiance',
             'units': 'W m-2',
             'range_after_scale_and_offset': [0.0, 1500.0]},
     'GHI': {'name': 'GHI',
             'dimensions': ['time', 'south_north', 'west_east'],
             'dtype': 'int16',
             'long_name': 'global horizonal irradiance',
             'units': 'W m-2',
             'range_after_scale_and_offset': [0.0, 1500.0]},
     'precip': {'name': 'precipitation_0m',
                'dimensions': ['time', 'south_north', 'west_east'],
                'dtype': 'int16',
                'long_name': 'cumulative surface precipitation',
                'units': 'mm',
                'range_after_scale_and_offset': [0.0, 1.0]},
     'precip_rate': {'name': 'precipitationrate_0m',
                     'dimensions': ['time', 'south_north', 'west_east'],
                     'dtype': 'int16',
                     'long_name': 'precipitation rate at the surface',
                     'units': 'mm hr-1',
                     'range_after_scale_and_offset': [0.0, 2000.0]}})

H5_VARS = {'inversemoninobukhovlength': {'heights': [2],
                                         'dtype': 'float32',
                                         'scale': 1,
                                         'units': 'm-1'},
           'relativehumidity': {'heights': [2],
                                'dtype': 'uint16',
                                'scale': 100.0,
                                'units': 'percent'},
           'pressure': {'heights': [0, 100, 200],
                        'dtype': 'uint16',
                        'scale': 0.1,
                        'units': 'Pa'},
           'temperature': {'heights': [2, 10, 20, 40, 60, 80, 100, 120,
                                       140, 160, 180, 200],
                           'dtype': 'int16',
                           'scale': 100.0,
                           'units': 'C'},
           'winddirection': {'heights': [10, 20, 40, 60, 80, 100, 120,
                                         140, 160, 180, 200],
                             'dtype': 'uint16',
                             'scale': 100.0,
                             'units': 'degree from N'},
           'windspeed': {'heights': [10, 20, 40, 60, 80, 100, 120,
                                     140, 160, 180, 200],
                         'dtype': 'uint16',
                         'scale': 100.0,
                         'units': 'm s-1'}}

LEGACY_H5_VARS = H5_VARS.copy()
LEGACY_H5_VARS.update(
    {'precipitationrate': {'heights': [0],
                           'dtype': 'uint16',
                           'scale': 10.0,
                           'units': 'mm hr-1'}})


def compute_scale_offset(var_range, n=16):
    """
    compute scale and offset needed to compress to n-bit signed int

    Parameters
    ----------
    var_range: ndarray
        [min, max] values after rescale and offset
    n: int
        number of bits for final compression

    Returns
    -------
    scale_factor:float
        scale factor for compression
    add_offset:float
        Add offset for compression
    """
    # Extract min and max values from range
    var_min = var_range[0]
    var_max = var_range[1]

    # stretch/compress data to the available packed range
    # 2**n - 2 is used to ensure missing values don't occur
    scale_factor = (var_max - var_min) / (2 ** n - 2)
    # translate the range to be symmetric about zero
    add_offset = (var_max + var_min) / 2

    return (np.float32(scale_factor), np.float32(add_offset))


def generate_wtk_attrs(var_attrs):
    """
    Generate h5 variable attribues table

    Parameters
    ----------
    var_attrs : dict
        Variable attribute dictionary with:
        heights, dtype, scale, units

    Returns
    -------
    h5_var_attrs : pandas.DataFrame
        DataFrame of h5 variable attributes
    """
    def scale_offset(var_range):
        if var_range is not None:
            out = compute_scale_offset(var_range)
        else:
            out = (None, None)

        return pd.Series(out, index=['scale_factor', 'add_offset'])

    def fill_value(dtype):
        try:
            val = np.iinfo(dtype).min
        except ValueError:
            val = None

        return pd.Series(val, index=['missing_value', '_FillValue'])

    wtk_var_attrs = pd.DataFrame(deepcopy(var_attrs)).T

    if 'names' in wtk_var_attrs:
        warn("'names' has been renamed 'name' please update future wtk "
             "variable attribute files", DeprecationWarning)
        if 'name' in wtk_var_attrs:
            mask = wtk_var_attrs['name'].isnull()
            wtk_var_attrs.loc[mask, 'name'] = wtk_var_attrs.loc[mask, 'names']
            wtk_var_attrs = wtk_var_attrs.drop(columns='names')
        else:
            wtk_var_attrs = wtk_var_attrs.rename(columns={'names': 'name'})

    cols = ['name', 'dimensions', 'dtype', 'long_name', 'units',
            'range_after_scale_and_offset']
    msg = f"{cols} keys are needed for each variable in 'var_attrs'"
    assert set(cols).issubset(wtk_var_attrs.columns), msg

    col = 'range_after_scale_and_offset'
    scale_offset = wtk_var_attrs[col].apply(scale_offset)
    wtk_var_attrs[['scale_factor', 'add_offset']] = scale_offset

    fill_value = wtk_var_attrs['dtype'].apply(fill_value)
    wtk_var_attrs[['missing_value', '_FillValue']] = fill_value

    wtk_var_attrs = wtk_var_attrs.where(wtk_var_attrs.notnull(), None)

    return wtk_var_attrs


def generate_h5_attrs(var_attrs):
    """
    Generate h5 variable attribues table

    Parameters
    ----------
    var_attrs : dict
        Variable attribute dictionary with:
        heights, dtype, scale, units

    Returns
    -------
    h5_var_attrs : pandas.DataFrame
        DataFrame of h5 variable attributes
    """

    h5_var_attrs = pd.DataFrame(columns=['dtype', 'scale', 'units'])
    for v, attrs in deepcopy(var_attrs).items():
        if 'heights' in attrs:
            for h in attrs.pop('heights'):
                v_name = '{}_{}m'.format(v, h)
                h5_var_attrs.loc[v_name] = attrs
        else:
            h5_var_attrs.loc[v] = attrs

    cols = ['dtype', 'scale', 'units']
    msg = f"{cols} keys are needed for each variable in 'var_attrs'"
    assert set(cols).issubset(h5_var_attrs.columns), msg

    h5_var_attrs = h5_var_attrs.where(h5_var_attrs.notnull(), None)

    return h5_var_attrs


def default_wtk_attrs(legacy=False):
    """
    Generate DataFrame of default WTK variables to extract from WRF and the
    needed attributes

    Returns
    -------
    pandas.DataFrame
        variable attributes for wrf to wtk conversion
        - [variable_names, wtk_names, dimensions, dtype, long_name, units,
            range_after_scale_and_offset, scale_factor, add_offset,
            missing_value, _FillValue, heights]
    """
    if legacy:
        wtk_vars = LEGACY_WTK_VARS
    else:
        wtk_vars = WTK_VARS

    return generate_wtk_attrs(wtk_vars)


def default_h5_attrs():
    """
    Generate DataFrame of default WTK variables to convert to .h5 format and
    their attributes

    Returns
    -------
    pandas.DataFrame
        Timeseries .h5 variable attributes
        - [variable_names, dtype, scale, units]
    """

    return generate_h5_attrs(H5_VARS)


ERA5_VARS = {'pressure': {'heights': [0],
                          'dtype': 'uint16',
                          'scale': 0.1,
                          'units': 'Pa'},
             'temperature': {'heights': [2],
                             'dtype': 'int16',
                             'scale': 100.0,
                             'units': 'C'},
             'winddirection': {'heights': [10, 100],
                               'dtype': 'uint16',
                               'scale': 100.0,
                               'units': 'degree from N'},
             'windspeed': {'heights': [10, 100],
                           'dtype': 'uint16',
                           'scale': 100.0,
                           'units': 'm s-1'}}


def default_era5_attrs():
    """
    Generate DataFrame of default ERA5 variables to convert to .h5 format and
    their attributes

    Returns
    -------
    'Pandas.DataFrame'
        Timeseries .h5 variable attributes
        - [variable_names, dtype, scale, units]
    """

    return generate_h5_attrs(ERA5_VARS)


# Note that source hrrr temp is in K but wtk code converts to C
HRRR_VARS = {'specifichumidity_2m': {'heights': None,
                                     'source_name': 'sh2',
                                     'dtype': 'uint16',
                                     'scale': 100.0,
                                     'units': 'kg kg-1'},
             'pressure_0m': {'heights': None,
                             'source_name': 'sp',
                             'dtype': 'uint16',
                             'scale': 0.1,
                             'units': 'Pa'},
             'temperature_2m': {'heights': None,
                                'source_name': 't2m',
                                'dtype': 'int16',
                                'scale': 100.0,
                                'units': 'C'},
             'temperature': {'heights': [40, 60, 80, 100, 120,
                                         140, 160, 180, 200],
                             'source_name': 't',
                             'dtype': 'int16',
                             'scale': 100.0,
                             'units': 'C'},
             'winddirection': {'heights': [40, 60, 80, 100, 120,
                                           140, 160, 180, 200],
                               'dtype': 'uint16',
                               'scale': 100.0,
                               'units': 'degree from N'},
             'windspeed': {'heights': [40, 60, 80, 100, 120,
                                       140, 160, 180, 200],
                           'dtype': 'uint16',
                           'scale': 100.0,
                           'units': 'm s-1'}}

# Note that source hrrr temp is in K but wtk code converts to C
HRRR_WTK_GRID_VARS = {'relativehumidity_2m': {'heights': None,
                                              'source_name': 'r2',
                                              'dtype': 'uint16',
                                              'scale': 100.0,
                                              'units': 'percent'},
                      'specifichumidity_2m': {'heights': None,
                                              'source_name': 'sh2',
                                              'dtype': 'uint16',
                                              'scale': 10000.0,
                                              'units': 'kg kg-1'},
                      'precipitationrate_0m': {'heights': None,
                                               'source_name': 'prate',
                                               'dtype': 'uint16',
                                               'scale': 10.0,
                                               'units': 'mm hr-1'},
                      'pressure_0m': {'heights': None,
                                      'source_name': 'sp',
                                      'dtype': 'uint16',
                                      'scale': 0.1,
                                      'units': 'Pa'},
                      'temperature_2m': {'heights': None,
                                         'source_name': 't2m',
                                         'dtype': 'int16',
                                         'scale': 100.0,
                                         'units': 'C'},
                      'temperature': {'heights': [10, 20, 40, 60, 80, 100,
                                                  120, 140, 160, 180, 200,
                                                  220, 240, 260, 280, 300, 
                                                  400, 500],
                                      'source_name': 't',
                                      'dtype': 'int16',
                                      'scale': 100.0,
                                      'units': 'C'},
                      'winddirection': {'heights': [10, 20, 40, 60, 80, 100, 
                                                    120, 140, 160, 180, 200,
                                                    220, 240, 260, 280, 300, 
                                                    400, 500],
                                        'dtype': 'uint16',
                                        'scale': 100.0,
                                        'units': 'degree from N'},
                      'windspeed': {'heights': [10, 20, 40, 60, 80, 100,
                                                120, 140, 160, 180, 200,
                                                220, 240, 260, 280, 300, 
                                                400, 500],
                                    'dtype': 'uint16',
                                    'scale': 100.0,
                                    'units': 'm s-1'},
                      'pressure': {'heights': [100, 200, 300], 
                                   'source_name': 'pres',
                                   'dtype': 'uint16', 
                                   'scale': 0.1, 
                                   'units': 'Pa'},
                      'skin_temperature': {'heights': None,
                                            'source_name': 'skt', 
                                            'dtype': 'int16', 
                                            'scale': 100.0, 
                                            'units': 'C'},
                      'latent_heat_flux': {'heights': None, 
                                           'source_name': 'slhtf',
                                           'dtype': 'int32', 
                                           'scale': 100.0, 
                                           'units': 'W m-2'},
                      'sensible_heat_flux': {'heights': None, 
                                             'source_name': 'ishf',
                                             'dtype': 'int32', 
                                             'scale': 100.0, 
                                             'units': 'W m-2'},
                      'friction_velocity_2m': {'heights': None,
                                             'source_name': 'fricv', 
                                             'dtype': 'uint16', 
                                             'scale': 10000.0, 
                                             'units': 'm s-1'},
                      'boundary_layer_height': {'heights': None,
                                                'source_name': 'blh', 
                                                'dtype': 'uint16', 
                                                'scale': 10.0, 
                                                'units': 'm'},
                      'roughness_length': {'heights': None, 
                                            'source_name': 'fsr',
                                            'dtype': 'uint16', 
                                            'scale': 1000.0, 
                                            'units': 'm'}} 

def generate_grib_attrs(var_attrs):
    """
    Generate h5 variable attributes table

    Parameters
    ----------
    var_attrs : dict
        Variable attribute dictionary with:
        heights, dtype, scale, units

    Returns
    -------
    h5_var_attrs : pandas.DataFrame
        DataFrame of h5 variable attributes
    """
    cols = ['heights', 'source_name', 'dtype', 'scale', 'units']
    h5_var_attrs = pd.DataFrame(deepcopy(var_attrs)).T

    msg = f"{cols} keys are needed for each variable in 'var_attrs'"
    assert set(cols).issubset(h5_var_attrs.columns), msg

    h5_var_attrs = h5_var_attrs.where(h5_var_attrs.notnull(), None)

    return h5_var_attrs


def default_hrrr_attrs():
    """
    Generate DataFrame of default HRRR variables to convert to .h5 format and
    their attributes

    Returns
    -------
    'Pandas.DataFrame'
        Timeseries .h5 variable attributes
        - [ds_name, heights, source_name, dtype, scale, units]
    """

    return generate_grib_attrs(HRRR_VARS)


# pylint: disable=dangerous-default-value
def load_wtk_attrs(json_path=None, default_attrs=WTK_VARS):
    """
    Load WTK variable attributes from given .json file

    Parameters
    ----------
    json_path : str, optional
        Path to .json file containing either pre-converted wtk variable
        attribute data or raw (input to generate_wtk_attrs) variable attribute
        data, if None use the given default data, by default None
    default_attrs : dict, optional
        Dictionary of default variables and their attributes,
        by default WTK_VARS

    Returns
    -------
    wtk_attrs : pandas.DataFrame
        DataFrame of variables to post-process to wtk .nc and the needed
        attributes
    """
    if json_path is None:
        wtk_attrs = generate_wtk_attrs(default_attrs)
    else:
        msg = ('WTK variable attributes must be provided as a .json file, '
               f'you provided: {json_path}')
        assert json_path.endswith('.json'), msg
        wtk_attrs = pd.read_json(json_path)
        if 'dtype' not in wtk_attrs:
            wtk_attrs = generate_wtk_attrs(safe_json_load(json_path))
        elif 'names' in wtk_attrs:
            warn("'names' has been renamed 'name' please update future wtk "
                 "variable attribute files", DeprecationWarning)
            wtk_attrs = wtk_attrs.rename(columns={'names': 'name'})

    if 'times' in wtk_attrs.index:
        msg = ("'times' is now a required variable along with XLAT and XLONG, "
               "please remove from future wtk attr jsons")
        warn(msg, DeprecationWarning)

        wtk_attrs = wtk_attrs.drop(labels='times')

    return wtk_attrs


def load_h5_attrs(json_path=None, default_attrs=H5_VARS,
                  generator='WTK'):
    """
    Load H5 variable attributes from given .json file

    Parameters
    ----------
    json_path : str, optional
        Path to .json file containing either pre-converted h5 variable
        attribute data or raw (input to generator) variable attribute
        data, if None use the given default data, by default None
    default_attrs : dict, optional
        Dictionary of default variables and their attributes,
        by default H5_VARS
    generator : str, optional
        Generator function to use to convert input dictionary to DataFrame
        of h5 variables and their attributes, either WTK or GRIB,
        by default WTK

    Returns
    -------
    h5_attrs : pandas.DataFrame
        DataFrame of variables to post-process to .h5 and the needed attributes
    """
    generators = {'wtk': generate_h5_attrs,
                  'grib': generate_grib_attrs}
    generator = generators[generator.lower()]
    if json_path is None:
        h5_attrs = generator(default_attrs)
    else:
        msg = ('H5 variable attributes must be provided as a .json file, '
               f'you provided: {json_path}')
        assert json_path.endswith('.json'), msg

        test_df = pd.read_json(json_path)
        index_names = list(test_df.index)

        if 'force_name' in index_names:
            logger.debug('Found "force_name" key, overriding h5 names')
            h5_attrs = pd.read_json(json_path).T
        else:
            logger.debug('Using legacy read_json orientation')
            h5_attrs = pd.read_json(json_path)

        if 'dtype' not in h5_attrs:
            logger.debug('Using safe_json_load')
            h5_attrs = generator(safe_json_load(json_path))

    return h5_attrs
