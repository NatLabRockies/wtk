#!/usr/bin/env python3
# -*- coding: utf-8 -*-
from wtk.variable_attributes import generate_wtk_attrs

# 1. Define custom hub-heights
ws_h = [10, 20, 40, 60, 80, 100, 120, 140, 160, 180, 200,
        220, 240, 260, 280, 300, 400, 500]
t_h = [2, 10, 20, 40, 60, 80, 100, 120, 140, 160, 180, 200,
       220, 240, 260, 280, 300, 400, 500]
p_h = [0, 100, 200, 300]

# 2. Setup standard dimensions
dims = ['time', 'south_north', 'west_east']

# 3. Build the variable dictionary
# Note: 'pressure', 'temperature', 'wind_speed', 'wind_dir', 'rh', 'precip'
# are diagnostic keys that trigger the tool's internal WRF calculation recipes.
wtk_vars = {
    'times': {
        'name': 'times',
        'dimensions': ['time', 'datelength'],
        'dtype': 'S1',
        'long_name': 'Date-Time stamp',
        'units': 'none',
        'range_after_scale_and_offset': None,
        'heights': None
    },
    'pressure': {
        'name': 'pressure_',
        'dimensions': dims,
        'dtype': 'int16',
        'long_name': 'pressure at',
        'units': 'Pa',
        'range_after_scale_and_offset': [50000.0, 110000.0],
        'heights': p_h
    },
    'temperature': {
        'name': 'temperature_',
        'dimensions': dims,
        'dtype': 'int16',
        'long_name': 'temperature at',
        'units': 'K',
        'range_after_scale_and_offset': [150.0, 350.0],
        'heights': t_h
    },
    'wind_dir': {
        'name': 'winddirection_',
        'dimensions': dims,
        'dtype': 'int16',
        'long_name': 'wind direction at',
        'units': 'degree',
        'range_after_scale_and_offset': [0.0, 360.0],
        'heights': ws_h
    },
    'wind_speed': {
        'name': 'windspeed_',
        'dimensions': dims,
        'dtype': 'int16',
        'long_name': 'wind speed at',
        'units': 'm s-1',
        'range_after_scale_and_offset': [0.0, 200.0],
        'heights': ws_h
    },
    'precip': {
        'name': 'precipitation_0m',
        'dimensions': dims,
        'dtype': 'int16',
        'long_name': 'cumulative surface precipitation',
        'units': 'mm',
        'range_after_scale_and_offset': [0.0, 1.0],
        'heights': None
    },
    'precip_rate': {
        'name': 'precipitationrate_0m',
        'dimensions': dims,
        'dtype': 'int16',
        'long_name': 'precipitation rate at the surface',
        'units': 'mm hr-1',
        'range_after_scale_and_offset': [0.0, 2000.0],
        'heights': None
    },
    'rh': {
        'name': 'relativehumidity_2m',
        'dimensions': dims,
        'dtype': 'int16',
        'long_name': 'relative humidity',
        'units': 'percent',
        'range_after_scale_and_offset': [0.0, 100.0],
        'heights': None
    },
    'RMOL': {
        'name': 'inversemoninobukhovlength_2m',
        'dimensions': dims,
        'dtype': 'int16',
        'long_name': 'inverse monin obukhov length',
        'units': 'm-1',
        'range_after_scale_and_offset': [-10.0, 10.0],
        'heights': None
    },
    'UST': {
        'name': 'friction_velocity_2m',
        'dimensions': dims,
        'dtype': 'int16',
        'long_name': 'friction velocity',
        'units': 'm s-1',
        'range_after_scale_and_offset': [0.0, 2.0],
        'heights': None
    },
    'HFX': {
        'name': 'surface_heat_flux',
        'dimensions': dims,
        'dtype': 'int16',
        'long_name': 'surface heat flux',
        'units': 'W m-2',
        'range_after_scale_and_offset': [-10.0, 1.0],
        'heights': None
    },
    'TSK': {
        'name': 'skin_temperature',
        'dimensions': dims,
        'dtype': 'int16',
        'long_name': 'skin temperature',
        'units': 'K',
        'range_after_scale_and_offset': [150.0, 350.0],
        'heights': None
    },
    'SST': {
        'name': 'surface_sea_temperature',
        'dimensions': dims,
        'dtype': 'int16',
        'long_name': 'surface sea temperature',
        'units': 'K',
        'range_after_scale_and_offset': [150.0, 350.0],
        'heights': None
    },
    'PBLH': {
        'name': 'boundary_layer_height',
        'dimensions': dims,
        'dtype': 'int16',
        'long_name': 'boundary layerheight',
        'units': 'm',
        'range_after_scale_and_offset': [0.0, 1.0],
        'heights': None
    }
}

# 4. Generate the WTK attribute table
# This calculates scale_factor, add_offset, etc.
final_df = generate_wtk_attrs(wtk_vars)

# 5. Export to JSON using default (Columnar) orientation
# This matches the working JSON format you provided.
out_path = 'wtk_hawaii_attrs.json'
final_df.to_json(out_path, indent=4)

print(f"Successfully generated Hawaii WTK attributes at: {out_path}")
