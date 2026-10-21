"""
Starting point for h5_hawaii_attrs.json: the default H5_VARS with the
Hawaii heights plus extra surface variables. The committed
h5_hawaii_attrs.json was then edited by hand to the final variable set
(e.g. surface_heat_flux instead of sensible_heat_flux); treat the JSON as
the reference.
"""
import os
import wtk
from rex.utilities.utilities import write_json

# Define custom hub-heights
ws_h = [10, 20, 40, 60, 80, 100, 120, 140, 160, 180, 200,
        220, 240, 260, 280, 300, 400, 500]
t_h = [2, 10, 20, 40, 60, 80, 100, 120, 140, 160, 180, 200,
       220, 240, 260, 280, 300, 400, 500]
p_h = [0, 100, 200, 300]


# Define additional variables to convert from .nc to .h5 format
new_vars = {'friction_velocity': {'heights': [2],
                                  'dtype': 'uint16',
                                  'scale': 10000.0,
                                  'units': 'm s-1'},
            'sensible_heat_flux': {'dtype': 'float32',
                                   'scale': 1.0,
                                   'units': 'W m-2'},
            'skin_temperature': {'dtype': 'int16',
                                 'units': 'C',
                                 'scale': 100.0},
            'boundary_layer_height': {'dtype': 'uint16',
                                      'units': 'm',
                                      'scale': 10.0},
            'surface_sea_temperature': {'dtype': 'int16',
                                        'scale': 100.0,
                                        'units': 'C'},
            'roughness_length': {'dtype': 'float32',
                                 'scale': 1.0,
                                 'units': 'm'},
            }

# Load the default H5 variables and their attributes
h5_vars = wtk.H5_VARS.copy()
# Add new variables to the dictionary
h5_vars.update(new_vars)
# Modify the hub-heights of the default variables
h5_vars['pressure']['heights'] = p_h
h5_vars['temperature']['heights'] = t_h
h5_vars['windspeed']['heights'] = ws_h
h5_vars['winddirection']['heights'] = ws_h

# Write to a .json file
out_path = os.path.join(os.getcwd(), 'h5_hawaii_attrs.json')
write_json(out_path, h5_vars)
