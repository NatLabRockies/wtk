# -*- coding: utf-8 -*-
"""
HRRR v1 (2015 - 2016-08-23 17:00 UTC) does not contain roughness length,
boundary-layer height, friction velocity or the surface heat fluxes. The
pipeline writes those hours anyway (as invalid packed integers), so this
script converts the affected datasets of the 2015 and 2016 annual files to
float32 (un-scaled) and sets every time step up to the cutoff to NaN.

The files are modified in place; run once, after gap filling.

    python v1_missing_variable_cleaning.py
"""
import os
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

BASE_DIR = Path(os.getenv("WTK_OUT_DIR", "./conus_met_toolkit"))
CUTOFF = '2016-08-23 17:00:00'  # last HRRR v1 time step (UTC)
VARS_TO_CLEAN = ['roughness_length', 'boundary_layer_height',
                 'friction_velocity_2m', 'latent_heat_flux',
                 'sensible_heat_flux']
TARGET_FILES = [BASE_DIR / 'hrrr_nat_f02_conus_2015.h5',
                BASE_DIR / 'hrrr_nat_f02_conus_2016.h5']


def upgrade_to_floats(file_path, target_vars,  # noqa: C901
                      cutoff_time=CUTOFF):
    fp = Path(file_path)
    if not fp.exists():
        print(f"  [SKIP] {fp.name} not found.")
        return

    print(f"\nProcessing {fp.name}...")

    with h5py.File(fp, 'r+') as f:
        # 1. Parse time index
        ti_strings = [x.decode('utf-8') if isinstance(x, bytes) else x
                      for x in f['time_index'][:]]
        ti = pd.to_datetime(ti_strings)
        if ti.tz is not None:
            ti = ti.tz_localize(None)

        cutoff_dt = pd.to_datetime(cutoff_time)
        if ti[0] > cutoff_dt:
            print(f"  [SKIP] All data in {fp.name} is after the cutoff.")
            return

        end_idx = np.where(ti <= cutoff_dt)[0][-1] + 1
        print(f"  Masking with NaN from index 0 to {end_idx - 1}...")

        # 2. Process each variable
        for var in target_vars:
            if var not in f:
                print(f"    - [WARNING] Variable '{var}' not found.")
                continue

            old_dataset = f[var]
            if old_dataset.dtype.kind == 'f':
                print(f"    - [SKIP] {var} is already a float.")
                continue

            print(f"    - Upgrading {var} to float32...")
            temp_var_name = var + '_temp_float'
            if temp_var_name in f:  # leftover from a crashed run
                del f[temp_var_name]

            old_attrs = dict(old_dataset.attrs)
            scale = float(old_attrs.pop('scale_factor',
                                        old_attrs.pop('scale', 1.0)))
            old_attrs.pop('fill_value', None)
            old_attrs.pop('_FillValue', None)

            new_dataset = f.create_dataset(
                temp_var_name,
                shape=old_dataset.shape,
                dtype='float32',
                chunks=old_dataset.chunks,
                compression=old_dataset.compression,
                compression_opts=old_dataset.compression_opts,
                fillvalue=np.nan,
            )

            chunk_size = 500
            for start in range(0, old_dataset.shape[0], chunk_size):
                stop = min(start + chunk_size, old_dataset.shape[0])
                raw_data = old_dataset[start:stop, :].astype('float32')
                if scale != 1.0:
                    raw_data = raw_data / scale
                if start < end_idx:
                    mask_stop = min(stop - start, end_idx - start)
                    raw_data[0:mask_stop, :] = np.nan
                new_dataset[start:stop, :] = raw_data

            for k, v in old_attrs.items():
                new_dataset.attrs[k] = v

            del f[var]
            f.flush()
            f.move(temp_var_name, var)
            f.flush()
            print(f"      [SUCCESS] {var} upgraded.")


if __name__ == '__main__':
    t0 = time.time()
    for file_name in TARGET_FILES:
        upgrade_to_floats(file_name, VARS_TO_CLEAN)
    print(f"Done in {(time.time() - t0) / 60:.1f} minutes")
