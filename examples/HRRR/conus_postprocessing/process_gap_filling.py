# -*- coding: utf-8 -*-
"""
Overwrite the gap-filled hours (``fill_flag == 1``) of a native-level annual
file with the corresponding hours of the pressure-level annual file.

Run after both ``hrrr_nat_f02_conus_<year>.h5`` and
``hrrr_pres_f02_conus_<year>.h5`` exist (CONUS 2015-2018). The native-level
file is modified **in place**. 2018 takes < 1 h; 2015-2017 take 6-7 h each.

    python process_gap_filling.py 2017
"""
import os
import sys
import time
from pathlib import Path

import numpy as np

from rex import Resource, Outputs

BASE_DIR = Path(os.getenv("WTK_OUT_DIR", "./conus_met_toolkit"))


def main(year):
    print(f"Processing file for year {year}...", flush=True)

    out_fp = str(BASE_DIR / f"hrrr_nat_f02_conus_{year}.h5")
    replacement_fp = str(BASE_DIR / f"hrrr_pres_f02_conus_{year}.h5")

    with Resource(out_fp) as res:
        fill_flag = res["fill_flag"]
        dsets = res.datasets

    for skip in ("meta", "time_index", "coordinates", "fill_flag"):
        dsets.remove(skip)

    replace_inds = np.where(fill_flag)[0]
    print(f"Replacing {len(replace_inds)} inds in output file...", flush=True)

    with Outputs(out_fp, mode="a") as out, Resource(replacement_fp) as res:
        for dset in dsets:
            print(f"Processing {dset!r}...", flush=True)
            start_time = time.time()
            out[dset, replace_inds] = res[dset, replace_inds]
            elapsed_time = (time.time() - start_time) / 60
            print(f"Transfer took {elapsed_time:.2f} minutes", flush=True)


if __name__ == "__main__":
    print("Starting script...", flush=True)
    start_time = time.time()
    main(*sys.argv[1:])
    elapsed_time = (time.time() - start_time) / 60
    print(f"Processing took {elapsed_time:.2f} minutes", flush=True)
