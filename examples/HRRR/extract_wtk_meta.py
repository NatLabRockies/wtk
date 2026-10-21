# -*- coding: utf-8 -*-
"""
Write the target-grid meta data (wtk_meta.csv) that RegriddedHRRRtoH5
regrids HRRR onto. Here it is taken from an existing WIND Toolkit style .h5
file (e.g. a WTK-LED or NOW-23 file) so the new dataset shares its grid;
any reV-style meta table (latitude, longitude, elevation, timezone, ...)
works.

Usage::

    python extract_wtk_meta.py existing_wtk_file.h5 extra_data/wtk_meta.csv
"""
import sys
import time
from pathlib import Path

from rex import Resource


def main(h5_path, out_csv):
    out_csv = Path(out_csv)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with Resource(h5_path) as res:
        res.meta.to_csv(out_csv)
    print(f"Wrote {out_csv}")


if __name__ == "__main__":
    start_time = time.time()
    main(*sys.argv[1:])
    elapsed_time = (time.time() - start_time) / 60
    print(f"WTK meta extraction took {elapsed_time:.2f} minutes")
