# -*- coding: utf-8 -*-
"""
Pressure-level twin of ../process_single_year_hrrr.py, used only for the
CONUS years 2015-2018 whose native-level (wrfnat) archive has gaps that are
not covered by the f03-f06 fallback.

It runs the identical pipeline on the pressure-level files
(``.wrfprsf02.grib2``, ``level_uv='isobaricInhPa'``); ``wtk.hrrr``
reconstructs the missing ``pres`` variable from the isobaric coordinate.
The resulting ``hrrr_pres_f02_conus_<year>.h5`` is then used by
``process_gap_filling.py`` to overwrite the ``fill_flag = 1`` hours of the
native-level file.

    python process_single_year_hrrr_pressure_levels.py 2017
"""
import os
import sys
import time
import getpass
from pathlib import Path

from rex import init_logger
from wtk.to_h5.regridded_hrrr_to_h5 import RegriddedHRRRtoH5


OUT_FILE_DIR = Path(os.getenv("WTK_OUT_DIR", "./conus_met_toolkit"))
WORKING_DIR = OUT_FILE_DIR / "processing"
EXTRA_DATA_DIR = OUT_FILE_DIR / "extra_data"
META_PATH = EXTRA_DATA_DIR / "wtk_meta.csv"
HRRR_ROOT = "s3://noaa-hrrr-bdp-pds/"


def _make_scratch_dir():
    """Try making scratch dir in $TMPDIR and /tmp/scratch. """
    tmp_dir = os.getenv("TMPDIR")
    if tmp_dir:
        try:
            return _make_scratch_user_dir(tmp_dir)
        except (PermissionError, FileNotFoundError):
            pass

    try:
        return _make_scratch_user_dir("/tmp/scratch")
    except (PermissionError, FileNotFoundError):
        pass

    return None


def _make_scratch_user_dir(dir_fp):
    """Make scratch directory using username."""
    user = getpass.getuser()
    scratch_dir = Path(dir_fp) / user
    scratch_dir.mkdir(exist_ok=True)
    return scratch_dir


def main(year):
    year = int(year)
    (WORKING_DIR / "logs").mkdir(parents=True, exist_ok=True)
    logger = init_logger(
        "wtk",
        log_level="DEBUG",
        log_file=str(WORKING_DIR / "logs" / f"hrrr_pres_{year}.log"),
    )
    logger.info("Processing HRRR pressure levels year %d", year)

    scratch_dir = str(_make_scratch_dir())
    logger.debug("Scratch dir is %s", scratch_dir)

    cache_fn = "_".join(["{array_name}", f"pres_{year}.pkl"])
    RegriddedHRRRtoH5.run(
        str(OUT_FILE_DIR / f"hrrr_pres_f02_conus_{year}.h5"),
        str(META_PATH),
        year=year,
        var_attr_path=None,
        hrrr_root=HRRR_ROOT,
        region="conus",
        flatten_order="F",
        suffix=".wrfprsf02.grib2",
        level_uv="isobaricInhPa",
        tmp_dir=scratch_dir,
        coords_atol=1e-3,
        max_workers=None,
        clobber=False,
        cache_pattern=str(EXTRA_DATA_DIR / cache_fn),
    )


if __name__ == "__main__":
    start_time = time.time()
    main(*sys.argv[1:])
    elapsed_time = (time.time() - start_time) / 60
    print(f"Processing took {elapsed_time:.2f} minutes")
