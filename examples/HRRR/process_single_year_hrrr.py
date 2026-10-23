# -*- coding: utf-8 -*-
"""
Process one year of HRRR GRIB2 files from the NOAA Open Data Dissemination
(NODD) S3 bucket into a reV-compliant annual .h5 file on the WIND Toolkit
grid.

This is the driver script used to produce the NLR HRRR MET Toolkit
(CONUS) and Alaska MET Toolkit datasets. Edit the configuration block
below (or set the ``WTK_REGION`` / ``WTK_OUT_DIR`` environment variables)
and run::

    python process_single_year_hrrr.py 2021

See README.rst in this directory for the full workflow.
"""
import os
import sys
import time
import getpass
from pathlib import Path

from rex import init_logger
from wtk.to_h5.regridded_hrrr_to_h5 import RegriddedHRRRtoH5


# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
# 'conus' -> 3-km CONUS domain (HRRR MET Toolkit)
# 'alaska' -> 3-km Alaska domain (Alaska MET Toolkit)
REGION = os.getenv("WTK_REGION", "conus")

# Native-level (nat) files at forecast hour 02. Alaska files carry an extra
# ".ak" tag in the file name.
SUFFIX = {"conus": ".wrfnatf02.grib2",
          "alaska": ".wrfnatf02.ak.grib2"}[REGION]

# Output location. Expected layout:
#   OUT_FILE_DIR/
#       extra_data/wtk_meta.csv      <- target (WTK) grid meta data
#       extra_data/*.pkl             <- regridding cache (created on 1st run)
#       processing/logs/             <- log files
OUT_FILE_DIR = Path(os.getenv("WTK_OUT_DIR", f"./{REGION}_met_toolkit"))
WORKING_DIR = OUT_FILE_DIR / "processing"
EXTRA_DATA_DIR = OUT_FILE_DIR / "extra_data"
META_PATH = EXTRA_DATA_DIR / "wtk_meta.csv"

HRRR_ROOT = "s3://noaa-hrrr-bdp-pds/"
# ---------------------------------------------------------------------------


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
    EXTRA_DATA_DIR.mkdir(parents=True, exist_ok=True)

    logger = init_logger(
        "wtk",
        log_level="DEBUG",
        log_file=str(WORKING_DIR / "logs" / f"hrrr_{REGION}_{year}.log"),
    )
    logger.info("Processing HRRR %s year %d", REGION, year)

    scratch_dir = str(_make_scratch_dir())
    logger.debug("Scratch dir is %s", scratch_dir)

    cache_fn = "_".join(["{array_name}", f"{year}.pkl"])
    RegriddedHRRRtoH5.run(
        str(OUT_FILE_DIR / f"hrrr_nat_f02_{REGION}_{year}.h5"),
        str(META_PATH),
        year=year,
        var_attr_path=None,  # None -> HRRR_WTK_GRID_VARS defaults
        hrrr_root=HRRR_ROOT,
        region=REGION,
        flatten_order="F",
        suffix=SUFFIX,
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
