#!/bin/bash
# =========================================================
# 5-min monthly .h5 -> hourly annual .h5 (every 12th time step, i.e. the
# top-of-the-hour instantaneous values; no averaging).
# Takes a single YEAR as an argument
# =========================================================

YEAR=$1
BASE_DIR="${HAWAII_ROOT:-/projects/<allocation>/Hawaii}/h5/YSU"
YEAR_DIR="${BASE_DIR}/${YEAR}"

# Safety check
if [ ! -d "$YEAR_DIR" ]; then
    echo "Directory not found: ${YEAR_DIR}"
    exit 1
fi

echo "========================================================"
echo "Starting Year: ${YEAR} on Node: $(hostname)"
echo "========================================================"

python - <<EOF
import os
import glob
import h5py
import numpy as np

year = ${YEAR}
base_dir = "${BASE_DIR}"
year_dir = "${YEAR_DIR}"
out_file = os.path.join(base_dir, f"Hawaii_MET_Toolkit_{year}_hourly.h5")
STATIC_VARS = ['meta', 'coordinates']

monthly_files = sorted(glob.glob(os.path.join(year_dir, f"Hawaii_MET_Toolkit_{year}_*.h5")))

if not monthly_files:
    print(f"[{year}] No monthly files found.")
    exit(0)

print(f"[{year}] Found {len(monthly_files)} files. Analyzing structure...")

total_hourly_steps = 0
hourly_steps_per_file = []

with h5py.File(monthly_files[0], 'r') as f0:
    datasets = list(f0.keys())
    time_var = 'time_index' if 'time_index' in f0 else 'time'
    # We still need this to setup the initial chunks, but we won't use it for logic later
    time_dim_size_jan = f0[time_var].shape[0]

for m_file in monthly_files:
    with h5py.File(m_file, 'r') as f:
        n_steps = f[time_var].shape[0]
        n_hourly = n_steps // 12
        hourly_steps_per_file.append(n_hourly)
        total_hourly_steps += n_hourly

print(f"[{year}] Creating output file: {os.path.basename(out_file)}")

with h5py.File(out_file, 'w') as fout:
    with h5py.File(monthly_files[0], 'r') as f0:
        for attr_name, attr_val in f0.attrs.items():
            fout.attrs[attr_name] = attr_val

        for dset_name in datasets:
            shape = f0[dset_name].shape
            dtype = f0[dset_name].dtype

            is_time_varying = (shape[0] == time_dim_size_jan and dset_name not in STATIC_VARS)
            if dset_name == time_var:
                is_time_varying = True

            if not is_time_varying:
                fout.create_dataset(dset_name, data=f0[dset_name][...])
            else:
                new_shape = (total_hourly_steps,) + shape[1:]
                chunks = f0[dset_name].chunks
                if chunks:
                    new_chunks = list(chunks)
                    new_chunks[0] = max(1, new_chunks[0] // 12)
                    chunks = tuple(new_chunks)
                else:
                    chunks = True

                fout.create_dataset(dset_name, shape=new_shape, dtype=dtype,
                                    chunks=chunks, compression='gzip', compression_opts=4)

            for attr_name, attr_val in f0[dset_name].attrs.items():
                fout[dset_name].attrs[attr_name] = attr_val

    current_idx = 0
    for i, m_file in enumerate(monthly_files):
        print(f"[{year}] Extracting -> {os.path.basename(m_file)}")
        h_steps = hourly_steps_per_file[i]

        with h5py.File(m_file, 'r') as fin:
            # FIX: Get the actual time length for THIS specific month
            current_month_time_length = fin[time_var].shape[0]

            for dset_name in datasets:
                shape = fin[dset_name].shape

                # FIX: Compare shape[0] to the current month's time length, not January's
                is_time_varying = (shape[0] == current_month_time_length and dset_name not in STATIC_VARS)
                if dset_name == time_var:
                    is_time_varying = True

                if is_time_varying:
                    if len(shape) == 1:
                        fout[dset_name][current_idx : current_idx + h_steps] = fin[dset_name][::12]
                    elif len(shape) == 2:
                        fout[dset_name][current_idx : current_idx + h_steps, :] = fin[dset_name][::12, :]
                    elif len(shape) == 3:
                        fout[dset_name][current_idx : current_idx + h_steps, :, :] = fin[dset_name][::12, :, :]

        current_idx += h_steps

print(f"[{year}] DONE!")
EOF

echo "Job completed successfully."
