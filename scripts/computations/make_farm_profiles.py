"""Extract farm-averaged (z, t) profiles from ROMS his files.

Variables per wet farm cell (computed per snapshot before farm averaging):
temp, salt, rho (potential density at p = 0), speed (|u|), speed3 (|u|^3),
tke, gls, eps (gls^1.5), AKs, B (-AKs * N^2), N2 (squared buoyancy frequency),
and S2 (squared vertical shear).
Interpolated to a piecewise 0-200 m z-grid relative to the sea surface:
1 m (0-30 m), 2.5 m (30-100 m), 5 m (100-200 m).
Stores mean, std, p10, p50, p90, and n_valid per (ocean_time, z) in one NetCDF per farm.

Usage (repo root; on the Copilot VM):
    python scripts/computations/make_farm_profiles.py --max-files 1 --outdir files/farm_profiles
"""
import argparse
import glob
import os
import sys
from collections import defaultdict
from pathlib import Path

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
sys.path.insert(0, ".")

import numpy as np
import xarray as xr

from analysis.farm_profiles import build_dataset, extract_farm_record, prepare_farms, zgrid_piecewise
from analysis.io import MASKS, farm_names, his_index, set_dirs


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--set", default="full", help="experiment set: full, case1, case2 (default: full)")
    p.add_argument("--run", default="wakeref", help="run name (default: wakeref)")
    p.add_argument("--farms", nargs="+", default=None, help="default: all farms")
    p.add_argument("--masks", default=MASKS)
    p.add_argument("--outdir", default=None, help="default: <processed>/<set>/farm_profiles")
    p.add_argument("--max-files", type=int, default=None, help="limit number of his files (for testing)")
    a = p.parse_args()

    exp_dir, proc_dir = set_dirs(a.set)
    outdir = a.outdir or f"{proc_dir}/farm_profiles"

    files = sorted(glob.glob(f"{exp_dir}/{a.run}/norkyst_his_*.nc"))
    if a.max_files is not None:
        files = files[: a.max_files]
    if not files:
        raise FileNotFoundError(f"No his files found in {exp_dir}/{a.run}/")

    index = his_index(files)
    times_sorted = sorted(index)
    by_file = defaultdict(list)
    for t in times_sorted:
        f, tidx = index[t]
        by_file[f].append((t, tidx))

    masks = xr.open_dataset(a.masks)
    farms = a.farms or farm_names(masks)
    zfix = zgrid_piecewise()

    with xr.open_dataset(files[0], decode_times=False) as ds0:
        prepared = prepare_farms(masks, ds0, farms)
        gls_units = ds0.gls.attrs.get("units", "")

    records = {farm: [] for farm in farms}
    times_out = []

    for fi, f in enumerate(sorted(by_file), 1):
        print(f"[{fi}/{len(by_file)}] {Path(f).name} ({len(by_file[f])} records)", flush=True)
        with xr.open_dataset(f, decode_times=False) as ds:
            for t, tidx in by_file[f]:
                times_out.append(t)
                for farm in farms:
                    records[farm].append(extract_farm_record(ds, tidx, prepared[farm], zfix))

    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    for farm in farms:
        ds_out = build_dataset(
            records[farm],
            times_out,
            zfix,
            farm=farm,
            run=a.run,
            n_cells=int(prepared[farm]["mask"].sum()),
            gls_units=gls_units,
        )
        enc = {
            v: {"zlib": True, "complevel": 4, "dtype": "int32" if v == "n_valid" else "float32"}
            for v in ds_out.data_vars
        }
        fname = out / f"profiles_{farm}_{a.run}.nc"
        ds_out.to_netcdf(fname, encoding=enc)
        print(f"Wrote {fname}", flush=True)


if __name__ == "__main__":
    main()
