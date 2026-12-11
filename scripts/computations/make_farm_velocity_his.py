"""Extract 3-hourly rotated (u, v) at fixed depth(s) for each wind farm from full his files.

Writes one NetCDF per (farm, run, month): farm_vel_<farm>_<run>_<YYYY-MM>.nc.

Usage (repo root), VM test:
    python scripts/computations/make_farm_velocity_his.py --max-files 2 --outdir files/farm_velocity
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

from analysis.io import BASE, MASKS, OUTDIR, farm_names, his_index, month_of
from analysis.rotary import extract_farm_uv, prepare_farms_with_angle

RUNS = ("wakeref", "semisub", "spar")
MONTHS = ("2022-04", "2022-08")
DEPTHS = (-10.0,)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--runs", nargs="+", default=list(RUNS))
    p.add_argument("--months", nargs="+", default=list(MONTHS))
    p.add_argument("--depths", nargs="+", type=float, default=list(DEPTHS), help="m, negative down")
    p.add_argument("--farms", nargs="+", default=None)
    p.add_argument("--masks", default=MASKS)
    p.add_argument("--outdir", default=f"{OUTDIR}/farm_velocity")
    p.add_argument("--max-files", type=int, default=None, help="limit files per month (testing)")
    a = p.parse_args()

    depths = np.asarray(a.depths, dtype="float64")
    masks = xr.open_dataset(a.masks)
    farms = a.farms or farm_names(masks)
    out = Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)

    for run in a.runs:
        files = sorted(glob.glob(f"{BASE}/{run}/norkyst_his_*.nc"))
        index = his_index(files)

        with xr.open_dataset(files[0], decode_times=False) as ds0:
            prepared = prepare_farms_with_angle(masks, ds0, farms)

        for month in a.months:
            times = sorted(t for t in index if month_of(t) == month)
            by_file = defaultdict(list)
            for t in times:
                f, tidx = index[t]
                by_file[f].append((t, tidx))

            file_list = sorted(by_file)
            if a.max_files:
                file_list = file_list[: a.max_files]

            u_rec = {farm: [] for farm in farms}
            v_rec = {farm: [] for farm in farms}
            t_out = []

            for fi, f in enumerate(file_list, 1):
                print(f"[{run} {month}] {fi}/{len(file_list)} {Path(f).name}", flush=True)
                with xr.open_dataset(f, decode_times=False) as ds:
                    for t, tidx in by_file[f]:
                        t_out.append(t)
                        for farm in farms:
                            ue, vn = extract_farm_uv(ds, tidx, prepared[farm], depths)
                            u_rec[farm].append(ue)
                            v_rec[farm].append(vn)

            for farm in farms:
                info = prepared[farm]
                ds_out = xr.Dataset(
                    {
                        "u_east": (("ocean_time", "cell", "z"), np.asarray(u_rec[farm], dtype="float32"),
                                   {"long_name": "eastward velocity", "units": "m s-1"}),
                        "v_north": (("ocean_time", "cell", "z"), np.asarray(v_rec[farm], dtype="float32"),
                                    {"long_name": "northward velocity", "units": "m s-1"}),
                    },
                    coords={
                        "ocean_time": ("ocean_time", np.asarray(t_out, dtype="float64"),
                                       {"units": "seconds since 1970-01-01 00:00:00",
                                        "calendar": "proleptic_gregorian"}),
                        "z": ("z", depths, {"units": "m", "positive": "up"}),
                        "lon": ("cell", info["lon"].astype("float32")),
                        "lat": ("cell", info["lat"].astype("float32")),
                    },
                    attrs={"farm": farm, "run": run, "month": month},
                )
                enc = {v: {"zlib": True, "complevel": 4, "dtype": "float32"} for v in ("u_east", "v_north")}
                fname = out / f"farm_vel_{farm}_{run}_{month}.nc"
                ds_out.to_netcdf(fname, encoding=enc)
            print(f"Wrote {len(farms)} files for {run} {month} ({len(t_out)} records)", flush=True)


if __name__ == "__main__":
    main()
