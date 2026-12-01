"""Hourly PEA of one run for a case set (case1/case2), from the hourly his files.

Includes the ramp-up records in his_0000. Records are matched by ocean_time; a stamp
present in two files (00:00 in his_0000 and his_0001) is used once (later file wins).

Output: <processed>/<set>/pea<depth>/pea_<run>_<set>.nc with dims (ocean_time, eta_rho, xi_rho),
variable pea in J m-3.

Usage (repo root), VM test:
    python scripts/computations/make_pea_case.py semisub case2 --zmin -50 --max-records 3 --outdir files/test
"""
import argparse
import glob
import os
import sys

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
sys.path.insert(0, ".")

import numpy as np
import xarray as xr

from analysis.io import set_dirs
from analysis.pea import pea

ETA_SLAB = 400  # eta rows per PEA slab; increase on HPC


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("run", help="wakeref, spar or semisub")
    p.add_argument("set", help="case1 or case2")
    p.add_argument("--zmin", type=float, default=None, help="lower integration limit (m, negative down)")
    p.add_argument("--zmax", type=float, default=None, help="upper integration limit (m, relative to surface)")
    p.add_argument("--ref", choices=["ts", "rho"], default="ts")
    p.add_argument("--max-records", type=int, default=None, help="use only the first N records (testing)")
    p.add_argument("--eta-slab", type=int, default=ETA_SLAB)
    p.add_argument("--outdir", default=None, help="default: <processed>/<set>/pea<depth>")
    a = p.parse_args()

    exp_dir, proc_dir = set_dirs(a.set)
    files = sorted(glob.glob(f"{exp_dir}/{a.run}/norkyst_his_*.nc"))
    if not files:
        raise SystemExit(f"No his files for {a.set}/{a.run}")

    index = {}  # ocean_time (s) -> (file, record)
    for f in files:
        with xr.open_dataset(f, decode_times=False) as ds:
            for i, t in enumerate(ds.ocean_time.values):
                index[float(t)] = (f, i)
    times = sorted(index)
    if a.max_records:
        times = times[: a.max_records]
    n = len(times)
    print(f"{a.set}/{a.run}: {n} records, "
          f"{np.datetime64(int(times[0]), 's')} to {np.datetime64(int(times[-1]), 's')}")

    fields = []
    lon = lat = None
    for k, t in enumerate(times):
        f, i = index[t]
        with xr.open_dataset(f, decode_times=False) as ds:
            fields.append(pea(ds, tidx=i, zmin=a.zmin, zmax=a.zmax, slab=a.eta_slab,
                              ref=a.ref).values.astype("float32"))
            if lon is None:
                lon, lat = ds.lon_rho.load(), ds.lat_rho.load()
        print(f"  {k + 1}/{n} done", end="\r")
    print()

    res = xr.Dataset(
        {"pea": (("ocean_time", "eta_rho", "xi_rho"), np.stack(fields),
                 {"units": "J m-3", "long_name": f"potential energy anomaly, {a.run}"})},
        coords={"lon_rho": lon, "lat_rho": lat,
                "ocean_time": ("ocean_time", np.array(times, dtype="float64"),
                               {"units": "seconds since 1970-01-01 00:00:00", "calendar": "proleptic_gregorian"})},
        attrs={
            "title": f"Hourly PEA, {a.run}, {a.set}",
            "ref": a.ref,
            "zmin": "bottom" if a.zmin is None else a.zmin,
            "zmax": "surface" if a.zmax is None else a.zmax,
            "source_files": " ".join(os.path.basename(f) for f in files),
        },
    )
    depth = "" if a.zmin is None else f"{int(-a.zmin)}"
    outdir = a.outdir or f"{proc_dir}/pea{depth}"
    os.makedirs(outdir, exist_ok=True)
    fname = f"{outdir}/pea_{a.run}_{a.set}.nc"
    enc = {"pea": {"zlib": True, "complevel": 4, "dtype": "float32", "_FillValue": np.float32(np.nan)}}
    res.to_netcdf(fname, encoding=enc)
    print("wrote", fname)


if __name__ == "__main__":
    main()
