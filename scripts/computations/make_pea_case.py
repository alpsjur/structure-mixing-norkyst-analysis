"""Hourly PEA of one run for a case set (case1/case2), from the hourly his files.

Includes the ramp-up records in his_0000. Records are matched by ocean_time; a stamp
present in two files (00:00 in his_0000 and his_0001) is used once (later file wins).

Several lower integration limits can be given to --zmin (m, negative down) and are made in one
pass, which shares the expensive density calculation. Without --zmin the whole column is used.

Output: <processed>/<set>/pea<abs(zmin)>/pea_<run>_<set>.nc (pea/ for the whole column) with dims
(ocean_time, eta_rho, xi_rho), variable pea in J m-3. With --outdir the subfolders go there.

Usage (repo root), VM test:
    python scripts/computations/make_pea_case.py semisub case2 --zmin -50 -150 --zmax 0 --max-records 3 --outdir files/test
"""
import argparse
import glob
import os
import sys

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
sys.path.insert(0, ".")

import numpy as np
import xarray as xr

from analysis.io import his_index, set_dirs
from analysis.pea import pea_ranges

ETA_SLAB = 100  # eta rows per PEA slab; increase on HPC


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("run", help="wakeref, spar or semisub")
    p.add_argument("set", help="case1 or case2")
    p.add_argument("--zmin", type=float, nargs="+", default=[None],
                   help="lower integration limit(s) (m, negative down); default: whole column")
    p.add_argument("--zmax", type=float, default=None, help="upper integration limit (m, relative to surface)")
    p.add_argument("--ref", choices=["ts", "rho"], default="ts")
    p.add_argument("--max-records", type=int, default=None, help="use only the first N records (testing)")
    p.add_argument("--eta-slab", type=int, default=ETA_SLAB)
    p.add_argument("--outdir", default=None, help="default: <processed>/<set>")
    p.add_argument("--skip-existing", action="store_true", help="skip depths whose output file exists")
    a = p.parse_args()

    exp_dir, proc_dir = set_dirs(a.set)
    base = a.outdir or proc_dir
    depths = a.zmin
    fnames = {}
    for d in depths:
        sub = "pea" if d is None else f"pea{int(-d)}"
        fnames[d] = f"{base}/{sub}/pea_{a.run}_{a.set}.nc"
    if a.skip_existing:
        depths = [d for d in depths if not os.path.exists(fnames[d])]
        if not depths:
            print(f"{a.set}/{a.run}: all outputs exist, skipping")
            return

    files = sorted(glob.glob(f"{exp_dir}/{a.run}/norkyst_his_*.nc"))
    if not files:
        raise SystemExit(f"No his files for {a.set}/{a.run}")
    index = his_index(files)
    times = sorted(index)
    if a.max_records:
        times = times[: a.max_records]
    n = len(times)
    print(f"{a.set}/{a.run}: {n} records, zmin {a.zmin}, "
          f"{np.datetime64(int(times[0]), 's')} to {np.datetime64(int(times[-1]), 's')}", flush=True)

    ranges = [(d, a.zmax) for d in depths]
    fields = [[] for _ in depths]
    lon = lat = None
    for k, t in enumerate(times):
        f, i = index[t]
        with xr.open_dataset(f, decode_times=False) as ds:
            for lst, da in zip(fields, pea_ranges(ds, tidx=i, ranges=ranges, slab=a.eta_slab, ref=a.ref)):
                lst.append(da.values.astype("float32"))
            if lon is None:
                lon, lat = ds.lon_rho.load(), ds.lat_rho.load()
        print(f"  {k + 1}/{n} done", end="\r", flush=True)
    print()

    for d, lst in zip(depths, fields):
        res = xr.Dataset(
            {"pea": (("ocean_time", "eta_rho", "xi_rho"), np.stack(lst),
                     {"units": "J m-3", "long_name": f"potential energy anomaly, {a.run}"})},
            coords={"lon_rho": lon, "lat_rho": lat,
                    "ocean_time": ("ocean_time", np.array(times, dtype="float64"),
                                   {"units": "seconds since 1970-01-01 00:00:00",
                                    "calendar": "proleptic_gregorian"})},
            attrs={
                "title": f"Hourly PEA, {a.run}, {a.set}",
                "ref": a.ref,
                "zmin": "bottom" if d is None else d,
                "zmax": "surface" if a.zmax is None else a.zmax,
                "source_files": " ".join(os.path.basename(f) for f in files),
            },
        )
        os.makedirs(os.path.dirname(fnames[d]), exist_ok=True)
        enc = {"pea": {"zlib": True, "complevel": 4, "dtype": "float32", "_FillValue": np.float32(np.nan)}}
        res.to_netcdf(fnames[d], encoding=enc)
        print("wrote", fnames[d])


if __name__ == "__main__":
    main()
