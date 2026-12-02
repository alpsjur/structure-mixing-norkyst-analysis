"""Paths and file helpers shared by the scripts."""
import glob

import numpy as np
import xarray as xr

ROOT = "/lustre/storeB/project/nwp/havvind/structure_mixing"
EXPERIMENTS = f"{ROOT}/experiments"  # <set>/<run>/
PROCESSED = f"{ROOT}/processed"  # <set>/<product>/
BASE = f"{EXPERIMENTS}/full"  # full-period runs: BASE/<run>/
OUTDIR = f"{PROCESSED}/full"  # full-period products: OUTDIR/<product>/


def set_dirs(case):
    """(experiments dir, processed dir) of a set, e.g. set_dirs("case2")."""
    return f"{EXPERIMENTS}/{case}", f"{PROCESSED}/{case}"
MASKS = f"{ROOT}/masks/windfarm_masks.nc"


def file_times(run):
    """Return {ocean_time (s): path} for all avg files of a run."""
    out = {}
    for f in sorted(glob.glob(f"{BASE}/{run}/norkyst_avg_*.nc")):
        with xr.open_dataset(f, decode_times=False) as ds:
            out[float(ds.ocean_time.values[0])] = f
    return out


def month_of(t):
    return str(np.datetime64(int(t), "s").astype("datetime64[M]"))


def eta_dim(da):
    return next(d for d in da.dims if d.startswith("eta_"))


def his_index(files):
    """{ocean_time (s): (file, record)} over his files; a stamp in two files is used once (later file wins)."""
    index = {}
    for f in files:
        with xr.open_dataset(f, decode_times=False) as ds:
            for i, t in enumerate(ds.ocean_time.values):
                index[float(t)] = (f, i)
    return index


def write_records(fname, records, times, attrs):
    """Write an iterable of 2D Datasets (one per time) to fname with an ocean_time dimension.

    Records are appended one at a time, so only one is held in memory.
    """
    import netCDF4

    first = True
    for k, rec in enumerate(records):
        rec = rec.astype("float32").expand_dims(ocean_time=[times[k]])
        if first:
            rec = rec.assign_coords(ocean_time=("ocean_time", np.array([times[k]], dtype="float64"),
                                                {"units": "seconds since 1970-01-01 00:00:00",
                                                 "calendar": "proleptic_gregorian"}))
            rec.attrs.update(attrs)
            enc = {v: {"zlib": True, "complevel": 4, "dtype": "float32", "_FillValue": np.float32(np.nan)}
                   for v in rec.data_vars}
            rec.to_netcdf(fname, encoding=enc, unlimited_dims=["ocean_time"])
            first = False
        else:
            with netCDF4.Dataset(fname, "a") as nc:
                nc["ocean_time"][k] = times[k]
                for v in rec.data_vars:
                    nc[v][k] = rec[v].values[0]


def farm_names(masks):
    """Wind-farm names of a mask dataset, ordered north to south (by mean latitude of the mask cells)."""
    farms = [v for v in masks.data_vars if not v.endswith("_sectors")]
    return sorted(farms, key=lambda f: -float(masks.lat_rho.where(masks[f] > 0).mean()))
