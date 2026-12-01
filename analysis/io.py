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
