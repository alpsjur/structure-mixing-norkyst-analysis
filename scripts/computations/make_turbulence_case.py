"""Hourly depth-range mean TKE, GLS and dissipation of one run for a case set (case1/case2), from the hourly his files.

Two depth ranges by default: 0-25 m (semisub extent) and 25-130 m (down to spar extent).
Per range: tke (m2 s-2), gls (mean psi), eps (gls**1.5 per record, GEN closure, m2 s-3),
H (water thickness inside the range, m). Combine ranges with thickness weights.
Includes the ramp-up records of his_0000. A stamp present in two files is used once (later file wins).

Output: <processed>/<set>/turbulence/turbulence_<run>_<set>.nc with dims (ocean_time, eta_rho, xi_rho),
one record per unique ocean_time.

Usage (repo root), VM test:
    python scripts/computations/make_turbulence_case.py semisub case2 --max-records 3 --outdir files/test
"""
import argparse
import glob
import os
import sys

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
sys.path.insert(0, ".")

import numpy as np
import xarray as xr

from analysis.io import his_index, set_dirs, write_records
from analysis.turbulence import turbulence

# ---- settings (override on the command line) -------------------------------
ETA_SLAB = 100  # eta rows per slab; increase on HPC
SEMISUB_DEPTH = 25.0  # m
SPAR_DEPTH = 130.0  # m
# -----------------------------------------------------------------------------


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("run", help="wakeref, spar or semisub")
    p.add_argument("set", help="case1 or case2")
    p.add_argument("--semisub-depth", type=float, default=SEMISUB_DEPTH)
    p.add_argument("--spar-depth", type=float, default=SPAR_DEPTH)
    p.add_argument("--max-records", type=int, default=None, help="use only the first N records (testing)")
    p.add_argument("--eta-slab", type=int, default=ETA_SLAB)
    p.add_argument("--outdir", default=None, help="default: <processed>/<set>/turbulence")
    a = p.parse_args()

    d1, d2 = a.semisub_depth, a.spar_depth
    names = {f"0_{d1:g}": (-d1, 0.0), f"{d1:g}_{d2:g}": (-d2, -d1)}

    exp_dir, proc_dir = set_dirs(a.set)
    files = sorted(glob.glob(f"{exp_dir}/{a.run}/norkyst_his_*.nc"))
    if not files:
        raise SystemExit(f"No his files for {a.set}/{a.run}")
    index = his_index(files)
    times = sorted(index)
    if a.max_records:
        times = times[: a.max_records]
    n = len(times)
    print(f"{a.set}/{a.run}: {n} records, "
          f"{np.datetime64(int(times[0]), 's')} to {np.datetime64(int(times[-1]), 's')}")

    def records():
        for k, t in enumerate(times):
            f, i = index[t]
            with xr.open_dataset(f, decode_times=False) as ds:
                yield turbulence(ds, names, tidxs=[i], slab=a.eta_slab).load()
            print(f"  {k + 1}/{n} done", end="\r")
        print()

    outdir = a.outdir or f"{proc_dir}/turbulence"
    os.makedirs(outdir, exist_ok=True)
    fname = f"{outdir}/turbulence_{a.run}_{a.set}.nc"
    attrs = {
        "title": f"Hourly depth-range mean turbulence, {a.run}, {a.set}",
        "ranges": " ".join(f"{k}: {v[0]:g} to {v[1]:g} m" for k, v in names.items()),
        "source_files": " ".join(os.path.basename(f) for f in files),
    }
    write_records(fname, records(), times, attrs)
    print("wrote", fname)


if __name__ == "__main__":
    main()
