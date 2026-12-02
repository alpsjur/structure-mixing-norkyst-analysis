"""Hourly wind-farm mean time series for a case set: PEA, current speed and turbulence.

Run from the repo root. One figure per run and variable (6 farm rows sharing the time axis), same layout as the
full-period farm time series: experiment and wakeref (left), experiment - wakeref (right).
Horizontal lines show the time mean (dashed, same colour as the curve; the difference panel has the mean of
the difference). The mean starts at the case start (ramp-up complete); the ramp-up period is shaded and excluded.
Farm mean = NaN-aware mean over the mask cells of the hourly field.
Depth range for current and turbulence matches the structure: semisub 0-25 m, spar 0-130 m (0_25 and 25_130
combined, weighted by H). PEA: pea50 and pea150 files (0-50 m, 0-150 m) for both runs.
Turbulence: the first record and the case-start record (00:00, start of his_0001) are dropped, since tke/gls
are reset to their minimum there (the processed file takes that stamp from his_0001).
Figures: figures/<variable>_timeseries/<variable>_<run>_<set>.png (speed -> current_timeseries)

Usage: python scripts/plotting/case_farm_timeseries.py [case2] [semisub|spar ...]  (default: case2, both runs)
Variables are set in VARS; processed files are read from <processed>/<set>/ (override with PROCESSED_DIR).
"""
import os
import sys

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
sys.path.insert(0, ".github/skills/figure-style")
sys.path.insert(0, ".")

from pathlib import Path

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

from analysis.io import MASKS, set_dirs, farm_names
from map_example import save_fig

# ---- settings ---------------------------------------------------------------
CASE_START = {"case1": "2022-04-16", "case2": "2022-08-09"}
RUNS = {"semisub": (["0_25"], "0-25 m"), "spar": (["0_25", "25_130"], "0-130 m")}
# name -> (folder, file prefix, variable, long label, unit, depth-dependent)
VARS = {
    "pea50": ("pea50", "pea", "pea", "PEA 0-50 m", "J m$^{-3}$", False),
    "pea150": ("pea150", "pea", "pea", "PEA 0-150 m", "J m$^{-3}$", False),
    "speed": ("current", "current", "speed", "current speed", "m s$^{-1}$", True),
    "tke": ("turbulence", "turbulence", "tke", "TKE", "m$^2$ s$^{-2}$", True),
    "gls": ("turbulence", "turbulence", "gls", "GLS (mean $\\psi$)", "", True),
    "eps": ("turbulence", "turbulence", "eps", "dissipation (GLS$^{1.5}$)", "m$^2$ s$^{-3}$", True),
}
PROCESSED_DIR = None  # default: processed dir of the set
# -----------------------------------------------------------------------------

masks = xr.open_dataset(MASKS)
FARMS = farm_names(masks)  # north to south


def farm_slices(mask):
    eta, xi = np.nonzero(mask)
    return slice(eta.min(), eta.max() + 1), slice(xi.min(), xi.max() + 1)


FARM_SEL = {}
for farm in FARMS:
    m = masks[farm].values > 0
    FARM_SEL[farm] = farm_slices(m) + (m,)


def farm_series(case, run, key, ranges):
    """farm -> DataArray (ocean_time) of the hourly farm mean."""
    folder, prefix, var, *_ = VARS[key]
    base = Path(PROCESSED_DIR) if PROCESSED_DIR else Path(set_dirs(case)[1])
    ds = xr.open_dataset(base / folder / f"{prefix}_{run}_{case}.nc")
    if folder == "turbulence":  # tke/gls are reset at the first record of each segment (run start, 00:00 case start)
        t = ds.ocean_time.values
        ds = ds.isel(ocean_time=(t != t[0]) & (t != np.datetime64(CASE_START[case])))
    out = {}
    for farm, (es, xs, m) in FARM_SEL.items():
        sub = ds.isel(eta_rho=es, xi_rho=xs)
        w = xr.DataArray(m[es, xs], dims=("eta_rho", "xi_rho"))
        if not VARS[key][5]:
            f = sub[var]
        elif len(ranges) == 1:
            f = sub[f"{var}_{ranges[0]}"]
        else:
            H = sum(sub[f"H_{r}"] for r in ranges)
            f = sum(sub[f"{var}_{r}"].fillna(0) * sub[f"H_{r}"] for r in ranges) / H.where(H > 0)
        out[farm] = f.where(w).mean(("eta_rho", "xi_rho")).load()
    return out


def hline(ax, series, color):
    ax.axhline(float(series.mean()), color=color, linestyle="--", linewidth=1)


def main():
    args = sys.argv[1:]
    case = args.pop(0) if args and args[0].startswith("case") else "case2"
    start = np.datetime64(CASE_START[case])
    for run in args or list(RUNS):
        ranges, label = RUNS[run]
        for key, (folder, _, _, name, unit, depth) in VARS.items():
            exp, wake = farm_series(case, run, key, ranges), farm_series(case, "wakeref", key, ranges)
            fig, axes = plt.subplots(len(FARMS), 2, figsize=(16, 2.4 * len(FARMS)), sharex=True,
                                     layout="constrained")
            for row, farm in zip(axes, FARMS):
                e, w = xr.align(exp[farm], wake[farm], join="inner")
                d = e - w
                after = e.ocean_time.values >= start
                row[0].plot(w.ocean_time, w, color="tab:gray", label="wakeref")
                row[0].plot(e.ocean_time, e, color="tab:blue", label=run)
                row[1].plot(d.ocean_time, d, color="tab:red")
                row[1].axhline(0, color="black", linewidth=0.5)
                hline(row[0], w[after], "tab:gray")
                hline(row[0], e[after], "tab:blue")
                hline(row[1], d[after], "tab:red")
                row[0].set_ylabel(farm.replace("_", " ") + (f"\n({unit})" if unit else ""))
                for ax in row:
                    ax.axvspan(e.ocean_time.values[0], start, color="gold", alpha=0.15, linewidth=0)
                    ax.grid(alpha=0.3)
            axes[0, 0].legend(loc="upper right", ncol=2)
            axes[0, 0].set_title(f"Hourly farm mean {name}" + (f" ({label})" if depth else "") + f", {case}")
            axes[0, 1].set_title(f"{run} - wakeref (dashed: mean from {np.datetime_as_string(start)}; "
                                 "shaded: ramp-up)")
            axes[-1, 0].xaxis.set_major_formatter(mdates.ConciseDateFormatter(mdates.AutoDateLocator()))
            save_fig(fig, f"{key}_{run}_{case}", f"{'current' if key == 'speed' else key}_timeseries")
            plt.close(fig)
            print(case, run, key, "done", flush=True)


if __name__ == "__main__":
    main()
