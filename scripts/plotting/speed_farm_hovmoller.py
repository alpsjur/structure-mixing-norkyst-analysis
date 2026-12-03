"""Hovmoller plots of 3-hourly farm-mean current speed for all wind farms.

One farm per row (ordered north to south), time on the x-axis, depth (0-200 m) on the y-axis,
and current speed (m s-1) as colour on a shared scale, with focus periods marked.

Output: figures/farm_profiles/speed_<run>_hovmoller.png

Usage (repo root):
    python scripts/plotting/speed_farm_hovmoller.py
"""
import argparse
import os
import sys

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
sys.path.insert(0, ".github/skills/figure-style")
sys.path.insert(0, ".")

from pathlib import Path

import cmocean
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

from analysis.io import MASKS, OUTDIR, farm_names
from map_example import save_fig

FOCUS_PERIODS = {
    "case1": (np.datetime64("2022-04-16T00:00"), np.datetime64("2022-04-20T00:00")),
    "case2": (np.datetime64("2022-08-09T00:00"), np.datetime64("2022-08-13T00:00")),
}


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--run", default="wakeref", help="run name (default: wakeref)")
    p.add_argument("--indir", default=f"{OUTDIR}/farm_profiles", help="directory with profiles_*.nc")
    p.add_argument("--masks", default=MASKS)
    a = p.parse_args()

    masks = xr.open_dataset(a.masks)
    farms = farm_names(masks)
    indir = Path(a.indir)

    datasets = {farm: xr.open_dataset(indir / f"profiles_{farm}_{a.run}.nc") for farm in farms}
    all_speed = np.concatenate([ds.speed_mean.values.ravel() for ds in datasets.values()])
    vmax = float(np.nanpercentile(all_speed, 99))

    fig, axes = plt.subplots(
        len(farms),
        1,
        figsize=(12, 11),
        sharex=True,
        sharey=True,
        constrained_layout=True,
    )

    pcm = None
    for ax, farm in zip(axes, farms):
        ds = datasets[farm]
        t = ds.ocean_time.values
        depth = -ds.z.values
        speed = ds.speed_mean.values.T  # (z, ocean_time)

        pcm = ax.pcolormesh(
            t,
            depth,
            speed,
            cmap=cmocean.cm.speed,
            vmin=0.0,
            vmax=vmax,
            shading="auto",
            rasterized=True,
        )
        for label, (t0, t1) in FOCUS_PERIODS.items():
            ax.axvspan(t0, t1, facecolor="crimson", alpha=0.14, zorder=2)
            for bound in (t0, t1):
                ax.axvline(bound, color="crimson", linestyle="--", linewidth=0.8, alpha=0.85, zorder=3)
            if ax is axes[0]:
                t_mid = t0 + (t1 - t0) / 2
                ax.text(
                    t_mid,
                    -6,
                    label,
                    ha="center",
                    va="bottom",
                    fontsize=8.5,
                    fontweight="bold",
                    color="crimson",
                    clip_on=False,
                )
        ax.set_title(farm, loc="left", fontsize=10, fontweight="bold")
        ax.set_ylabel("Depth (m)")
        ax.set_facecolor("#e8e8e8")

    axes[0].invert_yaxis()
    axes[0].set_ylim(200, 0)
    axes[-1].xaxis.set_major_locator(mdates.MonthLocator())
    axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%b %Y"))
    axes[-1].set_xlabel("Time")

    cbar = fig.colorbar(pcm, ax=axes, extend="max", pad=0.02, aspect=35)
    cbar.set_label(r"Current speed $|u|$ (m s$^{-1}$)")

    fig.suptitle(f"Wind-farm mean current speed ({a.run}, 3-hourly)", fontsize=12)
    save_fig(fig, f"speed_{a.run}_hovmoller", "farm_profiles")
    plt.close(fig)


if __name__ == "__main__":
    main()
