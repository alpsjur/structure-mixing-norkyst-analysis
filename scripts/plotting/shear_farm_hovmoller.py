"""Hovmoller plots of 3-hourly farm-mean squared vertical shear S^2 for all wind farms.

One farm per row (ordered north to south), time on the x-axis, depth (0-200 m) on the y-axis,
S^2 = (du/dz)^2 + (dv/dz)^2 (s-2) as colour on a shared log scale.

Output: figures/farm_profiles/shear_<run>_hovmoller.png

Usage (repo root):
    python scripts/plotting/shear_farm_hovmoller.py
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
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from matplotlib.colors import LogNorm

from analysis.io import MASKS, OUTDIR, farm_names
from map_example import save_fig
from scripts.plotting.density_farm_hovmoller import FOCUS_PERIODS, pycnocline_depth


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--run", default="wakeref", help="run name (default: wakeref)")
    p.add_argument("--indir", default=f"{OUTDIR}/farm_profiles", help="directory with profiles_*.nc")
    p.add_argument("--masks", default=MASKS)
    p.add_argument("--min-dsigma", type=float, default=0.15, help="min column delta(sigma0) to show pycnocline (kg m-3)")
    a = p.parse_args()

    masks = xr.open_dataset(a.masks)
    farms = farm_names(masks)
    indir = Path(a.indir)

    datasets = {farm: xr.open_dataset(indir / f"profiles_{farm}_{a.run}.nc") for farm in farms}
    all_s2 = np.concatenate([ds.S2_mean.values.ravel() for ds in datasets.values()])
    all_s2 = all_s2[np.isfinite(all_s2) & (all_s2 > 0)]
    vmin, vmax = np.nanpercentile(all_s2, [1, 99])

    norm = LogNorm(vmin=vmin, vmax=vmax)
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
        depth = -ds.z.values  # positive downward (0 to 200 m)
        s2 = ds.S2_mean.values.T  # (z, ocean_time)
        sigma0 = (ds.rho_mean.values - 1000.0).T

        pcm = ax.pcolormesh(
            t,
            depth,
            s2,
            cmap=cmocean.cm.speed,
            norm=norm,
            shading="auto",
            rasterized=True,
        )
        z_pyc = pycnocline_depth(sigma0, depth, smooth=True, min_dsigma=a.min_dsigma)
        ax.plot(
            t,
            z_pyc,
            color="white",
            linewidth=1.0,
            alpha=0.9,
            path_effects=[pe.Stroke(linewidth=2.0, foreground="black", alpha=0.5), pe.Normal()],
        )
        for label, (t0, t1) in FOCUS_PERIODS.items():
            ax.axvspan(t0, t1, facecolor="gold", alpha=0.18, zorder=2)
            for bound in (t0, t1):
                ax.axvline(bound, color="gold", linestyle="--", linewidth=0.8, alpha=0.85, zorder=3)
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
                    color="#b8860b",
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

    cbar = fig.colorbar(pcm, ax=axes, extend="both", pad=0.02, aspect=35)
    cbar.set_label(r"Squared vertical shear $S^2$ (s$^{-2}$)")

    fig.suptitle(f"Wind-farm mean S$^2$ ({a.run}, 3-hourly)", fontsize=12)
    save_fig(fig, f"shear_{a.run}_hovmoller", "farm_profiles")
    plt.close(fig)


if __name__ == "__main__":
    main()
