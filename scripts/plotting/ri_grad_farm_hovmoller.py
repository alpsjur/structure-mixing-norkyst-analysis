"""Hovmoller plots of gradient Richardson number Ri = N^2 / S^2 for all wind farms.

N^2 = -(g/rho0) d(rho)/dz, S^2 = (du/dz)^2 + (dv/dz)^2, both on s_w interfaces (see
analysis/farm_profiles.py). Local, nonlinear quantity; Ri < 0.25 is the shear-instability
criterion. Plotted on a symmetric log scale centred on Ri = 0.25, with pycnocline depth
and focus periods, over the full 0-200 m water column.

Output: figures/farm_profiles/ri_grad_<run>_hovmoller.png

Usage (repo root):
    python scripts/plotting/ri_grad_farm_hovmoller.py
"""
import os
import sys

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
sys.path.insert(0, ".github/skills/figure-style")
sys.path.insert(0, ".")

import argparse
from pathlib import Path

import cmocean
import matplotlib.dates as mdates
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from matplotlib.colors import SymLogNorm

from analysis.io import MASKS, OUTDIR, farm_names
from map_example import save_fig
from scripts.plotting.density_farm_hovmoller import FOCUS_PERIODS, pycnocline_depth

RI_CRIT = 0.25


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--run", default="wakeref", help="run name (default: wakeref)")
    p.add_argument("--indir", default=f"{OUTDIR}/farm_profiles", help="directory with profiles_*.nc")
    p.add_argument("--masks", default=MASKS)
    p.add_argument("--min-dsigma", type=float, default=0.15, help="min column delta(sigma0) for pycnocline (kg m-3)")
    a = p.parse_args()

    masks = xr.open_dataset(a.masks)
    farms = farm_names(masks)
    indir = Path(a.indir)

    norm = SymLogNorm(linthresh=RI_CRIT, vmin=-10.0, vmax=10.0, base=10)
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
        ds = xr.open_dataset(indir / f"profiles_{farm}_{a.run}.nc")
        t = ds.ocean_time.values
        depth = -ds.z.values
        n2 = ds.N2_mean.values.T
        s2 = ds.S2_mean.values.T
        sigma0 = (ds.rho_mean.values - 1000.0).T
        z_pyc = pycnocline_depth(sigma0, depth, smooth=True, min_dsigma=a.min_dsigma)

        with np.errstate(divide="ignore", invalid="ignore"):
            ri = np.where(s2 > 1e-12, n2 / s2, np.nan)

        pcm = ax.pcolormesh(
            t,
            depth,
            ri,
            cmap=cmocean.cm.balance,
            norm=norm,
            shading="auto",
            rasterized=True,
        )
        ax.plot(
            t,
            z_pyc,
            color="black",
            linewidth=1.0,
            alpha=0.85,
            path_effects=[pe.Stroke(linewidth=2.0, foreground="white", alpha=0.6), pe.Normal()],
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
    cbar.set_label(r"Gradient Richardson number $Ri = N^2 / S^2$ (critical: 0.25)")

    fig.suptitle(f"Gradient Richardson number ({a.run}, 3-hourly)", fontsize=12)
    save_fig(fig, f"ri_grad_{a.run}_hovmoller", "farm_profiles")
    plt.close(fig)


if __name__ == "__main__":
    main()
