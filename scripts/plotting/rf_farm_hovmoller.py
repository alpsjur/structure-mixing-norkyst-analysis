"""Hovmoller plots of flux Richardson number Rf = -B / P_d for all wind farms.

P_d = 0.5 * str_cd * str_a * speed3_mean, using structure parameters from docs/farm_str_a.csv
(farm-averaged str_a by default, or 1-turbine cell str_a with --cell-scale).
Depth is limited to the structure draft (25 m for semisub, 130 m for spar).
Plotted on a symmetric log scale around Rf = 1 (-B = P_d) with pycnocline depth and focus periods.

Output: figures/farm_profiles/rf_<structure>_<run>_hovmoller.png

Usage (repo root):
    python scripts/plotting/rf_farm_hovmoller.py --structure semisub
    python scripts/plotting/rf_farm_hovmoller.py --structure spar
"""
import argparse
import csv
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

DRAFTS = {"semisub": 25.0, "spar": 130.0}
STR_CSV = Path("docs/farm_str_a.csv")


def load_str_params(structure, cell_scale=False):
    """Return {farm: (str_cd, str_a)} from docs/farm_str_a.csv."""
    col = f"str_a_1turb_{structure}_m-1" if cell_scale else f"str_a_farm_avg_{structure}_m-1"
    out = {}
    with STR_CSV.open() as f:
        for row in csv.DictReader(f):
            out[row["farm"]] = (float(row["str_cd"]), float(row[col]))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--structure", choices=("semisub", "spar"), default="semisub")
    p.add_argument("--run", default="wakeref", help="run name (default: wakeref)")
    p.add_argument("--indir", default=f"{OUTDIR}/farm_profiles", help="directory with profiles_*.nc")
    p.add_argument("--masks", default=MASKS)
    p.add_argument("--cell-scale", action="store_true", help="use 1-turbine cell str_a instead of farm-averaged")
    p.add_argument("--min-dsigma", type=float, default=0.15, help="min column delta(sigma0) for pycnocline (kg m-3)")
    a = p.parse_args()

    draft = DRAFTS[a.structure]
    str_params = load_str_params(a.structure, cell_scale=a.cell_scale)
    masks = xr.open_dataset(a.masks)
    farms = farm_names(masks)
    indir = Path(a.indir)

    norm = LogNorm(vmin=1e-3, vmax=1e3)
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
        depth_full = -ds.z.values
        sigma0_full = (ds.rho_mean.values - 1000.0).T
        z_pyc = pycnocline_depth(sigma0_full, depth_full, smooth=True, min_dsigma=a.min_dsigma)

        in_draft = depth_full <= draft
        depth = depth_full[in_draft]
        b_mean = ds.B_mean.values[:, in_draft].T
        sp3 = ds.speed3_mean.values[:, in_draft].T

        cd, str_a = str_params[farm]
        p_d = 0.5 * cd * str_a * sp3
        with np.errstate(divide="ignore", invalid="ignore"):
            rf = np.where((p_d > 1e-12) & (b_mean < 0), -b_mean / p_d, np.nan)

        pcm = ax.pcolormesh(
            t,
            depth,
            rf,
            cmap=cmocean.cm.balance,
            norm=norm,
            shading="auto",
            rasterized=True,
        )
        ax.plot(
            t,
            np.where(z_pyc <= draft, z_pyc, np.nan),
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
                    -0.03 * draft,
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
    axes[0].set_ylim(draft, 0)
    axes[-1].xaxis.set_major_locator(mdates.MonthLocator())
    axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%b %Y"))
    axes[-1].set_xlabel("Time")

    cbar = fig.colorbar(pcm, ax=axes, extend="both", pad=0.02, aspect=35)
    cbar.set_label(r"Flux Richardson number $R_f = -B / P_d$")

    scale_lbl = "1-turbine cell" if a.cell_scale else "farm-averaged"
    fig.suptitle(
        f"Flux Richardson number ({a.structure}, {scale_lbl} $a$, {a.run}, 3-hourly)",
        fontsize=12,
    )
    suffix = "_cell" if a.cell_scale else ""
    save_fig(fig, f"rf_{a.structure}{suffix}_{a.run}_hovmoller", "farm_profiles")
    plt.close(fig)


if __name__ == "__main__":
    main()
