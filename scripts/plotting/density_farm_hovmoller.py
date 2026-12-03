"""Hovmoller plots of 3-hourly farm-mean potential density (sigma0) for all wind farms.

One farm per row (ordered north to south), time on the x-axis, depth (0-200 m) on the y-axis,
and potential density anomaly (rho - 1000, kg m-3) as colour on a shared scale.

Output: figures/farm_profiles/density_<run>_hovmoller.png

Usage (repo root):
    python scripts/plotting/density_farm_hovmoller.py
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

from analysis.io import MASKS, OUTDIR, farm_names
from map_example import save_fig

FOCUS_PERIODS = {
    "case1": (np.datetime64("2022-04-16T00:00"), np.datetime64("2022-04-20T00:00")),
    "case2": (np.datetime64("2022-08-09T00:00"), np.datetime64("2022-08-13T00:00")),
}


def pycnocline_depth(sigma0, depth, smooth=True, min_dsigma=0.05):
    """Depth (m, positive down) of max vertical density gradient d(sigma0)/d(depth).

    sigma0 has shape (nz, nt). If smooth=True, applies a 24-h (8-step) rolling mean in time
    and masks timestamps where column delta(sigma0) < min_dsigma.
    """
    field = sigma0
    if smooth:
        da = xr.DataArray(sigma0, dims=("z", "t")).rolling(t=8, center=True, min_periods=1).mean()
        field = da.values

    grad = np.gradient(field, depth, axis=0)
    # Ignore bottom NaN boundary artefacts where np.gradient spreads NaN one level upward
    valid = np.isfinite(grad)
    z_pyc = np.full(field.shape[1], np.nan)
    for k in range(field.shape[1]):
        ok = valid[:, k]
        if not np.any(ok):
            continue
        col = field[:, k]
        if min_dsigma is not None and (np.nanmax(col) - np.nanmin(col)) < min_dsigma:
            continue
        idx = np.argmax(grad[ok, k])
        z_pyc[k] = depth[ok][idx]
    return z_pyc


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--run", default="wakeref", help="run name (default: wakeref)")
    p.add_argument("--indir", default=f"{OUTDIR}/farm_profiles", help="directory with profiles_*.nc")
    p.add_argument("--masks", default=MASKS)
    p.add_argument("--raw-pycno", action="store_true", help="skip smoothing and weak-stratification mask")
    p.add_argument("--min-dsigma", type=float, default=0.15, help="min column delta(sigma0) to show pycnocline (kg m-3)")
    a = p.parse_args()

    masks = xr.open_dataset(a.masks)
    farms = farm_names(masks)
    indir = Path(a.indir)

    datasets = {farm: xr.open_dataset(indir / f"profiles_{farm}_{a.run}.nc") for farm in farms}
    all_sigma = np.concatenate([ds.rho_mean.values.ravel() - 1000.0 for ds in datasets.values()])
    vmin, vmax = np.nanpercentile(all_sigma, [1, 99])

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
        sigma0 = (ds.rho_mean.values - 1000.0).T  # (z, ocean_time)

        pcm = ax.pcolormesh(
            t,
            depth,
            sigma0,
            cmap=cmocean.cm.dense,
            vmin=vmin,
            vmax=vmax,
            shading="auto",
            rasterized=True,
        )
        z_pyc = pycnocline_depth(
            sigma0,
            depth,
            smooth=not a.raw_pycno,
            min_dsigma=None if a.raw_pycno else a.min_dsigma,
        )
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
    cbar.set_label(r"Potential density anomaly $\sigma_0$ (kg m$^{-3}$)")

    fig.suptitle(f"Wind-farm mean potential density ({a.run}, 3-hourly)", fontsize=12)
    suffix = "_raw_pycno" if a.raw_pycno else ""
    save_fig(fig, f"density_{a.run}_hovmoller{suffix}", "farm_profiles")
    plt.close(fig)


if __name__ == "__main__":
    main()
