"""Animate hourly depth-mean current speed of a case set: wakeref | run1 - wakeref | run2 - wakeref -> MP4.

Uses the files from scripts/computations/make_current_case.py (includes the ramp-up records).
All three panels use the same depth range (0_25, 25_130, or thickness-weighted 0_130).
By default, full-domain animations set the difference colour range per frame (99th percentile of
|difference| over both runs), while zoomed-in ``--region`` animations use a fixed colour range
across all frames (override with ``--vmax-mode``).
Run from the repo root, e.g.
    python scripts/plotting/speed_case_animation.py case1 --range 0_25 --region Vestavind_F
"""
import argparse
import os
import sys

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
sys.path.insert(0, ".github/skills/figure-style")
sys.path.insert(0, ".")

from pathlib import Path

import cartopy.crs as ccrs
import cmocean.cm as cmo
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from matplotlib.animation import FFMpegWriter

import map_example
from analysis.io import MASKS, set_dirs
from map_example import add_farm_outlines, draw_map

map_example.MASKS = MASKS

REGIONS = {
    "Nordavind_CD": ["Nordavind_C", "Nordavind_D"],
    "Nordvest_C": ["Nordvest_C"],
    "Vestavind_B": ["Vestavind_B"],
    "Vestavind_F": ["Vestavind_F"],
    "Sorvest_F": ["Sorvest_F"],
}
REGION_PADS = {
    "Nordavind_CD": 60,
    "Nordvest_C": 60,
    "Vestavind_B": 60,
    "Vestavind_F": 140,
    "Sorvest_F": 60,
}
RANGE_LABELS = {"0_25": "0-25 m", "25_130": "25-130 m", "0_130": "0-130 m"}


def select_speed(ds, depth_range):
    """Return 3D speed DataArray (ocean_time, eta_rho, xi_rho) for the requested depth range."""
    if depth_range in ("0_25", "25_130"):
        return ds[f"speed_{depth_range}"]
    H = ds["H_0_25"] + ds["H_25_130"]
    return (
        ds["speed_0_25"].fillna(0) * ds["H_0_25"]
        + ds["speed_25_130"].fillna(0) * ds["H_25_130"]
    ) / H.where(H > 0)


parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
parser.add_argument("set", help="case1 or case2")
parser.add_argument("--runs", nargs="+", default=["semisub", "spar"], help="experiment runs (max 2 panels)")
parser.add_argument("--range", default="0_25", choices=list(RANGE_LABELS),
                    help="Depth range for all panels (default: 0_25)")
parser.add_argument("--region", default=None, choices=list(REGIONS) + ["all"],
                    help="Zoom to a wind-farm region (or 'all' for one MP4 per region); default: full domain")
parser.add_argument("--pad", type=int, default=None,
                    help="Grid-cell padding around the wind-farm bounding box when --region is set (default: 140 for Vestavind_F, 60 for others)")
parser.add_argument("--vmax-mode", default="auto", choices=["auto", "fixed", "per-frame"],
                    help="Difference colour scale: 'fixed' across all frames, 'per-frame', or 'auto' (fixed for --region, per-frame for full domain)")
parser.add_argument("--current-dir", default=None, help="Directory with current files (default: <processed>/<set>/current)")
parser.add_argument("--outdir", default="figures/current_map", help="Default: figures/current_map")
parser.add_argument("--max-frames", type=int, default=None, help="Limit number of frames (for testing)")
parser.add_argument("--fps", type=int, default=3)
parser.add_argument("--dpi", type=int, default=100)
args = parser.parse_args()

CURRENT_DIR = Path(args.current_dir) if args.current_dir else Path(set_dirs(args.set)[1]) / "current"
RANGE_LABEL = RANGE_LABELS[args.range]
OUTDIR_FIG = Path(args.outdir)

runs = args.runs
dsets = {r: xr.open_dataset(CURRENT_DIR / f"current_{r}_{args.set}.nc") for r in ["wakeref"] + runs}
common = np.unique(np.concatenate([d.ocean_time.values for d in dsets.values()]))
for d in dsets.values():
    common = np.intersect1d(common, d.ocean_time.values)
if args.max_frames:
    common = common[: args.max_frames]
speed_full = {r: select_speed(d.sel(ocean_time=common), args.range) for r, d in dsets.items()}
times = speed_full["wakeref"].ocean_time.values
print(f"{len(times)} frames, {str(times[0])[:16]} to {str(times[-1])[:16]}")

lon_full, lat_full = dsets["wakeref"].lon_rho.load(), dsets["wakeref"].lat_rho.load()
masks = xr.open_dataset(MASKS) if args.region else None

if args.region == "all":
    regions_to_run = list(REGIONS)
elif args.region is not None:
    regions_to_run = [args.region]
else:
    regions_to_run = [None]

OUTDIR_FIG.mkdir(parents=True, exist_ok=True)

for region in regions_to_run:
    if region is not None:
        mask_union = np.zeros(lon_full.shape, dtype=bool)
        for farm in REGIONS[region]:
            mask_union |= masks[farm].values > 0
        eta, xi = np.nonzero(mask_union)
        n_eta, n_xi = mask_union.shape
        pad = args.pad if args.pad is not None else REGION_PADS[region]
        e0 = max(int(eta.min()) - pad, 0)
        e1 = min(int(eta.max()) + pad + 1, n_eta)
        x0 = max(int(xi.min()) - pad, 0)
        x1 = min(int(xi.max()) + pad + 1, n_xi)
        sl = dict(eta_rho=slice(e0, e1), xi_rho=slice(x0, x1))
        lon = lon_full.isel(**sl)
        lat = lat_full.isel(**sl)
        speed = {r: da.isel(**sl).load() for r, da in speed_full.items()}
        print(f"Region {region}: eta [{e0}:{e1}], xi [{x0}:{x1}] ({e1 - e0}x{x1 - x0} cells)")
        smax = float(np.nanpercentile(speed["wakeref"].values, 99))
    else:
        lon, lat = lon_full, lat_full
        speed = speed_full
        step = max(1, len(times) // 12)
        s_sub = np.concatenate([speed["wakeref"].isel(ocean_time=k).values[::5, ::5].ravel()
                                for k in range(0, len(times), step)])
        smax = float(np.nanpercentile(s_sub, 99))
    smax = smax if smax > 0 else 1.0
    print(f"  wakeref speed range: 0 to {smax:.3g} m s-1")

    use_fixed_vmax = (args.vmax_mode == "fixed") or (args.vmax_mode == "auto" and region is not None)
    if use_fixed_vmax:
        if region is not None:
            sw_all = speed["wakeref"].values
            all_abs = np.concatenate([np.abs(speed[r].values - sw_all).ravel() for r in runs])
        else:
            step = max(1, len(times) // 12)
            all_abs = np.concatenate([
                np.abs(speed[r].isel(ocean_time=k).values - speed["wakeref"].isel(ocean_time=k).values)[::5, ::5].ravel()
                for k in range(0, len(times), step)
                for r in runs
            ])
        fixed_vmax = float(np.nanpercentile(all_abs, 99))
        fixed_vmax = fixed_vmax if fixed_vmax > 0 else 1e-6
        print(f"  fixed difference range: +- {fixed_vmax:.3g} m s-1")
    else:
        fixed_vmax = None

    template = xr.DataArray(np.zeros(lon.shape), dims=lon.dims, coords={"lon_rho": lon, "lat_rho": lat})

    # Fixed axes positions (figure fractions) so the panels cannot move when tick labels change
    fig = plt.figure(figsize=(24, 10))
    PANEL_W, PANEL_H, PANEL_Y = 0.25, 0.78, 0.08
    CBAR_W, CBAR_Y, CBAR_H = 0.007, 0.2, 0.5
    axes = [fig.add_axes([x, PANEL_Y, PANEL_W, PANEL_H], projection=ccrs.NorthPolarStereo()) for x in (0.03, 0.34, 0.62)]
    cax_wake = fig.add_axes([0.285, CBAR_Y, CBAR_W, CBAR_H])
    cax_diff = fig.add_axes([0.90, CBAR_Y, CBAR_W, CBAR_H])
    pcm_wake = draw_map(axes[0], template, cmap=cmo.thermal, vmin=0, vmax=smax)
    v_init = fixed_vmax if fixed_vmax is not None else 1.0
    pcm_diff = [draw_map(ax, template, cmap=cmo.balance, vmin=-v_init, vmax=v_init) for ax in axes[1:1 + len(runs)]]
    for ax in axes:
        add_farm_outlines(ax)
    axes[0].set_title("wakeref")
    for ax, run in zip(axes[1:], runs):
        ax.set_title(f"{run} - wakeref")
    fig.colorbar(pcm_wake, cax=cax_wake, orientation="vertical", label="Current speed (m s$^{-1}$)", extend="max")
    fig.colorbar(pcm_diff[0], cax=cax_diff, orientation="vertical", label="Speed difference (m s$^{-1}$)",
                 extend="both")
    title = fig.suptitle("", y=0.97)

    suffix = f"_{region}" if region is not None else ""
    fname = OUTDIR_FIG / f"speed_{args.range}_{'-'.join(runs)}_{args.set}{suffix}.mp4"
    region_label = f" – {region}" if region is not None else ""
    writer = FFMpegWriter(fps=args.fps, codec="libx264", extra_args=["-pix_fmt", "yuv420p"])
    with writer.saving(fig, str(fname), dpi=args.dpi):
        for k, t in enumerate(times):
            sw = speed["wakeref"].isel(ocean_time=k).values
            diffs = [speed[r].isel(ocean_time=k).values - sw for r in runs]
            if fixed_vmax is not None:
                vmax = fixed_vmax
            else:
                vmax = max(float(np.nanpercentile(np.abs(d), 99)) for d in diffs)
                vmax = vmax if vmax > 0 else 1e-6
            pcm_wake.set_array(sw)
            for pcm, d in zip(pcm_diff, diffs):
                pcm.set_array(d)
                pcm.set_clim(-vmax, vmax)
            title.set_text(f"Hourly speed ({RANGE_LABEL}), {args.set}{region_label}, {str(t)[:16].replace('T', ' ')} UTC"
                           f"  (difference range $\\pm${vmax:.3g} m s$^{{-1}}$)")
            writer.grab_frame()
            print(f"  {k + 1}/{len(times)}", end="\r")
    plt.close(fig)
    print("\nwrote", fname)
