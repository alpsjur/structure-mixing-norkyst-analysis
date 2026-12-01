"""Animate hourly PEA of a case set: wakeref (log) | run1 - wakeref | run2 - wakeref -> MP4.

Uses the files from scripts/computations/make_pea_case.py (includes the ramp-up records).
The difference panels share one colour range that is set per frame (99th percentile of
|difference| over both runs).
Run from the repo root, e.g.
    python scripts/plotting/pea_case_animation.py case2 --runs semisub spar --depth 50
On the VM use --max-frames and --pea-dir (e.g. files/test) for a small test.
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
from matplotlib.colors import LogNorm

import map_example
from analysis.io import MASKS, set_dirs
from map_example import add_farm_outlines, draw_map

map_example.MASKS = MASKS

parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
parser.add_argument("set", help="case1 or case2")
parser.add_argument("--runs", nargs="+", default=["semisub", "spar"], help="experiment runs (max 2 panels)")
parser.add_argument("--depth", default="50", choices=["full", "50", "100", "150"],
                    help="PEA depth range: surface to 50/100/150 m, or whole column")
parser.add_argument("--pea-dir", default=None, help="Directory with PEA files (default: <processed>/<set>/pea<depth>)")
parser.add_argument("--outdir", default=None, help="Default: figures/pea<depth>_map")
parser.add_argument("--max-frames", type=int, default=None, help="Limit number of frames (for testing)")
parser.add_argument("--fps", type=int, default=6)
parser.add_argument("--dpi", type=int, default=100)
args = parser.parse_args()

SUBDIR = "pea" if args.depth == "full" else f"pea{args.depth}"
PEA_DIR = Path(args.pea_dir) if args.pea_dir else Path(set_dirs(args.set)[1]) / SUBDIR
DEPTH_LABEL = "whole column" if args.depth == "full" else f"0-{args.depth} m"
OUTDIR_FIG = Path(args.outdir) if args.outdir else Path("figures") / f"{SUBDIR}_map"
LOG_NORM = LogNorm(vmin=1, vmax=1000)  # J m-3; wakeref panel, same for all frames

runs = args.runs
dsets = {r: xr.open_dataset(PEA_DIR / f"pea_{r}_{args.set}.nc") for r in ["wakeref"] + runs}
common = np.unique(np.concatenate([d.ocean_time.values for d in dsets.values()]))
for d in dsets.values():
    common = np.intersect1d(common, d.ocean_time.values)
if args.max_frames:
    common = common[: args.max_frames]
pea = {r: d.pea.sel(ocean_time=common) for r, d in dsets.items()}
times = pea["wakeref"].ocean_time.values
print(f"{len(times)} frames, {str(times[0])[:16]} to {str(times[-1])[:16]}")

lon, lat = dsets["wakeref"].lon_rho.load(), dsets["wakeref"].lat_rho.load()
template = xr.DataArray(np.zeros(lon.shape), dims=lon.dims, coords={"lon_rho": lon, "lat_rho": lat})

# Fixed axes positions (figure fractions) so the panels cannot move when tick labels change
fig = plt.figure(figsize=(24, 10))
PANEL_W, PANEL_H, PANEL_Y = 0.25, 0.78, 0.08
CBAR_W, CBAR_Y, CBAR_H = 0.007, 0.2, 0.5
axes = [fig.add_axes([x, PANEL_Y, PANEL_W, PANEL_H], projection=ccrs.NorthPolarStereo()) for x in (0.03, 0.34, 0.62)]
cax_wake = fig.add_axes([0.285, CBAR_Y, CBAR_W, CBAR_H])
cax_diff = fig.add_axes([0.90, CBAR_Y, CBAR_W, CBAR_H])
pcm_wake = draw_map(axes[0], template, cmap=cmo.matter, norm=LOG_NORM)
pcm_diff = [draw_map(ax, template, cmap=cmo.balance, vmin=-1, vmax=1) for ax in axes[1:1 + len(runs)]]
for ax in axes:
    add_farm_outlines(ax)
axes[0].set_title("wakeref")
for ax, run in zip(axes[1:], runs):
    ax.set_title(f"{run} - wakeref")
fig.colorbar(pcm_wake, cax=cax_wake, orientation="vertical", label="PEA (J m$^{-3}$)", extend="both")
fig.colorbar(pcm_diff[0], cax=cax_diff, orientation="vertical", label="PEA difference (J m$^{-3}$)",
             extend="both")
title = fig.suptitle("", y=0.97)

OUTDIR_FIG.mkdir(parents=True, exist_ok=True)
fname = OUTDIR_FIG / f"pea_{'-'.join(runs)}_{args.set}.mp4"
writer = FFMpegWriter(fps=args.fps, codec="libx264", extra_args=["-pix_fmt", "yuv420p"])
with writer.saving(fig, str(fname), dpi=args.dpi):
    for k, t in enumerate(times):
        pw = pea["wakeref"].isel(ocean_time=k).values
        diffs = [pea[r].isel(ocean_time=k).values - pw for r in runs]
        vmax = max(float(np.nanpercentile(np.abs(d), 99)) for d in diffs)
        vmax = vmax if vmax > 0 else 1e-6
        pcm_wake.set_array(np.clip(pw, 1, None))  # clip noise (PEA < 1) so the log scale shows no holes
        for pcm, d in zip(pcm_diff, diffs):
            pcm.set_array(d)
            pcm.set_clim(-vmax, vmax)
        title.set_text(f"Hourly PEA ({DEPTH_LABEL}), {args.set}, {str(t)[:16].replace('T', ' ')} UTC"
                       f"  (difference range $\\pm${vmax:.3g} J m$^{{-3}}$)")
        writer.grab_frame()
        print(f"  {k + 1}/{len(times)}", end="\r")
plt.close(fig)
print("\nwrote", fname)
