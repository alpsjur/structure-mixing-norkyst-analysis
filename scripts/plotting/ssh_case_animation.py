"""Animate hourly SSH of a case set: wakeref | run1 - wakeref | run2 - wakeref -> MP4.

Reads zeta from the hourly his files (includes the ramp-up records; a stamp present in two
files is used once, later file wins). The difference panels share one colour range that is
set per frame (99th percentile of |difference| over both runs).
Run from the repo root, e.g.
    python scripts/plotting/ssh_case_animation.py case2 --runs semisub spar
On the VM use --max-frames for a small test.
"""
import argparse
import glob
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

parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
parser.add_argument("set", help="case1 or case2")
parser.add_argument("--runs", nargs="+", default=["semisub", "spar"], help="experiment runs (max 2 panels)")
parser.add_argument("--outdir", default="figures/ssh_map")
parser.add_argument("--max-frames", type=int, default=None, help="Limit number of frames (for testing)")
parser.add_argument("--fps", type=int, default=6)
parser.add_argument("--dpi", type=int, default=100)
args = parser.parse_args()

EXP_DIR = set_dirs(args.set)[0]


def record_index(run):
    """{ocean_time (s): (file, record)} for all his files of a run."""
    index = {}
    for f in sorted(glob.glob(f"{EXP_DIR}/{run}/norkyst_his_*.nc")):
        with xr.open_dataset(f, decode_times=False) as ds:
            for i, t in enumerate(ds.ocean_time.values):
                index[float(t)] = (f, i)
    return index


def read_zeta(index, t, mask):
    f, i = index[t]
    with xr.open_dataset(f, decode_times=False) as ds:
        return np.where(mask, ds.zeta.isel(ocean_time=i).values, np.nan)


runs = args.runs
indices = {r: record_index(r) for r in ["wakeref"] + runs}
times = sorted(set.intersection(*[set(ix) for ix in indices.values()]))
if args.max_frames:
    times = times[: args.max_frames]
print(f"{len(times)} frames, {np.datetime64(int(times[0]), 's')} to {np.datetime64(int(times[-1]), 's')}")

f0 = indices["wakeref"][times[0]][0]
with xr.open_dataset(f0, decode_times=False) as g:
    lon, lat, mask = g.lon_rho.load(), g.lat_rho.load(), g.mask_rho.values == 1
template = xr.DataArray(np.zeros(lon.shape), dims=lon.dims, coords={"lon_rho": lon, "lat_rho": lat})

# Fixed symmetric range for the wakeref SSH (99th percentile of |zeta| over subsampled frames)
step = max(1, len(times) // 12)
zs = np.concatenate([np.abs(read_zeta(indices["wakeref"], t, mask))[::10, ::10].ravel() for t in times[::step]])
zmax = float(np.nanpercentile(zs, 99))
print("wakeref zeta range +-", round(zmax, 2), "m")

# Fixed axes positions (figure fractions) so the panels cannot move when tick labels change
fig = plt.figure(figsize=(24, 10))
PANEL_W, PANEL_H, PANEL_Y = 0.25, 0.78, 0.08
CBAR_W, CBAR_Y, CBAR_H = 0.007, 0.2, 0.5
axes = [fig.add_axes([x, PANEL_Y, PANEL_W, PANEL_H], projection=ccrs.NorthPolarStereo()) for x in (0.03, 0.34, 0.62)]
cax_wake = fig.add_axes([0.285, CBAR_Y, CBAR_W, CBAR_H])
cax_diff = fig.add_axes([0.90, CBAR_Y, CBAR_W, CBAR_H])
pcm_wake = draw_map(axes[0], template, cmap=cmo.delta, vmin=-zmax, vmax=zmax)
pcm_diff = [draw_map(ax, template, cmap=cmo.balance, vmin=-1, vmax=1) for ax in axes[1:1 + len(runs)]]
for ax in axes:
    add_farm_outlines(ax)
axes[0].set_title("wakeref")
for ax, run in zip(axes[1:], runs):
    ax.set_title(f"{run} - wakeref")
fig.colorbar(pcm_wake, cax=cax_wake, orientation="vertical", label="SSH (m)", extend="both")
cbar = fig.colorbar(pcm_diff[0], cax=cax_diff, orientation="vertical", label="SSH difference (m)",
                    extend="both")
title = fig.suptitle("", y=0.97)

out = Path(args.outdir)
out.mkdir(parents=True, exist_ok=True)
fname = out / f"ssh_{'-'.join(runs)}_{args.set}.mp4"
writer = FFMpegWriter(fps=args.fps, codec="libx264", extra_args=["-pix_fmt", "yuv420p"])
with writer.saving(fig, str(fname), dpi=args.dpi):
    for k, t in enumerate(times):
        zw = read_zeta(indices["wakeref"], t, mask)
        diffs = [read_zeta(indices[r], t, mask) - zw for r in runs]
        vmax = max(float(np.nanpercentile(np.abs(d), 99)) for d in diffs)
        vmax = vmax if vmax > 0 else 1e-6
        pcm_wake.set_array(zw)
        for pcm, d in zip(pcm_diff, diffs):
            pcm.set_array(d)
            pcm.set_clim(-vmax, vmax)
        title.set_text(f"Hourly SSH, {args.set}, {str(np.datetime64(int(t), 's'))[:16].replace('T', ' ')} UTC"
                       f"  (difference range $\\pm${vmax:.3g} m)")
        writer.grab_frame()
        print(f"  {k + 1}/{len(times)}", end="\r")
plt.close(fig)
print("\nwrote", fname)
