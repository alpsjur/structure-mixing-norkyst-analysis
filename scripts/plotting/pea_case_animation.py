"""Animate hourly PEA of a case set: experiment | wakeref (log, shared colorbar) | experiment - wakeref -> MP4.

Uses the files from scripts/computations/make_pea_case.py (includes the ramp-up records).
Run from the repo root, e.g.
    python scripts/plotting/pea_case_animation.py case2 --runs semisub --depth 50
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
parser.add_argument("--runs", nargs="+", default=["semisub"])
parser.add_argument("--depth", default="50", choices=["full", "50", "100", "150"],
                    help="PEA depth range: surface to 50/100/150 m, or whole column")
parser.add_argument("--pea-dir", default=None, help="Directory with PEA files (default: <processed>/<set>/pea<depth>)")
parser.add_argument("--outdir", default=None, help="Default: figures/pea<depth>_map")
parser.add_argument("--max-frames", type=int, default=None, help="Limit number of frames (for testing)")
parser.add_argument("--fps", type=int, default=6)
parser.add_argument("--dpi", type=int, default=100)
parser.add_argument("--sample-stride", type=int, default=10,
                    help="Use every n-th cell in both directions for the difference colour range")
args = parser.parse_args()

SUBDIR = "pea" if args.depth == "full" else f"pea{args.depth}"
PEA_DIR = Path(args.pea_dir) if args.pea_dir else Path(set_dirs(args.set)[1]) / SUBDIR
DEPTH_LABEL = "whole column" if args.depth == "full" else f"0-{args.depth} m"
OUTDIR_FIG = Path(args.outdir) if args.outdir else Path("figures") / f"{SUBDIR}_map"
LOG_NORM = LogNorm(vmin=1, vmax=1000)  # J m-3; same for all runs and frames


def frames(exp, wake, max_frames):
    """Yield (time, pea_run, pea_wake) 2D arrays, one record at a time."""
    pe, pw = xr.align(exp.pea, wake.pea, join="inner")
    n = pe.sizes["ocean_time"] if max_frames is None else min(max_frames, pe.sizes["ocean_time"])
    for i in range(n):
        yield pe.ocean_time.values[i], pe.isel(ocean_time=i).values, pw.isel(ocean_time=i).values


for run in args.runs:
    frun = PEA_DIR / f"pea_{run}_{args.set}.nc"
    fwake = PEA_DIR / f"pea_wakeref_{args.set}.nc"
    if not (frun.exists() and fwake.exists()):
        print(f"Missing {frun} or {fwake}")
        continue
    exp, wake = xr.open_dataset(frun), xr.open_dataset(fwake)
    lon, lat = wake.lon_rho.load(), wake.lat_rho.load()
    template = xr.DataArray(np.zeros(lon.shape), dims=lon.dims, coords={"lon_rho": lon, "lat_rho": lat})

    # Pass 1: fixed symmetric difference range (99th percentile of |diff| over all frames)
    s = args.sample_stride
    samples = np.concatenate([np.abs((pe - pw)[::s, ::s]).ravel()
                              for _, pe, pw in frames(exp, wake, args.max_frames)])
    vmax = float(np.nanpercentile(samples, 99))
    print(run, "diff vmax", round(vmax, 2), "J m-3")

    fig, axes = plt.subplots(1, 3, figsize=(24, 10), subplot_kw={"projection": ccrs.NorthPolarStereo()},
                             layout="constrained")
    pcm_exp = draw_map(axes[0], template, cmap=cmo.matter, norm=LOG_NORM)
    pcm_wake = draw_map(axes[1], template, cmap=cmo.matter, norm=LOG_NORM)
    pcm_diff = draw_map(axes[2], template, cmap=cmo.balance, vmin=-vmax, vmax=vmax)
    for ax in axes:
        add_farm_outlines(ax)
    axes[0].set_title(run)
    axes[1].set_title("wakeref")
    axes[2].set_title(f"{run} - wakeref")
    fig.colorbar(pcm_exp, ax=axes[:2], orientation="vertical", label="PEA (J m$^{-3}$)",
                 extend="both", shrink=0.8)
    fig.colorbar(pcm_diff, ax=axes[2], orientation="vertical", label="PEA difference (J m$^{-3}$)",
                 extend="both", shrink=0.8)
    title = fig.suptitle("")

    out = OUTDIR_FIG
    out.mkdir(parents=True, exist_ok=True)
    fname = out / f"pea_{run}_{args.set}.mp4"
    writer = FFMpegWriter(fps=args.fps, codec="libx264", extra_args=["-pix_fmt", "yuv420p"])
    n = 0
    with writer.saving(fig, str(fname), dpi=args.dpi):
        # Pass 2: one frame per record; clip noise (PEA < 1) so log scale shows no holes
        for t, pe, pw in frames(exp, wake, args.max_frames):
            pcm_exp.set_array(np.clip(pe, 1, None))
            pcm_wake.set_array(np.clip(pw, 1, None))
            pcm_diff.set_array(pe - pw)
            title.set_text(f"Hourly PEA ({DEPTH_LABEL}), {args.set}, {str(t)[:16].replace('T', ' ')} UTC")
            writer.grab_frame()
            n += 1
    plt.close(fig)
    print(run, n, "frames ->", fname)
