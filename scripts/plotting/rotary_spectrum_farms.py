"""Plot cell-averaged rotary spectra for wind farms comparing wakeref, semisub, and spar.

Creates two figures per month in figures/rotary_spectrum/:
  - rotary_<month>_z<depth>m.png       (CW | CCW power spectral density)
  - rotary_ratio_<month>_z<depth>m.png (CW | CCW ratio PSD(run) / PSD(wakeref))

Usage (repo root):
    python scripts/plotting/rotary_spectrum_farms.py --indir files/farm_velocity
"""
import argparse
import os
import sys
from pathlib import Path

os.environ.setdefault("HDF5_USE_FILE_LOCKING", "FALSE")
sys.path.insert(0, ".github/skills/figure-style")
sys.path.insert(0, ".")

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

from analysis.io import MASKS, OUTDIR, farm_names
from analysis.rotary import f_inertial, rotary_psd
from map_example import save_fig

RUN_STYLES = {
    "wakeref": {"color": "0.25", "lw": 1.3, "label": "wakeref"},
    "semisub": {"color": "tab:blue", "lw": 1.2, "label": "semisub"},
    "spar": {"color": "tab:orange", "lw": 1.2, "label": "spar"},
}
F_K1 = 1.0027  # cpd
F_M2 = 1.9323  # cpd


def add_freq_markers(ax, f_i, label_top=False):
    markers = [(F_K1, "K1", ":", "center"), (f_i, "f ", "--", "right"), (F_M2, " M2", "-.", "left")]
    for freq, name, ls, ha in markers:
        ax.axvline(freq, color="0.5", ls=ls, lw=0.8, zorder=1)
        if label_top:
            ax.text(freq, 1.02, name, transform=ax.get_xaxis_transform(),
                    ha=ha, va="bottom", fontsize=8, color="0.35")


def load_spectra(indir, farms, runs, month, depth, nw, k):
    spec, f_lat = {}, {}
    for farm in farms:
        spec[farm] = {}
        for run in runs:
            with xr.open_dataset(indir / f"farm_vel_{farm}_{run}_{month}.nc", decode_times=False) as ds:
                sub = ds.sel(z=depth, method="nearest")
                dt_days = float(np.median(np.diff(ds.ocean_time.values))) / 86400.0
                spec[farm][run] = rotary_psd(sub.u_east.values, sub.v_north.values, dt_days, nw=nw, k=k)
                f_lat[farm] = float(f_inertial(ds.lat.values.mean()))
    return spec, f_lat


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--indir", default=f"{OUTDIR}/farm_velocity")
    p.add_argument("--months", nargs="+", default=["2022-04", "2022-08"])
    p.add_argument("--runs", nargs="+", default=["wakeref", "semisub", "spar"])
    p.add_argument("--depth", type=float, default=-10.0, help="depth in m (negative down)")
    p.add_argument("--nw", type=float, default=2.0, help="multitaper time-halfbandwidth")
    p.add_argument("--tapers", type=int, default=3, help="number of DPSS tapers")
    a = p.parse_args()

    indir = Path(a.indir)
    farms = farm_names(xr.open_dataset(MASKS))
    z_tag = f"z{abs(a.depth):g}m"

    for month in a.months:
        spec, f_lat = load_spectra(indir, farms, a.runs, month, a.depth, a.nw, a.tapers)

        # 1. Rotary PSD (CW | CCW)
        fig, axes = plt.subplots(len(farms), 2, figsize=(11, 2.2 * len(farms)),
                                 sharex=True, sharey=True, layout="constrained")
        for i, (row, farm) in enumerate(zip(axes, farms)):
            for run in a.runs:
                f, s_cw, s_ccw = spec[farm][run]
                st = RUN_STYLES[run]
                row[0].loglog(f, s_cw, **st)
                row[1].loglog(f, s_ccw, **st)
            for ax in row:
                add_freq_markers(ax, f_lat[farm], label_top=(i == 0))
                ax.grid(True, which="both", alpha=0.25)
            row[0].set_ylabel(f"{farm.replace('_', ' ')}\nPSD (m$^2$ s$^{{-2}}$ cpd$^{{-1}}$)")

        axes[0, 0].set_title("Clockwise (CW)", pad=14)
        axes[0, 1].set_title("Counter-clockwise (CCW)", pad=14)
        axes[0, 1].legend(loc="lower left", frameon=True)
        axes[-1, 0].set_xlabel("Frequency (cpd)")
        axes[-1, 1].set_xlabel("Frequency (cpd)")
        fig.suptitle(f"Rotary spectrum at {abs(a.depth):g} m — {month}", y=1.02)
        save_fig(fig, f"rotary_{month}_{z_tag}", "rotary_spectrum")
        plt.close(fig)

        # 2. Ratio PSD(run) / PSD(wakeref)
        exp_runs = [r for r in a.runs if r != "wakeref"]
        if "wakeref" in a.runs and exp_runs:
            fig, axes = plt.subplots(len(farms), 2, figsize=(11, 2.0 * len(farms)),
                                     sharex=True, sharey=True, layout="constrained")
            for i, (row, farm) in enumerate(zip(axes, farms)):
                f_ref, cw_ref, ccw_ref = spec[farm]["wakeref"]
                for run in exp_runs:
                    f, s_cw, s_ccw = spec[farm][run]
                    st = RUN_STYLES[run]
                    row[0].loglog(f, s_cw / cw_ref, **st)
                    row[1].loglog(f, s_ccw / ccw_ref, **st)
                for ax in row:
                    ax.axhline(1.0, color="0.25", lw=0.8)
                    add_freq_markers(ax, f_lat[farm], label_top=(i == 0))
                    ax.grid(True, which="both", alpha=0.25)
                row[0].set_ylabel(f"{farm.replace('_', ' ')}\nPSD / wakeref")

            axes[0, 0].set_title("Clockwise (CW) ratio", pad=14)
            axes[0, 1].set_title("Counter-clockwise (CCW) ratio", pad=14)
            axes[0, 1].legend(loc="upper right", frameon=True)
            axes[-1, 0].set_xlabel("Frequency (cpd)")
            axes[-1, 1].set_xlabel("Frequency (cpd)")
            fig.suptitle(f"Rotary PSD ratio vs wakeref at {abs(a.depth):g} m — {month}", y=1.02)
            save_fig(fig, f"rotary_ratio_{month}_{z_tag}", "rotary_spectrum")
            plt.close(fig)

        print(f"{month} done", flush=True)


if __name__ == "__main__":
    main()
