"""Hovmoller plots of farm-mean profiles for case1 and case2 across all wind farms.

Layout: 6 farm rows (ordered north to south) x 3 columns:
    wakeref | spar - wakeref | semisub - wakeref

Supports potential density anomaly (sigma0, default), buoyancy frequency squared (N2),
squared vertical shear (shear), gradient Richardson number (Ri = N2 / S2), turbulent
kinetic energy (tke), dissipation (eps), and current speed (speed), with wakeref
mixed-layer depth (density-threshold MLD, D3, default dSigma0=0.03 kg m-3), structure drafts (130 m spar, 25 m semisub), and the 6-hour ramp-up
period marked.

Reads:  <processed>/<case>/farm_profiles/profiles_<farm>_<run>.nc
Output: figures/farm_profiles/<var>_<case>_hovmoller.png

Usage (repo root):
    python scripts/plotting/case_farm_hovmoller.py
    python scripts/plotting/case_farm_hovmoller.py case1 case2 --var sigma0 N2 shear Ri tke eps speed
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
from matplotlib.colors import LogNorm, SymLogNorm

from analysis.io import MASKS, farm_names, set_dirs
from map_example import save_fig
from scripts.plotting.density_farm_hovmoller import pycnocline_depth

CASE_START = {
    "case1": np.datetime64("2022-04-16T00:00"),
    "case2": np.datetime64("2022-08-09T00:00"),
}
RI_CRIT = 0.25


def load_case_profiles(case, farms, indir=None):
    """Return {run: {farm: Dataset}} aligned on common timestamps."""
    base = Path(indir) if indir else Path(set_dirs(case)[1]) / "farm_profiles"
    runs = ("wakeref", "spar", "semisub")
    raw = {run: {farm: xr.open_dataset(base / f"profiles_{farm}_{run}.nc") for farm in farms} for run in runs}

    out = {run: {} for run in runs}
    for farm in farms:
        common_t = raw["wakeref"][farm].ocean_time.values
        for run in runs[1:]:
            common_t = np.intersect1d(common_t, raw[run][farm].ocean_time.values)
        for run in runs:
            out[run][farm] = raw[run][farm].sel(ocean_time=common_t)
    return out


def plot_case(case, var, farms, datasets, delta_sigma=0.03, z_ref=10.0):
    t_start = CASE_START[case]

    ref_fields = {}
    diff_fields = {"spar": {}, "semisub": {}}
    pyc_depths = {}
    times = {}
    depths = {}

    bad_mask = None
    if var in ("tke", "eps"):
        # tke/gls are reset to minimum at the first record of each segment (run start, 00:00 case start)
        t0 = next(iter(datasets["wakeref"].values())).ocean_time.values[0]
        bad_mask = lambda t_arr: (t_arr == t0) | (t_arr == t_start)

    for farm in farms:
        ds_ref = datasets["wakeref"][farm]
        t = ds_ref.ocean_time.values
        depth = -ds_ref.z.values  # positive downward (0 to 200 m)
        rho_ref = ds_ref.rho_mean.values.T  # (z, ocean_time)
        sigma0_ref = rho_ref - 1000.0

        times[farm] = t
        depths[farm] = depth
        pyc_depths[farm] = pycnocline_depth(sigma0_ref, depth, delta=delta_sigma, z_ref=z_ref)

        if var == "sigma0":
            ref_fields[farm] = sigma0_ref
            for run in ("spar", "semisub"):
                sigma0_run = datasets[run][farm].rho_mean.values.T - 1000.0
                diff_fields[run][farm] = sigma0_run - sigma0_ref
        elif var == "N2":
            n2_ref = ds_ref.N2_mean.values.T
            ref_fields[farm] = n2_ref
            for run in ("spar", "semisub"):
                diff_fields[run][farm] = datasets[run][farm].N2_mean.values.T - n2_ref
        elif var == "shear":
            s2_ref = ds_ref.S2_mean.values.T
            ref_fields[farm] = s2_ref
            for run in ("spar", "semisub"):
                diff_fields[run][farm] = datasets[run][farm].S2_mean.values.T - s2_ref
        elif var == "Ri":
            # Never average/difference Ri arithmetically in general, but a direct diff is used here
            # only for visual illustration; prefer the N2/shear panels for quantitative comparison.
            s2_ref = ds_ref.S2_mean.values
            n2_ref = ds_ref.N2_mean.values
            with np.errstate(divide="ignore", invalid="ignore"):
                ri_ref = np.where(s2_ref > 1e-12, n2_ref / s2_ref, np.nan).T
            ref_fields[farm] = ri_ref
            for run in ("spar", "semisub"):
                s2_run = datasets[run][farm].S2_mean.values
                n2_run = datasets[run][farm].N2_mean.values
                with np.errstate(divide="ignore", invalid="ignore"):
                    ri_run = np.where(s2_run > 1e-12, n2_run / s2_run, np.nan).T
                diff_fields[run][farm] = ri_run - ri_ref
        elif var in ("tke", "eps"):
            vname = f"{var}_mean"
            bad = bad_mask(t)
            ref_val = ds_ref[vname].values.T.copy()
            ref_val[:, bad] = np.nan
            ref_fields[farm] = ref_val
            for run in ("spar", "semisub"):
                run_val = datasets[run][farm][vname].values.T.copy()
                run_val[:, bad] = np.nan
                diff_fields[run][farm] = run_val - ref_val
        elif var == "speed":
            ref_val = ds_ref.speed_mean.values.T
            ref_fields[farm] = ref_val
            for run in ("spar", "semisub"):
                diff_fields[run][farm] = datasets[run][farm].speed_mean.values.T - ref_val

    all_diff = np.concatenate(
        [diff_fields[run][farm].ravel() for run in ("spar", "semisub") for farm in farms]
    )
    diff_vmax = float(np.nanpercentile(np.abs(all_diff), 99))
    if not np.isfinite(diff_vmax) or diff_vmax == 0:
        diff_vmax = 1e-6

    ref_extend = "both"
    if var == "sigma0":
        all_ref = np.concatenate([ref_fields[farm].ravel() for farm in farms])
        vmin_ref, vmax_ref = np.nanpercentile(all_ref, [1, 99])
        ref_kw = {"cmap": cmocean.cm.dense, "vmin": vmin_ref, "vmax": vmax_ref}
        ref_label = r"Potential density anomaly $\sigma_0$ (kg m$^{-3}$)"
        diff_label = r"$\Delta \sigma_0$ (kg m$^{-3}$)"
        var_title = "Potential density"
    elif var == "N2":
        ref_kw = {"cmap": cmocean.cm.thermal, "norm": LogNorm(vmin=1e-6, vmax=1e-3)}
        ref_label = r"$N^2$ (s$^{-2}$)"
        diff_label = r"$\Delta N^2$ (s$^{-2}$)"
        var_title = r"Buoyancy frequency $N^2$"
    elif var == "shear":
        ref_kw = {"cmap": cmocean.cm.thermal, "norm": LogNorm(vmin=1e-6, vmax=1e-2)}
        ref_label = r"$S^2$ (s$^{-2}$)"
        diff_label = r"$\Delta S^2$ (s$^{-2}$)"
        var_title = r"Squared vertical shear $S^2$"
    elif var == "Ri":
        ref_kw = {"cmap": cmocean.cm.balance, "norm": SymLogNorm(linthresh=RI_CRIT, vmin=-10.0, vmax=10.0, base=10)}
        ref_extend = "both"
        ref_label = r"Gradient Richardson number $Ri = N^2/S^2$ (critical: 0.25)"
        diff_label = r"$\Delta Ri$"
        var_title = "Gradient Richardson number"
    elif var == "tke":
        ref_kw = {"cmap": cmocean.cm.thermal, "norm": LogNorm(vmin=1e-7, vmax=1e-2)}
        ref_label = r"TKE (m$^2$ s$^{-2}$)"
        diff_label = r"$\Delta$TKE (m$^2$ s$^{-2}$)"
        var_title = "Turbulent kinetic energy (TKE)"
    elif var == "eps":
        ref_kw = {"cmap": cmocean.cm.thermal, "norm": LogNorm(vmin=1e-9, vmax=1e-4)}
        ref_label = r"Dissipation $\varepsilon$ (m$^2$ s$^{-3}$)"
        diff_label = r"$\Delta \varepsilon$ (m$^2$ s$^{-3}$)"
        var_title = r"Dissipation $\varepsilon$ (GLS$^{1.5}$)"
    else:
        all_ref = np.concatenate([ref_fields[farm].ravel() for farm in farms])
        vmax_ref = float(np.nanpercentile(all_ref, 99))
        ref_kw = {"cmap": cmocean.cm.speed, "vmin": 0.0, "vmax": vmax_ref}
        ref_extend = "max"
        ref_label = r"Current speed (m s$^{-1}$)"
        diff_label = r"$\Delta$speed (m s$^{-1}$)"
        var_title = "Current speed"

    fig, axes = plt.subplots(
        len(farms),
        3,
        figsize=(16, 2.2 * len(farms)),
        sharex=True,
        sharey=True,
        layout="constrained",
    )

    col_titles = ["wakeref", "spar \u2212 wakeref", "semisub \u2212 wakeref"]
    pcm_ref = None
    pcm_diff = None

    for i, farm in enumerate(farms):
        t = times[farm]
        depth = depths[farm]
        z_pyc = pyc_depths[farm]
        ref_data = np.clip(ref_fields[farm], 1e-12, None) if var in ("N2", "shear", "tke", "eps") else ref_fields[farm]

        panels = [
            (axes[i, 0], ref_data, ref_kw, None),
            (axes[i, 1], diff_fields["spar"][farm], {"cmap": cmocean.cm.balance, "vmin": -diff_vmax, "vmax": diff_vmax}, 130.0),
            (axes[i, 2], diff_fields["semisub"][farm], {"cmap": cmocean.cm.balance, "vmin": -diff_vmax, "vmax": diff_vmax}, 25.0),
        ]

        for j, (ax, field, kw, draft) in enumerate(panels):
            pcm = ax.pcolormesh(t, depth, field, shading="auto", rasterized=True, **kw)
            if j == 0:
                pcm_ref = pcm
            else:
                pcm_diff = pcm

            ax.plot(
                t,
                z_pyc,
                color="white",
                linewidth=1.0,
                alpha=0.9,
                path_effects=[pe.Stroke(linewidth=2.0, foreground="black", alpha=0.5), pe.Normal()],
            )
            if draft is not None:
                ax.axhline(draft, color="black", linestyle="--", linewidth=0.9, alpha=0.7)

            ax.axvspan(t[0], t_start, facecolor="gray", alpha=0.18, zorder=2)
            ax.axvline(t_start, color="black", linestyle=":", linewidth=0.9, alpha=0.7, zorder=3)
            ax.set_facecolor("#e8e8e8")

            if i == 0:
                ax.set_title(col_titles[j], fontsize=11, fontweight="bold")

        axes[i, 0].set_ylabel(f"{farm}\nDepth (m)", fontsize=9.5)

    axes[0, 0].invert_yaxis()
    axes[0, 0].set_ylim(200, 0)
    for ax in axes[-1, :]:
        ax.xaxis.set_major_locator(mdates.DayLocator())
        ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
        ax.set_xlabel("Time")

    cbar_ref = fig.colorbar(pcm_ref, ax=axes[:, 0], location="bottom", extend=ref_extend, pad=0.02, aspect=30)
    cbar_ref.set_label(ref_label)
    cbar_diff = fig.colorbar(pcm_diff, ax=axes[:, 1:], location="bottom", extend="both", pad=0.02, aspect=50)
    cbar_diff.set_label(diff_label)

    fig.suptitle(f"{var_title} — {case} (hourly farm mean)", fontsize=12)
    save_fig(fig, f"{var}_{case}_hovmoller", "farm_profiles")
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("cases", nargs="*", default=["case1", "case2"], help="case sets to plot (default: case1 case2)")
    p.add_argument("--var", nargs="+", choices=("sigma0", "N2", "shear", "Ri", "tke", "eps", "speed"), default=["sigma0"], help="variables to plot")
    p.add_argument("--indir", default=None, help="override directory with profiles_*.nc")
    p.add_argument("--masks", default=MASKS)
    p.add_argument("--delta-sigma", type=float, default=0.03,
                   help="density threshold for MLD/pycnocline (kg m-3, default: 0.03)")
    p.add_argument("--z-ref", type=float, default=10.0,
                   help="near-surface reference depth for MLD (m, default: 10)")
    a = p.parse_args()

    masks = xr.open_dataset(a.masks)
    farms = farm_names(masks)

    for case in a.cases:
        datasets = load_case_profiles(case, farms, indir=a.indir)
        for var in a.var:
            plot_case(case, var, farms, datasets, delta_sigma=a.delta_sigma, z_ref=a.z_ref)


if __name__ == "__main__":
    main()
