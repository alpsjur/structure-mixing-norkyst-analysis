"""Compare pycnocline / mixed-layer depth definitions for case-study farms.

Overlays several depth definitions (see notes/pycnocline_definitions.md and
analysis/stratification.py) on hovmoller plots of farm-mean profiles. One figure
per (case, variable, farm-group) so the line behaviour can be judged against the
field it is meant to track.

Variables (from profiles_<farm>_<run>.nc): sigma0 (rho_mean-1000), N2, S2
(shear), eps (dissipation). Definitions are computed from the wakeref (reference)
profiles and overlaid identically on wakeref and anomaly panels.

Reads:  <processed>/<case>/farm_profiles/profiles_<farm>_<run>.nc
Output: figures/pycnocline_diagnostics/<case>_<farm>_<var>.png

Usage (repo root):
    python scripts/plotting/pycnocline_definition_comparison.py
    python scripts/plotting/pycnocline_definition_comparison.py --case case2 --farms Nordvest_C Vestavind_B Nordavind_C Nordavind_D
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
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from matplotlib.colors import LogNorm

from analysis.io import MASKS, farm_names, set_dirs
from analysis.stratification import (
    isopycnal_depth,
    max_dsigma_dz,
    max_n2,
    mld_threshold,
    n2_moment,
    pea_center_depth,
    pea_fraction_depth,
    shallowest_n2_peak,
    sigma0_from_rho,
)
from map_example import save_fig

CASE_START = {
    "case1": np.datetime64("2022-04-16T00:00"),
    "case2": np.datetime64("2022-08-09T00:00"),
}

# (key, label, color, linestyle)
DEF_STYLES = [
    ("d0_max_dsigma", r"D0 max $d\sigma_0/dz$ (current)", "white", "-"),
    ("d1_max_n2", r"D1 max $N^2$", "tab:cyan", "-"),
    ("d2_shallowest_n2", r"D2 shallowest $N^2$ peak", "tab:orange", "-"),
    ("d3_mld_003", r"D3 MLD $\Delta\sigma_0$=0.03", "tab:green", "--"),
    ("d3_mld_0125", r"D3 MLD $\Delta\sigma_0$=0.125", "lime", ":"),
    ("d6_n2_moment_100", r"D6 $N^2$ center (0-100 m)", "tab:pink", "-."),
    ("d7_pea50_100", r"D7 PEA 50% depth (0-100 m)", "gold", "-"),
    ("d7b_pea_center_100", r"D7b PEA-weighted center (0-100 m)", "yellow", "--"),
    ("d7_pea50_200", r"D7 PEA 50% depth (0-200 m)", "0.7", "-"),
]


def compute_definitions(sigma0, n2, depth, zmax=200.0, isopycnal_target=None):
    """Return dict name -> (nt,) depth array (positive down)."""
    defs = {}
    defs["d0_max_dsigma"] = max_dsigma_dz(sigma0, depth, smooth_window=8, min_dsigma=0.15)
    defs["d1_max_n2"] = max_n2(n2, depth, smooth_window=8, zmin=2.0, zmax=zmax)
    defs["d2_shallowest_n2"] = shallowest_n2_peak(
        n2, depth, smooth_window=8, min_prominence=5e-5, zmin=2.0, zmax=zmax, fallback="max"
    )
    defs["d3_mld_003"] = mld_threshold(sigma0, depth, delta=0.03, z_ref=10.0)
    defs["d3_mld_0125"] = mld_threshold(sigma0, depth, delta=0.125, z_ref=10.0)
    # Integral measures depend on integration range; report a shelf-relevant
    # 0-100 m range (captures upper-ocean structure/spar extent) and 0-200 m.
    defs["d6_n2_moment_100"] = n2_moment(n2, depth, zmin=0.0, zmax=min(100.0, zmax), smooth_window=8)
    rho = sigma0 + 1000.0
    defs["d7_pea50_100"] = pea_fraction_depth(rho, depth, fraction=0.5, zmin=0.0, zmax=min(100.0, zmax), smooth_window=8, min_pea=1.0)
    defs["d7b_pea_center_100"] = pea_center_depth(rho, depth, zmin=0.0, zmax=min(100.0, zmax), smooth_window=8, min_pea=1.0)
    defs["d7_pea50_200"] = pea_fraction_depth(rho, depth, fraction=0.5, zmin=0.0, zmax=min(200.0, zmax), smooth_window=8, min_pea=1.0)
    if isopycnal_target is not None:
        defs["d5_isopycnal"] = isopycnal_depth(sigma0, depth, target=isopycnal_target)
    return defs


def load_case_profiles(case, farms, indir=None):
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


def get_field(ds, var):
    t = ds.ocean_time.values
    depth = -ds.z.values  # positive downward
    if var == "sigma0":
        field = (ds.rho_mean.values - 1000.0).T
        label = r"$\sigma_0$ (kg m$^{-3}$)"
        cmap_kw = dict(cmap=cmocean.cm.dense)
        positive = False
    elif var == "N2":
        field = ds.N2_mean.values.T
        label = r"$N^2$ (s$^{-2}$)"
        cmap_kw = dict(cmap=cmocean.cm.thermal, norm=LogNorm(vmin=1e-6, vmax=1e-3))
        positive = True
    elif var == "S2":
        field = ds.S2_mean.values.T
        label = r"$S^2$ (s$^{-2}$)"
        cmap_kw = dict(cmap=cmocean.cm.thermal, norm=LogNorm(vmin=1e-6, vmax=1e-2))
        positive = True
    elif var == "eps":
        field = ds.eps_mean.values.T
        label = r"$\varepsilon$ (m$^2$ s$^{-3}$)"
        cmap_kw = dict(cmap=cmocean.cm.thermal, norm=LogNorm(vmin=1e-9, vmax=1e-4))
        positive = True
    elif var == "tke":
        field = ds.tke_mean.values.T
        label = r"TKE (m$^2$ s$^{-2}$)"
        cmap_kw = dict(cmap=cmocean.cm.thermal, norm=LogNorm(vmin=1e-7, vmax=1e-2))
        positive = True
    elif var == "speed":
        field = ds.speed_mean.values.T
        label = r"speed (m s$^{-1}$)"
        cmap_kw = dict(cmap=cmocean.cm.speed)
        positive = False
    else:
        raise ValueError(var)
    return t, depth, field, label, cmap_kw, positive


def _finite_percentiles(arrays, q):
    vals = np.concatenate([np.asarray(a).ravel() for a in arrays])
    vals = vals[np.isfinite(vals)]
    if vals.size == 0:
        return [np.nan] * len(q)
    return np.nanpercentile(vals, q)


def plot_farm(case, farm, var, datasets, outroot, isopycnal_target=None):
    ds_ref = datasets["wakeref"][farm]
    ds_spar = datasets["spar"][farm]
    ds_sem = datasets["semisub"][farm]

    t, depth, f_ref, label, cmap_kw, positive = get_field(ds_ref, var)
    _, _, f_spar, _, _, _ = get_field(ds_spar, var)
    _, _, f_sem, _, _, _ = get_field(ds_sem, var)

    # anomaly (run - wakeref)
    a_spar = f_spar - f_ref
    a_sem = f_sem - f_ref

    # mask tke/eps reset timestamps
    if var in ("tke", "eps"):
        t_start = CASE_START[case]
        t0 = t[0]
        bad = (t == t0) | (t == t_start)
        f_ref = f_ref.copy(); f_ref[:, bad] = np.nan
        a_spar = a_spar.copy(); a_spar[:, bad] = np.nan
        a_sem = a_sem.copy(); a_sem[:, bad] = np.nan

    # definitions from wakeref
    sigma0 = (ds_ref.rho_mean.values - 1000.0).T
    n2 = ds_ref.N2_mean.values.T
    defs = compute_definitions(sigma0, n2, depth, zmax=200.0, isopycnal_target=isopycnal_target)

    # color scaling
    if "norm" not in cmap_kw:
        if var == "sigma0":
            vmin, vmax = _finite_percentiles([f_ref], [1, 99])
            cmap_kw = {**cmap_kw, "vmin": vmin, "vmax": vmax}
        elif var == "speed":
            vmax = _finite_percentiles([f_ref], [99])[0]
            cmap_kw = {**cmap_kw, "vmin": 0.0, "vmax": vmax}
    if positive:
        plot_ref = np.clip(f_ref, 1e-12, None)
    else:
        plot_ref = f_ref

    diff_vmax = _finite_percentiles([np.abs(a_spar), np.abs(a_sem)], [99])[0]
    if not np.isfinite(diff_vmax) or diff_vmax == 0:
        diff_vmax = 1.0

    fig, axes = plt.subplots(
        3, 1, figsize=(13, 8.5), sharex=True, sharey=True, constrained_layout=True
    )
    panels = [
        (axes[0], plot_ref, cmap_kw, f"wakeref {label}"),
        (axes[1], a_spar, dict(cmap=cmocean.cm.balance, vmin=-diff_vmax, vmax=diff_vmax), f"spar - wakeref  {label}"),
        (axes[2], a_sem, dict(cmap=cmocean.cm.balance, vmin=-diff_vmax, vmax=diff_vmax), f"semisub - wakeref  {label}"),
    ]

    t_start = CASE_START[case]
    for ax, field, kw, title in panels:
        pcm = ax.pcolormesh(t, depth, field, shading="auto", rasterized=True, **kw)
        for key, dlabel, color, ls in DEF_STYLES:
            if key not in defs:
                continue
            ax.plot(t, defs[key], color=color, ls=ls, lw=1.2, alpha=0.95, label=dlabel)
        if "d5_isopycnal" in defs:
            ax.plot(t, defs["d5_isopycnal"], color="magenta", ls=":", lw=1.4, alpha=0.95,
                    label=f"D5 isopycnal={isopycnal_target:.2f}")
        # structure drafts on anomaly panels
        if "spar - wakeref" in title:
            ax.axhline(130.0, color="black", ls="--", lw=0.9, alpha=0.7)
        if "semisub - wakeref" in title:
            ax.axhline(25.0, color="black", ls="--", lw=0.9, alpha=0.7)
        ax.axvspan(t[0], t_start, facecolor="gray", alpha=0.15, zorder=2)
        ax.axvline(t_start, color="black", ls=":", lw=0.9, alpha=0.7)
        ax.set_facecolor("#e8e8e8")
        ax.set_title(title, fontsize=10)
        ax.set_ylabel("Depth (m)")
        cb = fig.colorbar(pcm, ax=ax, pad=0.01, extend="both" if "vmin" in kw and kw.get("vmin", 0) < 0 else "max")
        cb.set_label(label)

    axes[0].invert_yaxis()
    axes[0].set_ylim(200, 0)
    axes[-1].xaxis.set_major_locator(mdates.DayLocator())
    axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
    axes[-1].set_xlabel("Time")

    # single legend (upper-left, covers ramp-up period rather than data)
    handles, labels = axes[0].get_legend_handles_labels()
    # dedupe while preserving order
    seen = set()
    h2, l2 = [], []
    for h, l in zip(handles, labels):
        if l in seen:
            continue
        seen.add(l)
        h2.append(h); l2.append(l)
    axes[0].legend(h2, l2, loc="upper left", ncol=1, fontsize=7, frameon=True,
                   framealpha=0.85, borderaxespad=0.2)

    farm_label = farm.replace("_", " ")
    fig.suptitle(f"{case} {farm_label} — {var} with pycnocline/MLD definitions (wakeref)", fontsize=11)
    outdir = Path(outroot) / case
    outdir.mkdir(parents=True, exist_ok=True)
    outname = f"{case}_{farm}_{var}_definitions"
    fig.savefig(outdir / f"{outname}.png", dpi=180, bbox_inches="tight")
    plt.close(fig)
    print(outdir / f"{outname}.png")


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--case", default="case2", help="case set (default: case2)")
    p.add_argument("--farms", nargs="+", default=None, help="farm names; default: problem+control set")
    p.add_argument("--vars", nargs="+", default=["sigma0", "N2", "S2", "eps"],
                   choices=["sigma0", "N2", "S2", "eps", "tke", "speed"],
                   help="variables to plot (one figure each)")
    p.add_argument("--indir", default=None, help="override profiles dir")
    p.add_argument("--masks", default=MASKS)
    p.add_argument("--outroot", default="figures/pycnocline_diagnostics")
    p.add_argument("--isopycnal", type=float, default=None,
                   help="optional sigma0 isopycnal to overlay as D5 (per-figure constant)")
    a = p.parse_args()

    masks = xr.open_dataset(a.masks)
    all_farms = farm_names(masks)
    if a.farms is None:
        # problem farms + controls (north/south context)
        wanted = ["Nordavind_C", "Nordavind_D", "Nordvest_C", "Vestavind_B"]
        farms = [f for f in wanted if f in all_farms]
    else:
        farms = a.farms
        missing = [f for f in farms if f not in all_farms]
        if missing:
            raise SystemExit(f"Unknown farms: {missing}. Known: {all_farms}")

    datasets = load_case_profiles(a.case, farms, indir=a.indir)

    # choose a representative isopycnal target per farm if not given? keep simple: None unless passed.
    for farm in farms:
        for var in a.vars:
            plot_farm(a.case, farm, var, datasets, a.outroot, isopycnal_target=a.isopycnal)

    masks.close()
    for run in datasets:
        for farm in datasets[run]:
            datasets[run][farm].close()


if __name__ == "__main__":
    main()
