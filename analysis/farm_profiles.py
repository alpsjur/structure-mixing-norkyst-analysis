"""Farm-averaged vertical profiles (z, t) on fixed depths from 3-hourly ROMS his output.

Variables computed per wet farm cell and snapshot: temp, salt, rho, speed, speed3, tke, gls, eps,
AKs, B (buoyancy production), N2 (squared buoyancy frequency), and S2 (squared vertical shear),
before interpolating to the piecewise fixed z grid and taking farm statistics.
"""
import warnings

import gsw
import numpy as np
import xarray as xr

from analysis.current import v_to_rho
from analysis.pea import G, z_levels
from analysis.ts import farm_bbox, to_fixed_z

RHO0 = 1025.0
VARIABLES = ("temp", "salt", "rho", "speed", "speed3", "tke", "gls", "eps", "AKs", "B", "N2", "S2")


def zgrid_piecewise():
    """Piecewise fixed depths (m, negative down): 1 m (0-30 m), 2.5 m (30-100 m), 5 m (100-200 m)."""
    z1 = -(0.5 + np.arange(30) * 1.0)
    z2 = -(31.25 + np.arange(28) * 2.5)
    z3 = -(102.5 + np.arange(20) * 5.0)
    return np.concatenate([z1, z2, z3])


def u_to_rho_slice(u, first, last):
    """(..., eta, xi_u slice) -> (..., eta, xi_rho slice); mirrors v_to_rho along xi."""
    pad = [(0, 0)] * (u.ndim - 1) + [(1 if first else 0, 1 if last else 0)]
    u = np.pad(u, pad, mode="edge")
    return 0.5 * (u[..., :-1] + u[..., 1:])


def prepare_farms(masks_ds, grid_ds, farms):
    """Precompute bounding-box slices, wet farm masks, and static coordinates per farm."""
    wet_rho = grid_ds.mask_rho.values == 1
    neta, nxi = wet_rho.shape
    prepared = {}
    for farm in farms:
        m = (masks_ds[farm].values > 0) & wet_rho
        es, xs = farm_bbox(m)
        msub = m[es, xs]
        prepared[farm] = {
            "es": es,
            "xs": xs,
            "es_v": slice(max(es.start - 1, 0), min(es.stop, neta - 1)),
            "xs_u": slice(max(xs.start - 1, 0), min(xs.stop, nxi - 1)),
            "first_eta": es.start == 0,
            "last_eta": es.stop == neta,
            "first_xi": xs.start == 0,
            "last_xi": xs.stop == nxi,
            "mask": msub,
            "h": grid_ds.h.isel(eta_rho=es, xi_rho=xs),
            "lon": grid_ds.lon_rho.isel(eta_rho=es, xi_rho=xs).values[msub],
            "lat": grid_ds.lat_rho.isel(eta_rho=es, xi_rho=xs).values[msub],
        }
    return prepared


def _cell_stats(arr):
    """Compute (mean, std, p10, p50, p90, n_valid) along axis=0 for (ncell, nz) array."""
    nz = arr.shape[1]
    n_valid = np.sum(np.isfinite(arr), axis=0).astype("int32")
    mean = np.full(nz, np.nan, dtype="float64")
    std = np.full(nz, np.nan, dtype="float64")
    p10 = np.full(nz, np.nan, dtype="float64")
    p50 = np.full(nz, np.nan, dtype="float64")
    p90 = np.full(nz, np.nan, dtype="float64")
    ok = n_valid > 0
    if np.any(ok):
        sub = arr[:, ok]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            mean[ok] = np.nanmean(sub, axis=0)
            std[ok] = np.nanstd(sub, axis=0)
            q = np.nanpercentile(sub, [10, 50, 90], axis=0)
        p10[ok], p50[ok], p90[ok] = q[0], q[1], q[2]
    return mean, std, p10, p50, p90, n_valid


def extract_farm_record(ds, tidx, info, zfix):
    """Extract farm-level summary stats on zfix for one time record of a his dataset."""
    es, xs, msub = info["es"], info["xs"], info["mask"]
    hc = float(ds.hc)
    zeta = ds.zeta.isel(ocean_time=tidx, eta_rho=es, xi_rho=xs)
    zr = z_levels(zeta, info["h"], ds.s_rho.values, ds.Cs_r.values, hc)[:, msub]
    zw = z_levels(zeta, info["h"], ds.s_w.values, ds.Cs_w.values, hc)[:, msub]
    zr_rel = zr - zw[-1]
    zw_rel = zw - zw[-1]

    temp = ds.temp.isel(ocean_time=tidx, eta_rho=es, xi_rho=xs).values[:, msub].astype("float64")
    salt = ds.salt.isel(ocean_time=tidx, eta_rho=es, xi_rho=xs).values[:, msub].astype("float64")

    p = gsw.p_from_z(zr_rel, info["lat"])
    SA = gsw.SA_from_SP(salt, p, info["lon"], info["lat"])
    CT = gsw.CT_from_pt(SA, temp)
    rho = gsw.rho(SA, CT, 0.0)

    u_raw = ds.u.isel(ocean_time=tidx, eta_u=es, xi_u=info["xs_u"]).values.astype("float64")
    v_raw = ds.v.isel(ocean_time=tidx, eta_v=info["es_v"], xi_v=xs).values.astype("float64")
    u_rho = u_to_rho_slice(np.nan_to_num(u_raw), info["first_xi"], info["last_xi"])[:, msub]
    v_rho = v_to_rho(np.nan_to_num(v_raw), info["first_eta"], info["last_eta"])[:, msub]
    speed = np.hypot(u_rho, v_rho)
    speed3 = speed ** 3

    tke = ds.tke.isel(ocean_time=tidx, eta_rho=es, xi_rho=xs).values[:, msub].astype("float64")
    gls = ds.gls.isel(ocean_time=tidx, eta_rho=es, xi_rho=xs).values[:, msub].astype("float64")
    eps = np.maximum(gls, 0.0) ** 1.5
    aks = ds.AKs.isel(ocean_time=tidx, eta_rho=es, xi_rho=xs).values[:, msub].astype("float64")

    n2 = np.empty_like(aks)
    n2[1:-1] = -(G / RHO0) * (rho[1:] - rho[:-1]) / (zr_rel[1:] - zr_rel[:-1])
    n2[0] = n2[1]
    n2[-1] = n2[-2]
    b_prod = -aks * n2

    s2 = np.empty_like(aks)
    s2[1:-1] = (
        (u_rho[1:] - u_rho[:-1]) / (zr_rel[1:] - zr_rel[:-1])
    ) ** 2 + (
        (v_rho[1:] - v_rho[:-1]) / (zr_rel[1:] - zr_rel[:-1])
    ) ** 2
    s2[0] = s2[1]
    s2[-1] = s2[-2]

    fields_rho = {"temp": temp, "salt": salt, "rho": rho, "speed": speed, "speed3": speed3}
    fields_w = {"tke": tke, "gls": gls, "eps": eps, "AKs": aks, "B": b_prod, "N2": n2, "S2": s2}

    out = {}
    n_valid = None
    for name, arr in fields_rho.items():
        prof = to_fixed_z(arr, zr_rel, zfix)
        mean, std, p10, p50, p90, nv = _cell_stats(prof)
        out[name] = (mean, std, p10, p50, p90)
        if n_valid is None:
            n_valid = nv

    for name, arr in fields_w.items():
        prof = to_fixed_z(arr, zw_rel, zfix)
        out[name] = _cell_stats(prof)[:5]

    out["n_valid"] = n_valid
    return out


def build_dataset(records, times, zfix, farm, run, n_cells, gls_units=""):
    """Assemble (ocean_time, z) Dataset for one farm."""
    nt, nz = len(times), len(zfix)
    units = {
        "temp": "degC",
        "salt": "1",
        "rho": "kg m-3",
        "speed": "m s-1",
        "speed3": "m3 s-3",
        "tke": "m2 s-2",
        "gls": gls_units,
        "eps": "m2 s-3",
        "AKs": "m2 s-1",
        "B": "m2 s-3",
        "N2": "s-2",
        "S2": "s-2",
    }
    long_names = {
        "temp": "potential temperature",
        "salt": "practical salinity",
        "rho": "potential density (p = 0 dbar)",
        "speed": "current speed sqrt(u^2 + v^2)",
        "speed3": "cubed current speed |u|^3",
        "tke": "turbulent kinetic energy",
        "gls": "generic length scale (psi)",
        "eps": "turbulent dissipation rate (gls^1.5)",
        "AKs": "vertical eddy diffusivity for scalars (AKs)",
        "B": "buoyancy production (-AKs * N^2)",
        "N2": "squared buoyancy frequency N^2 = -(g/rho0) d(rho)/dz",
        "S2": "squared vertical shear S^2 = (du/dz)^2 + (dv/dz)^2",
    }
    stats = ("mean", "std", "p10", "p50", "p90")

    data = {}
    for var in VARIABLES:
        for s_idx, stat in enumerate(stats):
            arr = np.empty((nt, nz), dtype="float32")
            for k, rec in enumerate(records):
                arr[k] = rec[var][s_idx]
            data[f"{var}_{stat}"] = (
                ("ocean_time", "z"),
                arr,
                {"long_name": f"{long_names[var]} ({stat} across wet farm cells)", "units": units[var]},
            )

    nv = np.empty((nt, nz), dtype="int32")
    for k, rec in enumerate(records):
        nv[k] = rec["n_valid"]
    data["n_valid"] = (("ocean_time", "z"), nv, {"long_name": "number of contributing wet farm cells"})

    ds = xr.Dataset(
        data,
        coords={
            "ocean_time": (
                "ocean_time",
                np.asarray(times, dtype="float64"),
                {"units": "seconds since 1970-01-01 00:00:00", "calendar": "proleptic_gregorian"},
            ),
            "z": ("z", zfix, {"units": "m", "positive": "up", "long_name": "depth relative to sea surface"}),
        },
        attrs={
            "farm": farm,
            "run": run,
            "n_farm_cells": int(n_cells),
            "z_grid": "1 m (0-30 m), 2.5 m (30-100 m), 5 m (100-200 m)",
            "source": "norkyst_his (3-hourly snapshots)",
        },
    )
    return ds
