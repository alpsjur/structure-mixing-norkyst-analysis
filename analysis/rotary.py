"""Farm velocity extraction at fixed depths and rotary power spectral density."""
import numpy as np
from scipy.signal.windows import dpss

from analysis.current import v_to_rho
from analysis.farm_profiles import prepare_farms, u_to_rho_slice
from analysis.pea import z_levels
from analysis.ts import to_fixed_z

OMEGA_CPD = 2.0 * 7.2921159e-5 * 86400.0 / (2.0 * np.pi)  # 2 * Omega in cycles/day


def f_inertial(lat_deg):
    """Local inertial frequency in cycles per day (cpd)."""
    return OMEGA_CPD * np.sin(np.deg2rad(lat_deg))


def prepare_farms_with_angle(masks_ds, grid_ds, farms):
    """Extend prepare_farms() with cos/sin of grid rotation angle for each farm's wet cells."""
    prepared = prepare_farms(masks_ds, grid_ds, farms)
    for info in prepared.values():
        ang = grid_ds.angle.isel(eta_rho=info["es"], xi_rho=info["xs"]).values[info["mask"]]
        info["cos_a"] = np.cos(ang)
        info["sin_a"] = np.sin(ang)
    return prepared


def extract_farm_uv(ds, tidx, info, depths):
    """Rotated (u_east, v_north) at fixed depths (m, negative down) for one farm and record.

    Returns (u_e, v_n), each of shape (ncell, nz).
    """
    es, xs, msub = info["es"], info["xs"], info["mask"]
    zeta = ds.zeta.isel(ocean_time=tidx, eta_rho=es, xi_rho=xs)
    zr = z_levels(zeta, info["h"], ds.s_rho.values, ds.Cs_r.values, float(ds.hc))[:, msub]
    zr_rel = zr - zeta.values[msub]

    u_raw = ds.u.isel(ocean_time=tidx, eta_u=es, xi_u=info["xs_u"]).values.astype("float64")
    v_raw = ds.v.isel(ocean_time=tidx, eta_v=info["es_v"], xi_v=xs).values.astype("float64")
    u = u_to_rho_slice(np.nan_to_num(u_raw), info["first_xi"], info["last_xi"])[:, msub]
    v = v_to_rho(np.nan_to_num(v_raw), info["first_eta"], info["last_eta"])[:, msub]

    u_e = u * info["cos_a"] - v * info["sin_a"]
    v_n = u * info["sin_a"] + v * info["cos_a"]
    return to_fixed_z(u_e, zr_rel, depths), to_fixed_z(v_n, zr_rel, depths)


def rotary_psd(u, v, dt_days=0.125, nw=2.0, k=3):
    """Cell-averaged multitaper rotary PSD for (nt, ncell) East/North velocity arrays.

    Returns (freqs, s_cw, s_ccw) with freqs in cpd (> 0) and PSDs in (m/s)^2 / cpd.
    CW corresponds to negative frequencies (Northern Hemisphere inertial oscillations).
    """
    valid = np.all(np.isfinite(u) & np.isfinite(v), axis=0)
    w = u[:, valid] + 1j * v[:, valid]
    w = w - w.mean(axis=0, keepdims=True)

    nt = w.shape[0]
    tapers = dpss(nt, nw, Kmax=k)  # (k, nt), unit-energy orthonormal tapers
    spec = np.fft.fft(tapers[:, :, None] * w[None, :, :], axis=1)
    psd = dt_days * (np.abs(spec) ** 2).mean(axis=0)  # average over tapers -> (nt, nvalid)
    psd = psd.mean(axis=1)  # average over wet farm cells

    freqs = np.fft.fftfreq(nt, d=dt_days)
    n_pos = (nt - 1) // 2
    f = freqs[1 : n_pos + 1]
    s_ccw = psd[1 : n_pos + 1]
    s_cw = psd[-1 : -n_pos - 1 : -1]
    return f, s_cw, s_ccw
