"""Stratification / pycnocline / mixed-layer depth diagnostics.

All functions operate on 1D profiles (depth, value) or 2D time-depth fields
with shape (nz, nt) and depth positive downward in metres (as in the plotting
scripts). They are intended for farm-mean profiles (e.g. profiles_*.nc).

Definitions (see notes/pycnocline_definitions.md for rationale and references):
- D0  max_dsigma_dz: depth of maximum vertical density gradient d(sigma0)/dz.
- D1  max_n2: depth of maximum buoyancy frequency N2.
- D2  shallowest_n2_peak: shallowest local N2 maximum above a prominence
      threshold (picks the upper/primary pycnocline when multiple peaks exist).
- D3  mld_threshold: mixed-layer depth from a density threshold relative to a
      near-surface reference (de Boyer Montégut et al., 2004 style).
- D4  mld_gradient: mixed-layer depth from a density-gradient (or N2) threshold.
- D5  isopycnal_depth: depth of a chosen isopycnal sigma0 = target.
- D6  n2_moment: first moment (center of mass) of positive N2 over a depth
      range (integral, robust "center of stratification").
- D7  pea_fraction_depth: depth above which a given fraction of water-column
      potential energy anomaly (PEA) is accumulated (PEA-connected).
"""
import numpy as np
import xarray as xr

G = 9.81
RHO0 = 1025.0


def _as_2d(field):
    field = np.asarray(field, dtype="float64")
    if field.ndim == 1:
        return field[:, None], True
    if field.ndim != 2:
        raise ValueError("field must be 1D (nz,) or 2D (nz, nt)")
    return field, False


def _smooth_time(field, window, min_periods=1):
    if window is None or window <= 1:
        return field
    da = xr.DataArray(field, dims=("z", "t")).rolling(
        t=window, center=True, min_periods=min_periods
    ).mean()
    return da.values


def _column_ok(col, min_dsigma):
    finite = np.isfinite(col)
    if not np.any(finite):
        return False, finite
    if min_dsigma is None:
        return True, finite
    return (np.nanmax(col) - np.nanmin(col)) >= min_dsigma, finite


def max_dsigma_dz(sigma0, depth, smooth_window=8, min_dsigma=0.15,
                  zmin=None, zmax=None):
    """D0: depth (m, positive down) of maximum d(sigma0)/d(depth).

    sigma0: (nz, nt) or (nz,). smooth_window in samples (8 = 24 h for 3-hourly).
    min_dsigma masks weakly stratified columns (max-min sigma0 < threshold).
    zmin/zmax restrict the search window (m, positive down).
    """
    field, squeeze = _as_2d(sigma0)
    field = _smooth_time(field, smooth_window)
    grad = np.gradient(field, depth, axis=0)
    out = np.full(field.shape[1], np.nan)
    for k in range(field.shape[1]):
        ok, finite = _column_ok(field[:, k], min_dsigma)
        valid = finite & np.isfinite(grad[:, k])
        if zmin is not None:
            valid &= depth >= zmin
        if zmax is not None:
            valid &= depth <= zmax
        if not ok or not np.any(valid):
            continue
        out[k] = depth[valid][np.argmax(grad[valid, k])]
    return out[0] if squeeze else out


def max_n2(n2, depth, smooth_window=8, min_n2_range=None, zmin=None, zmax=None):
    """D1: depth of maximum N2 (s-2). N2 has shape (nz, nt) or (nz,).

    min_n2_range: if set, skip columns where (max-min) N2 over valid points is
    below this value (weak stratification guard, analogous to min_dsigma).
    """
    field, squeeze = _as_2d(n2)
    field = _smooth_time(field, smooth_window)
    out = np.full(field.shape[1], np.nan)
    for k in range(field.shape[1]):
        col = field[:, k]
        valid = np.isfinite(col)
        if zmin is not None:
            valid &= depth >= zmin
        if zmax is not None:
            valid &= depth <= zmax
        if not np.any(valid):
            continue
        if min_n2_range is not None and (np.nanmax(col[valid]) - np.nanmin(col[valid])) < min_n2_range:
            continue
        out[k] = depth[valid][np.argmax(col[valid])]
    return out[0] if squeeze else out


def _local_maxima_1d(y):
    """Indices of local maxima in 1D array y (NaN-safe: NaN treated as -inf)."""
    yy = np.where(np.isfinite(y), y, -np.inf)
    if yy.size < 3:
        return np.array([], dtype=int)
    mid = (yy[1:-1] > yy[:-2]) & (yy[1:-1] >= yy[2:])
    return np.where(mid)[0] + 1


def _peak_prominence(y, idx):
    """Simple prominence: height above max of minima on each side until a higher peak."""
    n = y.size
    peak = y[idx]
    if not np.isfinite(peak):
        return np.nan
    # left
    left_min = peak
    i = idx - 1
    while i >= 0 and (not np.isfinite(y[i]) or y[i] <= peak):
        if np.isfinite(y[i]):
            left_min = min(left_min, y[i])
        i -= 1
    # right
    right_min = peak
    i = idx + 1
    while i < n and (not np.isfinite(y[i]) or y[i] <= peak):
        if np.isfinite(y[i]):
            right_min = min(right_min, y[i])
        i += 1
    base = max(left_min, right_min)
    return peak - base


def shallowest_n2_peak(n2, depth, smooth_window=8, min_prominence=5e-5,
                       zmin=None, zmax=None, fallback="max"):
    """D2: depth of the shallowest local N2 maximum above min_prominence.

    Selects the upper/primary pycnocline when multiple maxima exist.
    fallback: 'max' -> global max if no qualifying peak; 'nan' -> NaN.
    """
    field, squeeze = _as_2d(n2)
    field = _smooth_time(field, smooth_window)
    out = np.full(field.shape[1], np.nan)
    for k in range(field.shape[1]):
        col = field[:, k]
        valid = np.isfinite(col)
        if zmin is not None:
            valid &= depth >= zmin
        if zmax is not None:
            valid &= depth <= zmax
        idx_all = np.where(valid)[0]
        if idx_all.size < 3:
            continue
        y = col[idx_all]
        cand = _local_maxima_1d(y)
        good = [idx_all[i] for i in cand
                if _peak_prominence(y, i) >= min_prominence]
        if good:
            out[k] = depth[good[0]]  # shallowest
        elif fallback == "max" and np.any(valid):
            out[k] = depth[valid][np.argmax(col[valid])]
    return out[0] if squeeze else out


def mld_threshold(sigma0, depth, delta=0.03, z_ref=10.0, z_ref_tol=5.0,
                  zmin=None, zmax=None):
    """D3: mixed-layer depth from density threshold (de Boyer Montégut style).

    MLD = shallowest depth where sigma0(z) >= sigma0_ref + delta.
    sigma0_ref is the mean sigma0 within z_ref_tol of z_ref (m, positive down).
    """
    field, squeeze = _as_2d(sigma0)
    out = np.full(field.shape[1], np.nan)
    ref_band = np.abs(depth - z_ref) <= z_ref_tol
    if not np.any(ref_band):
        ref_band = np.abs(depth - depth[np.argmin(np.abs(depth - z_ref))]) < 1e-6
    for k in range(field.shape[1]):
        col = field[:, k]
        ref_vals = col[ref_band & np.isfinite(col)]
        if ref_vals.size == 0:
            continue
        ref = np.mean(ref_vals)
        valid = np.isfinite(col) & (depth >= (zmin if zmin is not None else depth.min()))
        if zmax is not None:
            valid &= depth <= zmax
        idx = np.where(valid & (col >= ref + delta))[0]
        if idx.size:
            out[k] = depth[idx[0]]
    return out[0] if squeeze else out


def mld_gradient(sigma0, depth, gradient_threshold=0.01, smooth_window=8,
                 zmin=None, zmax=None):
    """D4: MLD from density-gradient threshold.

    gradient_threshold in kg m-3 per m (i.e. d(sigma0)/d(depth)).
    """
    field, squeeze = _as_2d(sigma0)
    field = _smooth_time(field, smooth_window)
    grad = np.gradient(field, depth, axis=0)
    out = np.full(field.shape[1], np.nan)
    for k in range(field.shape[1]):
        valid = np.isfinite(grad[:, k])
        if zmin is not None:
            valid &= depth >= zmin
        if zmax is not None:
            valid &= depth <= zmax
        idx = np.where(valid & (grad[:, k] >= gradient_threshold))[0]
        if idx.size:
            out[k] = depth[idx[0]]
    return out[0] if squeeze else out


def isopycnal_depth(sigma0, depth, target, zmin=None, zmax=None):
    """D5: depth of isopycnal sigma0 == target (linear interpolation).

    Returns shallowest crossing in the search window.
    """
    field, squeeze = _as_2d(sigma0)
    out = np.full(field.shape[1], np.nan)
    for k in range(field.shape[1]):
        col = field[:, k]
        valid = np.isfinite(col)
        if zmin is not None:
            valid &= depth >= zmin
        if zmax is not None:
            valid &= depth <= zmax
        idx = np.where(valid)[0]
        if idx.size < 2:
            continue
        z = depth[idx]
        y = col[idx] - target
        sign = np.sign(y)
        changes = np.where(sign[:-1] * sign[1:] <= 0)[0]
        if changes.size == 0:
            continue
        i = changes[0]
        y0, y1 = y[i], y[i + 1]
        if y1 == y0:
            out[k] = z[i]
        else:
            out[k] = z[i] - y0 * (z[i + 1] - z[i]) / (y1 - y0)
    return out[0] if squeeze else out


def n2_moment(n2, depth, zmin=0.0, zmax=200.0, smooth_window=8,
              min_total=None):
    """D6: first moment (center of mass) of positive N2.

    z_center = integral z * N2+ dz / integral N2+ dz over [zmin, zmax].
    min_total: skip columns where integrated N2+ is below this (s-2 * m).
    """
    field, squeeze = _as_2d(n2)
    field = _smooth_time(field, smooth_window)
    out = np.full(field.shape[1], np.nan)
    z = np.asarray(depth, dtype="float64")
    mask = (z >= zmin) & (z <= zmax)
    for k in range(field.shape[1]):
        col = field[:, k]
        valid = mask & np.isfinite(col)
        if not np.any(valid):
            continue
        w = np.where(col[valid] > 0, col[valid], 0.0)
        total = np.trapezoid(w, z[valid])
        if total <= 0 or (min_total is not None and total < min_total):
            continue
        out[k] = np.trapezoid(z[valid] * w, z[valid]) / total
    return out[0] if squeeze else out


def _pea_profile(rho_col, z, zmin, zmax):
    """Return (zv, dz, contrib, total_pea) for one density profile.

    contrib is the per-layer PEA integrand (J m-2) using ref='rho' (depth-mean
    density), so total_pea = sum(contrib)/H matches analysis.pea (ref='rho').
    z is positive downward.
    """
    mask = (z >= zmin) & (z <= zmax) & np.isfinite(rho_col)
    idx = np.where(mask)[0]
    if idx.size < 3:
        return None
    zv = z[idx]
    rv = rho_col[idx]
    edges = np.empty(zv.size + 1)
    edges[1:-1] = 0.5 * (zv[:-1] + zv[1:])
    edges[0] = max(zmin, zv[0] - 0.5 * (zv[1] - zv[0]))
    edges[-1] = min(zmax, zv[-1] + 0.5 * (zv[-1] - zv[-2]))
    dz = np.diff(edges)
    dz = np.where(dz > 0, dz, 0.0)
    H = dz.sum()
    if H <= 0:
        return None
    rho_mean = (rv * dz).sum() / H
    z_neg = -zv
    contrib = G * (rho_mean - rv) * z_neg * dz  # J m-2 per layer
    total = contrib.sum() / H  # J m-3
    return zv, dz, contrib, total, H


def pea_fraction_depth(rho, depth, fraction=0.5, zmin=0.0, zmax=200.0,
                       smooth_window=8, min_pea=1.0):
    """D7: depth where cumulative PEA (from bottom upward) reaches a fraction.

    For a stably stratified column the PEA integrand is positive at depth and
    can be slightly negative near the surface; integrating from the bottom
    upward gives a mostly-monotonic cumulative that reaches total PEA at the
    surface. The reported depth (positive down) is where this cumulative first
    reaches `fraction` of total PEA (so fraction=0.5 -> "half the PEA lies
    below this depth"). min_pea (J m-3) skips weakly stratified columns.
    """
    field, squeeze = _as_2d(rho)
    field = _smooth_time(field, smooth_window)
    z = np.asarray(depth, dtype="float64")
    out = np.full(field.shape[1], np.nan)
    for k in range(field.shape[1]):
        res = _pea_profile(field[:, k], z, zmin, zmax)
        if res is None:
            continue
        zv, dz, contrib, total, H = res
        if not np.isfinite(total) or total < min_pea:
            continue
        target = fraction * total
        # bottom (large depth) -> surface (small depth)
        order = np.argsort(zv)[::-1]
        cum = np.cumsum(contrib[order]) / H
        crossed = np.where(cum >= target)[0]
        if crossed.size == 0:
            continue
        i = crossed[0]
        if i == 0:
            out[k] = zv[order[i]]
        else:
            c0, c1 = cum[i - 1], cum[i]
            z0, z1 = zv[order[i - 1]], zv[order[i]]
            out[k] = z0 + (target - c0) * (z1 - z0) / (c1 - c0) if c1 != c0 else z1
    return out[0] if squeeze else out


def pea_center_depth(rho, depth, zmin=0.0, zmax=200.0, smooth_window=8,
                     min_pea=1.0):
    """D7b: PEA-weighted center depth (first moment of PEA integrand).

    z_center = sum(z * contrib_pos) / sum(contrib_pos), using only positive
    contributions of the PEA integrand (stable-stratification part). This is a
    robust "where is the stratification energy centered" measure.
    """
    field, squeeze = _as_2d(rho)
    field = _smooth_time(field, smooth_window)
    z = np.asarray(depth, dtype="float64")
    out = np.full(field.shape[1], np.nan)
    for k in range(field.shape[1]):
        res = _pea_profile(field[:, k], z, zmin, zmax)
        if res is None:
            continue
        zv, dz, contrib, total, H = res
        if not np.isfinite(total) or total < min_pea:
            continue
        w = np.where(contrib > 0, contrib, 0.0)
        s = w.sum()
        if s <= 0:
            continue
        out[k] = (zv * w).sum() / s
    return out[0] if squeeze else out


def sigma0_from_rho(rho):
    """Convenience: sigma0 = rho - 1000."""
    return np.asarray(rho) - 1000.0
