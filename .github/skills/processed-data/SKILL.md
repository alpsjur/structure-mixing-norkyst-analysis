---
name: processed-data
description: Precomputed quantities. Use these instead of recomputing from raw avg files when possible.
---

# Precomputed files

Location: `/lustre/storeB/project/nwp/havvind/structure_mixing/processed/<set>/<product>/` (sibling of `experiments/<set>/<run>/`), with `<set>` = `full`, `case1` or `case2`. Open as described in `norkyst-data`. In code: `analysis.io.OUTDIR` is `processed/full`; `set_dirs("case2")` returns the experiments and processed directories of a case set. All files below are in `processed/full/` unless stated otherwise.

## Case-set files (`case1`, `case2`)
- `processed/<set>/pea<depth>/pea_<run>_<set>.nc` (`pea50`, ...; `pea/` for the whole column), made by `scripts/computations/make_pea_case.py` (`--zmin -50 -150 --zmax 0` makes several ranges in one pass) from the hourly `his` files, including the ramp-up records of `his_0000` (from 18:00 the day before the case start). Same variable and attributes as the monthly PEA files below, but hourly records (one per unique `ocean_time`) and one file per run.

## Monthly anomaly files: `anom_<run>_<YYYY-MM>.nc`
- Live in subfolder `anom/` within the processed data directory.
- Made by `scripts/computations/make_monthly_anomalies.py`: mean over the month of the daily `run - wakeref` (avg files paired by `ocean_time`, grouped by calendar month; Feb starts 2 Feb, so 27 files). ~1.3 GB each.
- Vars `temp, salt, u, v, w, zeta, ubar, vbar`; one record (`ocean_time` = mean of used stamps); float32, NaN on land, zlib. Same staggered grid and `lon/lat_*` coords as avg files.
- Attributes: `n_days`, `first_ocean_time`, `last_ocean_time`, `source_files`, `reference_files`.
- No grid/vertical-transform variables and no `his`-only fields (`tke`, `AKs`, `gls`).

## Monthly mean files: `mean_<run>_<YYYY-MM>.nc`
- Live in subfolder `mean/` within the processed data directory.
- Made by `scripts/computations/make_monthly_mean.py` (typically `wakeref`): mean of all avg files in the calendar month (all available timestamps, not matched to other runs).
- Same variables and attributes as anomaly files, plus static grid variables (`mask_rho/u/v`, `h`, `Vtransform`, `Vstretching`, `theta_s`, `theta_b`, `Tcline`, `hc`, `Cs_r`, `Cs_w`), so depths can be computed from this file.

## PEA files: `pea_<run>_<YYYY-MM>.nc`
- Whole column: subfolder `pea/` within the processed data directory. Upper-ocean PEA (integrated from the surface down to 50, 100 or 150 m; where shallower, the whole column): subfolders `pea50/`, `pea100/`, `pea150/`, same file names (`zmin` = -50/-100/-150, `zmax` = surface).
- Made by `scripts/computations/make_pea.py` using `analysis/pea.py`, one file per run and month.
- Var `pea` (J m-3), dims `(ocean_time, eta_rho, xi_rho)`, one record per day. Attributes: `n_days`, `zmin`, `zmax` (default whole column), `ref` (`ts` default; files made earlier or with `--ref rho` use mean-density reference, the latter named `pea_<run>_<YYYY-MM>_rhoref.nc`), `source_files`. The `ocean_time` coordinate covers the days in the month.
- The anomaly can be computed afterwards: `pea_run.pea - pea_wakeref.pea`, aligned on `ocean_time`. Then average over time, weighting by number of days. 


## Daily depth-range mean current files: `current_<run>_<YYYY-MM>.nc`
- Live in subfolder `current/` within the processed data directory.
- Made by `scripts/computations/make_current.py` using `analysis/current.py`, one file per run (incl. wakeref) and month.
- Two depth ranges below the surface: `0_25` (semisub extent) and `25_130` (down to spar extent). Per range: `ubar_<r>`, `vbar_<r>` (mean u, v at rho points, not rotated), `speed_<r>` (mean of sqrt(u2+v2)), `H_<r>` (water thickness inside the range, m; 0 where shallower, then means are NaN). Dims `(ocean_time, eta_rho, xi_rho)`, one record per day. Attributes: `n_days`, `ranges`, `source_files`. Available for all runs for 2022-02 to 2022-08 (Feb starts 2 Feb), like the PEA files. To get the spar range (0-130 m) combine the two ranges weighted by `H` (see `metrics`).

