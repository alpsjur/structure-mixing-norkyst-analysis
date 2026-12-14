# Pycnocline / mixed-layer depth definitions (literature sweep)

**Context (this project).** We need a robust depth metric that tracks the
stratified interface where wind-farm-induced mixing anomalies (dissipation/TKE,
N2, shear, density) are concentrated. The current definition (used in
`scripts/plotting/density_farm_hovmoller.py::pycnocline_depth` and
`case_farm_hovmoller.py`) is the depth of maximum vertical density gradient
`d(sigma0)/dz` on the 24 h-smoothed farm-mean profile, masked when the column
`Δsigma0 < 0.15 kg m-3`. It works well for a clean single pycnocline
(e.g. Nordavind C/D) but jumps to a deeper secondary gradient when stratification
is diffuse/two-layered (observed case 2, Nordvest C and Vestavind B, ~11–12 Aug).

Below are candidate alternatives, with the physical object they represent,
typical parameters, and pros/cons for this use. Implementations for comparison
are in `analysis/stratification.py`; the case-study comparison figures are
produced by `scripts/plotting/pycnocline_definition_comparison.py`.

## 1. Max density gradient / max N2 (pycnocline core)

- **D0 — max `d(sigma0)/dz` (current).** `z_pyc = argmax_z d(sigma0)/dz`.
  Equivalent to max `N2 = -(g/rho0) d rho/dz` for a monotonic profile.
  *Object:* most-stratified point (pycnocline core). *Pros:* direct, uses
  `rho_mean`/`sigma0`. *Cons:* single-point, jumps between peaks in multi-layer
  profiles; sensitive to noise/smoothing; answers "core" not "upper boundary".
- **D1 — max `N2`.** Same, but on `N2_mean` directly (the physically defined
  buoyancy frequency, already stored in `profiles_*.nc`). *Pros:* consistent
  with `N2` panels and with the shear/N2 fields; avoids re-differencing density.
  *Cons:* same single-peak brittleness as D0.

References: standard; max-buoyancy-frequency depth is the common "most stratified
point" diagnostic (e.g. used alongside MLD in Holte & Talley 2009; see also
Lorbacher et al. 2006 for gradient-based layer diagnostics).

## 2. Primary/upper pycnocline (handles multi-layer profiles)

- **D2 — shallowest significant `N2` peak.** Find local maxima of `N2(z)` and
  pick the *shallowest* whose prominence exceeds a threshold (fallback to global
  max if none). *Object:* upper/primary pycnocline. *Pros:* directly targets the
  "wrong jump to a deeper secondary gradient" failure mode; stays on the upper
  interface when a weaker lower one appears. *Cons:* needs a prominence
  parameter; depends on vertical smoothing.
- Variants (not all implemented): depth-windowed max N2 (e.g. search 5–120 m);
  N2-threshold layer (top/bottom/center of `N2 > N2_thresh`), which gives
  thickness as well as depth — useful where the pycnocline is broad.

## 3. Mixed-layer depth (MLD) — top of stratification

MLD is the base of the (quasi-)homogeneous surface layer, i.e. the *upper
boundary* of the pycnocline. It is distinct from the max-gradient "core" and can
sit shallower than D0/D1 in a thick/stepped pycnocline.

- **D3 — density threshold (de Boyer Montégut et al., 2004).**
  `MLD = min z` where `sigma0(z) >= sigma0(z_ref) + Δsigma0`, with
  `z_ref = 10 m`, `Δsigma0 = 0.03 kg m-3` (global standard). Also test
  `Δsigma0 = 0.01` (more sensitive) / `0.125` (Montégut/Kara range) and a
  near-surface reference, since shelf/freshwater profiles can be sensitive to
  `z_ref` and `Δ`. *Pros:* robust, widely used, interpretable. *Cons:* threshold
  is empirical; can miss a weakly stratified near-surface layer if `z_ref` is
  below it; gives the ML base, not the pycnocline interior.
- **D4 — density-gradient / N2 threshold.** `MLD = min z` where
  `d(sigma0)/dz` (or `N2`) exceeds a threshold. (Lorbacher et al. 2006; common in
  shelf seas.) *Pros:* responds to local stratification. *Cons:* noisy without
  smoothing; threshold choice.
- **Holte & Talley (2009) hybrid algorithm** (not implemented here). Analyses
  profile shape and chooses among threshold/gradient/intersection methods per
  profile type; more robust across regimes than a single threshold. Good
  benchmark if D3/D4 disagree strongly.
- **Bulk Richardson number MLD** (KPP; Large, McWilliams & Doney 1994). Depth
  where bulk `Ri_b` exceeds a critical value — dynamical (shear + stratification).
  Feasible in principle from `N2_mean`/`S2_mean` but note the `metrics` skill:
  do not average Ri arithmetically; compare `N2`/`S2` summaries instead.

References: Monterey & Levitus (1997); Kara, Rochford & Hurlburt (2000, JGR);
de Boyer Montégut et al. (2004, JGR); Lorbacher et al. (2006, JGR);
Holte & Talley (2009, JAOT); Thomson & Fine (2003, JAOT, split-and-merge);
Large, McWilliams & Doney (1994, Rev. Geophys., KPP).

## 4. Isopycnal / material-interface tracking

- **D5 — isopycnal depth.** Depth of a chosen isopycnal `sigma0 = sigma0*`
  (linear interpolation). *Object:* a material/water-mass interface.
  *Pros:* very stable in time when the layer exists; directly tests whether
  anomalies follow a density surface. *Cons:* `sigma0*` is farm/period-specific;
  meaningless if the isopycnal outcrops or grounds; not a "mixed layer" measure.

## 5. Integral / "center of stratification" measures

- **D6 — `N2` first moment.** `z_center = ∫ z N2+ dz / ∫ N2+ dz` over a depth
  range. *Object:* center of stratification (where stratification is
  concentrated). *Pros:* integral, smooth, resistant to noisy single-point peaks.
  *Cons:* not a sharp interface; depends on integration range; can sit below ML
  base.
- **D7 — PEA half-depth (PEA-connected).** Based on the potential energy anomaly
  `PEA = 1/H ∫ (rho_mix - rho) g z dz` (Simpson 1981; see `metrics`/`analysis/pea.py`,
  ref = depth-mean density). Define `z_{50}` as the depth where the cumulative PEA
  (integrated from the bottom upward) reaches 50% of total column PEA. Also report
  **D7b — PEA-weighted center depth** `z_PEA = ∫ z w(z) dz / ∫ w(z) dz` with
  `w = max(contrib, 0)`, the positive PEA integrand. *Object:* where the
  stratification *energy* is centered / partitioned. *Pros:* directly tied to the
  project's PEA metric; integral and robust; physically meaningful for "how much
  energy is needed to mix" and for how structure drafts intersect the stratified
  energy reservoir. *Cons:* depends on integration range (`zmin/zmax`) and on the
  mixed-reference choice; can be biased downward when deep weak stratification
  contributes; not an interface.

References: Simpson (1981) / Simpson et al. (1990) for PEA; stratification
first-moment/energy-partition ideas also appear as normalized first moment of
stratification (e.g. Guihou et al. 2018, JGR, thermocline depth).

## 6. Profile-shape / fit (depth + thickness)

- Fit an analytic stratified profile (sigmoid / error-function / two-layer with a
  transition) to `sigma0(z)`; parameters give pycnocline center, thickness, and
  density jump (e.g. González-Pola et al. 2007; common in shelf-sea diagnostics).
  *Pros:* separates depth from thickness/strength (relevant to how much of the
  25 m / 130 m structure sits in stratification). *Cons:* more implementation and
  failure modes on irregular profiles; not implemented here.

## How to choose for this project

- If the question is "where is the **mixed layer base** that surface/structure
  mixing acts on?" -> D3/D4 (MLD). Compare with structure drafts (25/130 m).
- If the question is "where is the **pycnocline core** (max stratification)?"
  -> D1/D2 (prefer D2 over D0/D1 when multi-layer jumps occur).
- If the question is "where is the **stratification energy** that mixing must
  erode (PEA)?" -> D7/D7b (PEA-connected) and/or D6.
- If the question is "does the anomaly follow a **material surface**?" -> D5.

For the case-2 farm comparison, plot D0,D1,D2,D3,D6,D7,(D7b) overlaid on
dissipation (eps), N2, shear (S2), and sigma0 hovmollers for Nordvest C and
Vestavind B (problem farms) and Nordavind C/D (controls). The "best" line is the
one that (a) tracks the anomaly band in eps/tke without spurious deep jumps,
(b) remains stable under small parameter changes, and (c) is physically
interpretable for the stated metric.
