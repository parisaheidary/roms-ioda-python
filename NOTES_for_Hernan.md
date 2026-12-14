# Notes on roms_matlab/ioda (commit 8e34555, 2026-11-18)

Found while porting the IODA tools to Python and testing with a WCOFS
observation file (wcofs_da.obs.20240401.t03z.nc: 3,478,546 obs, SSH, SST,
HF radar, Argo T/S). Line references are to the MATLAB files.

## Homework 1 (conversion)

1. **obs_k2z.m: W-level vs rho-level index.**
   `k1 = max(0, fix(Z-0.5))` treats `Zgrid` as a W-level index, while
   `roms_hofx.F` (`k1 = INT(Zgrid)`) uses a rho-level index. Interior
   `depth` comes out about half a cell shallow (h = 100 m, N = 4: Z = 1.0
   gives -75 m instead of -87.5 m), and for 1 < Z < 1.5 it extrapolates.
   Only `MetaData/depth` is affected, since H(x) uses `z_grid`. Intended?

2. **obs_k2z.m uses zeta = 0.** `depths(Hname, Hname, 5)` is called without
   `tindex`. Intended? (Then any file with the grid geometry is enough.)

3. **Surface vs sub-surface split is by level only (`Zgrid == N`).**
   Argo obs at the top level go to the SST/SSS files (WCOFS: 10 Argo T to
   SST, 9 Argo S make an SSS file). Should the split also use provenance?

4. **SSH repeat detection.** `unique(complex(lat, lon))` flags any SSH obs
   that shares a location with an earlier one. With binned along-track data,
   different passes and satellites share grid points, so 94,074 of 107,150
   WCOFS SSH obs (88%) are flagged. When SSH averaging is on, only
   `provenance > 0` is kept, which leaves 13,076. Should the test also use
   time or provenance?

5. **No fallback when `z_grid` is missing.** `Zgrid` is initialized to 0,
   so the `<= 0` branch in `roms_hofx.F` puts sub-surface obs at the top
   level. Should ROMS use `depth` in that case?

## Homework 2 (averaging)

Setup: time averaging for HF radar only, `time_window = 12` h (24 h window).

1. **The time-averaging clamp assumes suffix = window start.**
   `Tstr = min(max(0, dateTime-delta), window)`. With suffix = cycle end
   (WCOFS 2024040103), `dateTime` is negative and everything clamps to 0.
   I used suffix = 2024032903 for this reason. Should the clamp use the
   window start explicitly?

2. **Windows are truncated at the cycle edges.** Obs within `time_window`
   of the cycle start or end get a shorter window (down to 12 h). In the
   WCOFS test this is 101,588 of 310,238 HF radar obs (33%). Intended for
   cycling DA, or should the window use obs from the previous/next cycle?

## Homework 3 (VERIFICATION, nonlinear H(x))

Setup: ROMS develop `45c8a58`, CPP `NLM_DRIVER VERIFICATION IODA_OBS
FULL_GRID`, WCOFS window 2024-03-29 03z to 2024-04-01 03z, 5 IODA files
(adt, sst, temp, salt, uv_codar with 24 h averaging).

1. **H(x) is never written to `*_hofx.nc4` (all fill values).**
   `hofx_output_ioda` writes `hofx` and `ObsVetting` only if `wrtNLmod(ng)`,
   and `nl_roms.h` sets it only under `VERIFICATION && !IODA_OBS`. Local fix,
   added after that block:

   ```fortran
   #if defined VERIFICATION && defined IODA_OBS
         DO ng=1,Ngrids
           wrtNLmod(ng)=.TRUE.
         END DO
   #endif
   ```
   Is this the right fix?

2. **`ObsError` in `*_hofx.nc4` is 1/sigma^2, not sigma** (ADT 1111.1 vs
   0.03 in the input), under the same group name. Keep sigma in the output,
   or use a different group for the inverse variance?

3. **Rejected obs get `hofx = 0`** (4 Argo T, 4 Argo S with
   `ObsVetting = 0`). A fill value would be safer.

4. **Time-averaged H(x) vs hourly obs (HF radar).**

   | | RMSE u | r u | RMSE v | r v |
   |---|---|---|---|---|
   | no averaging | 0.159 | 0.53 | 0.163 | 0.63 |
   | 24 h averaged H(x) | 0.177 | 0.27 | 0.184 | 0.42 |

   Bias is unchanged, correlation drops by about half (tidal/inertial
   signal in the obs). Should the obs error be inflated for this, or should
   the obs also be averaged to the same window?

## Bugs / typos

The Python port keeps all of these as in MATLAB, marked `NOTE (bug kept)`.
The WCOFS run completes with them, but most fail silently (wrong branch or
wrong value) rather than with an error.

### roms2ioda.m
- `isempty(isfield(S,'reference_time'))` is never true (probably
  `isempty(S.reference_time)`).
- SSS flag block sets `sst_ind` but tests `any(sss_ind)`.
- Salinity: tests `isempty(isalt)` instead of `isempty(ksalt)`.
- Salinity: `areaAvgRadius = TEMPareaAvg * 1000` (should be SALTareaAvg).
- CODAR: `isempty(iuvel) || isempty(iuvel)` (second should be ivvel).
- CODAR: `Obs.PreQC{2} = Uobs.PreQC` (should be Vobs).
- `P.flag_values(P.ssh)` indexes flags by provenance value (assumes 1..n).

### create_ioda_obs.m
- ADT long_name test uses `'absolute_dynamic_topography'`, but `ncvname`
  is `absoluteDynamicTopography`, so it is never set.
- `S.stateID` and `S.source` used without `isfield`.
- `z_grid` valid range guarded by `isempty(Lm)` but uses `N`.
- Header: `stateId` vs `stateID`; longitude described as latitude;
  `datetime_ref`, `source`, `average_window` not documented.

### ioda_metadata.m
- `meridional_sea_water_velocity` is not CF (`northward_sea_water_velocity`).
- `switch numel(varargin)` has no `otherwise`.

### ioda_write.m
- `surveyTime` written under `isfield(S,'surveyIndex')`.
- EffectiveQC block writes `S.EffectiveError{i}`.

### ioda_read.m
- `spatialAverage` reads `/MetaData/stateID` into `S.areaAvgRadius`.
- ObsBias reads `/ObsError/`.
- `hofx1_1/2/3` read `hofx0_1/2/3`.
- `ncvname` taken from `I.Groups(2)` (depends on group order).
- Header names (`souce`, `epoch`, `dateTimeRef`, `variable_names`) differ
  from the code.

### plot_ioda.m
- `shortname` list has `uv_sur`, but roms2ioda writes `uv_codar`.
- `ptemp` matches `temp`, so ptemp PNGs overwrite the temp PNGs.
- `strfind` on the full path (directory names can change `shortname`).
- `ombg` block checks for the `oman` group.
- "Available Groups" column labels i, i+2, i+3 (should be i, i+1, i+2).

### obs_k2z.m
- `obs_read(Obs)` should be `obs_read(ObsData)`.
- `if (j2 > Jm) i2 = i1;` should be `j2 = j1`.
- `Zobs` not preallocated: `Obs.depth` can be shorter than `Ndatum`.

### obs_read.m
- `strcmp(...,'flag_values')` without `any()`, so flag attributes are
  practically never read (same for `obs_provenance`).
- Checks `grd_Lm_Mm_N` but reads `grid_Lm_Mm_N`.

### get_roms_grid.m
- `Gout.coarse_factor = []` after setting it (probably `refine_factor`).
- `if (~got.Vstretching) Gout.Vtransform = 1;` (should be Vstretching).
- `if (~(got.s_rho || got.Cs_w))` for rho stretching (probably `got.Cs_r`).
- `if (got.x_psi && got.x_psi)` (second probably `got.y_psi`).
