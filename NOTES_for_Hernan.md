# Notes on roms_matlab/ioda (commit 8e34555, 2026-11-18)

Found while porting the IODA tools to Python and testing with a WCOFS
observation file (wcofs_da.obs.20240401.t03z.nc: 3,478,546 obs, SSH, SST,
HF radar, Argo T/S). Line references are to the MATLAB files.

## Questions from Homework 1 (conversion)

1. **obs_k2z.m: W-level vs rho-level index.**
   `k1 = max(0, fix(Z-0.5)); r2 = (k2-k1)*(Z-k1)` treats `Zgrid` as a W-level
   index. ROMS H(x) (`roms_hofx.F`, `k1 = INT(Zgrid)`) uses a rho-level index.
   For interior points the computed `depth` is about half a cell shallow, and for
   1 < Z < 1.5 r1 is negative (extrapolation). Example with h = 100 m, N = 4,
   uniform s: Z = 1.0 gives -75 m (w level 1) instead of -87.5 m (rho level 1).
   Only `MetaData/depth` is affected. H(x) uses `z_grid`. Is this intended?

2. **obs_k2z.m uses zeta = 0.** `depths(Hname, Hname, 5)` is called without
   `tindex`, so the zeta in the history file is not used. Intended? (Then any
   file with the grid geometry is enough for the conversion.)

3. **Surface vs sub-surface split is by level only (`Zgrid == N`).**
   Profile data (Argo) exactly at the top level go to the SST/SSS files with the
   satellite data. In the WCOFS file: 10 Argo T go to SST and 9 Argo S produce an
   SSS file. Should the split also use provenance (or platform)?

4. **SSH repeat detection.** `unique(complex(lat, lon))` over all SSH obs
   flags any obs sharing lat/lon with an earlier one as "repeated" (negative
   provenance). With along-track data binned to grid points, different passes
   and satellites share locations: 94,074 of 107,150 WCOFS SSH obs (88%) are
   flagged. Should the test also include time or provenance?

5. **Should ROMS fall back to `depth` when `z_grid` is missing?**
   `Zgrid` is initialized to 0 when `z_grid` is not in the file. The `<= 0`
   branch in `roms_hofx.F` would then put sub-surface obs at the top level. Is
   `depth` copied to `Zgrid` somewhere when `z_grid` is absent?

## Questions from Homework 2 (area/time averaging)

Setup used: time averaging for HF radar only, `time_window = 12` h
(24-hour window), no area averaging.

1. **Time-averaging clamp assumes suffix = start of the DA window.**
   `Tstr = min(max(0, dateTime-delta), window)` (same for `Tend`). If `suffix`
   is the cycle end (e.g. WCOFS 2024040103 for the window 0329 03z to
   0401 03z), `dateTime` is negative and all Begin/End values clamp to 0.
   We used suffix = 2024032903 (window start) for this reason. Should the
   clamp use the window start instead of assuming 0?

2. **SSH repeats are removed when SSH averaging is set.**
   With `radius` or `time_window` set for SSH, only `provenance > 0` is kept.
   With the repeat detection above (HW1 Q4), this would leave 13,076 of
   107,150 WCOFS SSH obs. Is this the intended behavior for binned altimetry?

3. **Time windows are truncated at the DA cycle edges.**
   `dateTimeAverageBegin/End` are clamped to [0, cycle length], so obs within
   `time_window` of the cycle start or end get a shorter window (down to 12 h
   for obs at 0 h and 72 h). In the WCOFS test (HF radar, 24 h window,
   72 h cycle) 101,588 of 310,238 obs (33%) have a truncated window. Is this
   intended for cycling DA, or should the window extend into the
   previous/next cycle (with obs from those cycles)?

## Questions from Homework 3 (VERIFICATION, nonlinear H(x))

Setup used: ROMS develop `45c8a58` (2026-12-01), CPP `NLM_DRIVER VERIFICATION
IODA_OBS FULL_GRID`, WCOFS window 2024-03-29 03z to 2024-04-01 03z, 5 IODA
files (adt, sst, temp, salt, uv_codar with 12 h half-window time averaging).

1. **`*_hofx.nc4` files are created but H(x) is never written (fill values).**
   `hofx_output_ioda` (`roms_hofx.F`) writes the `hofx` and `ObsVetting`
   groups only `IF (wrtNLmod(ng))`. `wrtNLmod` is initialized to `.FALSE.`
   (`mod_fourdvar.F`) and in `nl_roms.h` it is set to `.TRUE.` only inside
   `#if defined VERIFICATION && !defined IODA_OBS` (legacy path). With
   IODA_OBS nothing sets it, so all `hofx` values are 1e37 and `ObsVetting`
   is empty, although `nlm_hofx%stats` reports the statistics in the log.
   Local fix used (after the existing block in `nl_roms.h`):

   ```fortran
   #if defined VERIFICATION && defined IODA_OBS
         DO ng=1,Ngrids
           wrtNLmod(ng)=.TRUE.
         END DO
   #endif
   ```
   Is this the intended fix?

2. **`ObsError` in `*_hofx.nc4` is inverse variance, not standard deviation.**
   Input IODA files have `ObsError` = std (e.g. ADT 0.03 m). In the output
   `_hofx` files the same group holds 1/sigma^2 (ADT 1111.1, UV 400, T 100,
   S 2500). This matches the comment in `roms_obs.F` (error squared and
   inverted for non-weak-constraint algorithms), but the output keeps the
   same group name. Should the output keep std (as IODA expects), or use a
   different group/attribute for the inverse variance?

3. **4 Argo T and 4 Argo S obs have `ObsVetting = 0` and `hofx = 0`.**
   Rejected obs get H(x) = 0 instead of the fill value. A fill value would
   be safer for users reading the files.

4. **Time-averaged H(x) against hourly observations.**
   Same WCOFS window and HF radar obs, H(x) with and without averaging:

   | HF radar | RMSE u | r u | RMSE v | r v |
   |---|---|---|---|---|
   | no averaging | 0.159 | 0.53 | 0.163 | 0.63 |
   | 24 h averaged H(x) | 0.177 | 0.27 | 0.184 | 0.42 |

   The bias does not change, but RMSE grows about 12% and correlation drops
   by about half, because the hourly obs keep tidal/inertial variability
   that the averaged model cannot represent (representation error). Is the
   time-averaged H(x) meant to be compared with hourly obs (then the obs
   error should be inflated by the high-frequency variance), or should the
   obs also be time-averaged to the same window before assimilation?

## Bugs / typos

### roms2ioda.m
- `isempty(isfield(S,'reference_time'))` is never true. Probably meant
  `isempty(S.reference_time)`.
- SSS flag block: sets `sst_ind` but tests `any(sss_ind)` (undefined).
- Salinity block: tests `isempty(isalt)` instead of `isempty(ksalt)`.
- Salinity block: `Obs.areaAvgRadius = TEMPareaAvg * 1000` (should be SALTareaAvg).
- CODAR block: `if ~(isempty(iuvel) || isempty(iuvel))` (second should be ivvel).
- CODAR block: `Obs.PreQC{2} = Uobs.PreQC` (should be Vobs).
- CODAR assumes u and v obs are paired in the same order/location (not checked).
- SSH block does not set `Obs.areaAvgRadius = SSHareaAvg` before the `if` (the
  other types do). No effect, since it is set inside the `if`.
- Flag lookups `P.flag_values(P.ssh)` index flag arrays with provenance values
  (assumes codes 1..n).

### create_ioda_obs.m
- ObsValue long_name: tests `Vname == 'absolute_dynamic_topography'`, but
  `ncvname` is `absoluteDynamicTopography`, so the ADT long_name is never set.
- `provenance` block uses `S.stateID` without checking it exists.
- `S.source` accessed without `isfield`.
- `z_grid` valid range guarded by `isempty(Lm)` but uses `N`. x/y valid range
  is double, z is single.
- Header: `stateId` vs code `stateID`; longitude described as "observation
  latitude"; `datetime_ref`, `source`, `average_window` used but not documented.

### ioda_metadata.m
- `'meridional_sea_water_velocity'` is not a CF standard name
  (`northward_sea_water_velocity`).
- `switch numel(varargin)` has no `otherwise`.

### ioda_write.m
- `surveyTime` written under `isfield(S,'surveyIndex')`.
- EffectiveQC block writes `S.EffectiveError{i}`.

### ioda_read.m
- `spatialAverage`: reads `/MetaData/stateID` into `S.areaAvgRadius`.
- ObsBias group: reads `/ObsError/`.
- `hofx1_1/2/3`: read `hofx0_1/2/3`.
- `ncvname` taken from `I.Groups(2)` (depends on group order).
- Header field names (`souce`, `epoch`, `dateTimeRef`, `variable_names`)
  differ from the code.

### plot_ioda.m
- `shortname` list has `uv_sur` but roms2ioda writes `uv_codar`, so plotting a
  `*_uv_codar_*` file fails (`shortname` undefined).
- `ptemp` files match `temp`, so their PNG names overwrite the temp PNGs.
- `strfind` on the full path (directory names can change `shortname`).
- `ombg` block checks for the `oman` group.
- "Available Groups" listing labels columns i, i+2, i+3 (should be i, i+1, i+2).

### obs_k2z.m
- `Obs = obs_read(Obs)` should be `obs_read(ObsData)`.
- `if (j2 > Jm) i2 = i1;` should be `j2 = j1` (never reached).
- `Zobs` not preallocated: if the last obs are outside the grid, `Obs.depth`
  is shorter than `Ndatum`.

### obs_read.m
- `if (strcmp({I.Variables(ivar).Attributes.Name},'flag_values'))` without
  `any()`: true only if it is the variable's only attribute, so flag attributes
  are practically never read. Same for the `obs_provenance` global attribute.
- Checks `grd_Lm_Mm_N` but reads `grid_Lm_Mm_N`.

### get_roms_grid.m
- `Gout.coarse_factor = 0; Gout.refine_factor = 0; Gout.coarse_factor = [];`
  (last one probably `refine_factor`).
- `if (~got.Vstretching) Gout.Vtransform = 1;` (should be Vstretching).
- `if (~(got.s_rho || got.Cs_w))` for rho stretching (probably `got.Cs_r`).
- `if (got.x_psi && got.x_psi)` (second probably `got.y_psi`).
