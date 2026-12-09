# Homework 3: ROMS nonlinear H(x) with IODA observation operators

ROMS NLM in VERIFICATION mode for one WCOFS window (2024-03-29 03z to
2024-04-01 03z), writing H(x) to `*_hofx.nc4` files next to the IODA inputs.
The background is `rst.nowcast.20240329.nc` (same initial conditions as the
WCOFS RBL4DVAR cycle of 2024-04-01), so H(x) is the background H(x_b).

## Build

ROMS `develop` (commit `45c8a58`, 2026-12-01) with CPP options:

    -DNLM_DRIVER -DVERIFICATION -DIODA_OBS -DFULL_GRID

plus a local fix in `ROMS/Drivers/nl_roms.h`, edited directly in the develop
working copy (uncommitted, no separate branch; see `nl_roms_verification_ioda.patch`):

```fortran
#if defined VERIFICATION && defined IODA_OBS
      DO ng=1,Ngrids
        wrtNLmod(ng)=.TRUE.
      END DO
#endif
```

Without it the `_hofx` files are created but the `hofx` and `ObsVetting` groups
stay at fill values: `hofx_output_ioda` writes them only if `wrtNLmod` is TRUE,
and `nl_roms.h` sets it only for legacy (non-IODA) observations.

## Files

| File | Purpose |
|---|---|
| `submit_verification.sh` | SLURM script: one NLM window, fills the templates, runs ROMS |
| `roms_wcofs_verif.tmp` | ROMS standard input template (from the WCOFS DA template) |
| `s4dvar.in` | 4D-Var input template from ROMS develop; only `NOBSFILES`/`OBSname` are used |
| `example_inputs/` | Filled inputs from the 20240401 run |
| `hw3_hofx_analysis.py` | Innovation statistics and figures for each `_hofx` file (one run) |
| `hw3_compare_avg_noavg.py` | HF radar H(x) with 24 h averaging vs no averaging (two runs) |
| `nl_roms_verification_ioda.patch` | Local fix to `nl_roms.h` |
| `../notebooks/HW3_runNL_ROMS.ipynb` | Notebook with all HW3 cells and outputs |

## Runs

| Run | IODA files | Suffix | HF radar H(x) |
|---|---|---|---|
| `20240401` | HW2 files (`output_hw2`) | `2024032903` | time-averaged, `time_window = 12` h (24 h window, 12-24 h at cycle edges) |
| `20240401_noavg` | HW1 files (`output`) | `2024040103` | no averaging |

Both runs use the same observations (5 files: adt, sst, temp, salt, uv_codar;
no SSS). Only the time reference of `dateTime` differs between the two sets.
Wall-clock time: about 3 min on 800 tasks (16 x 50).

## Results: run `20240401` (HF radar time-averaged)

Innovation d = obs - H(x), obs with `ObsVetting = 1` only; obs error = sigma
from the input IODA file.

| Obs | N used | rejected | bias | RMSE | std(d) | r | obs error |
|---|---|---|---|---|---|---|---|
| ADT (m) | 107,150 | 0 | -0.0295 | 0.0817 | 0.0762 | 0.990 | 0.030 |
| SST (C) | 2,718,079 | 0 | -0.3761 | 0.7574 | 0.6574 | 0.986 | 0.457 |
| Argo T (C) | 16,417 | 4 | -0.0083 | 0.6320 | 0.6320 | 0.981 | 0.100 |
| Argo S | 16,416 | 4 | -0.0144 | 0.1600 | 0.1593 | 0.961 | 0.020 |
| HF radar u (m/s) | 310,238 | 0 | -0.0150 | 0.1772 | 0.1766 | 0.269 | 0.050 |
| HF radar v (m/s) | 310,238 | 0 | -0.0335 | 0.1835 | 0.1804 | 0.416 | 0.050 |

## Results: run `20240401_noavg` (no averaging)

| Obs | N used | rejected | bias | RMSE | std(d) | r | obs error |
|---|---|---|---|---|---|---|---|
| ADT (m) | 107,150 | 0 | -0.0295 | 0.0817 | 0.0762 | 0.990 | 0.030 |
| SST (C) | 2,718,079 | 0 | -0.3761 | 0.7574 | 0.6574 | 0.986 | 0.457 |
| Argo T (C) | 16,417 | 4 | -0.0083 | 0.6320 | 0.6320 | 0.981 | 0.100 |
| Argo S | 16,416 | 4 | -0.0144 | 0.1600 | 0.1593 | 0.961 | 0.020 |
| HF radar u (m/s) | 310,238 | 0 | -0.0159 | 0.1585 | 0.1577 | 0.534 | 0.050 |
| HF radar v (m/s) | 310,238 | 0 | -0.0326 | 0.1629 | 0.1596 | 0.633 | 0.050 |

## Comparison: HF radar with and without time averaging

| HF radar | bias u | RMSE u | r u | bias v | RMSE v | r v |
|---|---|---|---|---|---|---|
| no averaging | -0.016 | 0.159 | 0.53 | -0.033 | 0.163 | 0.63 |
| 24 h averaged H(x) | -0.015 | 0.177 | 0.27 | -0.034 | 0.184 | 0.42 |
| change | ~0 | +12% | -0.26 | ~0 | +13% | -0.22 |

- ADT, SST, T and S are identical in the two runs (sanity check: only HF radar
  has averaging, and ROMS handles both time references correctly, including
  negative `dateTime` for suffix = cycle end).
- Averaging does not change the bias, as expected.
- With averaged H(x), RMSE grows by about 12% and correlation drops by about
  half: the hourly obs keep tidal/inertial variability that the 24 h averaged
  model cannot represent, so it shows up as misfit (representation error).
  This is clear in the time series below.

**HF radar at the location with the most obs:** hourly obs (black), H(x) with
no averaging (blue), H(x) with 24 h averaging (red).

![HF radar time series](figs/hfr_timeseries_one_location.png)

**RMS of obs - H(x) per survey**, both runs:

![RMS per survey](figs/hfr_rms_per_survey.png)

**Obs vs H(x)** (rows u, v; columns averaged, no averaging):

![Scatter avg vs no avg](figs/hfr_scatter_avg_vs_noavg.png)

**Change in vector RMSE per location** (averaged - no averaging; red = averaging
farther from the hourly obs):

![RMSE change map](figs/hfr_rmse_change_map.png)
- Even without averaging, the background has moderate skill for hourly
  surface currents (r about 0.5-0.6).

## Interpretation (background, before assimilation)

- **ADT:** model about 3 cm higher than obs; RMSE about 2.7 x obs error; r 0.99
  (large spatial range).
- **SST:** clear warm bias of the background (-0.38 C), RMSE 0.76 C vs obs
  error 0.46 C.
- **Argo T/S:** almost no bias, but RMSE about 6-8 x obs error (thermocline and
  halocline structure).
- **HF radar:** see the comparison above.
- 4 Argo T and 4 Argo S obs are rejected (`ObsVetting = 0`, H(x) = 0).

## Notes on the output files

- ROMS writes `ObsError` in `_hofx` files as 1/sigma^2, not sigma as in the
  input files (ADT 1111.1 = 1/0.03^2, UV 400, T 100, S 2500). The analysis
  script reads sigma from the input IODA file in the same folder.
- New groups in `_hofx` files: `hofx` (model at obs locations) and
  `ObsVetting` (1 used, 0 rejected).
- Open questions (HW3 Q1-Q4) are in `../NOTES_for_Hernan.md`.

## Figures

The four HF radar comparison figures above are in `figs/`. The other figures
are not in the repo (they are produced by the scripts):

- `20240401/figs_hofx/`, `20240401_noavg/figs_hofx/`: one figure per variable
  (obs vs H(x), histogram of d, d per survey, map of d or d vs depth) and
  `hofx_statistics.csv`.
- `figs_compare/`: `stats_avg_vs_noavg.csv`, `hfr_scatter_avg_vs_noavg.png`,
  `hfr_timeseries_one_location.png`, `hfr_rms_per_survey.png`,
  `hfr_rmse_change_map.png`.
