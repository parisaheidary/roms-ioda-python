# Homework 3: ROMS nonlinear H(x) with IODA observation operators

ROMS NLM in VERIFICATION mode for one WCOFS window (2024-03-29 03z to
2024-04-01 03z), writing H(x) to `*_hofx.nc4` files next to the IODA inputs.

## Build

ROMS `develop` (commit `45c8a58`, 2026-12-01) with CPP options:

    -DNLM_DRIVER -DVERIFICATION -DIODA_OBS -DFULL_GRID

plus a local fix in `ROMS/Drivers/nl_roms.h`, edited directly in the develop
working copy (uncommitted, no separate branch; see `nl_roms_verification_ioda.patch`):
without it the `_hofx` files are created but `hofx` and `ObsVetting` stay at
fill values, because `wrtNLmod` is only set for legacy (non-IODA) obs.

## Files

| File | Purpose |
|---|---|
| `submit_verification.sh` | SLURM script: one NLM window, fills the templates, runs ROMS |
| `roms_wcofs_verif.tmp` | ROMS standard input template (from the WCOFS DA template) |
| `s4dvar.in` | 4D-Var input template from ROMS develop; only `NOBSFILES`/`OBSname` are used |
| `example_inputs/` | Filled inputs from the 20240401 run |
| `hw3_hofx_analysis.py` | Innovation statistics and figures for each `_hofx` file |
| `hw3_compare_avg_noavg.py` | HF radar H(x) with 24 h averaging vs no averaging |
| `nl_roms_verification_ioda.patch` | Local fix to `nl_roms.h` |

## Runs

- `20240401`: HW2 IODA files (HF radar `time_window = 12` h, 24 h window), suffix `2024032903`
- `20240401_noavg`: HW1 IODA files (no averaging), suffix `2024040103`

## Results (obs - H(x), background from rst.nowcast.20240329)

| Obs | N used | bias | RMSE | r | obs error |
|---|---|---|---|---|---|
| ADT (m) | 107,150 | -0.030 | 0.082 | 0.99 | 0.03 |
| SST (C) | 2,718,079 | -0.376 | 0.757 | 0.99 | 0.46 |
| Argo T (C) | 16,417 | -0.008 | 0.632 | 0.98 | 0.10 |
| Argo S | 16,416 | -0.014 | 0.160 | 0.96 | 0.02 |
| HF radar u (m/s), no avg / 24 h avg | 310,238 | -0.016 / -0.015 | 0.159 / 0.177 | 0.53 / 0.27 | 0.05 |
| HF radar v (m/s), no avg / 24 h avg | 310,238 | -0.033 / -0.034 | 0.163 / 0.184 | 0.63 / 0.42 | 0.05 |

Notes: ROMS writes `ObsError` in `_hofx` files as 1/sigma^2 (the analysis reads
sigma from the input file). 4 Argo T and 4 Argo S obs are rejected
(`ObsVetting = 0`, H(x) = 0). Open questions are in `../NOTES_for_Hernan.md`.
