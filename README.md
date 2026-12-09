# roms-ioda-python

Python port of the ROMS IODA observation tools from
[roms_matlab/ioda](https://github.com/myroms/roms_matlab/tree/main/ioda).
It converts a native (legacy) ROMS 4D-Var observation file into IODA
NetCDF-4 files, reads them back and plots them. See the
[ROMS Observation Operators wiki](https://github.com/myroms/roms/wiki/ROMS-Observation-Operators).

The port is **1:1** with the MATLAB code (roms_matlab commit `8e34555`,
2026-11-18). Bugs and typos in the original are kept as they are and marked
with `# NOTE:` comments. The few Python-only additions are optional and off by
default. They are listed below.

## Files

| Python file | MATLAB source | Purpose |
|---|---|---|
| `ioda_metadata.py` | `ioda/ioda_metadata.m` | Metadata structure `M` (variable names, cycle length, averaging scales) |
| `create_ioda_obs.py` | `ioda/create_ioda_obs.m`, `utility/date_stamp.m` | Defines an IODA NetCDF-4 file (groups, variables, attributes) |
| `ioda_write.py` | `ioda/ioda_write.m` | Writes a data structure to an existing IODA file (not used by `roms2ioda`) |
| `roms_utils.py` | `4dvar/obs_read.m`, `4dvar/obs_k2z.m`, `utility/depths.m`, `grid/get_roms_grid.m` (partial), `netcdf/nc_read.m`, `netcdf/nc_getatt.m`, `seawater/sw_pres.m`, `sw_ptmp.m`, `sw_adtg.m` | Helpers |
| `roms2ioda.py` | `ioda/roms2ioda.m` | Converter: native ROMS obs file to IODA files |
| `ioda_read.py` | `ioda/ioda_read.m` | Reads an IODA file into a dict |
| `plot_ioda.py` | `ioda/plot_ioda.m` | Quick-look plots (matplotlib) |
| `plot_ioda_map.py` | none (Python only) | 2D cartopy map: jet colormap, coastline, 200 m isobath, domain outline, quiver for HF radar |

`NOTES_for_Hernan.md` lists the issues found in the MATLAB code and the open questions.

## Requirements

Python 3.9+, `numpy`, `scipy`, `pandas`, `netCDF4`, `matplotlib`, `cartopy` (only for `plot_ioda_map.py`).

## Usage (Homework 1)

```python
import sys
sys.path.insert(0, "/path/to/roms-ioda-python")

from ioda_metadata import ioda_metadata, meta_get
from roms2ioda import roms2ioda
from ioda_read import ioda_read
from plot_ioda import plot_ioda
from plot_ioda_map import plot_ioda_map

OBS = "wcofs_da.obs.20240401.t03z.nc"     # native ROMS 4D-Var obs file
HIS = "rst.nowcast.20240329.nc"           # any ROMS file of the grid (geometry only)
GRD = "grd_wcofs4_visc10_50-50-50.nc"     # grid file (for maps)

# 1) metadata (cycle length in hours); optional averaging scales
M = ioda_metadata(72)
# meta_get(M, 'SSH')['radius'] = 40         # km
# meta_get(M, 'SSH')['time_window'] = 18    # hours (half window)

# 2) convert: writes output/wcofs_<type>_2024040103.nc4
roms2ioda(OBS, HIS, "output/wcofs", "2024040103", M,
          profile_prov=[21, 22, 23, 24])    # optional, see below

# 3) read and check
S = ioda_read("output/wcofs_temp_2024040103.nc4")

# 4) plot
plot_ioda("output/wcofs_temp_2024040103.nc4", None, "figs/wcofs_")
plot_ioda_map("output/wcofs_sst_2024040103.nc4", GRD, "figs/", ms=0.3, provenance=11)
plot_ioda_map("output/wcofs_uv_codar_2024040103.nc4", GRD, "figs/")
```

### Output files

| File | Content |
|---|---|
| `*_adt_*.nc4` | SSH (type 1) as absolute dynamic topography |
| `*_sst_*.nc4` | temperature (type 6) at the top level (`Zgrid == N`) |
| `*_sss_*.nc4` | salinity (type 7) at the top level |
| `*_temp_*.nc4` | sub-surface in situ temperature |
| `*_ptemp_*.nc4` | same obs converted to potential temperature (S = 35, pr = 0) |
| `*_salt_*.nc4` | sub-surface salinity |
| `*_uv_codar_*.nc4` | HF radar u, v (types 4, 5) rotated to east/north, depth -2 m |

## Notes on behavior

- **`suffix`** sets the output file names AND the time reference
  (`dateTime` = seconds since `suffix`). It is a free choice. The time-averaging
  clamp assumes `suffix` = start of the DA window (see NOTES).
- **`HisName`** is only used for geometry (`h`, s-coordinate parameters,
  lon/lat/angle). `obs_k2z` uses zeta = 0, so one file per grid is enough.
- **Depth.** `z_grid` keeps the original fractional levels from the native file,
  and ROMS H(x) uses `z_grid` when it is positive. `depth` (meters) is computed
  by `obs_k2z` and is informational (see the half-cell NOTE).
- **ObsError** is written as a standard deviation (`sqrt` of the native variance).

## Python-only additions (off by default)

- `roms2ioda(..., profile_prov=None)`: list of profile-platform provenance codes
  (e.g. Argo, glider). With the default `None` the split is by level only, as in
  MATLAB, so profile points exactly at the top level go to SST/SSS. With a list,
  those provenances always go to temp/ptemp/salt.
- `plot_ioda_map.py`: map tool (not in MATLAB).
- `ioda_metadata.meta_get`, `ioda_metadata.meta_table`: replace the MATLAB idioms
  `M(strcmp({M.name},'SSH'))` and `struct2table(M)`.

## Conventions used in the port

- MATLAB structs are dicts, cell arrays are lists, and struct arrays are lists of dicts.
- `nc_read` reverses the NetCDF dimensions like MATLAB, so ROMS fields are
  `(i, j, k)` and MATLAB index `n` is Python index `n-1`.
- MATLAB `int32()` / `int64()` round to the nearest integer. `_mint()` reproduces that
  (numpy `astype` truncates).
- Loops over observations (`obs_k2z`) are vectorized with the same arithmetic.

## Not ported (yet)

`ioda_ijpos.m`, `ioda_ijkpos.m`, `ioda_superobs.m`, `ioda_add_filter.m`, and the
vertical block of `get_roms_grid.m` (`stretching`, `set_depth`; not used by `roms2ioda`).

## License

The ported code is derived from roms_matlab, Copyright (c) 2002-2026 The ROMS
Group, MIT license. See `LICENSE`.
