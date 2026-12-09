# ============ HW3: compare H(x) with and without time averaging ============
# Run A: HW2 IODA files (HF radar time_window = 12 h half -> 24 h window)
# Run B: HW1 IODA files (no averaging)
# Same obs in both runs (only the time reference differs), so the obs are
# matched one to one. Makes:
#   1) stats table for all variables, both runs
#   2) HF radar: obs vs H(x) scatter, both runs
#   3) HF radar: time series at one location (obs, hourly H(x), averaged H(x))
#   4) HF radar: RMS of d per survey, both runs
#   5) HF radar: map of per-location RMSE change (avg - noavg)
# ===========================================================================
import os, glob
import numpy as np, pandas as pd, netCDF4 as nc
import matplotlib.pyplot as plt
import cartopy.crs as ccrs, cartopy.feature as cfeature

EXP   = "/gpfs/f6/bil-cifim10/proj-shared/3DMDA/Parisa.Heidary/ROMS_ioda_test/HW3_test_run/ExpDA23"
RUN_A = dict(label="24 h time-avg", dir=f"{EXP}/20240401",       suffix="2024032903")
RUN_B = dict(label="no averaging",  dir=f"{EXP}/20240401_noavg", suffix="2024040103")
GRD   = "/gpfs/f6/bil-cifim10/proj-shared/3DMDA/Parisa.Heidary/WCOFS/Inputs/Prm/grd_wcofs4_visc10_50-50-50.nc"
REF   = np.datetime64("2024-03-29T03:00:00")     # common time axis (window start)
FIG   = f"{EXP}/figs_compare"
os.makedirs(FIG, exist_ok=True)

def read(run, typ):
    """Read one _hofx file -> dict with t (hours since REF), lon, lat, and per-variable obs, hx, ok."""
    f = f"{run['dir']}/wcofs_{typ}_{run['suffix']}_hofx.nc4"
    with nc.Dataset(f) as d:
        g = d['MetaData']
        ref = np.datetime64(g['dateTime'].units.replace('seconds since ', '').replace('Z', ''))
        out = dict(t=(g['dateTime'][:].astype('int64') + (ref - REF).astype('timedelta64[s]').astype('int64')) / 3600.0,
                   lon=np.asarray(g['longitude'][:]), lat=np.asarray(g['latitude'][:]),
                   tavg=('dateTimeAverageBegin' in g.variables), V={})
        for v in d['ObsValue'].variables:
            obs = np.ma.filled(d['ObsValue'][v][:].astype(float), np.nan)
            hx  = np.ma.filled(d['hofx'][v][:].astype(float), np.nan)
            vet = np.ma.filled(d['ObsVetting'][v][:], 0)
            out['V'][v] = dict(obs=obs, hx=hx, ok=(vet == 1) & np.isfinite(obs) & (np.abs(hx) < 1e30))
    return out

def stats(o, x):
    d = o - x
    return dict(N=o.size, bias=np.mean(d), rmse=np.sqrt(np.mean(d**2)), corr=np.corrcoef(o, x)[0, 1])

# ---------------- 1) stats table, all variables ----------------
rows = []
for typ in ['adt', 'sst', 'temp', 'salt', 'uv_codar']:
    for run in (RUN_A, RUN_B):
        if not os.path.exists(f"{run['dir']}/wcofs_{typ}_{run['suffix']}_hofx.nc4"):
            continue
        R = read(run, typ)
        for v, D in R['V'].items():
            rows.append(dict(type=typ, variable=v, run=run['label'], time_avg=R['tavg'],
                             **stats(D['obs'][D['ok']], D['hx'][D['ok']])))
T = pd.DataFrame(rows)
T.to_csv(f"{FIG}/stats_avg_vs_noavg.csv", index=False)
print(T.round(4).to_string(index=False))

# ---------------- HF radar comparison ----------------
A, B = read(RUN_A, 'uv_codar'), read(RUN_B, 'uv_codar')
same = (np.allclose(A['lon'], B['lon']) and np.allclose(A['lat'], B['lat'])
        and np.allclose(A['t'], B['t']))
print("\nHF radar obs identical in both runs (lon, lat, time):", same)
vars_uv = list(A['V'])

# 2) scatter obs vs H(x)
fig, axs = plt.subplots(2, 2, figsize=(12, 11))
for i, v in enumerate(vars_uv):
    for j, (R, lab) in enumerate([(A, RUN_A['label']), (B, RUN_B['label'])]):
        D = R['V'][v]; o, x = D['obs'][D['ok']], D['hx'][D['ok']]; s = stats(o, x)
        ax = axs[i, j]
        L = np.nanpercentile(np.abs(np.r_[o, x]), 99.5) * 1.05
        hb = ax.hexbin(o, x, gridsize=120, bins='log', mincnt=1, cmap='jet', extent=(-L, L, -L, L))
        ax.plot([-L, L], [-L, L], 'k--', lw=1); ax.set_xlim(-L, L); ax.set_ylim(-L, L)
        ax.set_title(f"{v} | {lab}\nbias {s['bias']:.3f}  RMSE {s['rmse']:.3f}  r {s['corr']:.3f}", fontsize=10)
        ax.set_xlabel('obs (m/s)'); ax.set_ylabel('H(x) (m/s)'); ax.set_aspect('equal')
        fig.colorbar(hb, ax=ax, shrink=0.8, label='log10(count)')
plt.tight_layout(); fig.savefig(f"{FIG}/hfr_scatter_avg_vs_noavg.png", dpi=150); plt.show()

# 3) time series at the location with the most obs
key = pd.Series(list(zip(np.round(A['lon'], 4), np.round(A['lat'], 4))))
loc = key.value_counts().index[0]
sel = (key == loc).values
fig, axs = plt.subplots(2, 1, figsize=(13, 8), sharex=True)
for ax, v in zip(axs, vars_uv):
    i = np.where(sel & A['V'][v]['ok'] & B['V'][v]['ok'])[0]
    i = i[np.argsort(A['t'][i])]
    ax.plot(A['t'][i], A['V'][v]['obs'][i], 'k.-', ms=4, lw=0.8, label='obs (hourly)')
    ax.plot(B['t'][i], B['V'][v]['hx'][i], 'b-', lw=1.5, label=f"H(x) {RUN_B['label']}")
    ax.plot(A['t'][i], A['V'][v]['hx'][i], 'r-', lw=2, label=f"H(x) {RUN_A['label']}")
    ax.axhline(0, color='gray', lw=0.5); ax.set_ylabel(f'{v} (m/s)'); ax.grid(alpha=0.3)
    ax.legend(loc='upper right', fontsize=9)
axs[0].set_title(f"HF radar at lon {loc[0]:.3f}, lat {loc[1]:.3f}  ({sel.sum()} obs)")
axs[1].set_xlabel('hours since 2024-03-29 03Z')
plt.tight_layout(); fig.savefig(f"{FIG}/hfr_timeseries_one_location.png", dpi=150); plt.show()

# 4) RMS of d per survey
fig, axs = plt.subplots(1, 2, figsize=(14, 4.5))
for ax, v in zip(axs, vars_uv):
    for R, lab, c in [(A, RUN_A['label'], 'r'), (B, RUN_B['label'], 'b')]:
        D = R['V'][v]; ok = D['ok']
        s = pd.DataFrame({'t': R['t'][ok], 'd': (D['obs'] - D['hx'])[ok]}).groupby('t')['d']
        ax.plot(s.mean().index, np.sqrt((s.apply(lambda x: np.mean(x**2))).values), c + '.-', ms=3, label=lab)
    ax.set_title(f'{v}: RMS(obs - H(x)) per survey'); ax.set_xlabel('hours since 2024-03-29 03Z')
    ax.set_ylabel('m/s'); ax.grid(alpha=0.3); ax.legend()
plt.tight_layout(); fig.savefig(f"{FIG}/hfr_rms_per_survey.png", dpi=150); plt.show()

# 5) map: per-location RMSE (avg) - RMSE (noavg), speed misfit
with nc.Dataset(GRD) as d:
    lo, la, h, mk = d['lon_rho'][:], d['lat_rho'][:], d['h'][:], d['mask_rho'][:]
u, v = vars_uv
okall = A['V'][u]['ok'] & A['V'][v]['ok'] & B['V'][u]['ok'] & B['V'][v]['ok']
def vec_rmse(R):
    e2 = (R['V'][u]['obs'] - R['V'][u]['hx'])**2 + (R['V'][v]['obs'] - R['V'][v]['hx'])**2
    return pd.DataFrame({'lon': A['lon'][okall], 'lat': A['lat'][okall], 'e2': e2[okall]}) \
             .groupby(['lon', 'lat'])['e2'].mean().pipe(np.sqrt)
ra, rb = vec_rmse(A), vec_rmse(B)
M = pd.DataFrame({'a': ra, 'b': rb}).reset_index()
M['diff'] = M.a - M.b
pad = 0.5
ext = [M.lon.min() - pad, M.lon.max() + pad, M.lat.min() - pad, M.lat.max() + pad]
lim = np.nanpercentile(np.abs(M['diff']), 98)
fig = plt.figure(figsize=(8, 10))
ax = fig.add_subplot(projection=ccrs.PlateCarree())
ax.set_extent(ext, crs=ccrs.PlateCarree())
ax.contour(lo, la, np.where(mk > 0.5, h, np.nan), levels=[200], colors='gray', linewidths=0.7,
           transform=ccrs.PlateCarree())
try:                                      # check Natural Earth before drawing
    coast = cfeature.NaturalEarthFeature('physical', 'coastline', '10m')
    list(coast.geometries())[:1]; use_ne = True
except Exception:
    use_ne = False; print('Natural Earth not available: using grid mask as coastline')
if use_ne:
    ax.add_feature(cfeature.NaturalEarthFeature('physical', 'land', '10m'), facecolor='0.85', zorder=4)
    ax.add_feature(coast, edgecolor='k', facecolor='none', lw=0.5, zorder=5)
else:
    ax.contour(lo, la, mk, levels=[0.5], colors='k', linewidths=0.5, transform=ccrs.PlateCarree())
sc = ax.scatter(M.lon, M.lat, c=M['diff'], s=6, cmap='RdBu_r', vmin=-lim, vmax=lim,
                transform=ccrs.PlateCarree(), zorder=3)
ax.set_aspect(1 / np.cos(np.deg2rad(0.5 * (ext[2] + ext[3]))))
gl = ax.gridlines(draw_labels=True, lw=0.3, color='gray', alpha=0.5); gl.top_labels = gl.right_labels = False
fig.colorbar(sc, ax=ax, shrink=0.6, label='vector RMSE: avg - noavg (m/s)')
ax.set_title(f"HF radar vector RMSE change per location\nblue = averaging closer to hourly obs, red = farther\n"
             f"median: avg {M.a.median():.3f}, noavg {M.b.median():.3f} m/s", fontsize=10)
fig.savefig(f"{FIG}/hfr_rmse_change_map.png", dpi=150, bbox_inches='tight'); plt.show()

print(f"\nSaved in {FIG}")
