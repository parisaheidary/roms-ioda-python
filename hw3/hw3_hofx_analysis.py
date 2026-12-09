# ===================== HW3: H(x) analysis, one cell =====================
# Reads the *_hofx.nc4 files from the ROMS VERIFICATION run and makes,
# for each file and variable:
#   - statistics of innovation d = obs - H(x) (used obs only, ObsVetting=1)
#   - scatter obs vs H(x), histogram of d
#   - map of d (surface types) or d vs depth (profiles)
#   - time series of mean and RMS of d per survey
# Saves a CSV table and PNGs in FIG_DIR.
# =========================================================================
import glob, os
import numpy as np, pandas as pd, netCDF4 as nc
import matplotlib.pyplot as plt
import cartopy.crs as ccrs, cartopy.feature as cfeature

RUN_DIR = "/gpfs/f6/bil-cifim10/proj-shared/3DMDA/Parisa.Heidary/ROMS_ioda_test/HW3_test_run/ExpDA23/20240401"
GRD     = "/gpfs/f6/bil-cifim10/proj-shared/3DMDA/Parisa.Heidary/WCOFS/Inputs/Prm/grd_wcofs4_visc10_50-50-50.nc"
FIG_DIR = f"{RUN_DIR}/figs_hofx"
os.makedirs(FIG_DIR, exist_ok=True)

# ---------------- grid (map background) ----------------
with nc.Dataset(GRD) as d:
    lo, la = d['lon_rho'][:], d['lat_rho'][:]
    h, mk = d['h'][:], d['mask_rho'][:]
blon = np.concatenate((lo[0, :], lo[1:, -1], lo[-1, -2::-1], lo[-2::-1, 0]))
blat = np.concatenate((la[0, :], la[1:, -1], la[-1, -2::-1], la[-2::-1, 0]))
try:
    coast = cfeature.NaturalEarthFeature('physical', 'coastline', '10m')
    list(coast.geometries())[:1]; use_ne = True
except Exception:
    use_ne = False; print('Natural Earth not available: using grid mask as coastline')

def base_map(ax, ext):
    ax.set_extent(ext, crs=ccrs.PlateCarree())
    ax.contour(lo, la, np.where(mk > 0.5, h, np.nan), levels=[200], colors='gray',
               linewidths=0.7, transform=ccrs.PlateCarree(), zorder=2)
    ax.plot(blon, blat, color='m', lw=1.0, transform=ccrs.PlateCarree(), zorder=6)
    if use_ne:
        ax.add_feature(cfeature.NaturalEarthFeature('physical', 'land', '10m'),
                       facecolor='0.85', zorder=4)
        ax.add_feature(coast, edgecolor='k', facecolor='none', lw=0.5, zorder=5)
    else:
        ax.contour(lo, la, mk, levels=[0.5], colors='k', linewidths=0.5,
                   transform=ccrs.PlateCarree(), zorder=5)
    ax.set_aspect(1 / np.cos(np.deg2rad(0.5 * (ext[2] + ext[3]))))
    gl = ax.gridlines(draw_labels=True, lw=0.3, color='gray', alpha=0.5)
    gl.top_labels = gl.right_labels = False

# ---------------- read one hofx file ----------------
def read_hofx(f):
    with nc.Dataset(f) as d:
        g = d['MetaData']
        M = {k: np.asarray(g[k][:]) for k in g.variables if g[k].dimensions == ('Location',)}
        units = g['dateTime'].units
        V = {}
        for v in d['ObsValue'].variables:
            obs = np.ma.filled(d['ObsValue'][v][:].astype(float), np.nan)
            hx  = np.ma.filled(d['hofx'][v][:].astype(float), np.nan)
            # NOTE: ROMS writes ObsError in *_hofx.nc4 as INVERSE VARIANCE
            # (1/sigma^2), not std as in the input IODA file. Read the std
            # from the input file (same name without _hofx) if it is there.
            f_in = f.replace('_hofx.nc4', '.nc4')
            if os.path.exists(f_in):
                with nc.Dataset(f_in) as di:
                    err = np.ma.filled(di['ObsError'][v][:].astype(float), np.nan)
            else:
                e = np.ma.filled(d['ObsError'][v][:].astype(float), np.nan)
                err = 1.0 / np.sqrt(e)
            vet = (np.asarray(d['ObsVetting'][v][:]) if 'ObsVetting' in d.groups
                   else np.ones(obs.size, int))
            un  = d['ObsValue'][v].units if 'units' in d['ObsValue'][v].ncattrs() else ''
            V[v] = dict(obs=obs, hx=hx, err=err, vet=vet, units=un)
    return M, V, units

rows = []
for f in sorted(glob.glob(f"{RUN_DIR}/*_hofx.nc4")):
    name = os.path.basename(f).replace('_hofx.nc4', '')
    M, V, units = read_hofx(f)
    t_h = M['dateTime'] / 3600.0
    has_depth = 'depth' in M and 'uv_codar' not in name
    tavg = 'dateTimeAverageBegin' in M

    for v, D in V.items():
        ok = (D['vet'] == 1) & np.isfinite(D['obs']) & np.isfinite(D['hx']) & (np.abs(D['hx']) < 1e30)
        d = D['obs'] - D['hx']
        if ok.sum() == 0:
            print(f"SKIP {name} {v}: no usable obs (hofx all fill or ObsVetting not 1)")
            rows.append(dict(file=name, variable=v, units=D['units'], n_obs=D['obs'].size,
                             n_used=0, n_rejected=int((D['vet'] != 1).sum())))
            continue
        o, x, dd = D['obs'][ok], D['hx'][ok], d[ok]
        r = np.corrcoef(o, x)[0, 1] if ok.sum() > 2 else np.nan
        row = dict(file=name, variable=v, units=D['units'], n_obs=D['obs'].size,
                   n_used=int(ok.sum()), n_rejected=int((D['vet'] != 1).sum()),
                   bias_obs_minus_hx=np.mean(dd), rmse=np.sqrt(np.mean(dd**2)),
                   std_d=np.std(dd), corr=r, mean_obs_error=np.nanmean(D['err'][ok]),
                   time_averaged=tavg)
        if tavg:
            L = (M['dateTimeAverageEnd'] - M['dateTimeAverageBegin']) / 3600.0
            row['tavg_window_h_min_max'] = f"{L.min():.0f}-{L.max():.0f}"
        rows.append(row)

        # -------- figure: scatter | histogram | map or profile | time series --------
        fig = plt.figure(figsize=(16, 10))
        fig.suptitle(f"{name}: {v}   d = obs - H(x)   (N used = {ok.sum():,}, "
                     f"rejected = {row['n_rejected']:,})\n"
                     f"bias = {row['bias_obs_minus_hx']:.3f}, RMSE = {row['rmse']:.3f}, "
                     f"r = {r:.3f}, mean obs err = {row['mean_obs_error']:.3f} {D['units']}"
                     + ("   [time-averaged H(x)]" if tavg else ""), fontsize=11)

        ax = fig.add_subplot(2, 3, 1)
        lim = np.nanpercentile(np.r_[o, x], [0.5, 99.5])
        if o.size > 50000:
            hb = ax.hexbin(o, x, gridsize=150, bins='log', cmap='jet', extent=(*lim, *lim))
            fig.colorbar(hb, ax=ax, label='log10(count)')
        else:
            ax.plot(o, x, '.', ms=2, alpha=0.5)
        ax.plot(lim, lim, 'k--', lw=1)
        ax.set_xlim(lim); ax.set_ylim(lim)
        ax.set_xlabel(f'obs ({D["units"]})'); ax.set_ylabel(f'H(x) ({D["units"]})')
        ax.set_title('obs vs H(x)'); ax.grid(alpha=0.3)

        ax = fig.add_subplot(2, 3, 2)
        dl = np.nanpercentile(np.abs(dd), 99.5)
        ax.hist(dd, bins=100, range=(-dl, dl), color='tab:blue')
        ax.axvline(0, color='k', lw=1); ax.axvline(np.mean(dd), color='r', lw=1.5, label='bias')
        ax.set_xlabel(f'd = obs - H(x) ({D["units"]})'); ax.set_title('innovation histogram')
        ax.legend(); ax.grid(alpha=0.3)

        ax = fig.add_subplot(2, 3, 3)
        tt = t_h[ok]
        ts = pd.DataFrame({'t': tt, 'd': dd}).groupby('t')['d']
        ax.plot(ts.mean().index, ts.mean().values, 'r.-', ms=3, label='mean d')
        ax.plot(ts.apply(lambda s: np.sqrt(np.mean(s**2))).index,
                ts.apply(lambda s: np.sqrt(np.mean(s**2))).values, 'k.-', ms=3, label='RMS d')
        ax.axhline(0, color='gray', lw=0.8)
        ax.set_xlabel(f'hours since {units.replace("seconds since ", "")}')
        ax.set_title('innovation per survey'); ax.legend(); ax.grid(alpha=0.3)

        if has_depth:
            ax = fig.add_subplot(2, 3, (4, 5))
            ax.scatter(dd, M['depth'][ok], s=3, c=tt, cmap='jet')
            ax.axvline(0, color='k', lw=1)
            ax.set_xlabel(f'd = obs - H(x) ({D["units"]})'); ax.set_ylabel('depth (m)')
            ax.set_title('innovation vs depth (color = hours)'); ax.grid(alpha=0.3)
            ax = fig.add_subplot(2, 3, 6, projection=ccrs.PlateCarree())
            lon, lat = M['longitude'][ok], M['latitude'][ok]
            # mean d per profile location
            P = pd.DataFrame({'lon': lon, 'lat': lat, 'd': dd}).groupby(['lon', 'lat'], as_index=False).mean()
            ext = [lo.min(), lo.max(), la.min(), la.max()]
            base_map(ax, ext)
            sc = ax.scatter(P.lon, P.lat, c=P.d, s=20, cmap='RdBu_r', vmin=-dl, vmax=dl,
                            transform=ccrs.PlateCarree(), zorder=3, edgecolors='k', linewidths=0.2)
            fig.colorbar(sc, ax=ax, shrink=0.7, label='mean d per profile')
            ax.set_title('profile-mean innovation')
        else:
            ax = fig.add_subplot(2, 3, (4, 6), projection=ccrs.PlateCarree())
            lon, lat = M['longitude'][ok], M['latitude'][ok]
            pad = 0.5
            ext = [lon.min() - pad, lon.max() + pad, lat.min() - pad, lat.max() + pad]
            base_map(ax, ext)
            sc = ax.scatter(lon, lat, c=dd, s=(0.3 if dd.size > 1e6 else 3), cmap='RdBu_r',
                            vmin=-dl, vmax=dl, linewidths=0, transform=ccrs.PlateCarree(), zorder=3)
            fig.colorbar(sc, ax=ax, shrink=0.7, label=f'd ({D["units"]})')
            ax.set_title('innovation map (all surveys)')

        plt.tight_layout()
        fig.savefig(f"{FIG_DIR}/{name}_{v}_innovation.png", dpi=150, bbox_inches='tight')
        plt.show()

stats = pd.DataFrame(rows)
stats.to_csv(f"{FIG_DIR}/hofx_statistics.csv", index=False)
pd.set_option('display.width', 200, 'display.max_columns', 20)
print(stats.round(4).to_string(index=False))
print(f"\nSaved figures and table in {FIG_DIR}")
