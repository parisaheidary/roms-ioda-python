"""
plot_ioda_map.py

PYTHON-ONLY tool (no MATLAB counterpart). 2D map of IODA observations
for WCOFS: lon/lat scatter colored by value, jet colormap, cartopy,
coastline and 200 m isobath, cos(latitude) aspect ratio.

S = plot_ioda_map(ncname, grdname, PNGprefix=None, clim=None, ms=2,
                  isobath=200)

On Input:

   ncname     IODA NetCDF-4 file (from roms2ioda.py)
   grdname    ROMS grid file (h, lon_rho, lat_rho, mask_rho), used for the
              map extent and the isobath contour
   PNGprefix  PNG file prefix (OPTIONAL; default no PNG)
   clim       (vmin, vmax) color limits (OPTIONAL; default data 1-99
              percentiles), or dict {ioda_vname: (vmin, vmax)}
   ms         marker size (points^2) for scatter
   isobath    isobath depth (m) contoured from grid h (default 200)

What is plotted:
   - Files WITHOUT depth (adt, sst, sss): every observation.
   - Files WITH depth (temp, ptemp, salt): one point per profile, the
     SHALLOWEST observation (max z_grid) of each (lon, lat, dateTime)
     profile, to check profile locations and near-surface values.
   - uv_codar: one quiver map (east/north velocity, colored by speed),
     time-mean per location by default.
   One figure per variable (nvars); one quiver figure for uv_codar.
   The WCOFS domain outline (grid perimeter) is drawn in magenta.

Coastline: cartopy Natural Earth 10m coastline (needs the shapefiles,
downloaded on first use or available in cartopy's data dir). If it is
not available (no internet on the node), the model coastline (grid
mask_rho = 0.5 contour) is drawn instead and a message is printed.
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import netCDF4
import cartopy.crs as ccrs
import cartopy.feature as cfeature

from ioda_read import ioda_read


def _read_grid(grdname):
    with netCDF4.Dataset(grdname, 'r') as nc:
        G = {k: np.asarray(nc[k][:]) for k in ('lon_rho', 'lat_rho', 'h')}
        G['mask_rho'] = (np.asarray(nc['mask_rho'][:]) if 'mask_rho' in nc.variables
                         else np.ones_like(G['h']))
    return G


def _surface_profiles(S):
    """Index of the shallowest obs (max z_grid) of each profile, where a
    profile is a unique (lon, lat, dateTime)."""
    zcol = S['z_grid'] if 'z_grid' in S else -np.asarray(S['depth'])
    df = pd.DataFrame({'lon': S['longitude'], 'lat': S['latitude'],
                       't': S['dateTime'], 'z': zcol})
    return df.groupby(['lon', 'lat', 't'])['z'].idxmax().values


def _domain_outline(G):
    """WCOFS domain boundary: perimeter of the rho grid."""
    lo, la = G['lon_rho'], G['lat_rho']
    blon = np.concatenate((lo[0, :], lo[1:, -1], lo[-1, -2::-1], lo[-2::-1, 0]))
    blat = np.concatenate((la[0, :], la[1:, -1], la[-1, -2::-1], la[-2::-1, 0]))
    return blon, blat


def plot_ioda_map(ncname, grdname, PNGprefix=None, clim=None, ms=2,
                  isobath=200, provenance=None, uv_mean=True, qstride=1,
                  qscale=None, qref=0.5):
    """
    Extra options:
      provenance  int or list: plot only these provenance codes
                  (e.g. 11 or 13 for one SST product). Default all.
      uv_mean     uv_codar: average u, v over time at each location
                  before plotting (default True).
      qstride     uv_codar: plot every qstride-th arrow (default 1).
      qscale      uv_codar: matplotlib quiver scale (default auto).
      qref        uv_codar: reference arrow length (m/s), default 0.5.
    """

    S = ioda_read(ncname)
    G = _read_grid(grdname)
    MyFile = ncname.split('/')[-1]
    is_uv = S['nvars'] == 2 and 'uv_codar' in MyFile

    is_profile = ('depth' in S) and not is_uv
    ind = _surface_profiles(S) if is_profile else np.arange(S['nlocs'])

    if provenance is not None:
        keep = np.isin(np.asarray(S['provenance'])[ind], np.atleast_1d(provenance))
        ind = ind[keep]

    lon = np.asarray(S['longitude'])[ind]
    lat = np.asarray(S['latitude'])[ind]

    # Map extent from grid, cos(lat) aspect ratio.
    lon0, lon1 = np.nanmin(G['lon_rho']) - 0.5, np.nanmax(G['lon_rho']) + 0.5
    lat0, lat1 = np.nanmin(G['lat_rho']) - 0.5, np.nanmax(G['lat_rho']) + 0.5
    blon, blat = _domain_outline(G)
    aspect = 1.0 / np.cos(np.deg2rad(0.5 * (lat0 + lat1)))

    # Coastline availability (checked once).
    use_ne = True
    try:
        coast = cfeature.NaturalEarthFeature('physical', 'coastline', '10m')
        list(coast.geometries())[:1]
    except Exception:
        use_ne = False
        print(' PLOT_IODA_MAP: Natural Earth coastline not available; '
              'using grid mask_rho as coastline.')

    t = np.asarray(S['dateTime'])
    tstr = (f"{S['DateIODA']} + [{t.min()/3600:.1f}, {t.max()/3600:.1f}] h")

    def _base_map():
        fig = plt.figure(figsize=(7, 10))
        ax = fig.add_subplot(projection=ccrs.PlateCarree())
        ax.set_extent([lon0, lon1, lat0, lat1], crs=ccrs.PlateCarree())
        hm = np.where(G['mask_rho'] > 0.5, G['h'], np.nan)
        ax.contour(G['lon_rho'], G['lat_rho'], hm, levels=[isobath],
                   colors='gray', linewidths=0.8,
                   transform=ccrs.PlateCarree(), zorder=2)
        ax.plot(blon, blat, color='m', lw=1.2, transform=ccrs.PlateCarree(),
                zorder=6)
        if use_ne:
            ax.add_feature(cfeature.NaturalEarthFeature(
                'physical', 'land', '10m'), facecolor='0.85', zorder=4)
            ax.add_feature(coast, edgecolor='k', facecolor='none',
                           linewidth=0.6, zorder=5)
        else:
            ax.contour(G['lon_rho'], G['lat_rho'], G['mask_rho'],
                       levels=[0.5], colors='k', linewidths=0.6,
                       transform=ccrs.PlateCarree(), zorder=5)
        ax.set_aspect(aspect)
        gl = ax.gridlines(draw_labels=True, linewidth=0.3, color='gray',
                          alpha=0.5)
        gl.top_labels = False
        gl.right_labels = False
        ax.plot([], [], color='gray', lw=0.8, label=f'{isobath} m isobath')
        ax.plot([], [], color='m', lw=1.2, label='WCOFS domain')
        ax.legend(loc='lower left', fontsize=8)
        return fig, ax

    ptag = '' if provenance is None else f' prov={provenance}'

    # ---------------- uv_codar: quiver ----------------
    if is_uv:
        u = np.asarray(S['ObsValue'][0])[ind]
        v = np.asarray(S['ObsValue'][1])[ind]
        lo, la = lon, lat
        if uv_mean:
            df = pd.DataFrame({'lon': lo, 'lat': la, 'u': u, 'v': v})
            m = df.groupby(['lon', 'lat'], as_index=False).mean()
            lo, la, u, v = (m['lon'].values, m['lat'].values,
                            m['u'].values, m['v'].values)
        sl = slice(None, None, qstride)
        lo, la, u, v = lo[sl], la[sl], u[sl], v[sl]
        spd = np.hypot(u, v)
        if clim is None:
            vmin, vmax = 0.0, np.nanpercentile(spd, 99)
        else:
            vmin, vmax = clim
        fig, ax = _base_map()
        q = ax.quiver(lo, la, u, v, spd, cmap='jet', clim=(vmin, vmax),
                      scale=qscale, width=0.002, transform=ccrs.PlateCarree(),
                      zorder=3)
        ax.quiverkey(q, 0.80, 0.03, qref, f'{qref} m/s', labelpos='E',
                     coordinates='axes')
        cb = fig.colorbar(q, ax=ax, shrink=0.6, pad=0.03)
        cb.set_label('speed (m s-1)')
        what = 'time-mean per location' if uv_mean else 'all obs'
        ax.set_title(f"{MyFile}\nHF radar u,v (east/north): {lo.size} arrows "
                     f"({what}, stride {qstride}){ptag}\n{tstr}", fontsize=9)
        if PNGprefix:
            tag = MyFile.replace('.nc4', '')
            fig.savefig(f"{PNGprefix}{tag}_quiver_map.png", dpi=300,
                        bbox_inches='tight')
        S['map_index'] = ind
        return S

    figs = []
    for n in range(S['nvars']):
        Vname = S['ncvname'][n]
        val = np.asarray(S['ObsValue'][n])[ind]

        if clim is None:
            vmin, vmax = np.nanpercentile(val, [1, 99])
        elif isinstance(clim, dict):
            vmin, vmax = clim.get(Vname, np.nanpercentile(val, [1, 99]))
        else:
            vmin, vmax = clim

        fig, ax = _base_map()
        sc = ax.scatter(lon, lat, c=val, s=ms, cmap='jet', vmin=vmin,
                        vmax=vmax, linewidths=0, transform=ccrs.PlateCarree(),
                        zorder=3)

        cb = fig.colorbar(sc, ax=ax, shrink=0.6, pad=0.03)
        cb.set_label(f"{Vname} ({S['units'][n]})")

        what = 'shallowest obs per profile' if is_profile else 'all obs'
        ax.set_title(f"{MyFile}\n{Vname}: {ind.size} pts ({what}){ptag}\n{tstr}",
                     fontsize=9)

        if PNGprefix:
            tag = MyFile.replace('.nc4', '')
            ptxt = '' if provenance is None else '_prov' + '-'.join(
                str(p) for p in np.atleast_1d(provenance))
            fig.savefig(f"{PNGprefix}{tag}_{Vname}{ptxt}_map.png", dpi=300,
                        bbox_inches='tight')
        figs.append(fig)

    S['map_index'] = ind
    return S
