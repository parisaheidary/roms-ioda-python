"""
roms_utils.py

Python ports of the roms_matlab helper functions needed by roms2ioda
(roms_matlab commit 8e34555, 2026-11-18). 1:1 ports, NOTE comments mark
things to check against the MATLAB originals.

    nc_read        netcdf/nc_read.m        (native-interface path only)
    nc_getatt      netcdf/nc_getatt.m      (simplified, see NOTE)
    datenum        MATLAB built-in datenum (Python helper)
    obs_read       4dvar/obs_read.m
    depths         utility/depths.m
    obs_k2z        4dvar/obs_k2z.m
    get_roms_grid  grid/get_roms_grid.m    (only branches used by roms2ioda)
    sw_pres        seawater/sw_pres.m
    sw_ptmp        seawater/sw_ptmp.m
    sw_adtg        seawater/sw_adtg.m

ARRAY ORDER CONVENTION (important):
    MATLAB native NetCDF reads arrays with the dimensions REVERSED relative
    to ncdump (e.g. h(eta_rho, xi_rho) in the file is h(xi_rho, eta_rho) in
    MATLAB). To keep all indexing 1:1 with the MATLAB code, nc_read() here
    also reverses the dimensions (f.T). So 2D/3D ROMS fields are (i, j[, k])
    exactly as in MATLAB. MATLAB 1-based index n is Python index n-1.
"""

import datetime
import numpy as np
import netCDF4


# ===========================================================================
# MATLAB built-in helpers
# ===========================================================================

def datenum(s, fmt=None):
    """MATLAB datenum: days since year 0 (datenum('0000-01-00') = 0).
    Accepts a datetime, or a string parsed with fmt (Python strptime
    format) or, if fmt is None, 'YYYY-MM-DD hh:mm:ss' / 'YYYY-MM-DD'."""
    if isinstance(s, datetime.datetime):
        d = s
    elif fmt is not None:
        d = datetime.datetime.strptime(s.strip(), fmt)
    else:
        s = s.strip()
        for f in ('%Y-%m-%d %H:%M:%S', '%Y-%m-%d %H:%M', '%Y-%m-%d'):
            try:
                d = datetime.datetime.strptime(s, f)
                break
            except ValueError:
                continue
        else:
            raise ValueError(f'datenum: cannot parse {s!r}')
    frac = (d - datetime.datetime(d.year, d.month, d.day)).total_seconds()
    return d.toordinal() + 366 + frac / 86400.0


def datestr(dn, fmt='%Y-%m-%dT%H:%M:%SZ'):
    """MATLAB datestr for a datenum (default 'yyyy-mm-ddTHH:MM:SSZ').
    NOTE: MATLAB datestr rounds to the nearest second for this format;
          same here."""
    dn = float(dn)
    days = int(np.floor(dn))
    secs = int(round((dn - days) * 86400.0))
    d = datetime.datetime.fromordinal(days - 366) + \
        datetime.timedelta(seconds=secs)
    return d.strftime(fmt)


def _mif(x):
    """Truth value of MATLAB 'if (x)' for an array: true only if x is
    non-empty and ALL elements are nonzero."""
    x = np.asarray(x)
    return x.size > 0 and bool(np.all(x))


# ===========================================================================
# nc_read  (netcdf/nc_read.m, nc_read_matlab path)
# ===========================================================================

def nc_read(ncfile, Vname, Tindex=None, ReplaceValue=0, PreserveType=False):
    """
    NC_READ:  Read requested NetCDF variable

    f = nc_read(ncfile, Vname, Tindex, ReplaceValue, PreserveType)

    Tindex        Optional time record (1-based, as MATLAB). Only used if
                  the variable has the unlimited dimension or 'time' in a
                  dimension name.
    ReplaceValue  Value for _FillValue/missing_value points (default 0).
    PreserveType  If False, convert numeric data to double.

    Returns the array with dimensions REVERSED (MATLAB order).

    NOTE: the land_points() step for ROMS files with only water points
          (xy_rho / xyz_rho dimensions) is not ported.
    NOTE: MATLAB matches fill values with abs(f-spval) < 4*eps(spval);
          same tolerance used here.
    """
    with netCDF4.Dataset(ncfile, 'r') as nc:
        if Vname not in nc.variables:
            raise KeyError(f'NC_READ: cannot find NetCDF variable: {Vname}')
        var = nc.variables[Vname]
        var.set_auto_maskandscale(False)
        attrs = var.ncattrs()

        spval = None
        for a in ('_FillValue', '_fillvalue', 'missing_value'):
            if a in attrs:
                spval = var.getncattr(a)
        scale = var.getncattr('scale_factor') if 'scale_factor' in attrs else None
        offset = var.getncattr('add_offset') if 'add_offset' in attrs else None

        # Time record selection.
        if Tindex is not None and var.ndim > 0:
            idx = []
            for dname in var.dimensions:
                dim = nc.dimensions[dname]
                if dim.isunlimited() or ('time' in dname.lower()):
                    idx.append(int(Tindex) - 1)          # 1-based -> 0-based
                else:
                    idx.append(slice(None))
            f = var[tuple(idx)]
        else:
            f = var[...]

    f = np.asarray(f)

    if f.dtype.kind in ('S', 'U', 'O'):                  # char/string data
        if f.dtype.kind == 'S':
            f = netCDF4.chartostring(f) if f.ndim > 0 else f.tobytes().decode()
        return f

    ind = None
    if spval is not None:
        spval = np.asarray(spval).ravel()[0]
        ind = np.abs(f.astype(np.float64) - spval) < \
            4 * np.spacing(np.abs(np.float64(spval)))

    if offset is not None or scale is not None:
        if not PreserveType:
            f = f.astype(np.float64)
        if scale is not None:
            f = f * scale
        if offset is not None:
            f = f + offset

    if not PreserveType:
        f = f.astype(np.float64)

    if ind is not None and np.any(ind):
        f = np.array(f, copy=True)
        f[ind] = ReplaceValue

    if f.ndim > 1:
        f = f.T                                          # MATLAB dim order
    if f.ndim == 0:
        f = f[()]
    return f


# ===========================================================================
# nc_getatt  (netcdf/nc_getatt.m)
# ===========================================================================

def nc_getatt(ncfile, Aname, Vname=None):
    """
    NC_GETATT: get a variable attribute, or a global attribute if Vname
    is not given.

    NOTE: simplified port. The MATLAB function supports several NetCDF
          interfaces (native/java/mexnc) and URL files; here only the
          local-file case, returning the attribute value as stored.
          Returns [] (None) if not found, like the MATLAB version.
    """
    with netCDF4.Dataset(ncfile, 'r') as nc:
        obj = nc if Vname is None else nc.variables[Vname]
        if Aname in obj.ncattrs():
            v = obj.getncattr(Aname)
            if isinstance(v, bytes):
                v = v.decode()
            return v
    return None


def _nc_varnames(ncfile):
    with netCDF4.Dataset(ncfile, 'r') as nc:
        return list(nc.variables.keys())


def _nc_varattnames(ncfile, Vname):
    with netCDF4.Dataset(ncfile, 'r') as nc:
        return list(nc.variables[Vname].ncattrs())


def _nc_globattnames(ncfile):
    with netCDF4.Dataset(ncfile, 'r') as nc:
        return list(nc.ncattrs())


# ===========================================================================
# obs_read  (4dvar/obs_read.m)
# ===========================================================================

def obs_read(ncfile):
    """
    OBS_READ:  Reads ROMS legacy 4D-Var observation NetCDF file

    S = obs_read(ncfile)   (dict; MATLAB struct)

    Fields: ncfile, Nsurvey, Nstate, Ndatum, spherical, reference_time
    (MATLAB datenum), reference_date, time_units, Nobs, survey_time,
    variance, type, provenance, label, time, lon, lat, depth, Xgrid,
    Ygrid, Zgrid, error, value, hofx, hofx_initial, hofx_final, and the
    optional flag/global attributes (see MATLAB header).

    NOTE: MATLAB transposes vectors to row vectors; numpy 1-D arrays have
          no row/column distinction, so that step is a no-op here.
    """

    # Initialize output structure.
    S = {}

    # Inquire input observations NetCDF file.
    vnames = _nc_varnames(ncfile)
    gatts  = _nc_globattnames(ncfile)

    S['ncfile'] = ncfile
    S['Nsurvey'] = 0
    S['Nstate'] = 0
    S['Ndatum'] = 0

    got = dict(provenance=0, label=0)

    # Check it reference date ('days since YYYY-MM-DD hh:mm:ss') exist and
    # get its datenum. Check first variable 'obs_time' and then
    # 'survey_time' if the reference date in the 'units' attribute is not
    # available. Also set reference date in the 'ISO 8601' format.

    TimeAtt = nc_getatt(ncfile, 'units', 'obs_time')
    if 'T' in TimeAtt:
        TimeAtt = TimeAtt.replace('T', ' ')
    if 'Z' in TimeAtt:
        TimeAtt = TimeAtt.replace('Z', ' ')
    S['time_units'] = TimeAtt

    ind = TimeAtt.find('since')
    if ind < 0:
        TimeAtt = nc_getatt(ncfile, 'units', 'survey_time')
        ind = TimeAtt.find('since')

    if ind >= 0:
        # MATLAB: TimeAtt(ind+6:ind+24) -> 19 chars 'YYYY-MM-DD hh:mm:ss'
        epoch = datenum(TimeAtt[ind + 6:ind + 25])
        S['reference_time'] = epoch
        S['reference_date'] = datestr(epoch, '%Y-%m-%dT%H:%M:%SZ')
    else:
        S['reference_time'] = []
        S['reference_date'] = []

    # Read variables.
    for name in vnames:
        if name == 'spherical':
            S['spherical'] = nc_read(ncfile, 'spherical')
        elif name == 'Nobs':
            S['Nobs'] = nc_read(ncfile, 'Nobs')
        elif name == 'survey_time':
            S['survey_time'] = nc_read(ncfile, 'survey_time')
            S['Nsurvey'] = np.size(S['survey_time'])
        elif name == 'obs_variance':
            S['variance'] = nc_read(ncfile, 'obs_variance')
            S['Nstate'] = np.size(S['variance'])
        elif name == 'obs_type':
            S['type'] = nc_read(ncfile, 'obs_type')
        elif name == 'obs_provenance':
            S['provenance'] = nc_read(ncfile, 'obs_provenance')
            got['provenance'] = 1
        elif name == 'obs_label':
            S['label'] = nc_read(ncfile, 'obs_label')
            got['label'] = 1
        elif name == 'obs_time':
            S['time'] = nc_read(ncfile, 'obs_time')
        elif name == 'obs_lon':
            S['lon'] = nc_read(ncfile, 'obs_lon')
        elif name == 'obs_lat':
            S['lat'] = nc_read(ncfile, 'obs_lat')
        elif name == 'obs_depth':
            S['depth'] = nc_read(ncfile, 'obs_depth')
        elif name == 'obs_Xgrid':
            S['Xgrid'] = nc_read(ncfile, 'obs_Xgrid')
        elif name == 'obs_Ygrid':
            S['Ygrid'] = nc_read(ncfile, 'obs_Ygrid')
        elif name == 'obs_Zgrid':
            S['Zgrid'] = nc_read(ncfile, 'obs_Zgrid')
        elif name == 'obs_error':
            S['error'] = nc_read(ncfile, 'obs_error')
        elif name == 'obs_value':
            S['value'] = nc_read(ncfile, 'obs_value')
            S['Ndatum'] = np.size(S['value'])
        elif name == 'NLmodel_value':
            S['hofx'] = nc_read(ncfile, 'NLmodel_value')
            # NOTE: MATLAB transposes unconditionally here; nc_read already
            #       returns MATLAB order, so transpose again to match.
            S['hofx'] = np.transpose(S['hofx'])
        elif name == 'NLmodel_initial':
            S['hofx_initial'] = nc_read(ncfile, 'NLmodel_initial')
        elif name == 'NLmodel_final':
            S['hofx_final'] = nc_read(ncfile, 'NLmodel_final')

    # Read in 'flag_values' and 'flag_meanings' attributes for 'obs_type'.
    # NOTE: MATLAB uses 'if (strcmp({...Attributes.Name},'flag_values'))'
    #       WITHOUT any(). MATLAB 'if' on a logical array is true only if
    #       ALL elements are true, i.e. only when flag_values is the
    #       variable's ONLY attribute. Reproduced with _mif(). In practice
    #       these attributes are almost never read.

    if 'obs_type' in vnames:
        anames = _nc_varattnames(ncfile, 'obs_type')
        if _mif([a == 'flag_values' for a in anames]):
            Avalue = nc_getatt(ncfile, 'flag_values', 'obs_type')
            if not _isempty(Avalue):
                S['state_flag_values'] = Avalue
        if _mif([a == 'flag_meanings' for a in anames]):
            Avalue = nc_getatt(ncfile, 'flag_meanings', 'obs_type')
            if not _isempty(Avalue):
                S['state_flag_meanings'] = Avalue

    # Read in 'flag_values' and 'flag_meanings' attributes for
    # 'obs_provenace'.  (same NOTE as above)

    if got['provenance']:
        anames = _nc_varattnames(ncfile, 'obs_provenance')
        if _mif([a == 'flag_values' for a in anames]):
            Avalue = nc_getatt(ncfile, 'flag_values', 'obs_provenance')
            if not _isempty(Avalue):
                S['origin_flag_values'] = Avalue
        if _mif([a == 'flag_meanings' for a in anames]):
            Avalue = nc_getatt(ncfile, 'flag_meanings', 'obs_provenance')
            if not _isempty(Avalue):
                S['origin_flag_meanings'] = Avalue

    # Global attributes.

    if 'title' in gatts:
        Avalue = nc_getatt(ncfile, 'title')
        if not _isempty(Avalue):
            S['title'] = Avalue

    if 'grd_file' in gatts:
        Avalue = nc_getatt(ncfile, 'grd_file')
        if not _isempty(Avalue):
            S['grd_file'] = Avalue

    # NOTE: MATLAB checks for 'grd_Lm_Mm_N' but reads 'grid_Lm_Mm_N'.
    if 'grd_Lm_Mm_N' in gatts:
        Avalue = nc_getatt(ncfile, 'grid_Lm_Mm_N')
        if not _isempty(Avalue):
            S['grid_Lm_Mm_N'] = np.asarray(Avalue).astype(np.int32)

    if 'str_date' in gatts:
        Avalue = nc_getatt(ncfile, 'str_date')
        if not _isempty(Avalue):
            S['str_date'] = Avalue

    if 'end_date' in gatts:
        Avalue = nc_getatt(ncfile, 'end_date')
        if not _isempty(Avalue):
            S['end_date'] = Avalue

    if 'state_variables' in gatts:
        Avalue = nc_getatt(ncfile, 'state_variables')
        if not _isempty(Avalue):
            S['global_variables'] = Avalue

    # NOTE: no any() here in MATLAB (same issue as flag attributes).
    if _mif([a == 'obs_provenance' for a in gatts]):
        Avalue = nc_getatt(ncfile, 'obs_provenance')
        if not _isempty(Avalue):
            S['global_provenance'] = Avalue

    if 'obs_sources' in gatts:
        Avalue = nc_getatt(ncfile, 'obs_sources')
        if not _isempty(Avalue):
            S['global_sources'] = Avalue

    return S


# ===========================================================================
# depths  (utility/depths.m)
# ===========================================================================

def depths(fname, gname, igrid=1, idims=0, tindex=0):
    """
    DEPTHS:  Compute the ROMS depths associated with a 3D variable

    z = depths(fname, gname, igrid, idims, tindex)

    If tindex is 0 (default), zeta = 0 (unperturbed depths).
    igrid: 1=rho, 2=psi, 3=u, 4=v, 5=w points.
    idims: 0 => (i,j,k) MATLAB/Fortran order, 1 => (j,i,k).
    Returns z (meters, negative), MATLAB order (i, j, k).
    """

    # Initialize vertical tranformation and stretching function to
    # original formulation values.

    Vtransform = 1
    Vstretching = 1
    got_hc = False

    # Read in S-coordinate parameters.

    for name in _nc_varnames(fname):
        if name == 'Vtransform':
            Vtransform = nc_read(fname, 'Vtransform')
        elif name == 'Vstretching':
            Vstretching = nc_read(fname, 'Vstretching')
        elif name == 'hc':
            got_hc = True
        elif name == 'sc_r':
            name_r = 'sc_r'
        elif name == 's_rho':
            name_r = 's_rho'
        elif name == 'sc_w':
            name_w = 'sc_w'
        elif name == 's_w':
            name_w = 's_w'

    sc_r = np.atleast_1d(nc_read(fname, name_r))
    Cs_r = np.atleast_1d(nc_read(fname, 'Cs_r'))
    sc_w = np.atleast_1d(nc_read(fname, name_w))
    Cs_w = np.atleast_1d(nc_read(fname, 'Cs_w'))

    N = len(sc_r)
    Np = N + 1

    if len(sc_w) == N:
        sc_w = np.concatenate(([-1.0], sc_w))
        Cs_w = np.concatenate(([-1.0], Cs_w))

    # Get bottom topography.

    h = nc_read(gname, 'h')
    Lp, Mp = h.shape
    L = Lp - 1
    M = Mp - 1

    if igrid == 1:
        if idims: h = h.T
    elif igrid == 2:
        hp = 0.25 * (h[0:L, 0:M] + h[1:Lp, 0:M] + h[0:L, 1:Mp] + h[1:Lp, 1:Mp])
        if idims: hp = hp.T
    elif igrid == 3:
        hu = 0.5 * (h[0:L, 0:Mp] + h[1:Lp, 0:Mp])
        if idims: hu = hu.T
    elif igrid == 4:
        hv = 0.5 * (h[0:Lp, 0:M] + h[0:Lp, 1:Mp])
        if idims: hv = hv.T
    elif igrid == 5:
        if idims: h = h.T

    # Set critical depth parameter.

    if got_hc:
        hc = nc_read(fname, 'hc')
    else:
        hc = np.min(h)

    # Get free-surface

    if tindex == 0:
        zeta = np.zeros((Lp, Mp))
    else:
        zeta = nc_read(fname, 'zeta', tindex)

    if igrid == 1:
        if idims: zeta = zeta.T
    elif igrid == 2:
        zetap = 0.25 * (zeta[0:L, 0:M] + zeta[1:Lp, 0:M] +
                        zeta[0:L, 1:Mp] + zeta[1:Lp, 1:Mp])
        if idims: zetap = zetap.T
    elif igrid == 3:
        zetau = 0.5 * (zeta[0:L, 0:Mp] + zeta[1:Lp, 0:Mp])
        if idims: zetau = zetau.T
    elif igrid == 4:
        zetav = 0.5 * (zeta[0:Lp, 0:M] + zeta[0:Lp, 1:Mp])
        if idims: zetav = zetav.T
    elif igrid == 5:
        if idims: zeta = zeta.T

    # Compute depths.  (MATLAB k=1:N -> Python k=0..N-1)

    if igrid == 1:   hh, zz, nk, sc, Cs = h,  zeta,  N,  sc_r, Cs_r
    elif igrid == 2: hh, zz, nk, sc, Cs = hp, zetap, N,  sc_r, Cs_r
    elif igrid == 3: hh, zz, nk, sc, Cs = hu, zetau, N,  sc_r, Cs_r
    elif igrid == 4: hh, zz, nk, sc, Cs = hv, zetav, N,  sc_r, Cs_r
    elif igrid == 5: hh, zz, nk, sc, Cs = h,  zeta,  Np, sc_w, Cs_w

    z = np.zeros(hh.shape + (nk,))

    if Vtransform == 1:
        if igrid == 5:
            z[:, :, 0] = -h
            for k in range(1, Np):
                z0 = (sc[k] - Cs[k]) * hc + Cs[k] * hh
                z[:, :, k] = z0 + zz * (1.0 + z0 / hh)
        else:
            for k in range(nk):
                z0 = (sc[k] - Cs[k]) * hc + Cs[k] * hh
                z[:, :, k] = z0 + zz * (1.0 + z0 / hh)
    elif Vtransform == 2:
        for k in range(nk):
            z0 = (hc * sc[k] + Cs[k] * hh) / (hc + hh)
            z[:, :, k] = zz + (zz + hh) * z0

    return z


# ===========================================================================
# obs_k2z  (4dvar/obs_k2z.m)
# ===========================================================================

def obs_k2z(ObsData, Hname):
    """
    OBS_K2Z:  Computes observation depths from fractional vertical
              coordinate. It uses ROMS algorithm.

    Obs = obs_k2z(ObsData, Hname)

    ObsData   ROMS observation file name (string) or observation dict
    Hname     ROMS history NetCDF file name (string)

    Output Obs['depth'] (meters) computed from Obs['Zgrid'].

    NOTE (bug kept): MATLAB calls obs_read(Obs) instead of
          obs_read(ObsData) when ObsData is a file name (errors). Here
          the same: passing a string raises NameError-like failure.
    NOTE (bug kept): depths(Hname,Hname,5) is called WITHOUT tindex, so
          zeta = 0 is used. The zeta in Hname is NOT used.
    NOTE (check): k1 = fix(Z-0.5), r2 = Z-k1 treats Z as a W-level index,
          but ROMS H(x) (roms_hofx.F) uses Z as a RHO-level index
          (k1 = INT(Z)). The resulting depth is ~half a cell shallow for
          interior points, and r1 < 0 (extrapolation) for 1 < Z < 1.5.
    NOTE (typo kept): in the 'j2 > Jm' branch MATLAB sets i2=i1 (should
          be j2=j1). Never triggered because j1 < Ymax = Jm-1.
    NOTE: MATLAB loops over observations; this port is vectorized with
          identical arithmetic. MATLAB 'Zobs' is not preallocated: points
          outside the grid keep 0, and if the LAST observations are
          outside the grid the MATLAB array is shorter than Ndatum. That
          truncation is reproduced at the end.
    """

    # Read in observation structure.

    if not isinstance(ObsData, dict):
        Obs = obs_read(Obs)          # noqa: F821  (MATLAB bug kept)
    else:
        Obs = ObsData

    # Set ROMS application depth at W-points.

    Zw = depths(Hname, Hname, 5)

    Im, Jm, Km = Zw.shape

    Xmin = 0
    Xmax = Im - 1
    Ymin = 0
    Ymax = Jm - 1

    # Interpolate vertical fractional coordinates to depths.

    Ndatum = int(Obs['Ndatum'])
    Xg = np.asarray(Obs['Xgrid'], dtype=np.float64)
    Yg = np.asarray(Obs['Ygrid'], dtype=np.float64)
    Zg = np.asarray(Obs['Zgrid'], dtype=np.float64)

    Zobs = np.zeros(Ndatum)
    assigned = np.zeros(Ndatum, dtype=bool)

    inb = ((Xmin <= Xg) & (Xg < Xmax)) & ((Ymin <= Yg) & (Yg < Ymax))
    ii = np.nonzero(inb)[0]
    assigned[ii] = True

    X = Xg[ii]; Y = Yg[ii]; ObsDepth = Zg[ii]

    i1 = np.trunc(X).astype(int)                         # fix()
    j1 = np.trunc(Y).astype(int)
    i2 = i1 + 1
    j2 = j1 + 1
    i2 = np.where(i2 > Im, i1, i2)                       # eastern boundary
    i2 = np.where(j2 > Jm, i1, i2)                       # (typo kept)
    p2 = (i2 - i1) * (X - i1)
    q2 = (j2 - j1) * (Y - j1)
    p1 = 1 - p2
    q1 = 1 - q2
    w11 = p1 * q1
    w21 = p2 * q1
    w22 = p2 * q2
    w12 = p1 * q2

    zres = np.zeros(ii.size)

    pos = ObsDepth > 0
    surf = pos & (np.abs(ObsDepth) < 1)                  # surface obs
    interp = pos & ~surf                                 # fractional level
    meters = ~pos                                        # already meters

    zres[surf] = 0.0
    zres[meters] = ObsDepth[meters]

    if np.any(interp):
        Z = ObsDepth[interp]
        k1 = np.maximum(0, np.trunc(Z - 0.5).astype(int))  # W-point
        k2 = np.minimum(k1 + 1, Km)
        r2 = (k2 - k1) * (Z - k1)
        r1 = 1 - r2

        a1, a2, b1, b2 = i1[interp], i2[interp], j1[interp], j2[interp]
        Hmat1 = w11[interp] * r1
        Hmat2 = w21[interp] * r1
        Hmat3 = w22[interp] * r1
        Hmat4 = w12[interp] * r1
        Hmat5 = w11[interp] * r2
        Hmat6 = w21[interp] * r2
        Hmat7 = w22[interp] * r2
        Hmat8 = w12[interp] * r2

        # MATLAB Zw(i+1, j+1, k+1) (1-based) -> Python Zw[i, j, k]
        val = (Hmat1 * Zw[a1, b1, k1] + Hmat2 * Zw[a2, b1, k1] +
               Hmat3 * Zw[a2, b2, k1] + Hmat4 * Zw[a1, b2, k1] +
               Hmat5 * Zw[a1, b1, k2] + Hmat6 * Zw[a2, b1, k2] +
               Hmat7 * Zw[a2, b2, k2] + Hmat8 * Zw[a1, b2, k2])
        val = np.where((r1 + r2) > 0, val, np.nan)
        zres[interp] = val

    Zobs[ii] = zres

    # MATLAB growth semantics: length = last assigned index.
    if np.any(assigned):
        last = np.nonzero(assigned)[0][-1] + 1
        if last < Ndatum:
            print(f' OBS_K2Z NOTE: last {Ndatum - last} observations outside '
                  f'grid; MATLAB Zobs would be shorter than Ndatum.')
        Zobs = Zobs[:last]
    else:
        Zobs = np.zeros(0)

    Obs['depth'] = Zobs

    return Obs


# ===========================================================================
# get_roms_grid  (grid/get_roms_grid.m)  -- partial port
# ===========================================================================

def get_roms_grid(Ginp, Sinp=None, Tindex=None):
    """
    GET_ROMS_GRID:  Builds ROMS grid structure (dict).

    PARTIAL PORT. Only the path used by roms2ioda is ported:
        G = get_roms_grid(HisName, HisName)
    i.e. Ginp and Sinp are NetCDF file names. roms2ioda only uses
    G['Lm'], G['Mm'], G['N'], G['lon_rho'], G['lat_rho'], G['angle'].

    NOT PORTED (NOTE):
      - Ginp as struct, Sinp as struct (parameters) or numeric record.
      - coarse_factor / refine_factor attributes (nested grids).
      - Cartesian (non-spherical) x_/y_ boundary and perimeter fields.
      - The vertical block (stretching() and set_depth() for z_r, z_p,
        z_u, z_v, z_w, Hz). In MATLAB it runs when the file has 'zeta'
        (e.g. a history/restart file), always with zeta = 0 here because
        TimeRecord is empty. Its outputs are not used by roms2ioda; the
        parameter checks that precede it ARE ported.
    """

    if not isinstance(Ginp, str):
        raise NotImplementedError('get_roms_grid: only file-name Ginp ported')
    if Sinp is not None and not isinstance(Sinp, str):
        raise NotImplementedError('get_roms_grid: only file-name Sinp ported')

    process = dict(horizontal=False, parameters=False, zeta=False,
                   vertical=False)
    TimeRecord = None
    Gout = {}

    Gout['grid_name'] = Ginp
    vnames = _nc_varnames(Ginp)
    anames = _nc_globattnames(Ginp)
    is3d = 's_rho' in vnames

    if Sinp is not None:
        process['zeta'] = True
        Gout['his_name'] = Sinp
        snames = _nc_varnames(Sinp)
        is3d = 's_rho' in snames

    if Tindex is not None:
        TimeRecord = Tindex

    Gout['TimeRecord'] = TimeRecord
    Gout['Lm'] = None
    Gout['Mm'] = None
    Gout['N'] = None
    Gout['coarse_factor'] = 0
    Gout['refine_factor'] = 0
    Gout['coarse_factor'] = None
    # NOTE: MATLAB sets coarse_factor=0, refine_factor=0, then
    #       coarse_factor=[] again (probably meant refine_factor=[]).

    if is3d:
        for f in ('Vtransform', 'Vstretching', 'theta_s', 'theta_b',
                  'Tcline', 'hc', 's_rho', 'Cs_r', 's_w', 'Cs_w'):
            Gout[f] = None

    spherical = nc_read(Ginp, 'spherical')
    if isinstance(spherical, str):
        spherical = 1 if spherical in ('T', 't') else 0
    Gout['spherical'] = spherical
    Gout['uniform'] = False
    Gout['curvilinear'] = False
    Gout['vector_rotation'] = False

    varhor = ['x_rho', 'y_rho', 'x_psi', 'y_psi', 'x_u', 'y_u', 'x_v', 'y_v']
    if spherical:
        varhor += ['lon_rho', 'lat_rho', 'lon_psi', 'lat_psi',
                   'lon_u', 'lat_u', 'lon_v', 'lat_v',
                   'lon_perimeter', 'lat_perimeter']
        for g in ('rho', 'u', 'v'):
            for side in ('west', 'east', 'south', 'north'):
                varhor += [f'lon_{g}_{side}', f'lat_{g}_{side}']
    else:
        varhor += ['x_perimeter', 'y_perimeter']
        for g in ('rho', 'u', 'v'):
            for side in ('west', 'east', 'south', 'north'):
                varhor += [f'x_{g}_{side}', f'y_{g}_{side}']
    varhor += ['mask_rho', 'mask_psi', 'mask_u', 'mask_v',
               'angle', 'pm', 'pn', 'dndx', 'dmde', 'h', 'f']

    varver = ['Vtransform', 'Vstretching', 'theta_s', 'theta_b', 'Tcline',
              'hc', 's_rho', 'Cs_r', 's_w', 'Cs_w', 'Hz', 'z_rho', 'z_u',
              'z_v']

    varlist = varhor + varver if is3d else varhor

    process['horizontal'] = True
    got = {f: False for f in varlist}
    got['N'] = False
    got['zeta'] = False
    got['lon_coast'] = 'lon_coast' in vnames
    got['lat_coast'] = 'lat_coast' in vnames
    got['wtype_grid'] = 'wtype_grid' in vnames

    zeta_file = None
    for field in vnames:
        if field in got:
            got[field] = True
        if field in ('Vtransform', 'Vstretching', 'theta_s', 'theta_b',
                     'Tcline', 'hc', 'Cs_r', 'Cs_w'):
            Gout[field] = nc_read(Ginp, field)
        elif field in ('s_rho', 'sc_r'):
            Gout[field] = np.atleast_1d(nc_read(Ginp, field))
            Gout['N'] = len(Gout[field])
            got['N'] = True
        elif field in ('s_w', 'sc_w'):
            Gout[field] = nc_read(Ginp, field)
        elif field == 'zeta':
            if is3d:
                process['vertical'] = True
            got['zeta'] = True
            zeta_file = Ginp

    if process['vertical']:
        if not got.get('Vtransform', False):
            Gout['Vtransform'] = 1
            got['Vtransform'] = True
        if not got.get('Vstretching', False):
            Gout['Vtransform'] = 1
            # NOTE: MATLAB sets Vtransform=1 here; should be Vstretching=1.
            got['Vstretching'] = True

    if process['zeta']:
        for f in ('N', 'Vtransform', 'Vstretching', 'theta_s', 'theta_b',
                  'Tcline', 'hc', 's_rho', 'Cs_r', 's_w', 'Cs_w', 'zeta'):
            got[f] = False
        for field in _nc_varnames(Sinp):
            if field in ('Vtransform', 'Vstretching', 'theta_s', 'theta_b',
                         'Tcline', 'hc', 'Cs_r', 'Cs_w'):
                Gout[field] = nc_read(Sinp, field)
                got[field] = True
            elif field in ('s_rho', 'sc_r'):
                Gout[field] = np.atleast_1d(nc_read(Sinp, field))
                got[field] = True
                Gout['N'] = len(Gout[field])
                got['N'] = True
            elif field in ('s_w', 'sc_w'):
                Gout[field] = nc_read(Sinp, field)
                got[field] = True
            elif field == 'zeta':
                got[field] = True
                zeta_file = Sinp
                process['vertical'] = True
        if not got['Vtransform']:
            Gout['Vtransform'] = 1
            got['Vtransform'] = True
        if not got['Vstretching']:
            Gout['Vstretching'] = 1
            got['Vstretching'] = True

    if process['horizontal']:
        for field in varhor:
            if got.get(field, False):
                Gout[field] = nc_read(Ginp, field)
            else:
                Gout[field] = None

        if got['h']:
            Lr, Mr = Gout['h'].shape
            L = Lr - 1; Lm = L - 1
            M = Mr - 1; Mm = M - 1
            Gout['Lm'] = Lm       # horizontal (Lm,Mm) as in ROMS input script
            Gout['Mm'] = Mm
            if not got['mask_rho']:
                Gout['mask_rho'] = np.ones((Lr, Mr)); got['mask_rho'] = True
            if not got['mask_psi']:
                Gout['mask_psi'] = np.ones((L, M)); got['mask_psi'] = True
            if not got['mask_u']:
                Gout['mask_u'] = np.ones((L, Mr)); got['mask_u'] = True
            if not got['mask_v']:
                Gout['mask_v'] = np.ones((Lr, M)); got['mask_v'] = True
            if not got['angle']:
                Gout['angle'] = np.zeros((Lr, Mr)); got['angle'] = True

        if spherical:
            for g in ('rho', 'u', 'v'):
                for c in ('lon', 'lat'):
                    if got[f'{c}_{g}']:
                        a = Gout[f'{c}_{g}']
                        Gout[f'{c}_{g}_west']  = a[0, :]
                        Gout[f'{c}_{g}_east']  = a[-1, :]
                        Gout[f'{c}_{g}_south'] = a[:, 0]
                        Gout[f'{c}_{g}_north'] = a[:, -1]
            # NOTE: lon/lat_perimeter (from psi points) not ported.

        if got['pm'] and got['pn']:
            npm = np.unique(Gout['pm']).size
            npn = np.unique(Gout['pn']).size
            if npm == 1 and npn == 1:
                Gout['uniform'] = True
            if npm > 1 or npn > 1:
                Gout['curvilinear'] = True

        if got['angle']:
            ua = np.unique(Gout['angle'])
            # MATLAB: if (length(unique(a)) > 1 || unique(a) > 0)
            if ua.size > 1 or _mif(ua > 0):
                Gout['vector_rotation'] = True

        if got['lon_coast']:
            Gout['lon_coast'] = nc_read(Ginp, 'lon_coast')
            Gout['lat_coast'] = nc_read(Ginp, 'lat_coast')
        if got['wtype_grid']:
            Gout['wtype_grid'] = nc_read(Ginp, 'wtype_grid')

    if process['vertical'] and is3d:
        for f in ('Vtransform', 'Vstretching', 'theta_s', 'theta_b', 'hc',
                  'N'):
            if (not got.get(f, False)) or _isempty(Gout.get(f)):
                raise ValueError(f" GET_ROMS_GRID: unassigned field '{f}'"
                                 f" in structure: Gout")
        if Gout.get('h') is None:
            print(' ')
            print('   GET_ROMS_GRID - input file does not have grid data:')
            print('            Ginp:  ' + Ginp)
        else:
            if TimeRecord is None:
                Gout['TimeRecord'] = 'Computing unperturbed depths, zeta=0'
            # NOTE: stretching()/set_depth() (z_r, z_p, z_u, z_v, z_w, Hz)
            #       not ported; not used by roms2ioda.
            # NOTE: MATLAB checks '~(got.s_rho || got.Cs_w)' for the rho
            #       stretching; probably meant got.Cs_r.

    return Gout


# ===========================================================================
# Seawater: sw_pres, sw_ptmp, sw_adtg  (CSIRO SEAWATER library)
# ===========================================================================

def _expand_like(P, ref, name):
    """MATLAB scalar/row/column/matrix expansion used in sw_*.m."""
    P = np.asarray(P, dtype=np.float64)
    ref = np.asarray(ref, dtype=np.float64)
    if P.size == 1:
        return np.full(ref.shape, P.ravel()[0])
    if P.shape == ref.shape:
        return P
    try:
        return np.broadcast_to(P, ref.shape).copy()
    except ValueError:
        raise ValueError(f'check_stp: {name} has wrong dimensions')


def sw_pres(DEPTH, LAT):
    """SW_PRES: pressure (db) from depth (m) and latitude (deg)."""
    DEPTH = np.asarray(DEPTH, dtype=np.float64)
    try:
        LAT = _expand_like(LAT, DEPTH, 'LAT')
    except ValueError:
        raise ValueError('sw_pres.m:  Inputs arguments have wrong dimensions')
    DEG2RAD = np.pi / 180
    X = np.sin(np.abs(LAT) * DEG2RAD)
    C1 = 5.92E-3 + X ** 2 * 5.25E-3
    pres = ((1 - C1) - np.sqrt(((1 - C1) ** 2) - (8.84E-6 * DEPTH))) / 4.42E-6
    return pres


def sw_adtg(S, T, P):
    """SW_ADTG: adiabatic temperature gradient (K/dbar)."""
    S = np.asarray(S, dtype=np.float64)
    T = np.asarray(T, dtype=np.float64)
    if S.shape != T.shape:
        raise ValueError('check_stp: S & T must have same dimensions')
    P = _expand_like(P, S, 'P')

    T68 = 1.00024 * T

    a0 = 3.5803E-5
    a1 = +8.5258E-6
    a2 = -6.836E-8
    a3 = 6.6228E-10
    b0 = +1.8932E-6
    b1 = -4.2393E-8
    c0 = +1.8741E-8
    c1 = -6.7795E-10
    c2 = +8.733E-12
    c3 = -5.4481E-14
    d0 = -1.1351E-10
    d1 = 2.7759E-12
    e0 = -4.6206E-13
    e1 = +1.8676E-14
    e2 = -2.1687E-16

    ADTG = (a0 + (a1 + (a2 + a3 * T68) * T68) * T68
            + (b0 + b1 * T68) * (S - 35)
            + ((c0 + (c1 + (c2 + c3 * T68) * T68) * T68)
               + (d0 + d1 * T68) * (S - 35)) * P
            + (e0 + (e1 + e2 * T68) * T68) * P * P)
    return ADTG


def sw_ptmp(S, T, P, PR):
    """SW_PTMP: potential temperature (ITS-90) referenced to PR."""
    S = np.asarray(S, dtype=np.float64)
    T = np.asarray(T, dtype=np.float64)
    if S.shape != T.shape:
        raise ValueError('check_stp: S & T must have same dimensions')
    P = _expand_like(P, S, 'P')
    PR = _expand_like(PR, S, 'PR')

    del_P = PR - P
    del_th = del_P * sw_adtg(S, T, P)
    th = T * 1.00024 + 0.5 * del_th
    q = del_th

    del_th = del_P * sw_adtg(S, th / 1.00024, P + 0.5 * del_P)
    th = th + (1 - 1 / np.sqrt(2)) * (del_th - q)
    q = (2 - np.sqrt(2)) * del_th + (-2 + 3 / np.sqrt(2)) * q

    del_th = del_P * sw_adtg(S, th / 1.00024, P + 0.5 * del_P)
    th = th + (1 + 1 / np.sqrt(2)) * (del_th - q)
    q = (2 + np.sqrt(2)) * del_th + (-2 - 3 / np.sqrt(2)) * q

    del_th = del_P * sw_adtg(S, th / 1.00024, P + del_P)
    PT = (th + (del_th - 2 * q) / 6) / 1.00024
    return PT


# ---------------------------------------------------------------------------

def _isempty(x):
    if x is None:
        return True
    if isinstance(x, str):
        return len(x) == 0
    return np.size(x) == 0
