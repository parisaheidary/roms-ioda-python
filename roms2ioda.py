"""
roms2ioda.py

Python port of roms_matlab/ioda/roms2ioda.m
(roms_matlab commit 8e34555, 2026-11-18). 1:1 port, NOTE comments mark
things to check against the MATLAB original.

ROMS2IODA:  Converts ROMS observation NetCDF to IODA NetCDF4 files

roms2ioda(ObsData, HisName, prefix, suffix, M)

This function converts a ROMS 4D-Var observation NetCDF file into several
IODA NetCDF files. One file per observation type is usually the way that
the JEDI/UFO observation operator requires. Output files are of the form:

                       prefix_obstype_suffix.nc4

For example:           wc13_sst_20040103.nc4

On Input:

   ObsData     ROMS standard 4D-Var observation NetCDF filename (string)
            or ROMS observation data structure (dict, from obs_read)

   HisName     ROMS application history NetCDF filename (string)
               (only geometry is used: h, s-coordinate, lon/lat/angle;
                zeta is NOT used, see roms_utils.obs_k2z)

   prefix      Output file prefix associated with application (string)
               (may include a directory path)

   suffix      Output file suffix associated with date and time, use
                 YYYYMMDD or YYYYMMDDhh (numeric or string).
                 The output dateTime is 'seconds since' the suffix time.

   M           IODA metadata (list of dicts) from ioda_metadata.py

Output files (only those with data):
   prefix_adt_suffix.nc4       SSH (type 1), as ADT
   prefix_sst_suffix.nc4       type 6 at Zgrid == N
   prefix_sss_suffix.nc4       type 7 at Zgrid == N
   prefix_temp_suffix.nc4      type 6 at Zgrid != N (in situ)
   prefix_ptemp_suffix.nc4     same obs, converted to potential temp.
   prefix_salt_suffix.nc4      type 7 at Zgrid != N
   prefix_uv_codar_suffix.nc4  types 4 and 5, rotated to east/north

USAGE:

   from ioda_metadata import ioda_metadata, meta_get
   M = ioda_metadata(72)
   roms2ioda(ObsFile, HisName, 'output/wcofs', '2024032903', M)

Dependencies: create_ioda_obs.py, ioda_metadata.py, roms_utils.py

MATLAB -> Python conventions used here:
   - MATLAB int32()/int64() ROUND to nearest (half away from zero);
     numpy astype() truncates. _mint() reproduces MATLAB rounding.
   - Index arrays (find) are 0-based in Python. Values that MATLAB WRITES
     to the file as indices (surveyIndex) are kept 1-based, as MATLAB.
"""

import numpy as np
import netCDF4
from scipy.interpolate import LinearNDInterpolator, NearestNDInterpolator

from create_ioda_obs import create_ioda_obs
from ioda_metadata import meta_get
from roms_utils import (obs_read, obs_k2z, get_roms_grid, nc_getatt,
                        sw_pres, sw_ptmp, datenum, _mif, _isempty)


# ---------------------------------------------------------------------------
# MATLAB-idiom helpers
# ---------------------------------------------------------------------------

def _mint(x, dtype):
    """MATLAB int32()/int64(): round half away from zero."""
    x = np.asarray(x, dtype=np.float64)
    return (np.sign(x) * np.floor(np.abs(x) + 0.5)).astype(dtype)


def _new_obs():
    """MATLAB struct(...) initialization in extract_observations."""
    keys = ['ncfile', 'source', 'roms_grid', 'nlocs', 'nobs', 'nsurvey',
            'nvars', 'average_window', 'units', 'ncvname', 'variable_names',
            'TimeIODA', 'DateIODA', 'dateTime', 'surveyTime', 'surveyIndex',
            'date_time', 'depth', 'latitude', 'longitude', 'provenance',
            'stateID', 'sequenceNumber', 'areaAvgRadius', 'timeAvgBegin',
            'timeAvgEnd', 'x_grid', 'y_grid', 'z_grid', 'ObsError',
            'ObsValue', 'PreQC']
    return {k: [] for k in keys}


# ---------------------------------------------------------------------------
# Main function
# ---------------------------------------------------------------------------

def roms2ioda(ObsData, HisName, prefix, suffix, M, profile_prov=None):
    """
    profile_prov  (PYTHON-ONLY OPTION, not in MATLAB; default None)
        List of provenance codes of PROFILE platforms (e.g. Argo, gliders),
        such as [21, 22, 23, 24].

        Why: MATLAB roms2ioda.m splits surface vs sub-surface by vertical
        level only: type 6/7 with Zgrid == N go to SST/SSS, the rest to
        temp/salt. Profile points that sit exactly at the top level
        (Zgrid == N, e.g. Argo values shallower than the top rho point)
        then end up in the SST/SSS files together with satellite data.
        (WCOFS 20240401 t03z: 10 Argo T -> SST, 9 Argo S -> SSS.)

        None  -> MATLAB behavior (1:1).
        list  -> obs whose provenance is in profile_prov never go to
                 SST/SSS; they go to temp/ptemp/salt even at Zgrid == N.
    """

    # Initialize area-averaged and time-averaged parameters from Metdata
    # structure, M.  (MATLAB [] -> None; _isempty(None) is True)

    SSHareaAvg  = meta_get(M, 'SSH')['radius']
    SSHtimeAvg  = meta_get(M, 'SSH')['time_window']

    SSTareaAvg  = meta_get(M, 'SST')['radius']
    SSTtimeAvg  = meta_get(M, 'SST')['time_window']

    SSSareaAvg  = meta_get(M, 'SSS')['radius']
    SSStimeAvg  = meta_get(M, 'SSS')['time_window']

    UVareaAvg   = meta_get(M, 'uv_CODAR')['radius']
    UVtimeAvg   = meta_get(M, 'uv_CODAR')['time_window']

    SALTareaAvg = meta_get(M, 'salt')['radius']
    SALTtimeAvg = meta_get(M, 'salt')['time_window']

    TEMPareaAvg = meta_get(M, 'temp')['radius']
    TEMPtimeAvg = meta_get(M, 'temp')['time_window']

    # Read native ROMS observation file and load to S structure.

    if isinstance(ObsData, str):
        S = obs_read(ObsData)
    else:
        S = ObsData

    # NetCDF information (MATLAB: I = ncinfo(S.ncfile)): attribute names
    # of 'obs_provenance', used below for flag attributes.
    with netCDF4.Dataset(S['ncfile'], 'r') as nc:
        prov_atts = (list(nc.variables['obs_provenance'].ncattrs())
                     if 'obs_provenance' in nc.variables else [])

    # Get ROMS grid structure.

    G = get_roms_grid(HisName, HisName)

    # Build IODA date and time numeric (YYYYMMDDhh) global attribute
    # 'date_time'.

    if not isinstance(suffix, str):
        suffix = str(int(suffix))                     # num2str

    if len(suffix) == 8:
        DateTimeIODA = float(suffix + '00')           # str2num -> double
    else:
        DateTimeIODA = float(suffix)

    # Check if the 'reference_time' field in observation structure is
    # available and not empty.

    if 'reference_time' not in S:
        raise ValueError("ROMS2IODA: cannot find 'reference_time' in "
                         "observation structure. Get update 'obs_read.m' "
                         "function")

    # NOTE: MATLAB tests isempty(isfield(S,'reference_time')), which is
    #       never true (isfield returns a logical scalar). The intended
    #       check is isempty(S.reference_time). Kept as a no-op.

    # Make sure that observation depths are in negative meters.

    S['Zgrid'] = np.array(S['depth'], copy=True)
    S = obs_k2z(S, HisName)

    # Estimate data assimilation cycle time-window.

    cyc = [m['cycle_length'] for m in M if not _isempty(m['cycle_length'])]
    if len(cyc) > 0:                                  # ~isempty([M.cycle_length])
        days_window = np.unique(cyc) / 24
        if days_window.size == 1:
            days_window = float(days_window[0])
    else:
        days_window = np.floor((np.max(S['time']) - np.min(S['time'])) + 0.5)

    # ----------------------------------------------------------------------
    # Inquire observation structure about type meassurent types.
    # ----------------------------------------------------------------------

    types = np.unique(S['type'])

    got_ssh  = np.any(types == 1)
    got_uvel = np.any(types == 4)
    got_vvel = np.any(types == 5)
    got_temp = np.any(types == 6)
    got_salt = np.any(types == 7)

    # Python-only: profile-platform mask (see profile_prov docstring).
    if profile_prov is None:
        is_prof = np.zeros(np.shape(S['type']), dtype=bool)
    else:
        is_prof = np.isin(np.asarray(S['provenance']), profile_prov)
    surf = (S['Zgrid'] == G['N']) & ~is_prof       # MATLAB: Zgrid == N
    subs = ~surf                                    # MATLAB: Zgrid ~= N

    issh  = np.nonzero(S['type'] == 1)[0]
    iuvel = np.nonzero(S['type'] == 4)[0]
    ivvel = np.nonzero(S['type'] == 5)[0]
    itemp = np.nonzero(S['type'] == 6)[0]
    isalt = np.nonzero(S['type'] == 7)[0]

    # Repeated altimetry observations: set provenance negative for
    # repeated (lat, lon) locations; first occurrence stays positive.
    # NOTE: MATLAB unique(complex(lat,lon)) sorts complex numbers by
    #       abs/angle and numpy by real/imag; only the SET of
    #       first-occurrence indices (IA) is used, which is the same.

    S['provenance'] = np.asarray(S['provenance'], dtype=np.float64).copy()

    norepeat = True
    if (issh.size > 0) and norepeat:
        key = np.asarray(S['lat'])[issh] + 1j * np.asarray(S['lon'])[issh]
        _, IA = np.unique(key, return_index=True)
        if IA.size > 0:
            sshProv = -np.abs(S['provenance'][issh])  # Set negative
            sshProv[IA] = -sshProv[IA]                # Turn positive unique
            S['provenance'][issh] = sshProv           # overwrite

        if (not _isempty(SSHareaAvg)) or (not _isempty(SSHtimeAvg)):
            issh = np.nonzero((S['type'] == 1) & (S['provenance'] > 0))[0]
    else:
        if (not _isempty(SSHareaAvg)) or (not _isempty(SSHtimeAvg)):
            issh = np.nonzero((S['type'] == 1) & (S['provenance'] > 0))[0]

    # Get provenance indices for each state variable.

    P = dict(ssh=[], uvel=[], vvel=[], temp=[], salt=[])
    if issh.size > 0:
        P['ssh'] = np.unique(S['provenance'][issh])
    if iuvel.size > 0:
        P['uvel'] = np.unique(S['provenance'][iuvel])
    if ivvel.size > 0:
        P['vvel'] = np.unique(S['provenance'][ivvel])
    if itemp.size > 0:
        P['temp'] = np.unique(S['provenance'][itemp])
    if isalt.size > 0:
        P['salt'] = np.unique(S['provenance'][isalt])

    # If available, get 'flag_values' and 'flag_meanings' attributes for
    # 'obs_provenance' variable.

    got_flagAtt = False
    if 'flag_values' in prov_atts:
        flag_values = nc_getatt(S['ncfile'], 'flag_values', 'obs_provenance')
        flag_meanings = nc_getatt(S['ncfile'], 'flag_meanings',
                                  'obs_provenance')
        P['flag_values'] = np.atleast_1d(flag_values)
        P['flag_meanings'] = flag_meanings.split()
        got_flagAtt = True

    # NOTE: the flag lookups below index flag_values/flag_meanings WITH
    #       provenance values (MATLAB P.flag_values(P.ssh)), i.e. they
    #       assume provenance codes are 1..n. Python uses code-1.
    def _flag_pick(codes):
        idx = np.asarray(codes, dtype=int) - 1
        fv = _mint(P['flag_values'][idx], np.int32)
        fm = ' '.join(P['flag_meanings'][i] for i in idx)
        return fv, fm

    def _flag_pick_mask(mask):
        mask = np.asarray(mask, dtype=bool)
        fv = _mint(P['flag_values'][mask], np.int32)
        fm = ' '.join(m for m, k in zip(P['flag_meanings'], mask) if k)
        return fv, fm

    def _time_avg(Obs, timeAvg):
        # NOTE (ask Hernan): the clamp below assumes dateTime runs from 0
        #       to the cycle length, i.e. suffix = START of the DA window.
        #       If suffix is the cycle END (e.g. WCOFS 2024040103 for the
        #       window 0329 03z - 0401 03z), dateTime is negative and all
        #       Tstr/Tend clamp to 0. Should the clamp use the window
        #       start instead of assuming 0? (only matters with
        #       time_window set in M)
        delta  = timeAvg * 3600                       # to secods
        window = days_window * 86400
        Tstr = np.minimum(np.maximum(0, Obs['dateTime'] - delta), window)
        Tend = np.minimum(np.maximum(0, Obs['dateTime'] + delta), window)
        Obs['timeAvgBegin'] = Tstr
        Obs['timeAvgEnd']   = Tend
        Obs['average_window'] = timeAvg

    # ----------------------------------------------------------------------
    # Process sea surface height observations. IODA wants absolute
    # dynamic topography (ADT).
    # ----------------------------------------------------------------------

    if got_ssh:
        if issh.size > 0:
            has_depth = False
            Obs = extract_observations(S, issh, DateTimeIODA, has_depth)
            Obs['ncfile']         = prefix + '_adt_' + suffix + '.nc4'
            Obs['roms_grid']      = [G['Lm'], G['Mm'], G['N']]
            Obs['nvars']          = 1
            Obs['units']          = ['meter']
            Obs['ncvname']        = [meta_get(M, 'SSH')['ioda_vname']]
            Obs['stateID']        = 1
            Obs['areaAvgRadius']  = []
            # NOTE: MATLAB does NOT set Obs.areaAvgRadius = SSHareaAvg here
            #       (it does for SST/SSS/UV); only inside the if below.
            Obs['timeAvgWindow']  = SSHtimeAvg
            Obs['variables_name'] = [meta_get(M, 'SSH')['standard_name']]
            Obs['datetime_ref']   = DateTimeIODA
            if got_flagAtt:
                Obs['flag_values'], Obs['flag_meanings'] = _flag_pick(P['ssh'])
            if not _isempty(SSHareaAvg):
                Obs['areaAvgRadius'] = SSHareaAvg * 1000     # to meters
            if not _isempty(SSHtimeAvg):
                _time_avg(Obs, SSHtimeAvg)
            create_ioda_obs(Obs)
            write_observations(Obs)

    # ----------------------------------------------------------------------
    # Process sea surface temperature.
    # ----------------------------------------------------------------------

    if got_temp:
        isst = np.nonzero((S['type'] == 6) & surf)[0]
        if isst.size > 0:
            has_depth = False
            Obs = extract_observations(S, isst, DateTimeIODA, has_depth)
            Obs['ncfile']         = prefix + '_sst_' + suffix + '.nc4'
            Obs['roms_grid']      = [G['Lm'], G['Mm'], G['N']]
            Obs['nvars']          = 1
            Obs['units']          = ['C']
            Obs['ncvname']        = [meta_get(M, 'SST')['ioda_vname']]
            Obs['stateID']        = 6
            Obs['areaAvgRadius']  = SSTareaAvg if SSTareaAvg is not None else []
            Obs['timeAvgWindow']  = SSTtimeAvg
            Obs['variables_name'] = [meta_get(M, 'SST')['standard_name']]
            Obs['datetime_ref']   = DateTimeIODA
            if got_flagAtt:
                sst_ind = ['SST' in m.upper() for m in P['flag_meanings']]
                if any(sst_ind):
                    Obs['flag_values'], Obs['flag_meanings'] = \
                        _flag_pick_mask(sst_ind)
                else:
                    Obs['flag_values'], Obs['flag_meanings'] = \
                        _flag_pick(P['temp'])
            if not _isempty(SSTareaAvg):
                Obs['areaAvgRadius'] = SSTareaAvg * 1000     # to meters
            if not _isempty(SSTtimeAvg):
                _time_avg(Obs, SSTtimeAvg)
            create_ioda_obs(Obs)
            write_observations(Obs)

    # ----------------------------------------------------------------------
    # Process satellite sea surface salinity, like SMAP satellite data.
    # ----------------------------------------------------------------------

    if got_salt:
        isss = np.nonzero((S['type'] == 7) & surf)[0]
        if isss.size > 0:
            has_depth = False
            Obs = extract_observations(S, isss, DateTimeIODA, has_depth)
            Obs['ncfile']         = prefix + '_sss_' + suffix + '.nc4'
            Obs['roms_grid']      = [G['Lm'], G['Mm'], G['N']]
            Obs['nvars']          = 1
            Obs['units']          = ['dimensionless']
            Obs['ncvname']        = [meta_get(M, 'SSS')['ioda_vname']]
            Obs['stateID']        = 7
            Obs['areaAvgRadius']  = SSSareaAvg if SSSareaAvg is not None else []
            Obs['timeAvgWindow']  = SSStimeAvg
            Obs['variables_name'] = [meta_get(M, 'SSS')['standard_name']]
            Obs['datetime_ref']   = DateTimeIODA
            if got_flagAtt:
                sst_ind = ['SSS' in m.upper() for m in P['flag_meanings']]
                # NOTE (bug kept): MATLAB sets sst_ind but tests
                #       any(sss_ind) -> undefined variable error.
                if any(sss_ind):                       # noqa: F821
                    Obs['flag_values'], Obs['flag_meanings'] = \
                        _flag_pick_mask(sss_ind)       # noqa: F821
                else:
                    Obs['flag_values'], Obs['flag_meanings'] = \
                        _flag_pick(P['salt'])
            if not _isempty(SSSareaAvg):
                Obs['areaAvgRadius'] = SSSareaAvg * 1000     # to meters
            if not _isempty(SSStimeAvg):
                _time_avg(Obs, SSStimeAvg)
            create_ioda_obs(Obs)
            write_observations(Obs)

    # ----------------------------------------------------------------------
    # Process sub-surface insitu temperature.
    # ----------------------------------------------------------------------

    if got_temp:
        ktemp = np.nonzero((S['type'] == 6) & subs)[0]
        if ktemp.size > 0:
            has_depth = True
            Obs = extract_observations(S, ktemp, DateTimeIODA, has_depth)
            Obs['ncfile']         = prefix + '_temp_' + suffix + '.nc4'
            Obs['roms_grid']      = [G['Lm'], G['Mm'], G['N']]
            Obs['nvars']          = 1
            Obs['units']          = ['C']
            Obs['stateID']        = 6
            Obs['ncvname']        = [meta_get(M, 'temp')['ioda_vname']]
            Obs['variables_name'] = [meta_get(M, 'temp')['standard_name']]
            Obs['datetime_ref']   = DateTimeIODA
            if got_flagAtt:
                sst_ind = np.array(['SST' in P['flag_meanings'][int(c) - 1].upper()
                                    for c in P['temp']], dtype=bool)
                if np.any(sst_ind):                  # remove SST provenance
                    P['temp'] = np.asarray(P['temp'])[~sst_ind]
                Obs['flag_values'], Obs['flag_meanings'] = \
                    _flag_pick(P['temp'])
            if not _isempty(TEMPareaAvg):
                Obs['areaAvgRadius'] = TEMPareaAvg * 1000    # to meters
            if not _isempty(TEMPtimeAvg):
                _time_avg(Obs, TEMPtimeAvg)
            create_ioda_obs(Obs)
            write_observations(Obs)

    # ----------------------------------------------------------------------
    # Process sub-surface potential temperature. It is assumed that all
    # the observations in the input NetCDF are insitu temperature. Below,
    # they are converted to potential temperature.
    # ----------------------------------------------------------------------

    if got_temp:
        ktemp = np.nonzero((S['type'] == 6) & subs)[0]
        if ktemp.size > 0:
            has_depth = True
            Obs = extract_observations(S, ktemp, DateTimeIODA, has_depth)

            p = sw_pres(np.abs(Obs['depth']), Obs['latitude'])  # decibars
            s = np.ones(np.shape(Obs['ObsValue'])) * 35.0
            pr = np.zeros(np.shape(Obs['ObsValue']))
            ptemp = sw_ptmp(s, Obs['ObsValue'], p, pr)
            Obs['ObsValue'] = ptemp
            # NOTE: fixed salinity 35 and depth from obs_k2z (see its
            #       half-cell NOTE) are used for the conversion.

            Obs['ncfile']         = prefix + '_ptemp_' + suffix + '.nc4'
            Obs['roms_grid']      = [G['Lm'], G['Mm'], G['N']]
            Obs['nvars']          = 1
            Obs['units']          = ['C']
            Obs['ncvname']        = [meta_get(M, 'ptemp')['ioda_vname']]
            Obs['stateID']        = 6
            Obs['variables_name'] = [meta_get(M, 'ptemp')['standard_name']]
            Obs['datetime_ref']   = DateTimeIODA
            if got_flagAtt:
                sst_ind = np.array(['SST' in P['flag_meanings'][int(c) - 1].upper()
                                    for c in P['temp']], dtype=bool)
                if np.any(sst_ind):                  # remove SST provenance
                    P['temp'] = np.asarray(P['temp'])[~sst_ind]
                Obs['flag_values'], Obs['flag_meanings'] = \
                    _flag_pick(P['temp'])
            # NOTE: no area/time averaging for ptemp in MATLAB.
            create_ioda_obs(Obs)
            write_observations(Obs)

    # ----------------------------------------------------------------------
    # Process salinity.
    # ----------------------------------------------------------------------

    if got_salt:
        ksalt = np.nonzero((S['type'] == 7) & subs)[0]
        if isalt.size > 0:
            # NOTE (bug kept): MATLAB tests isempty(isalt) instead of
            #       isempty(ksalt). If all salinity is at the surface,
            #       an empty salt file (0 locations) is attempted.
            has_depth = True
            Obs = extract_observations(S, ksalt, DateTimeIODA, has_depth)
            Obs['ncfile']         = prefix + '_salt_' + suffix + '.nc4'
            Obs['roms_grid']      = [G['Lm'], G['Mm'], G['N']]
            Obs['nvars']          = 1
            Obs['units']          = ['dimensionless']
            Obs['ncvname']        = [meta_get(M, 'salt')['ioda_vname']]
            Obs['stateID']        = 7
            Obs['variables_name'] = [meta_get(M, 'salt')['standard_name']]
            Obs['datetime_ref']   = DateTimeIODA
            if got_flagAtt:
                Obs['flag_values'], Obs['flag_meanings'] = \
                    _flag_pick(P['salt'])
            if not _isempty(SALTareaAvg):
                # NOTE (bug kept): uses TEMPareaAvg instead of SALTareaAvg.
                Obs['areaAvgRadius'] = TEMPareaAvg * 1000    # to meters
            if not _isempty(SALTtimeAvg):
                _time_avg(Obs, SALTtimeAvg)
            create_ioda_obs(Obs)
            write_observations(Obs)

    # ----------------------------------------------------------------------
    # Process gridded HF radar near surface (z=-2 m) velocities. The
    # CODAR velocity components in the native ROMS observation file are
    # rotated to grid curvilinear coordinates, we need to rotate back to
    # geographical EAST and NORTH directions.
    # ----------------------------------------------------------------------

    if got_uvel and got_vvel:
        # NOTE (typo kept): MATLAB tests isempty(iuvel) twice; ivvel is
        #       never checked.
        if not (iuvel.size == 0 or iuvel.size == 0):
            # NOTE: assumes u and v obs are paired in the same order and
            #       locations (U(k) and V(k) are the same point). Not
            #       checked in MATLAB either.
            has_depth = True
            Uobs = extract_observations(S, iuvel, DateTimeIODA, has_depth)
            Vobs = extract_observations(S, ivvel, DateTimeIODA, has_depth)
            Obs  = dict(Uobs)
            Obs['depth']          = np.ones(np.shape(Obs['depth'])) * (-2)  # z= -2 m
            Obs['ObsError']       = [Uobs['ObsError'], Vobs['ObsError']]
            Obs['ObsValue']       = [Uobs['ObsValue'], Vobs['ObsValue']]
            Obs['PreQC']          = [Uobs['PreQC'], Uobs['PreQC']]
            # NOTE (bug kept): PreQC{2} uses Uobs.PreQC (both zeros here).
            Obs['ncfile']         = prefix + '_uv_codar_' + suffix + '.nc4'
            Obs['roms_grid']      = [G['Lm'], G['Mm'], G['N']]
            Obs['nvars']          = 2
            Obs['units']          = ['m s-1', 'm s-1']
            Obs['ncvname']        = list(meta_get(M, 'uv_CODAR')['ioda_vname'])
            Obs['stateID']        = [4, 5]
            Obs['areaAvgRadius']  = UVareaAvg if UVareaAvg is not None else []
            Obs['timeAvgWindow']  = UVtimeAvg
            Obs['variables_name'] = list(meta_get(M, 'uv_CODAR')['standard_name'])
            Obs['datetime_ref']   = DateTimeIODA
            if got_flagAtt:
                Obs['flag_values'], Obs['flag_meanings'] = \
                    _flag_pick(P['uvel'])
            if not _isempty(UVtimeAvg):
                _time_avg(Obs, UVtimeAvg)
            if not _isempty(UVareaAvg):
                Obs['areaAvgRadius'] = UVareaAvg * 1000      # to meters
            Obs = rotate_codar(Obs, G)
            create_ioda_obs(Obs)
            write_observations(Obs)

    return


# ---------------------------------------------------------------------------
# Extract requested observation type from structure.
# ---------------------------------------------------------------------------

def extract_observations(S, ind, DateTimeIODA, has_depth):

    # Initialize structure.

    Obs = _new_obs()

    # Fill some values in the structure.

    Obs['source']         = S['ncfile']

    Obs['nlocs']          = len(ind)
    Obs['nvars']          = 1
    Obs['nobs']           = Obs['nlocs'] * Obs['nvars']
    if has_depth:
        # NOTE: if obs_k2z returned a shorter depth array (trailing obs
        #       outside the grid), MATLAB errors here; so does Python.
        Obs['depth']      = np.asarray(S['depth'])[ind]
    Obs['latitude']       = np.asarray(S['lat'])[ind]
    Obs['longitude']      = np.asarray(S['lon'])[ind]
    Obs['provenance']     = np.asarray(S['provenance'])[ind]
    Obs['sequenceNumber'] = np.arange(1, Obs['nlocs'] + 1, dtype=np.int32)
    Obs['x_grid']         = np.asarray(S['Xgrid'])[ind]
    Obs['y_grid']         = np.asarray(S['Ygrid'])[ind]
    if has_depth:
        Obs['z_grid']     = np.asarray(S['Zgrid'])[ind]
    Obs['ObsError']       = np.sqrt(np.asarray(S['error'])[ind])  # std dev
    Obs['ObsValue']       = np.asarray(S['value'])[ind]
    Obs['PreQC']          = np.zeros(np.shape(Obs['longitude']), dtype=np.int32)

    # Compute dateTime seconds from IODA file reference time.

    ioda_epoch = datenum(str(int(DateTimeIODA)), '%Y%m%d%H')

    time_days      = S['reference_time'] + np.asarray(S['time'])[ind]
    ioda_time_days = time_days - ioda_epoch

    Obs['dateTime'] = _mint(ioda_time_days * 86400, np.int64)   # seconds

    # [survey,IA,IC] = unique(Obs.dateTime, 'stable');
    _, first = np.unique(Obs['dateTime'], return_index=True)
    IA = np.sort(first)                                  # stable order
    survey = Obs['dateTime'][IA]
    Obs['surveyTime']  = survey.astype(np.int64)
    Obs['surveyIndex'] = (IA + 1).astype(np.int32)       # 1-based, as MATLAB
    Obs['nsurvey']     = len(Obs['surveyTime'])

    # cellstr(datestr(ioda_epoch + ioda_time_days, 'yyyy-mm-ddTHH:MM:SSZ'))
    # (not written to the file; kept for 1:1 structure content)
    sec = np.round(ioda_time_days * 86400).astype('int64')
    base = np.datetime64(_iso(ioda_epoch), 's')
    Obs['date_time'] = np.datetime_as_string(base + sec.astype('timedelta64[s]'),
                                             unit='s')
    Obs['date_time'] = np.char.add(Obs['date_time'], 'Z')

    # Set IODA file time reference global attributes.

    Obs['TimeIODA'] = DateTimeIODA
    Obs['DateIODA'] = _iso(ioda_epoch) + 'Z'

    return Obs


def _iso(dn):
    from roms_utils import datestr
    return datestr(dn, '%Y-%m-%dT%H:%M:%S')


# ---------------------------------------------------------------------------
# Rotate CODAR velocities from grid to geographical EAST and NORTH.
# ---------------------------------------------------------------------------

def rotate_codar(S, G):

    # Interpolate ROMS curvilinear angle to CODAR observation locations.
    # MATLAB: F = scatteredInterpolant(lon_rho(:), lat_rho(:), angle(:));
    #         angle = F(S.longitude, S.latitude);
    # NOTE: MATLAB scatteredInterpolant default is 'linear' interpolation
    #       with 'linear' EXTRApolation. scipy LinearNDInterpolator returns
    #       NaN outside the convex hull; those points use nearest neighbor
    #       here instead (difference only for obs outside the grid hull).

    pts = np.column_stack((np.ravel(G['lon_rho'], order='F'),
                           np.ravel(G['lat_rho'], order='F')))
    vals = np.ravel(G['angle'], order='F')
    xi = np.column_stack((S['longitude'], S['latitude']))

    F = LinearNDInterpolator(pts, vals)
    angle = F(xi)
    bad = np.isnan(angle)
    if np.any(bad):
        angle[bad] = NearestNDInterpolator(pts, vals)(xi[bad])

    # Rotate velocity component to geographical EAST and NORTH.

    Urot = S['ObsValue'][0]
    Vrot = S['ObsValue'][1]

    cos_angle = np.cos(angle)
    sin_angle = np.sin(angle)

    Ugeo = Urot * cos_angle - Vrot * sin_angle
    Vgeo = Vrot * cos_angle + Urot * sin_angle

    # Replace velocity components.

    Obs = dict(S)
    Obs['ObsValue'] = [Ugeo, Vgeo]

    return Obs


# ---------------------------------------------------------------------------
# Writes requested observation type data to output NetCDF file.
# ---------------------------------------------------------------------------

def write_observations(Obs):

    print('*** Writing  observations file:  ' + Obs['ncfile'])

    nc = netCDF4.Dataset(Obs['ncfile'], 'a')
    # NOTE: MATLAB opens/closes the file on each ncwrite; Python opens once.

    def w(path, values):
        var = nc[path.lstrip('/')]
        if var.dtype == str:
            var[:] = np.asarray(values, dtype=object)
        else:
            var[:] = np.asarray(values)

    try:
        # Write out 'MetaData' Group variables.

        w('MetaData/dateTime', _mint(Obs['dateTime'], np.int64))
        # MATLAB: if (~isnan(x)) -> true only if x non-empty and no NaN
        if _mif(~np.isnan(np.asarray(Obs['timeAvgBegin'], dtype=float))):
            w('MetaData/dateTimeAverageBegin',
              _mint(Obs['timeAvgBegin'], np.int64))
        if _mif(~np.isnan(np.asarray(Obs['timeAvgEnd'], dtype=float))):
            w('MetaData/dateTimeAverageEnd',
              _mint(Obs['timeAvgEnd'], np.int64))
        if not _isempty(Obs['depth']):
            w('MetaData/depth', Obs['depth'])
        w('MetaData/latitude', Obs['latitude'])
        w('MetaData/longitude', Obs['longitude'])
        if not _isempty(Obs['provenance']):
            w('MetaData/provenance', _mint(Obs['provenance'], np.int32))
            # NOTE: MATLAB passes doubles to an nc_int variable; ncwrite
            #       converts with rounding. Large SSH provenance codes
            #       (e.g. 701238991) fit in int32.
        w('MetaData/stateID', _mint(np.atleast_1d(Obs['stateID']), np.int32))
        w('MetaData/sequenceNumber', Obs['sequenceNumber'])
        if _mif(~np.isnan(np.asarray(Obs['areaAvgRadius'], dtype=float))):
            w('MetaData/spatialAverage', np.atleast_1d(Obs['areaAvgRadius']))
        w('MetaData/surveyIndex', _mint(Obs['surveyIndex'], np.int32))
        w('MetaData/surveyTime', _mint(Obs['surveyTime'], np.int64))
        w('MetaData/variables_name', Obs['variables_name'])
        w('MetaData/x_grid', Obs['x_grid'])
        w('MetaData/y_grid', Obs['y_grid'])
        if not _isempty(Obs['z_grid']):
            w('MetaData/z_grid', Obs['z_grid'])

        # Write out 'ObsError', 'ObsValue', 'PreQC' Group variables.
        # MATLAB: iscell(x) -> loop over nvars, else single variable.

        for grp in ('ObsError', 'ObsValue', 'PreQC'):
            data = Obs[grp]
            if isinstance(data, list):                   # iscell
                for i in range(Obs['nvars']):
                    w('/' + grp + '/' + Obs['ncvname'][i], data[i])
            else:
                w('/' + grp + '/' + Obs['ncvname'][0], data)
    finally:
        nc.close()

    return
