"""
ioda_read.py

Python port of roms_matlab/ioda/ioda_read.m
(roms_matlab commit 8e34555, 2026-11-18). 1:1 port, NOTE comments mark
things to check against the MATLAB original.

IODA_READ:  Reads IODA observation NetCDF-4 file

S = ioda_read(ncfile)

This function reads IODA observation NetCDF4 file and stores all the
variables in structure array, S (dict here).

On Output:

   S       IODA Observations data (dict; MATLAB struct and cell arrays):

             S['ncfile']           NetCDF file name (string)
             S['souce']            Native 4D-Var source file (string)
             S['nlocs']            number of observations
             S['nvars']            number of variables
             S['epoch']            IODA time reference YYYYMMDDHH
             S['datenum']          epoch date number
             S['dateTimeRef']      IODA time reference string

             Group MetaData:
             S['dateTime']         seconds since yyyy-mm-ddTHH:MM:SSZ
             S['depth']            depth of observations
             S['longitude'], S['latitude']
             S['provenance']       observation origin identifier
             S['sequenceNumber']   observation sequence number
             S['stateID']          ROMS state variable index
             S['surveyIndex']      observation survey time indices
             S['surveyTime']       observation survey time
             S['variable_names']   UFO/IODA standard name
             S['x_grid'], S['y_grid'], S['z_grid']

             Other Groups, lists (MATLAB cell arrays) of length nvars:
             S['ObsValue'], S['units'], S['ObsError'], S['PreQC']

NOTE (docstring, kept from MATLAB): lists 'souce', 'epoch', 'dateTimeRef',
     'variable_names'; the code actually sets 'source', 'TimeIODA',
     'DateIODA', 'variables_name'.
NOTE: MATLAB ncread replaces _FillValue by NaN for floating-point
     variables and leaves integer variables as stored. Same here.
"""

import numpy as np
import netCDF4

from roms_utils import datenum


def _ncread(nc, path):
    """MATLAB double(ncread(ncfile, path)) for a group variable."""
    var = nc[path.lstrip('/')]
    if var.dtype == str:
        return np.asarray(var[:], dtype=object)
    var.set_auto_mask(False)
    f = np.asarray(var[:])
    if f.dtype.kind == 'f' and '_FillValue' in var.ncattrs():
        fv = np.asarray(var.getncattr('_FillValue'), dtype=var.dtype)
        mask = (f == fv)
        f = f.astype(np.float64)
        f[mask] = np.nan
    return f.astype(np.float64)


def ioda_read(ncfile):

    # Initialize.  (MATLAB struct(...) field order kept)

    S = {k: [] for k in ['ncfile', 'roms_grid', 'source', 'nlocs', 'nvars',
                         'nsurvey', 'TimeIODA', 'DateIODA', 'datenum',
                         'datetime_ref', 'ncvname', 'variables_name', 'units',
                         'dateTime', 'timeAvgBegin', 'timeAvgEnd', 'depth',
                         'latitude', 'longitude', 'provenance',
                         'sequenceNumber', 'spatialAverage', 'stateID',
                         'surveyIndex', 'surveyTime', 'x_grid', 'y_grid',
                         'z_grid']}

    nc = netCDF4.Dataset(ncfile, 'r')
    try:
        # Inquire NetCDF4 file.

        S['ncfile']  = ncfile
        S['nlocs']   = nc.dimensions['Location'].size
        S['nvars']   = nc.dimensions['nvars'].size
        S['nsurvey'] = nc.dimensions['survey'].size

        # Get IODA reference time YYYYMMDDHH global attribute.

        gatts = nc.ncattrs()
        S['TimeIODA'] = nc.getncattr('date_time')
        S['DateIODA'] = nc.getncattr('datetimeReference')
        if 'sourceFiles' in gatts:
            S['source'] = nc.getncattr('sourceFiles')
        S['datenum'] = datenum(str(int(S['TimeIODA'])), '%Y%m%d%H')
        S['datetime_ref'] = S['TimeIODA']

        # Get ROMS application grid dimensions.

        if 'roms_grid' in gatts:
            S['roms_grid'] = nc.getncattr('roms_grid')

        # Read in 'MetaData' Group.

        Gvars = list(nc['MetaData'].variables.keys())

        meta = [('dateTime',             'dateTime'),
                ('dateTimeAverageBegin', 'timeAvgBegin'),
                ('dateTimeAverageEnd',   'timeAvgEnd'),
                ('depth',                'depth'),
                ('longitude',            'longitude'),
                ('latitude',             'latitude'),
                ('provenance',           'provenance'),
                ('sequenceNumber',       'sequenceNumber'),
                ('stateID',              'stateID')]
        for ncname, field in meta:
            if ncname in Gvars:
                S[field] = _ncread(nc, '/MetaData/' + ncname)
            else:
                del S[field]                              # rmfield

        if 'spatialAverage' in Gvars:
            # NOTE (bug kept): MATLAB reads '/MetaData/stateID' into
            #       S.areaAvgRadius (should read 'spatialAverage'), and
            #       leaves S.spatialAverage empty.
            S['areaAvgRadius'] = _ncread(nc, '/MetaData/stateID')
        else:
            del S['spatialAverage']

        for ncname in ('surveyIndex', 'surveyTime', 'x_grid', 'y_grid',
                       'z_grid'):
            if ncname in Gvars:
                S[ncname] = _ncread(nc, '/MetaData/' + ncname)
            else:
                del S[ncname]

        S['variables_name'] = [str(v) for v in
                               _ncread(nc, '/MetaData/variables_name')]

        # Set IODA NetCDF variables.
        # NOTE: MATLAB takes names from I.Groups(2), i.e. the SECOND group
        #       in the file (ObsError when written by create_ioda_obs),
        #       in variable-definition order. Same here.

        groups = list(nc.groups.keys())
        g2 = nc[groups[1]]
        vnames = list(g2.variables.keys())
        S['ncvname'] = [vnames[i] for i in range(S['nvars'])]

        def read_group(gname, field, src=None):
            if gname in groups:
                S[field] = []
                for i in range(S['nvars']):
                    Vname = '/' + (src or gname) + '/' + S['ncvname'][i]
                    S[field].append(_ncread(nc, Vname))

        # Read in 'EffectiveError', 'EffectiveQC' Groups.
        read_group('EffectiveError', 'EffectiveError')
        read_group('EffectiveQC', 'EffectiveQC')

        # Read in 'ObsBias' Group.
        # NOTE (bug kept): MATLAB reads '/ObsError/' into S.ObsBias.
        read_group('ObsBias', 'ObsBias', src='ObsError')

        # Read in 'ObsError' Group.
        read_group('ObsError', 'ObsError')

        # Read in 'ObsValue' Group (and units).
        if 'ObsValue' in groups:
            S['ObsValue'] = []
            S['units'] = []
            for i in range(S['nvars']):
                v = nc['ObsValue'][S['ncvname'][i]]
                S['ObsValue'].append(_ncread(nc, '/ObsValue/' + S['ncvname'][i]))
                S['units'].append(v.getncattr('units')
                                  if 'units' in v.ncattrs() else None)

        # Read in 'PreQC' Group.
        read_group('PreQC', 'PreQC')

        # H(x) and statistics groups.
        read_group('hofx', 'hofx')                  # Model at obs, H(x)
        read_group('hofxInitial', 'hofxInitial')    # Initial H(x), native
        read_group('hofxFinal', 'hofxFinal')        # Final H(x), native
        read_group('hofx0', 'hofx0')                # Initial H(x)
        read_group('hofx0_1', 'hofx0_1')
        read_group('hofx0_2', 'hofx0_2')
        read_group('hofx0_3', 'hofx0_3')
        read_group('hofx1', 'hofx1')                # Final H(x)
        # NOTE (bug kept): MATLAB reads hofx0_N into S.hofx1_N.
        read_group('hofx1_1', 'hofx1_1', src='hofx0_1')
        read_group('hofx1_2', 'hofx1_2', src='hofx0_2')
        read_group('hofx1_3', 'hofx1_3', src='hofx0_3')
        read_group('oman', 'oman')                  # obs minus analysis
        read_group('Residual', 'Residual')
        read_group('ombg', 'ombg')                  # obs minus background
        read_group('Innovation', 'Innovation')
        read_group('Increment', 'Increment')        # analysis - background
    finally:
        nc.close()

    return S
