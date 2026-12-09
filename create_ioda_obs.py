"""
create_ioda_obs.py

Python port of roms_matlab/ioda/create_ioda_obs.m
(roms_matlab commit 8e34555, 2026-11-18). 1:1 port, NOTE comments mark
things to check against the MATLAB original. Also includes a port of
roms_matlab/utility/date_stamp.m (used for the 'history' attribute).

CREATE_IODA_OBS:  Creates an IODA observation NetCDF4 file

create_ioda_obs(S, file)

This function creates an IODA observation file using specified structure,
S, for data assimilation within JEDI.

Currently, it creates a NetCDF-4 file with the following groups:

  group: MetaData {
    variables:
      int64 dateTime(Location) ;
      int64 dateTimeAverageBegin(Location) ;     (optional)
      int64 dateTimeAverageEnd(Location) ;       (optional)
      float depth(Location) ;                    (3D control variable)
      float latitude(Location) ;
      float longitude(Location) ;
      int provenance(Location) ;
      int sequenceNumber(Location) ;
      float spatialAverage(nvars) ;              (optional)
      int stateID(nvars);
      int surveyIndex(nsurvey)  ;
      int64 surveyTime(nsurvey)  ;
      string variables_name(nvars) ;
      float x_grid(Location) ;
      float y_grid(Location) ;
      float z_grid(Location) ;                   (3D control variable)
  }
  group: ObsError { float myObsVariableName(Location) ; }
  group: ObsValue { float myObsVariableName(Location) ; }
  group: PreQC    { int   myObsVariableName(Location) ; }

On Input:

   S        Observations file creation parameters (dict; MATLAB struct):

              S['ncfile']            NetCDF file name (string)
              S['roms_grid']         ROMS application [Lm, Mm, N] values
              S['ncvname']           IODA NetCDF4 variable name (list)
              S['nlocs']             number of observations
              S['nsurvey']           number of survey times
              S['nvars']             number of variables
              S['timeWindow']        mumber of time-aeraged windows
              S['dateTime']          observation time
              S['depth']             depth of observation
              S['latitude']          observation latitude
              S['longitude']         observation latitude
              S['provenance']        observation provenance
              S['sequenceNumber']    observation sequence number
              S['areaAvgRadius']     area-averaged radius
              S['timeAvgBegin']      time-averaged window start
              S['timeAvgEnd']        time-averaged window end
              S['stateId']           state variable identifier
              S['surveyIndex']       indices as it appear in dateTime
              S['surveyTime']        observation survey times
              S['units']             variables units (list)
              S['variable_names']    IODA variable standard name (list)
              S['x_grid']            fractional x-grid location
              S['y_grid']            fractional y-grid location
              S['z_grid']            fractional z-grid location
              S['DateIODA']          IODA reference date string
              S['TimeIODA']          IODA reference time YYYYMMDDHH

   file     Output observation file name (string, OPTIONAL). If provided,
              it creates this file instead the one in S['ncfile'].

NOTE (docstring, kept from MATLAB): 'stateId' is listed but the code uses
     'stateID'; 'longitude' is described as "observation latitude".
NOTE: fields actually required by the code but not listed above:
     'datetime_ref' (YYYYMMDDHH, used for all time units), 'source'
     (accessed without an isfield check), 'average_window' (when the
     timeAvg fields are present), 'flag_values'/'flag_meanings' (optional).
NOTE: only the file is created and the dimension variables written here;
     the data are written later by ioda_write.

The MATLAB "version >= 2022b" warning (NC_STRING) does not apply; the
netCDF4 Python library supports NetCDF-4 string variables.
"""

import os
import sys
import datetime

import numpy as np
import netCDF4


def create_ioda_obs(S, file=None):

    if file is None:                                    # nargin < 2
        if 'ncfile' in S:
            ncfile = S['ncfile']
        else:
            raise ValueError('CREATE_IODA_OBS - Cannot find file name field: '
                             'ncfile, in structure array S')
    else:
        ncfile = file

    # ----------------------------------------------------------------------
    # Initialize.
    # ----------------------------------------------------------------------

    # Set FillValues.

    Ispval = np.int64(-2147483643)
    Fspval = np.float32(1.0e+37)

    # NOTE: MATLAB gets Mversion/Vyear here but never uses them. Not ported.

    # Set indices for local dimension structure vector element.
    # (MATLAB 1-based indices -> Python 0-based)

    nlocs = 0            # "Location"   dimension index
    nvars = 1            # "nvars"      dimension index
    nsurv = 2            # "survey"     dimension index

    # Set indices for NetCDF/HDF5 Group local structure vector element.

    Meta = 0             # MetaData Group
    ObsE = 1             # ObsError Group
    ObsV = 2             # ObsValue Group
    PreQ = 3             # PreQC    Group

    # Set variable representation kind (netCDF4-python dtypes).

    nc_int    = 'i4'     # integer
    nc_int64  = 'i8'     # 64-bit integer
    nc_real   = 'f4'     # floating-point
    nc_string = str      # string type (NetCDF-4 vlen string)

    # ROMS Application dimension parameters

    if 'roms_grid' in S:
        Lm = S['roms_grid'][0]
        Mm = S['roms_grid'][1]
        N  = S['roms_grid'][2]
    else:
        Lm = None
        Mm = None
        N  = None

    # Control switches.

    do_depth = False                     # surface observations
    if 'depth' in S:
        if not _isempty(S['depth']):
            do_depth = True              # sub-surface observations

    do_fractional = False                # do not include fractional locations
    if 'x_grid' in S:
        if not _isempty(S['x_grid']):
            do_fractional = True         # include fractional locations

    do_provenance = False                # do not include observation origin
    if 'provenance' in S:
        if not _isempty(S['provenance']):
            do_provenance = True         # include observation origin

    do_stateID = False                   # do not include state variable ID
    surface_obs = False
    if 'stateID' in S:
        if not _isempty(S['stateID']):
            do_stateID = True            # include state variable ID
        for i in range(S['nvars']):
            Vname = str(S['ncvname'][i])
            if 'Surface' in Vname:
                surface_obs = True

    do_areaAvg = False
    if 'areaAvgRadius' in S:
        if not _isempty(S['areaAvgRadius']):
            do_areaAvg = True

    do_timeAvgBegin = False
    if 'timeAvgBegin' in S:
        if not _isempty(S['timeAvgBegin']):
            do_timeAvgBegin = True

    do_timeAvgEnd = False
    if 'timeAvgEnd' in S:
        if not _isempty(S['timeAvgEnd']):
            do_timeAvgEnd = True

    # ----------------------------------------------------------------------
    # Set NetCDF4 file dimensions.
    # ----------------------------------------------------------------------

    D = [dict(), dict(), dict()]
    D[nlocs]['name'] = 'Location';  D[nlocs]['size'] = S['nlocs']
    D[nvars]['name'] = 'nvars';     D[nvars]['size'] = S['nvars']
    D[nsurv]['name'] = 'survey';    D[nsurv]['size'] = S['nsurvey']

    # ----------------------------------------------------------------------
    # Create NetCDF4 observation file.
    # ----------------------------------------------------------------------

    print(' ')
    print('*** Creating observations file:  ' + ncfile)

    # NETCDF4 + NC_CLOBBER
    ncid = netCDF4.Dataset(ncfile, mode='w', format='NETCDF4', clobber=True)

    # ----------------------------------------------------------------------
    # Define NetCDF4 file dimensions.
    # ----------------------------------------------------------------------

    for dim in range(len(D)):
        name = str(D[dim]['name'])
        size = D[dim]['size']
        D[dim]['did'] = ncid.createDimension(name, size)

    # ----------------------------------------------------------------------
    # Define NetCDF4 file global attributes.
    # ----------------------------------------------------------------------

    ncid.setncattr('_ioda_layout', 'ObsGroup')
    ncid.setncattr('_ioda_layout_version', np.int32(3))
    ncid.setncattr('odb_version', np.int32(1))
    if Lm is not None:
        ncid.setncattr('roms_grid', np.asarray(S['roms_grid'], dtype=np.int32))
    ncid.setncattr('date_time', S['TimeIODA'])
    # NOTE: in MATLAB TimeIODA comes from str2num(...), a double, so
    #       'date_time' is written as a double attribute. Python writes
    #       whatever type S['TimeIODA'] holds (roms2ioda.py passes float).
    ncid.setncattr('datetimeReference', S['DateIODA'])

    string = 'Native ROMS 4D-Var observations file converted to IODA'
    ncid.setncattr('description', string)

    if not _isempty(S['source']):
        # NOTE: no isfield check in MATLAB; missing 'source' is an error.
        ncid.setncattr('sourceFiles', S['source'])

    history = ('Created from Matlab script: ' + 'create_ioda_obs' +
               ' on ' + date_stamp())
    # NOTE: kept "Matlab script: create_ioda_obs" (mfilename) for 1:1
    #       output; change to the Python name later if wanted.
    ncid.setncattr('history', history)

    # ----------------------------------------------------------------------
    # Define NetCDF4 file variables: same as dimension names.
    # ----------------------------------------------------------------------
    #
    # For now, set chunk size to dimension value.
    # NOTE: MATLAB does not set chunking explicitly (library default);
    #       Python also uses the library default.

    for i in range(len(D)):
        Vname = str(D[i]['name'])
        if Vname == 'Location':
            D[i]['vid'] = ncid.createVariable(Vname, nc_int, (Vname,),
                                              fill_value=np.int32(-1))
            D[i]['vid'].setncattr('suggested_chunk_dim', np.int32(S['nlocs']))
        elif Vname == 'nvars':
            D[i]['vid'] = ncid.createVariable(Vname, nc_int, (Vname,),
                                              fill_value=np.int32(-1))
            D[i]['vid'].setncattr('suggested_chunk_dim', np.int32(S['nvars']))
        elif Vname == 'survey':
            D[i]['vid'] = ncid.createVariable(Vname, nc_int, (Vname,),
                                              fill_value=np.int32(-1))
            D[i]['vid'].setncattr('suggested_chunk_dim',
                                  np.int32(S['nsurvey']))

    # ----------------------------------------------------------------------
    # Define NetCDF4 files Groups: 'MetaData', 'ObsError', 'ObsValue', and
    #                              'PreQc',
    # ----------------------------------------------------------------------

    G = [dict(), dict(), dict(), dict()]
    G[Meta]['gid'] = ncid.createGroup('MetaData')
    G[ObsE]['gid'] = ncid.createGroup('ObsError')
    G[ObsV]['gid'] = ncid.createGroup('ObsValue')
    G[PreQ]['gid'] = ncid.createGroup('PreQC')

    # ----------------------------------------------------------------------
    # Define variables in the 'MetaData' Group.
    # ----------------------------------------------------------------------

    MetaVars = ['dateTime', 'latitude', 'longitude', 'sequenceNumber',
                'surveyTime', 'surveyIndex', 'variables_name']
    if do_depth:
        MetaVars = MetaVars + ['depth']
    if do_fractional:
        MetaVars = MetaVars + ['x_grid', 'y_grid']
        if do_depth:
            MetaVars = MetaVars + ['z_grid']
    if do_provenance:
        MetaVars = MetaVars + ['provenance']
    if do_stateID:
        MetaVars = MetaVars + ['stateID']
    if do_areaAvg:
        MetaVars = MetaVars + ['spatialAverage']
    if do_timeAvgBegin:
        MetaVars = MetaVars + ['dateTimeAverageBegin']
    if do_timeAvgEnd:
        MetaVars = MetaVars + ['dateTimeAverageEnd']

    G[Meta]['vars'] = sorted(MetaVars)       # ASCII sort, same as MATLAB
    G[Meta]['vid'] = [None] * len(G[Meta]['vars'])

    gid = G[Meta]['gid']
    Dloc = D[nlocs]['name']
    Dvar = D[nvars]['name']
    Dsur = D[nsurv]['name']

    for i in range(len(G[Meta]['vars'])):
        Vname = str(G[Meta]['vars'][i])

        if Vname == 'dateTime':
            v = gid.createVariable(Vname, nc_int64, (Dloc,),
                                   fill_value=Ispval)
            v.setncattr('long_name', 'elapsed observation time since reference')
            v.setncattr('units', _seconds_since(S['datetime_ref']))

        elif Vname == 'dateTimeAverageBegin':
            v = gid.createVariable(Vname, nc_int64, (Dloc,),
                                   fill_value=Ispval)
            v.setncattr('long_name', 'start of time averaging filter')
            v.setncattr('units', _seconds_since(S['datetime_ref']))
            v.setncattr('filter', _num2str(S['average_window']) +
                        '-hour half-length averaging')

        elif Vname == 'dateTimeAverageEnd':
            v = gid.createVariable(Vname, nc_int64, (Dloc,),
                                   fill_value=Ispval)
            v.setncattr('long_name', 'end of time averaging filter')
            v.setncattr('units', _seconds_since(S['datetime_ref']))
            v.setncattr('filter', _num2str(S['average_window']) +
                        '-hour half-length averaging')

        elif Vname == 'depth':
            v = gid.createVariable(Vname, nc_real, (Dloc,),
                                   fill_value=Fspval)
            v.setncattr('long_name', 'observation depth below sea level')
            v.setncattr('units', 'meter')
            v.setncattr('negative', 'downwards')

        elif Vname == 'latitude':
            v = gid.createVariable(Vname, nc_real, (Dloc,),
                                   fill_value=Fspval)
            v.setncattr('long_name', 'observation latitude')
            v.setncattr('units', 'degrees_north')

        elif Vname == 'longitude':
            v = gid.createVariable(Vname, nc_real, (Dloc,),
                                   fill_value=Fspval)
            v.setncattr('long_name', 'observation longitude')
            v.setncattr('units', 'degrees_east')

        elif Vname == 'provenance':
            v = gid.createVariable(Vname, nc_int, (Dloc,),
                                   fill_value=np.int32(0))
            v.setncattr('long_name', 'observation origin identifier')
            # NOTE: uses S['stateID'] without checking do_stateID; if
            #       provenance is given but stateID is not, MATLAB errors.
            if np.any(np.asarray(S['stateID']) == 1):
                string = 'repetitive observation at different times and error'
                v.setncattr('negative', string)
            if 'flag_values' in S:
                v.setncattr('flag_values', S['flag_values'])
                v.setncattr('flag_meanings', S['flag_meanings'])

        elif Vname == 'stateID':
            v = gid.createVariable(Vname, nc_int, (Dvar,),
                                   fill_value=np.int32(-1))
            v.setncattr('long_name', 'state variable index')
            if surface_obs and (N is not None):
                v.setncattr('surface_level', np.int32(N))
            # (MATLAB has flag_values/flag_meanings commented out here.)

        elif Vname == 'sequenceNumber':
            v = gid.createVariable(Vname, nc_int, (Dloc,),
                                   fill_value=np.int32(-1))
            v.setncattr('long_name', 'observation sequence number')

        elif Vname == 'spatialAverage':
            v = gid.createVariable(Vname, nc_real, (Dvar,),
                                   fill_value=Fspval)
            v.setncattr('long_name', 'spatial averaging radius')
            v.setncattr('units', 'meter')

        elif Vname == 'surveyTime':
            v = gid.createVariable(Vname, nc_int64, (Dsur,),
                                   fill_value=Ispval)
            v.setncattr('long_name', 'observation survey time')
            v.setncattr('units', _seconds_since(S['datetime_ref']))

        elif Vname == 'surveyIndex':
            v = gid.createVariable(Vname, nc_int, (Dsur,),
                                   fill_value=np.int32(-1))
            v.setncattr('long_name',
                        'observation survey time indices as they appear '
                        'in dateTime')

        elif Vname == 'variables_name':
            v = gid.createVariable(Vname, nc_string, (Dvar,),
                                   fill_value='MISSING')
            v.setncattr('long_name', 'observation UFO/IODA standard name')

        elif Vname == 'x_grid':
            v = gid.createVariable(Vname, nc_real, (Dloc,),
                                   fill_value=Fspval)
            v.setncattr('long_name', 'observation fractional x-grid location')
            if Lm is not None:
                v.setncattr('valid_min', 0.5)            # double, as MATLAB
                v.setncattr('valid_max', float(Lm) + 0.5)

        elif Vname == 'y_grid':
            v = gid.createVariable(Vname, nc_real, (Dloc,),
                                   fill_value=Fspval)
            v.setncattr('long_name', 'observation fractional y-grid location')
            if Mm is not None:
                v.setncattr('valid_min', 0.5)
                v.setncattr('valid_max', float(Mm) + 0.5)

        elif Vname == 'z_grid':
            v = gid.createVariable(Vname, nc_real, (Dloc,),
                                   fill_value=Fspval)
            v.setncattr('long_name', 'observation fractional z-grid location')
            if Lm is not None:
                # NOTE: guarded by isempty(Lm) but uses N.
                v.setncattr('valid_min', np.float32(1))
                v.setncattr('valid_max', np.float32(N))
            # NOTE: x_grid/y_grid valid_min/max are double, z_grid single.

        G[Meta]['vid'][i] = v

    # ----------------------------------------------------------------------
    # Define variables in the 'ObsError' Group.
    # ----------------------------------------------------------------------

    if do_depth:
        coords = 'longitude, latitude, depth, dateTime'
    else:
        coords = 'longitude, latitude, dateTime'

    G[ObsE]['vid'] = [None] * S['nvars']
    for i in range(S['nvars']):
        Vname = str(S['ncvname'][i])
        v = G[ObsE]['gid'].createVariable(Vname, nc_real, (Dloc,),
                                          fill_value=Fspval)
        v.setncattr('long_name', 'observation error standard deviation')
        string = str(S['units'][i])
        if len(string) > 0:
            v.setncattr('units', string)
        v.setncattr('coordinates', coords)
        G[ObsE]['vid'][i] = v

    # ----------------------------------------------------------------------
    # Define variables in the 'ObsValue' Group.
    # ----------------------------------------------------------------------

    G[ObsV]['vid'] = [None] * S['nvars']
    for i in range(S['nvars']):
        Vname = str(S['ncvname'][i])
        v = G[ObsV]['gid'].createVariable(Vname, nc_real, (Dloc,),
                                          fill_value=Fspval)
        if Vname == 'absolute_dynamic_topography':
            # NOTE: ncvname is the IODA name 'absoluteDynamicTopography'
            #       (set from M.ioda_vname in roms2ioda), so this branch
            #       never matches and ADT gets 'observation value'.
            string = 'observation value, ADT = MDT + SLA'
        else:
            string = 'observation value'
        v.setncattr('long_name', string)
        string = str(S['units'][i])
        if len(string) > 0:
            v.setncattr('units', string)
        v.setncattr('coordinates', coords)
        G[ObsV]['vid'][i] = v

    # ----------------------------------------------------------------------
    # Define variables in the 'PreQC' Group.
    # ----------------------------------------------------------------------

    G[PreQ]['vid'] = [None] * S['nvars']
    for i in range(S['nvars']):
        Vname = str(S['ncvname'][i])
        v = G[PreQ]['gid'].createVariable(Vname, nc_int, (Dloc,),
                                          fill_value=np.int32(-1))
        v.setncattr('long_name',
                    'observation preset quality control filter identifier')
        v.setncattr('coordinates', coords)
        G[PreQ]['vid'][i] = v

    # ----------------------------------------------------------------------
    # End NetCDF4 file definition. (netCDF4-python: no explicit endDef)
    # ----------------------------------------------------------------------

    # ----------------------------------------------------------------------
    # Write some variables.
    # ----------------------------------------------------------------------

    # Ungroupled variables.
    # NOTE: dimension variables are filled with zeros (not 0..n-1).

    for i in range(len(D)):
        size = D[i]['size']
        values = np.zeros(size, dtype=np.int32)
        D[i]['vid'][:] = values

    # ----------------------------------------------------------------------
    # Close NetCDF4 file.
    # ----------------------------------------------------------------------

    ncid.close()

    return


# ---------------------------------------------------------------------------
# date_stamp: port of roms_matlab/utility/date_stamp.m
# Format: 'Wednesday - December 9, 2026 - 11:22:5.123 AM'
# ---------------------------------------------------------------------------

def date_stamp():
    wkday = ['Sunday', 'Monday', 'Tuesday', 'Wednesday', 'Thursday',
             'Friday', 'Saturday']
    month = ['January', 'February', 'March', 'April', 'May', 'June', 'July',
             'August', 'September', 'October', 'November', 'December']
    ampm = [' AM', ' PM']

    now = datetime.datetime.now()                         # clock
    year, imonth, day = now.year, now.month, now.day
    hour, minute = now.hour, now.minute
    second = now.second + now.microsecond * 1.0e-6

    half = (hour // 12) % 2                               # 0=AM, 1=PM
    hour = hour % 12
    if hour == 0:
        hour = 12
    iwday = (now.weekday() + 1) % 7                       # Sunday = 0

    # NOTE: MATLAB num2str does not zero-pad minute/second and prints the
    #       fractional seconds from clock; reproduced approximately.
    return (wkday[iwday] + ' - ' + month[imonth - 1] + ' ' + str(day) +
            ', ' + str(year) + ' - ' + str(hour) + ':' + str(minute) + ':' +
            _num2str(second) + ampm[half])


# ---------------------------------------------------------------------------
# Python-only helpers for MATLAB idioms.
# ---------------------------------------------------------------------------

def _isempty(x):
    """MATLAB isempty."""
    if x is None:
        return True
    try:
        return len(x) == 0
    except TypeError:
        return np.size(x) == 0


def _num2str(x):
    """Approximate MATLAB num2str for scalars (integers print without
    decimals; otherwise up to 4 decimals, like '%.4f' trimmed)."""
    x = float(np.asarray(x).ravel()[0])
    if x == int(x):
        return str(int(x))
    return f'{x:.4f}'.rstrip('0').rstrip('.')


def _seconds_since(datetime_ref):
    """epoch = datenum(num2str(S.datetime_ref),'yyyymmddHH');
       ['seconds since ' datestr(epoch,'yyyy-mm-ddTHH:MM:SSZ')]"""
    s = str(int(datetime_ref))
    epoch = datetime.datetime.strptime(s, '%Y%m%d%H')
    return 'seconds since ' + epoch.strftime('%Y-%m-%dT%H:%M:%SZ')
