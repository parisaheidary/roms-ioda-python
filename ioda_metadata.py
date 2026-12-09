"""
ioda_metadata.py

Python port of roms_matlab/ioda/ioda_metadata.m
(roms_matlab commit 8e34555, 2026-11-18). 1:1 port, NOTE comments mark
things to check against the MATLAB original.

IODA_METADATA:  Sets metadata structure for IODA-type NetCDF4 files

M = ioda_metadata(cycle_length, report)

This function initializes the metadata structure, M, for IODA-enhanced
NetCDF-4 files. It sets the names of the data assimilation control
variables, the area-averaged, and the time-averaged parameters to
empty values. Users will need to assign these values at a later stage.

On Input:
   cycle_length   Data Assimilation cycle length (hours)
   report         Switch to report metadata (OPTIONAL)

On Output:
   M              IODA enhanced NetCDF-4 file metadata structure
                  (list of dicts, one per variable; MATLAB struct array)

                  M[i]['name']           variable short name
                  M[i]['cycle_length']   Data Assimilation cycle (hours)
                  M[i]['radius']         area-averaged radius (km) scale
                  M[i]['time_window']    half time-averaged window (hours)
                  M[i]['ioda_vname']     IODA NetCDF-4 variable name
                  M[i]['standard_name']  variable standard name

                  names = 'SSH', 'SST', 'SSS', 'uv_CODAR',
                          'ptemp', 'temp', 'salt'

USAGE (Python equivalents of the MATLAB usage block):

    M = ioda_metadata(cycle_length)
    M = ioda_metadata(cycle_length, True)

    # [M.cycle_length] = deal(96);
    for m in M: m['cycle_length'] = 96

    # M(strcmp({M.name}, 'SSH')).radius = 40;
    meta_get(M, 'SSH')['radius'] = 40          # km
    meta_get(M, 'SSH')['time_window'] = 18     # 36 hours

    # M(strcmp({M.name}, 'uv_CODAR')).time_window = 12;
    meta_get(M, 'uv_CODAR')['time_window'] = 12

    # disp( struct2table(M) );
    print(meta_table(M))
"""

import pandas as pd


def ioda_metadata(cycle_length, *varargin):

    # Initialize.

    if len(varargin) == 0:
        report = False
    elif len(varargin) == 1:
        report = varargin[0]
    # NOTE: MATLAB switch has no 'otherwise'; with >1 optional args
    #       'report' is undefined and MATLAB errors later. Same here
    #       (NameError) to stay 1:1.

    # Define structure array where is element is associated with a variable
    # in ROMS data assimilation control vector.

    M = [dict(name=None, cycle_length=None, radius=None,
              time_window=None, ioda_vname=None, standard_name=None)
         for _ in range(7)]

    # Initialize structure values.  (MATLAB M(1) -> Python M[0])

    M[0]['name']          = 'SSH'
    M[0]['ioda_vname']    = 'absoluteDynamicTopography'
    M[0]['standard_name'] = 'absolute_dynamic_topography'

    M[1]['name']          = 'SST'
    M[1]['ioda_vname']    = 'seaSurfaceTemperature'
    M[1]['standard_name'] = 'sea_surface_temperature'

    M[2]['name']          = 'SSS'
    M[2]['ioda_vname']    = 'seaSurfaceSalinity'
    M[2]['standard_name'] = 'sea_surface_salinity'

    M[3]['name']          = 'uv_CODAR'
    M[3]['ioda_vname']    = ['waterZonalVelocity',
                             'waterMeridionalVelocity']
    M[3]['standard_name'] = ['eastward_sea_water_velocity',
                             'meridional_sea_water_velocity']
    # NOTE: CF standard name is 'northward_sea_water_velocity';
    #       'meridional_sea_water_velocity' is not a CF name. Kept as is.

    M[4]['name']          = 'ptemp'
    M[4]['ioda_vname']    = 'waterPotentialTemperature'
    M[4]['standard_name'] = 'sea_water_potential_temperature'

    M[5]['name']          = 'temp'
    M[5]['ioda_vname']    = 'waterTemperature'
    M[5]['standard_name'] = 'sea_water_temperature'

    M[6]['name']          = 'salt'
    M[6]['ioda_vname']    = 'salinity'
    M[6]['standard_name'] = 'sea_water_salinity'

    # Set data assimilation cycle length.

    for m in M:
        m['cycle_length'] = cycle_length

    # Report.

    if report:
        nvars = len(M)

        print(' ')
        print('IODA NetCDF-4 file Metadata Structure:')
        print(' ')

        for i in range(nvars):
            for k, v in M[i].items():
                print(f'{k:>16s}: {v}')
            print(' ')

        print(' ')
        print(meta_table(M))

    return M


# ---------------------------------------------------------------------------
# Python-only helpers (no MATLAB counterpart; replace MATLAB idioms).
# ---------------------------------------------------------------------------

def meta_get(M, name):
    """Equivalent of M(strcmp({M.name}, name)). Returns the dict (by
    reference, so assignments update M)."""
    hits = [m for m in M if m['name'] == name]
    if len(hits) == 0:
        raise KeyError(f'ioda_metadata: no entry named {name!r}')
    return hits[0]


def meta_table(M):
    """Equivalent of struct2table(M)."""
    return pd.DataFrame(M)


if __name__ == '__main__':
    M = ioda_metadata(72, True)
