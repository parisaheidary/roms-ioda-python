"""
plot_ioda.py

Python port of roms_matlab/ioda/plot_ioda.m
(roms_matlab commit 8e34555, 2026-11-18). 1:1 port with matplotlib,
NOTE comments mark things to check against the MATLAB original.

PLOT_IODA:  Plots field from an IODA/UFO files.

S = plot_ioda(ncname, group, PNGprefix)

On Input:

   ncname        IODA/UFO NetCDF4 filename (string)

   group         NetCDF group values to plot (string, OPTIONAL)
                   'hofx'        ~> Model at observation locations, H(x)
                   'hofx0'       ~> Initial H(x)
                   'hofx1'       ~> Final H(x)
                   'ObsValue'    ~> observation value
                   'oman'        ~> observation minus analysis
                   'ombg'        ~> observation minus background
                   None          ~> plots selected groups

   PNGprefix     PNG filename prefix (string; OPTIONAL)
                   (default: PNG files are not generated)

On Output:

   S             IODA/UFO data (dict, from ioda_read)

MATLAB -> matplotlib:
   figure          -> plt.figure()
   plot(..,'r+')   -> ax.plot(..,'r+')
   plot3           -> 3D axes (projection='3d')
   datetick        -> matplotlib date axis
   exportgraphics(gcf, png, 'resolution', 300) -> savefig(png, dpi=300)
   untexlabel      -> not needed (matplotlib titles are not TeX by
                      default); file name used as is.
"""

import datetime

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
import netCDF4

from ioda_read import ioda_read


def _dn2dt(dn):
    """MATLAB datenum -> datetime (array)."""
    dn = np.atleast_1d(np.asarray(dn, dtype=np.float64))
    base = datetime.datetime(1, 1, 1)
    return np.array([base + datetime.timedelta(days=float(d) - 367.0)
                     for d in dn])


def _save(fig, PNGprefix, shortname, n, tail):
    if not (PNGprefix is None or len(PNGprefix) == 0):
        png_file = PNGprefix + shortname[n] + tail
        fig.savefig(png_file, dpi=300, bbox_inches='tight')


def plot_ioda(ncname, *varargin):

    # Inquire input NetCDF file.

    with netCDF4.Dataset(ncname, 'r') as nc:
        GroupNames = list(nc.groups.keys())
        MetaVars = list(nc['MetaData'].variables.keys())
    Ngroups = len(GroupNames)

    # Set optional arguments.

    if len(varargin) == 0:
        group = 'ObsValue'                               # default
        got_grp = False
        PNGprefix = None
    elif len(varargin) == 1:
        group = varargin[0]
        if group is None or len(group) == 0:
            group = 'ObsValue'
            got_grp = False
        else:
            got_grp = True
        PNGprefix = None
    elif len(varargin) == 2:
        group = varargin[0]
        if group is None or len(group) == 0:
            group = 'ObsValue'
            got_grp = False
        else:
            got_grp = True
        PNGprefix = varargin[1]
    # NOTE: MATLAB has no 'otherwise' (>2 optional args -> undefined vars).

    # Check if requested group is available

    if got_grp:
        if group not in GroupNames:
            print(' ')
            print('NetCDF4 Group: ' + group + ' not found in: ' + ncname)
            print(' ')
            print('Available Groups:')
            print(' ')
            # NOTE (kept): MATLAB labels the 2nd and 3rd columns as i+2
            #       and i+3 (should be i+1 and i+2).
            for i in range(1, Ngroups + 1, 3):            # MATLAB 1:3:Ngroups
                s = '  ' + f'{i:2d}' + ') ' + GroupNames[i - 1]
                s = s.ljust(26)
                if i < Ngroups:
                    s = s + '  ' + f'{i + 2:2d}' + ') ' + GroupNames[i]
                    s = s.ljust(52)
                if i < Ngroups - 1:
                    s = s + '  ' + f'{i + 3:2d}' + ') ' + GroupNames[i + 1]
                print(s)
            print(' ')
            raise ValueError('PLOT_IODA: cannot find NetCDF4 Group: ' + group)

    # Read input IODA/UFO NetCDF4 file.

    S = ioda_read(ncname)

    # Set shortname (used for saving PNG files).
    # NOTE (kept): the test is strfind on the FULL path, in this order.
    #       - 'ptemp' files match 'temp' -> same PNG names as temp files.
    #       - 'uv_codar' files match nothing -> MATLAB errors at
    #         S.shortname = shortname (undefined). Same here (NameError).
    #         MATLAB looks for 'uv_sur', but roms2ioda writes 'uv_codar'.
    #       - a directory name containing these strings changes the result.

    if 'TS' in ncname:
        shortname = ['S', 'T']
    elif 'temp' in ncname:
        shortname = ['temp']
    elif 'salt' in ncname:
        shortname = ['salt']
    elif 'sst' in ncname:
        shortname = ['sst']
    elif 'sss' in ncname:
        shortname = ['sss']
    elif 'adt' in ncname:
        shortname = ['adt']
    elif 'usur' in ncname:
        shortname = ['usur']
    elif 'vsur' in ncname:
        shortname = ['vsur']
    elif 'uv_sur' in ncname:
        shortname = ['u_sur', 'v_sur']
    S['shortname'] = shortname                          # noqa: F821

    # Set Date for time axis labels.

    t = S['datenum'] + np.asarray(S['dateTime']) / 86400
    t_dt = _dn2dt(t)
    # NOTE: MATLAB also builds 'time' and 'Date' (datestr lists); they
    #       are never used. Not ported.

    # ----------------------------------------------------------------------
    # Plot data.
    # ----------------------------------------------------------------------

    MyFile = ncname.split('/')[-1]                     # remove directory path

    if 'sequenceNumber' in S:
        Nlocs = S['sequenceNumber']
    else:
        Nlocs = np.arange(1, S['nlocs'] + 1)

    has_depth = 'depth' in MetaVars

    def depth_plot(n, Vname, other, lab, title, tail):
        fig = plt.figure()
        ax = fig.add_subplot()
        if other is None:
            ax.plot(S['ObsValue'][n], S['depth'], 'r+')
        else:
            ax.plot(S['ObsValue'][n], S['depth'], 'r+',
                    other[n], S['depth'], 'bo')
            ax.legend(['OBS', lab], loc='best')
        ax.set_xlabel(Vname)
        ax.set_ylabel('depth')
        ax.grid(True)
        ax.set_title(title)
        _save(fig, PNGprefix, shortname, n, tail)

    def lonlat_plot(n, Vname, other, lab, title, tail, ind=None):
        fig = plt.figure()
        ax = fig.add_subplot(projection='3d')
        lon = np.asarray(S['longitude']); lat = np.asarray(S['latitude'])
        val = np.asarray(S['ObsValue'][n])
        if ind is not None:
            lon, lat, val = lon[ind], lat[ind], val[ind]
        ax.plot(lon, lat, val, 'r+')
        if other is not None:
            ax.plot(lon, lat, other[n], 'bo')
            ax.legend(['OBS', lab], loc='best')
        ax.set_xlabel('Longitude')
        ax.set_ylabel('latitude')
        ax.set_zlabel(Vname)
        ax.grid(True)
        ax.set_title(title)
        _save(fig, PNGprefix, shortname, n, tail)

    def enum_plot(n, Vname, other, lab, title, tail):
        fig = plt.figure()
        ax = fig.add_subplot()
        ax.plot(Nlocs, S['ObsValue'][n], 'r+', Nlocs, other[n], 'bo')
        ax.legend(['OBS', lab], loc='best')
        ax.set_xlabel('Observation Number')
        ax.set_ylabel(Vname)
        ax.grid(True)
        ax.set_title(title)
        _save(fig, PNGprefix, shortname, n, tail)

    def show_group(gname):
        return ((not got_grp) and (gname in GroupNames)) or (group == gname)

    # Plot for each state variable in the data structure.

    for n in range(S['nvars']):

        Vname = S['ncvname'][n]

        # ------------------------------------------------------------------
        # Plot "ObsValue" Group.
        # ------------------------------------------------------------------

        if show_group('ObsValue'):

            if has_depth:
                depth_plot(n, Vname, None, None,
                           'Group:  ObsValue,   File:  ' + MyFile,
                           '_obsZ.png')
            else:
                lonlat_plot(n, Vname, None, None,
                            'Group:  ObsValue,   File:  ' + MyFile,
                            '_obsXY.png')

                if Vname == 'absoluteDynamicTopography':
                    ind = np.nonzero(np.asarray(S['provenance']) > 0)[0]
                    if ind.size > 0:          # removes repetitive observations
                        lonlat_plot(n, Vname, None, None,   # (negative prov)
                                    'Group:  UniqueObs,   File:  ' + MyFile,
                                    '_noreps_obsXY.png', ind=ind)

        # ------------------------------------------------------------------
        # Plot "hofx" Group.
        # ------------------------------------------------------------------

        if show_group('hofx'):

            enum_plot(n, Vname, S['hofx'], 'HofX',
                      'Group:  hofx,   File:  ' + MyFile, '_enum.png')

            fig = plt.figure()
            ax = fig.add_subplot()
            ax.plot(t_dt, S['ObsValue'][n], 'r+', t_dt, S['hofx'][n], 'bo')
            ax.legend(['OBS', 'HofX'], loc='best')
            ax.xaxis.set_major_formatter(mdates.DateFormatter('%d-%b-%Y'))
            ax.set_ylabel(Vname)
            ax.grid(True)
            ax.set_title('Group:  hofx,   File:  ' + MyFile)
            _save(fig, PNGprefix, shortname, n, '_date.png')

            fig = plt.figure()
            ax = fig.add_subplot()
            ax.scatter(Nlocs, np.asarray(S['ObsValue'][n]) - np.asarray(S['hofx'][n]),
                       marker='o', edgecolors='b', facecolors='b')
            ax.plot(Nlocs, np.zeros(np.shape(Nlocs)), color='red',
                    linestyle='--', linewidth=2)
            ax.set_xlabel('Observation Number')
            ax.set_ylabel(Vname + ' Innovation Vector')
            ax.set_title('d = OBS - HofX for File:  ' + MyFile)
            _save(fig, PNGprefix, shortname, n, '_innov.png')

            if has_depth:
                depth_plot(n, Vname, S['hofx'], 'HofX',
                           'HofX File:  ' + MyFile, '_depth.png')
            else:
                lonlat_plot(n, Vname, S['hofx'], 'HofX',
                            'Group:  hofx,   File:  ' + MyFile, '_lonlat.png')

        # ------------------------------------------------------------------
        # Plot "hofx0" Group: initial HofX.
        # ------------------------------------------------------------------

        if show_group('hofx0'):
            enum_plot(n, Vname, S['hofx0'], 'Initial HofX',
                      'Group:  hofx0,   File:  ' + MyFile, '_hofx0.png')
            if has_depth:
                depth_plot(n, Vname, S['hofx0'], 'Initial HofX',
                           'Group:  hofx0,   File:  ' + MyFile,
                           '_hofx0_depth.png')
            else:
                lonlat_plot(n, Vname, S['hofx0'], 'Initial HofX',
                            'Group:  hofx0,   File:  ' + MyFile,
                            '_hofx0_lonlat.png')

        # Ensemble HofX.

        if show_group('hofx0_1'):
            enum_plot(n, Vname, S['hofx0_1'], 'Initial HofX',
                      'Group:  hofx0 member 1,   File:  ' + MyFile,
                      '_hofx0_1.png')
            if has_depth:
                depth_plot(n, Vname, S['hofx0_1'], 'Initial HofX',
                           'Group:  hofx0 member 1,   File:  ' + MyFile,
                           '_hofx0_1_depth.png')
            else:
                lonlat_plot(n, Vname, S['hofx0_1'], 'Initial HofX',
                            'Group:  hofx0 member 1,   File:  ' + MyFile,
                            '_hofx0_1_lonlat.png')

        # ------------------------------------------------------------------
        # Plot "hofx1" Group: Final HofX.
        # ------------------------------------------------------------------

        if show_group('hofx1'):
            enum_plot(n, Vname, S['hofx1'], 'Final HofX',
                      'Group:  hofx1,   File:  ' + MyFile, '_hofx1.png')
            if has_depth:
                depth_plot(n, Vname, S['hofx1'], 'Final HofX',
                           'Group:  hofx1,   File:  ' + MyFile,
                           '_hofx1_depth.png')
            else:
                lonlat_plot(n, Vname, S['hofx1'], 'Final HofX',
                            'Group:  hofx1,   File:  ' + MyFile,
                            '_hofx1_lonlat.png')

        # Ensemble HofX.

        if show_group('hofx1_1'):
            enum_plot(n, Vname, S['hofx1_1'], 'Final HofX',
                      'Group:  hofx1 member 1,   File:  ' + MyFile,
                      '_hofx1_1.png')
            if has_depth:
                depth_plot(n, Vname, S['hofx1_1'], 'Final HofX',
                           'Group:  hofx1 member 1,   File:  ' + MyFile,
                           '_hofx1_1_depth.png')
            else:
                lonlat_plot(n, Vname, S['hofx1_1'], 'Final HofX',
                            'Group:  hofx1 member 1,   File:  ' + MyFile,
                            '_hofx1_1_lonlat.png')

        # ------------------------------------------------------------------
        #  Plot observation minus analysis
        # ------------------------------------------------------------------

        if show_group('oman'):
            fig = plt.figure()
            ax = fig.add_subplot()
            ax.bar(Nlocs, S['oman'][n], color=(.5, 0, .5))
            ax.set_xlabel('Observation Number')
            ax.set_ylabel(Vname)
            ax.grid(True)
            ax.set_title('oman = OBS - Analysis,   File:  ' + MyFile)
            _save(fig, PNGprefix, shortname, n, '_oman.png')

        # ------------------------------------------------------------------
        #  Plot observation minus background.
        # ------------------------------------------------------------------

        # NOTE (bug kept): MATLAB checks for the 'oman' group here, not
        #       'ombg' (fails if 'oman' exists but 'ombg' does not).
        if ((not got_grp) and ('oman' in GroupNames)) or (group == 'ombg'):
            fig = plt.figure()
            ax = fig.add_subplot()
            ax.bar(Nlocs, S['ombg'][n], color=(0, .5, .5))
            ax.set_xlabel('Observation Number')
            ax.set_ylabel(Vname)
            ax.grid(True)
            ax.set_title('ombg = OBS - Background,   File:  ' + MyFile)
            _save(fig, PNGprefix, shortname, n, '_ombg.png')

    # plot next state variable, if any.

    return S
