#!/usr/bin/env python3
"""Write the nudging targets and large-scale forcing for a single-column run.

The model reads this file through its 'lbc_in' stream. Every quantity that is
not given in a profile file is taken from the initial conditions, or is zero
for the vertical velocity and the large-scale tendencies:

    ./write_scm_forcing.py scm.init.nc
    ./write_scm_forcing.py scm.init.nc --profile forcing.txt
    ./write_scm_forcing.py scm.init.nc --profile 0:a.txt --profile 48:b.txt

A profile file is a text table. Its first line names the columns, of which z
is required and the others are any of:

    z          height (m)
    theta      potential temperature target (K)
    qv         water vapor mixing ratio target (kg/kg)
    u, v       wind target, and geostrophic wind (m/s)
    w          large-scale vertical velocity (m/s)
    theta_adv  large-scale tendency of potential temperature (K/s)
    qv_adv     large-scale tendency of water vapor (kg/kg/s)

Profiles are interpolated linearly in height and held constant beyond their
ends. A number and a colon before the file name give the time of the profile
in hours from the start of the run. Between profiles the forcing varies
linearly, and it is constant before the first and after the last.

w, theta_adv, and qv_adv have an effect only if config_ls_subsidence and
config_ls_advection are on in namelist.atmosphere.
"""

import argparse
import datetime
import re
import sys

import netCDF4
import numpy as np

COLUMNS = ['theta', 'qv', 'u', 'v', 'w', 'theta_adv', 'qv_adv']
TIME_FORMAT = '%Y-%m-%d_%H:%M:%S'


def read_profile(path):
    """Read a table of profiles.

    Parameters
    ----------
    path : str
        Text file whose first line names its columns.

    Returns
    -------
    dict of ndarray
        The columns by name.
    """
    with open(path) as f:
        names = f.readline().lstrip('#').split()
        data = np.loadtxt(f, ndmin=2)
    unknown = set(names) - set(COLUMNS) - {'z'}
    if unknown or 'z' not in names:
        raise ValueError(f'{path}: the first line must name the columns: z '
                         'and any of ' + ', '.join(COLUMNS))
    if data.shape[1] != len(names):
        raise ValueError(f'{path}: {len(names)} column names but '
                         f'{data.shape[1]} columns')
    profile = dict(zip(names, data.T))
    if np.any(np.diff(profile['z']) <= 0.0):
        raise ValueError(f'{path}: z must increase')
    return profile


def model_column(init):
    """Take the initial column from an initial conditions file.

    Parameters
    ----------
    init : netCDF4.Dataset
        Initial conditions made with config_init_case = 14.

    Returns
    -------
    z : ndarray
        Heights of layer midpoints in m.
    zw : ndarray
        Heights of layer interfaces in m.
    column : dict of ndarray
        Initial profiles of every quantity in COLUMNS.
    """
    zw = init['zgrid'][0].data
    angle = init['angleEdge'][:].data
    # Least squares recovers (u, v) from the components normal to the edges
    normals = np.stack([np.cos(angle), np.sin(angle)], axis=1)
    wind = np.linalg.lstsq(normals, init['u'][0].data, rcond=None)[0]
    zero = np.zeros(len(zw) - 1)
    column = {'theta': init['theta'][0, 0].data,
              'qv': init['qv'][0, 0].data,
              'u': wind[0], 'v': wind[1], 'w': np.zeros(len(zw)),
              'theta_adv': zero, 'qv_adv': zero}
    return 0.5 * (zw[1:] + zw[:-1]), zw, column


def forcing_at(hours, profiles, z, zw, column):
    """Evaluate the forcing on the model levels at one time.

    Parameters
    ----------
    hours : float
        Hours from the start of the run.
    profiles : list of tuple
        Time in hours and profile, in order of time.
    z, zw : ndarray
        Heights of layer midpoints and interfaces in m.
    column : dict of ndarray
        Values to use for the quantities that the profiles leave out.

    Returns
    -------
    dict of ndarray
        Profiles of every quantity in COLUMNS.
    """
    out = dict(column)
    for name in COLUMNS:
        given = [(t, p) for t, p in profiles if name in p]
        if not given:
            continue
        zout = zw if name == 'w' else z
        levels = np.array([np.interp(zout, p['z'], p[name])
                           for _, p in given])
        times = [t for t, _ in given]
        out[name] = np.array([np.interp(hours, times, levels[:, k])
                              for k in range(len(zout))])
    return out


def write_forcing(init_path, out_path, start, profiles, days, interval):
    """Write a forcing file.

    Parameters
    ----------
    init_path, out_path : str
        Initial conditions to read, and forcing file to write.
    start : datetime.datetime
        Start of the run.
    profiles : list of tuple
        Time in hours and profile, in order of time.
    days : float
        Length of the run. The file extends one interval beyond it, because
        the model always interpolates toward a later record.
    interval : float
        Hours between records.
    """
    nrec = int(np.ceil(days * 24.0 / interval)) + 2
    with netCDF4.Dataset(init_path) as init, \
            netCDF4.Dataset(out_path, 'w',
                            format='NETCDF3_64BIT_OFFSET') as nc:
        z, zw, column = model_column(init)
        ncells = len(init.dimensions['nCells'])
        angle = init['angleEdge'][:].data[:, None]
        rho = init['rho'][0, 0].data

        for name, size in [('Time', None), ('StrLen', 64),
                           ('nCells', ncells), ('nEdges', len(angle)),
                           ('nVertLevels', len(z)),
                           ('nVertLevelsP1', len(zw))]:
            nc.createDimension(name, size)
        nc.createVariable('xtime', 'S1', ('Time', 'StrLen'))
        cells = ('Time', 'nCells', 'nVertLevels')
        for name in ['theta', 'qv', 'rho', 'theta_adv', 'qv_adv']:
            nc.createVariable('lbc_' + name, 'f8', cells)
        nc.createVariable('lbc_w', 'f8', ('Time', 'nCells', 'nVertLevelsP1'))
        nc.createVariable('lbc_u', 'f8', ('Time', 'nEdges', 'nVertLevels'))

        for i in range(nrec):
            now = forcing_at(i * interval, profiles, z, zw, column)
            stamp = start + datetime.timedelta(hours=i * interval)
            text = stamp.strftime(TIME_FORMAT).ljust(64)
            nc['xtime'][i] = np.array(list(text), 'S1')
            for name in ['theta', 'qv', 'theta_adv', 'qv_adv', 'w']:
                nc['lbc_' + name][i] = np.tile(now[name], (ncells, 1))
            nc['lbc_rho'][i] = np.tile(rho, (ncells, 1))
            nc['lbc_u'][i] = (np.cos(angle) * now['u']
                              + np.sin(angle) * now['v'])


def namelist_value(text, name):
    """Find the value of a namelist option.

    Parameters
    ----------
    text : str
        Contents of the namelist file.
    name : str
        Name of the option.

    Returns
    -------
    str
        The value, without quotes.
    """
    m = re.search(rf'^\s*{name}\s*=\s*(.*?)\s*$', text, flags=re.MULTILINE)
    if m is None:
        raise ValueError(f'{name} not found in the namelist')
    return m.group(1).strip('\'"')


def main(argv=None):
    """Write the forcing file for the run described by a namelist.

    Parameters
    ----------
    argv : list of str, optional
        Arguments to use in place of those of the process.
    """
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('init', help='initial conditions file')
    p.add_argument('--profile', action='append', default=[],
                   metavar='[HOURS:]FILE', help='profile file; repeatable')
    p.add_argument('--namelist', default='namelist.atmosphere',
                   help='namelist giving the start and length of the run')
    p.add_argument('--streams', default='streams.atmosphere',
                   help="streams file giving the interval of 'lbc_in'")
    p.add_argument('-o', '--output', default='scm_forcing.nc')
    args = p.parse_args(argv)

    with open(args.namelist) as f:
        namelist = f.read()
    start = datetime.datetime.strptime(
        namelist_value(namelist, 'config_start_time'), TIME_FORMAT)
    duration = namelist_value(namelist, 'config_run_duration')
    m = re.fullmatch(r'(?:(\d+)_)?(\d+):(\d+):(\d+)', duration)
    if m is None:
        sys.exit(f'Error: cannot interpret config_run_duration {duration}')
    d, h, mi, s = (int(x or 0) for x in m.groups())
    days = d + h / 24.0 + mi / 1440.0 + s / 86400.0

    with open(args.streams) as f:
        tag = re.search(r'<\w+\s+name="lbc_in"[^>]*>', f.read())
    m = re.search(r'input_interval="(?:(\d+)_)?(\d+):(\d+):(\d+)"',
                  tag.group(0) if tag else '')
    if m is None:
        sys.exit("Error: no input_interval for 'lbc_in' in " + args.streams)
    d, h, mi, s = (int(x or 0) for x in m.groups())
    interval = 24.0 * d + h + mi / 60.0 + s / 3600.0

    profiles = []
    for item in args.profile:
        m = re.match(r'([0-9.]+):(.+)', item)
        hours, path = (float(m.group(1)), m.group(2)) if m else (0.0, item)
        if hours % interval:
            print(f'Warning: {path} is at {hours} h, which is not a multiple '
                  f"of the {interval} h between records; shorten the 'lbc_in' "
                  'input_interval to resolve it', file=sys.stderr)
        profiles.append((hours, read_profile(path)))
    profiles.sort(key=lambda item: item[0])

    write_forcing(args.init, args.output, start, profiles, days, interval)
    print(f'Wrote {args.output}')


if __name__ == '__main__':
    sys.exit(main())
