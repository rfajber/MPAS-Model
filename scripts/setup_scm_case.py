#!/usr/bin/env python3
"""Set up a case directory for a single-column run of MPAS-Atmosphere.

The column is a small doubly periodic planar mesh in which every cell starts
out identical (see src/core_atmosphere/dynamics/README.scm.md):

    ./setup_scm_case.py --lat 15 --lon 0 --case-dir my_scm
    cd my_scm
    ./init_atmosphere_model
    ./write_scm_forcing.py scm.init.nc
    ./atmosphere_model
    ./extract_scm_column.py history.*.nc -o column.nc

Without --sounding, the RCEMIP analytic tropical sounding (Wing et al. 2018,
https://doi.org/10.5194/gmd-11-793-2018) for the given SST is used, with a
uniform wind. By default the SST is fixed, and the only forcing is relaxation
of the wind toward its initial profile and the matching geostrophic force.
"""

import argparse
import datetime
import os
import shutil
import sys

import netCDF4
import numpy as np

from setup_held_suarez_case import (fail, set_namelist_options,
                                    set_stream_attribute)

GRAVITY = 9.79764
RD = 287.04
SCRIPTS = ['write_scm_forcing.py', 'extract_scm_column.py']
STREAM_LISTS = ['output', 'diagnostics', 'surface', 'diag_ugwp']
THOMPSON_TABLES = ['MP_THOMPSON_QRacrQG_DATA.DBL',
                   'MP_THOMPSON_QRacrQS_DATA.DBL',
                   'MP_THOMPSON_freezeH2O_DATA.DBL',
                   'MP_THOMPSON_QIautQS_DATA.DBL']
LAND_OUTPUT = ['sfc_albedo', 'z0', 'lai', 'grdflx', 'canwat', 'smstot',
               'sfcrunoff', 'udrunoff', 'noahres']
LAND_USE = 'MODIFIED_IGBP_MODIS_NOAH'
EXCLUDED_VEGETATION = {13: 'urban', 15: 'ice', 17: 'water'}
EXCLUDED_SOIL = {14: 'water', 16: 'ice'}
EXTRA_OUTPUT = ['nudging_dtheta', 'nudging_dqv', 'ls_dtheta', 'ls_dqv',
                'rthdynten', 'rqvdynten']


def make_mesh(nx, ny, dc):
    """Build a doubly periodic planar mesh of regular hexagons.

    The numbering follows planar_hex in MPAS-Tools, so the two give the same
    mesh.

    Parameters
    ----------
    nx, ny : int
        Number of cells in each row, and number of rows, which must be even.
    dc : float
        Distance between cell centers in m.

    Returns
    -------
    dims : dict
        Size of each dimension.
    fields : dict
        For each variable, a tuple of its dimension names and its values.
    attrs : dict
        Global attributes.
    """
    if ny % 2 != 0:
        raise ValueError('ny must be even for the mesh to be periodic')
    ncells = nx * ny
    nedges, nvertices = 3 * ncells, 2 * ncells
    r3 = np.sqrt(3.0)
    cell = np.arange(ncells)
    row, col = np.divmod(cell, nx)
    odd = row % 2

    def at(drow, dcol):
        """Index of the cell at an offset from each cell.

        Parameters
        ----------
        drow, dcol : int or ndarray
            Offsets in rows and columns.

        Returns
        -------
        ndarray
            Zero-based cell indices.
        """
        return ((row + drow) % ny) * nx + (col + dcol) % nx

    # Neighbors counterclockwise from the west; odd rows are shifted east
    coc = np.stack([at(0, -1), at(-1, odd - 1), at(-1, odd), at(0, 1),
                    at(1, odd), at(1, odd - 1)], axis=1)
    eoc = np.stack([3 * cell, 3 * cell + 1, 3 * cell + 2, 3 * coc[:, 3],
                    3 * coc[:, 4] + 1, 3 * coc[:, 5] + 2], axis=1)
    voc = np.stack([2 * cell, 2 * cell + 1, 2 * coc[:, 2],
                    2 * coc[:, 3] + 1, 2 * coc[:, 3], 2 * coc[:, 4] + 1],
                   axis=1)

    coe = np.zeros((nedges, 2), int)
    voe = np.zeros((nedges, 2), int)
    eoe = np.full((nedges, 12), -1)
    weights = np.zeros((nedges, 12))
    w = np.array([[2, 1, 0, 1, 2], [2, -1, 0, 1, -2],
                  [-2, -1, 0, -1, -2]]) / (6.0 * r3)
    for j in range(3):
        coe[eoc[:, j], 1] = cell
        coe[eoc[:, j + 3], 0] = cell
        voe[eoc[:, j], 0] = voc[:, j + 1]
        voe[eoc[:, j], 1] = voc[:, j]
        for i in range(5):
            eoe[eoc[:, j + 3], i] = eoc[:, (j + 4 + i) % 6]
            eoe[eoc[:, j], i + 5] = eoc[:, (j + 1 + i) % 6]
            weights[eoc[:, j + 3], i] = w[j, i]
            weights[eoc[:, j], i + 5] = w[j, i]

    cov = np.zeros((nvertices, 3), int)
    for j, k in enumerate([0, 2, 1, 0, 2, 1]):
        cov[voc[:, j], k] = cell
    eov = np.zeros((nvertices, 3), int)
    for j, k in enumerate([0, 2, 1]):
        eov[voc[:, j], k] = eoc[:, j]
        eov[voc[:, j + 1], k] = eoc[:, j]

    xc = dc * (col + 0.5 + 0.5 * odd)
    yc = dc * (row + 1) * r3 / 2.0
    xe, ye, angle = np.zeros(nedges), np.zeros(nedges), np.zeros(nedges)
    for j in range(3):
        a = j * np.pi / 3.0
        xe[eoc[:, j]] = xc - 0.5 * dc * np.cos(a)
        ye[eoc[:, j]] = yc - 0.5 * dc * np.sin(a)
        angle[eoc[:, j]] = a
    xv, yv = np.zeros(nvertices), np.zeros(nvertices)
    for j, sign in enumerate([1.0, -1.0]):
        xv[voc[:, j]] = xc - 0.5 * dc
        yv[voc[:, j]] = yc + sign * dc * r3 / 6.0

    def full(n, value):
        """Make a constant array of floats.

        Parameters
        ----------
        n : int or tuple
            Shape of the array.
        value : float
            Value to fill it with.

        Returns
        -------
        ndarray
            The array.
        """
        return np.full(n, value, float)

    c, e, v = ('nCells',), ('nEdges',), ('nVertices',)
    fields = {
        'indexToCellID': (c, cell + 1),
        'indexToEdgeID': (e, np.arange(nedges) + 1),
        'indexToVertexID': (v, np.arange(nvertices) + 1),
        'nEdgesOnCell': (c, np.full(ncells, 6)),
        'nEdgesOnEdge': (e, np.full(nedges, 10)),
        'cellsOnCell': (c + ('maxEdges',), coc + 1),
        'edgesOnCell': (c + ('maxEdges',), eoc + 1),
        'verticesOnCell': (c + ('maxEdges',), voc + 1),
        'cellsOnEdge': (e + ('TWO',), coe + 1),
        'verticesOnEdge': (e + ('TWO',), voe + 1),
        'edgesOnEdge': (e + ('maxEdges2',), eoe + 1),
        'cellsOnVertex': (v + ('vertexDegree',), cov + 1),
        'edgesOnVertex': (v + ('vertexDegree',), eov + 1),
        'weightsOnEdge': (e + ('maxEdges2',), weights),
        'kiteAreasOnVertex': (v + ('vertexDegree',),
                              full((nvertices, 3), dc**2 * r3 / 12.0)),
        'xCell': (c, xc), 'yCell': (c, yc), 'zCell': (c, full(ncells, 0)),
        'xEdge': (e, xe), 'yEdge': (e, ye), 'zEdge': (e, full(nedges, 0)),
        'xVertex': (v, xv), 'yVertex': (v, yv),
        'zVertex': (v, full(nvertices, 0)),
        'latCell': (c, full(ncells, 0)), 'lonCell': (c, full(ncells, 0)),
        'latEdge': (e, full(nedges, 0)), 'lonEdge': (e, full(nedges, 0)),
        'latVertex': (v, full(nvertices, 0)),
        'lonVertex': (v, full(nvertices, 0)),
        'angleEdge': (e, angle),
        'dcEdge': (e, full(nedges, dc)),
        'dvEdge': (e, full(nedges, dc * r3 / 3.0)),
        'areaCell': (c, full(ncells, dc**2 * r3 / 2.0)),
        'areaTriangle': (v, full(nvertices, dc**2 * r3 / 4.0)),
        'meshDensity': (c, full(ncells, 1)),
    }
    dims = {'nCells': ncells, 'nEdges': nedges, 'nVertices': nvertices,
            'maxEdges': 6, 'maxEdges2': 12, 'TWO': 2, 'vertexDegree': 3}
    attrs = {'on_a_sphere': 'NO', 'sphere_radius': 0.0, 'is_periodic': 'YES',
             'x_period': nx * dc, 'y_period': ny * dc * r3 / 2.0}
    return dims, fields, attrs


def write_mesh(path, nx, ny, dc):
    """Write a doubly periodic planar mesh to a NetCDF file.

    Parameters
    ----------
    path : str
        File to create.
    nx, ny : int
        Number of cells in each row, and number of rows.
    dc : float
        Distance between cell centers in m.
    """
    dims, fields, attrs = make_mesh(nx, ny, dc)
    with netCDF4.Dataset(path, 'w', format='NETCDF3_64BIT_OFFSET') as nc:
        for name, size in dims.items():
            nc.createDimension(name, size)
        for name, (dim, values) in fields.items():
            kind = 'i4' if values.dtype.kind == 'i' else 'f8'
            nc.createVariable(name, kind, dim)[:] = values
        nc.setncatts(attrs)


def layer_interfaces(nlevels, ztop, dz_surface):
    """Heights of layer interfaces that stretch smoothly with height.

    Parameters
    ----------
    nlevels : int
        Number of layers.
    ztop : float
        Height of the model top in m.
    dz_surface : float
        Approximate thickness of the lowest layer in m.

    Returns
    -------
    ndarray
        The nlevels + 1 interface heights in m.
    """
    s = np.linspace(0.0, 1.0, nlevels + 1)
    a = min(1.0, dz_surface * nlevels / ztop)
    return ztop * (a * s + (1.0 - a) * s**2)


def rcemip_sounding(sst, z):
    """Analytic tropical sounding of Wing et al. (2018).

    Parameters
    ----------
    sst : float
        Sea surface temperature in K. The surface humidity is given in the
        paper for 295, 300, and 305 K, and is interpolated between them.
    z : ndarray
        Heights in m.

    Returns
    -------
    psfc : float
        Surface pressure in Pa.
    theta : ndarray
        Potential temperature in K.
    qv : ndarray
        Water vapor mixing ratio in kg/kg.
    """
    psfc, zt, gamma = 101480.0, 15000.0, 0.0067
    q0 = np.interp(sst, [295.0, 300.0, 305.0], [0.0120, 0.01865, 0.0240])
    q = np.where(z <= zt,
                 q0 * np.exp(-z / 4000.0) * np.exp(-(z / 7500.0)**2), 1e-14)
    tv0 = sst * (1.0 + 0.608 * q0)
    tvt = tv0 - gamma * zt
    tv = np.where(z <= zt, tv0 - gamma * z, tvt)
    expo = GRAVITY / (RD * gamma)
    pt = psfc * (tvt / tv0)**expo
    p = np.where(z <= zt, psfc * (np.maximum(tv, tvt) / tv0)**expo,
                 pt * np.exp(-GRAVITY * (z - zt) / (RD * tvt)))
    theta = tv / (1.0 + 0.608 * q) * (1.0e5 / p)**(2.0 / 7.0)
    return psfc, theta, q / (1.0 - q)


def write_sounding(path, sst, u, v, ztop):
    """Write the RCEMIP sounding with a uniform wind.

    Parameters
    ----------
    path : str
        File to create.
    sst : float
        Sea surface temperature in K.
    u, v : float
        Zonal and meridional wind in m/s.
    ztop : float
        Height in m that the sounding has to reach.
    """
    z = np.arange(0.0, ztop + 100.0, 100.0)
    psfc, theta, qv = rcemip_sounding(sst, z)
    with open(path, 'w') as f:
        f.write(f'# RCEMIP analytic sounding for an SST of {sst} K\n')
        f.write('# surface pressure (Pa)\n')
        f.write(f'{psfc}\n')
        f.write('# z (m), theta (K), qv (kg/kg), u (m/s), v (m/s)\n')
        for row in zip(z, theta, qv):
            f.write(f'{row[0]:9.1f} {row[1]:12.6f} {row[2]:14.6e} '
                    f'{u:10.4f} {v:10.4f}\n')


def read_table(path, section, key, columns):
    """Read one row of a parameter table of the Noah land surface scheme.

    Parameters
    ----------
    path : str
        VEGPARM.TBL or SOILPARM.TBL.
    section : str
        Line that starts the part of the file to read.
    key : int
        Category to look up.
    columns : dict
        For each quantity wanted, the position of its column. The category
        itself is column 0.

    Returns
    -------
    dict of float
        The quantities by name.
    """
    with open(path) as f:
        lines = f.read().splitlines()
    start = [line.strip() for line in lines].index(section)
    count = int(lines[start + 1].replace(',', ' ').split()[0])
    for line in lines[start + 2:start + 3 + count]:
        # Some rows of the tables lack a comma between columns
        row = line.split("'")[0].replace(',', ' ').split()
        if row and row[0] == str(key):
            return {name: float(row[i]) for name, i in columns.items()}
    raise ValueError(f'category {key} not found under {section} in {path}')


def land_options(args, tables):
    """Work out the namelist options that describe a land surface.

    Parameters
    ----------
    args : argparse.Namespace
        The parsed command line.
    tables : str
        Directory that holds VEGPARM.TBL and SOILPARM.TBL.

    Returns
    -------
    dict of str
        Options for the single_column record of namelist.init_atmosphere.
    """
    veg = read_table(os.path.join(tables, 'VEGPARM.TBL'), LAND_USE,
                     args.vegetation,
                     {'green': 1, 'snow_albedo': 7, 'albedo': 12})
    soil = read_table(os.path.join(tables, 'SOILPARM.TBL'), 'STAS', args.soil,
                      {'saturation': 4, 'field_capacity': 5, 'wilting': 9})
    skin = args.sst if args.skin_temperature is None else args.skin_temperature
    temps = args.soil_temperature or [skin]
    deep = args.deep_soil_temperature
    wetness = args.soil_wetness or [0.5]
    span = soil['field_capacity'] - soil['wilting']
    moisture = [soil['wilting'] + w * span for w in wetness]
    if max(moisture) > soil['saturation']:
        largest = (soil['saturation'] - soil['wilting']) / span
        fail(f'--soil-wetness {max(wetness)} is more water than soil category '
             f'{args.soil} can hold; it is saturated at {largest:.2f}')
    green = args.green_fraction
    albedo = args.albedo

    def four(values):
        """Format values for the four soil layers.

        Parameters
        ----------
        values : list of float
            One value for all layers, or one for each.

        Returns
        -------
        str
            A Fortran string with four numbers.
        """
        values = values * 4 if len(values) == 1 else values
        return "'" + ' '.join(f'{v:.6g}' for v in values) + "'"

    return {
        'config_scm_land': '.true.',
        'config_scm_vegetation': str(args.vegetation),
        'config_scm_soil': str(args.soil),
        'config_scm_green_fraction':
            str(100.0 * veg['green'] if green is None else green),
        'config_scm_albedo': str(veg['albedo'] if albedo is None else albedo),
        'config_scm_snow_albedo': str(veg['snow_albedo'] / 100.0),
        'config_scm_skin_temperature': str(skin),
        'config_scm_deep_soil_temperature':
            str(temps[-1] if deep is None else deep),
        'config_scm_soil_temperature': four(temps),
        'config_scm_soil_moisture': four(moisture)}


def check_surface_args(p, args):
    """Stop if the options for the surface are not consistent.

    Fills in the defaults of the options for land that do not depend on the
    parameter tables.

    Parameters
    ----------
    p : argparse.ArgumentParser
        Parser with which to report errors.
    args : argparse.Namespace
        The parsed command line, which is modified.
    """
    land_only = ['lsm', 'vegetation', 'soil', 'green_fraction', 'albedo',
                 'skin_temperature', 'soil_temperature',
                 'deep_soil_temperature', 'soil_wetness']
    if args.surface == 'ocean':
        for name in land_only:
            if getattr(args, name) is not None:
                flag = '--' + name.replace('_', '-')
                p.error(f'{flag} requires --surface land')
        return
    if args.slab:
        p.error('--slab is an ocean, and cannot be used with --surface land')
    if args.physics_suite == 'none':
        p.error('--surface land requires physics')
    args.lsm = args.lsm or 'noah'
    args.vegetation = 10 if args.vegetation is None else args.vegetation
    args.soil = 6 if args.soil is None else args.soil
    for name, value, last, excluded in [
            ('vegetation', args.vegetation, 20, EXCLUDED_VEGETATION),
            ('soil', args.soil, 19, EXCLUDED_SOIL)]:
        if value in excluded:
            p.error(f'--{name} {value} is {excluded[value]}, not land that '
                    'this case supports')
        if not 1 <= value <= last:
            p.error(f'--{name} must lie between 1 and {last}')
    if args.green_fraction is not None and not 0 <= args.green_fraction <= 100:
        p.error('--green-fraction is in percent, from 0 to 100')
    if args.albedo is not None and not 0.0 <= args.albedo <= 1.0:
        p.error('--albedo must lie between 0 and 1')
    if args.albedo is not None and args.lsm == 'noahmp':
        p.error('--albedo has no effect with --lsm noahmp, which computes '
                'the albedo from the vegetation and soil')
    for name in ['soil_temperature', 'soil_wetness']:
        values = getattr(args, name)
        if values is not None and len(values) not in (1, 4):
            p.error('--' + name.replace('_', '-') + ' takes 1 or 4 values')
    if args.soil_wetness and min(args.soil_wetness) < 0.0:
        p.error('--soil-wetness must not be negative')


def logical(value):
    """Format a Python bool as a Fortran namelist value.

    Parameters
    ----------
    value : bool
        Value to format.

    Returns
    -------
    str
        '.true.' or '.false.'.
    """
    return '.true.' if value else '.false.'


def edit(src, dst, editor):
    """Copy a text file, passing its contents through a function.

    Parameters
    ----------
    src, dst : str
        Files to read and to write.
    editor : callable
        Function from the old text to the new text.
    """
    with open(src) as f:
        text = f.read()
    with open(dst, 'w') as f:
        f.write(editor(text))


def parse_args(argv=None):
    """Parse the command line.

    Parameters
    ----------
    argv : list of str, optional
        Arguments to parse in place of those of the process.

    Returns
    -------
    argparse.Namespace
        The parsed arguments.
    """
    here = os.path.dirname(os.path.abspath(__file__))
    root = os.path.dirname(here)
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--lat', type=float, required=True,
                   help='latitude in degrees north; sets insolation and f')
    p.add_argument('--lon', type=float, required=True,
                   help='longitude in degrees east; sets local solar time')
    p.add_argument('--case-dir', required=True, help='directory to create')
    p.add_argument('--mpas-root', default=root,
                   help='MPAS tree in which both cores have been built '
                   '(default: this repository)')
    p.add_argument('--init-root', help='tree in which init_atmosphere was '
                   'built, if not --mpas-root')
    p.add_argument('--start', default='2000-03-21_00:00:00',
                   help='start time (default %(default)s)')
    p.add_argument('--days', type=float, default=10.0,
                   help='length of the run (default %(default)s)')
    p.add_argument('--dt', type=float, default=300.0,
                   help='time step in s (default %(default)s)')
    p.add_argument('--output-hours', type=int, default=1,
                   help='hours between history output (default %(default)s)')

    g = p.add_argument_group('grid')
    g.add_argument('--nx', type=int, default=4, help='cells per row')
    g.add_argument('--ny', type=int, default=4, help='rows; must be even')
    g.add_argument('--dx', type=float, default=60000.0,
                   help='cell spacing in m, which the scale-aware physics '
                   'also uses (default %(default)s)')
    g.add_argument('--nlevels', type=int, default=60)
    g.add_argument('--ztop', type=float, default=30000.0)
    g.add_argument('--dz-surface', type=float, default=50.0,
                   help='approximate thickness of the lowest layer in m')

    g = p.add_argument_group('initial state')
    g.add_argument('--sst', type=float, default=300.0,
                   help='surface temperature in K, which also sets the '
                   'default sounding')
    g.add_argument('--sounding', help='sounding file; see README.scm.md')
    g.add_argument('--u', type=float, default=5.0,
                   help='zonal wind of the default sounding in m/s')
    g.add_argument('--v', type=float, default=0.0,
                   help='meridional wind of the default sounding in m/s')

    g = p.add_argument_group('surface and physics')
    g.add_argument('--surface', default='ocean', choices=['ocean', 'land'],
                   help='kind of surface (default %(default)s)')
    g.add_argument('--slab', action='store_true',
                   help='use the slab ocean in place of a fixed SST')
    g.add_argument('--slab-depth', type=float, default=2.5)
    g.add_argument('--slab-qflux', type=float, default=0.0,
                   help='constant heating of the slab in W/m2; negative '
                   'values stand for heat exported by the ocean')
    g.add_argument('--physics-suite', default='mesoscale_reference',
                   choices=['mesoscale_reference', 'convection_permitting',
                            'none'])

    g = p.add_argument_group('land surface, with --surface land')
    g.add_argument('--lsm', choices=['noah', 'noahmp'],
                   help='land surface scheme (default noah)')
    g.add_argument('--vegetation', type=int,
                   help='MODIS land use category (default 10, grassland)')
    g.add_argument('--soil', type=int,
                   help='STATSGO soil category (default 6, loam)')
    g.add_argument('--green-fraction', type=float,
                   help='green vegetation cover in percent (default: from '
                   'the vegetation table)')
    g.add_argument('--albedo', type=float,
                   help='snow-free albedo, for noah only (default: from the '
                   'vegetation table)')
    g.add_argument('--soil-wetness', type=float, nargs='+', metavar='W',
                   help='initial soil moisture, for all layers or for each '
                   'of the four from the top: 0 is the wilting point and 1 is '
                   'field capacity (default 0.5)')
    g.add_argument('--skin-temperature', type=float,
                   help='initial skin temperature in K (default --sst)')
    g.add_argument('--soil-temperature', type=float, nargs='+', metavar='T',
                   help='initial soil temperature in K, for all layers or '
                   'for each of the four (default: the skin temperature)')
    g.add_argument('--deep-soil-temperature', type=float,
                   help='temperature in K below the soil, held fixed '
                   '(default: that of the lowest layer)')

    g = p.add_argument_group('nudging and large-scale forcing')
    g.add_argument('--tau-u', type=float, default=21600.0,
                   help='relaxation time of the wind in s; 0 turns it off')
    g.add_argument('--tau-theta', type=float, default=0.0,
                   help='same for potential temperature (default off)')
    g.add_argument('--tau-qv', type=float, default=0.0,
                   help='same for water vapor (default off)')
    g.add_argument('--no-geostrophic', action='store_true',
                   help='leave out the geostrophic force')
    g.add_argument('--advection', action='store_true',
                   help='add prescribed tendencies of theta and qv')
    g.add_argument('--subsidence', action='store_true',
                   help='add advection by a prescribed vertical velocity')
    args = p.parse_args(argv)
    if not -90.0 <= args.lat <= 90.0:
        p.error('--lat must lie between -90 and 90')
    if args.ny % 2:
        p.error('--ny must be even')
    check_surface_args(p, args)
    return args


def main(argv=None):
    """Create the case directory.

    Parameters
    ----------
    argv : list of str, optional
        Arguments to use in place of those of the process.
    """
    args = parse_args(argv)
    case = os.path.abspath(args.case_dir)
    atm_root = os.path.abspath(args.mpas_root)
    init_root = os.path.abspath(args.init_root or args.mpas_root)
    here = os.path.dirname(os.path.abspath(__file__))

    links = {
        'atmosphere_model': os.path.join(atm_root, 'atmosphere_model'),
        'init_atmosphere_model': os.path.join(init_root,
                                              'init_atmosphere_model')}
    for name in SCRIPTS:
        links[name] = os.path.join(here, name)
    if args.physics_suite != 'none':
        tables = os.path.join(atm_root, 'src', 'core_atmosphere', 'physics',
                              'physics_wrf', 'files')
        if not os.path.isdir(tables):
            fail(f'the physics lookup tables were not found in {tables}')
        for name in sorted(os.listdir(tables)):
            if name.endswith(('.TBL', '.DBL', '_DATA')):
                links[name] = os.path.join(tables, name)
    if args.lsm == 'noahmp':
        links['NoahmpTable.TBL'] = os.path.join(
            atm_root, 'src', 'core_atmosphere', 'physics', 'physics_noahmp',
            'parameters', 'NoahmpTable.TBL')
    if args.physics_suite == 'convection_permitting':
        # Thompson microphysics tables, made by the build_tables program
        for name in THOMPSON_TABLES:
            links[name] = os.path.join(atm_root, name)
    atm_in = os.path.join(atm_root, 'default_inputs')
    init_in = os.path.join(init_root, 'default_inputs')
    needed = list(links.values()) + [
        os.path.join(atm_in, 'namelist.atmosphere'),
        os.path.join(init_in, 'namelist.init_atmosphere')]
    if args.sounding:
        needed.append(args.sounding)
    missing = [f for f in needed if not os.path.isfile(f)]
    if missing:
        fail('these files were not found:\n  ' + '\n  '.join(missing))
    if os.path.isdir(case) and os.listdir(case):
        fail(f'{case} already exists and is not empty')

    land = args.surface == 'land'
    land_init = land_options(args, tables) if land else {}

    os.makedirs(case, exist_ok=True)
    for name, src in links.items():
        os.symlink(src, os.path.join(case, name))

    write_mesh(os.path.join(case, 'scm.grid.nc'), args.nx, args.ny, args.dx)
    zw = layer_interfaces(args.nlevels, args.ztop, args.dz_surface)
    np.savetxt(os.path.join(case, 'zeta_levels.txt'), zw, fmt='%.6f')
    sounding = os.path.join(case, 'scm_sounding.txt')
    if args.sounding:
        shutil.copyfile(args.sounding, sounding)
    else:
        write_sounding(sounding, args.sst, args.u, args.v, args.ztop)

    init_options = {
        'nhyd_model': {'config_init_case': '14',
                       'config_start_time': f"'{args.start}'",
                       'config_stop_time': f"'{args.start}'"},
        'dimensions': {'config_nvertlevels': str(args.nlevels)},
        'vertical_grid': {
            'config_ztop': str(args.ztop),
            'config_specified_zeta_levels': "'zeta_levels.txt'"},
        'single_column': {
            'config_scm_sounding_file': "'scm_sounding.txt'",
            'config_scm_lat': str(args.lat),
            'config_scm_lon': str(args.lon),
            'config_scm_sst': str(args.sst)}}
    init_options['single_column'].update(land_init)

    def edit_init_namelist(text):
        """Set the options of namelist.init_atmosphere.

        Parameters
        ----------
        text : str
            Contents of the default file.

        Returns
        -------
        str
            The edited contents.
        """
        text += '&single_column\n/\n'
        return set_namelist_options(text, init_options, 'namelist')

    edit(os.path.join(init_in, 'namelist.init_atmosphere'),
         os.path.join(case, 'namelist.init_atmosphere'), edit_init_namelist)

    def edit_init_streams(text):
        """Set the file names in streams.init_atmosphere.

        Parameters
        ----------
        text : str
            Contents of the default file.

        Returns
        -------
        str
            The edited contents.
        """
        for stream, name in [('input', 'scm.grid.nc'),
                             ('output', 'scm.init.nc')]:
            text = set_stream_attribute(text, stream, 'filename_template',
                                        name, 'streams.init_atmosphere')
        return text

    edit(os.path.join(init_in, 'streams.init_atmosphere'),
         os.path.join(case, 'streams.init_atmosphere'), edit_init_streams)

    length = datetime.timedelta(seconds=round(args.days * 86400.0))
    hms = str(datetime.timedelta(seconds=length.seconds)).zfill(8)
    geostrophic = not args.no_geostrophic
    physics = {'config_physics_suite': f"'{args.physics_suite}'"}
    if args.physics_suite != 'none':
        # There is no terrain, so no gravity wave drag
        physics.update({
            'config_lsm_scheme': f"'sf_{args.lsm}'" if land else "'off'",
            'config_gwdo_scheme': "'off'"})
    if args.slab:
        physics.update({'config_slab_ocean': '.true.',
                        'config_slab_depth': str(args.slab_depth),
                        'config_slab_qflux': str(args.slab_qflux)})
    atm_options = {
        'nhyd_model': {
            'config_dt': str(args.dt),
            'config_start_time': f"'{args.start}'",
            'config_run_duration': f"'{length.days}_{hms}'",
            'config_len_disp': str(args.dx)},
        'single_column': {'config_single_column': '.true.'},
        'damping': {'config_zd': str(0.75 * args.ztop)},
        'nudging': {
            'config_apply_nudging': '.true.',
            'config_nudging_tau_u': str(args.tau_u),
            'config_nudging_tau_theta': str(args.tau_theta),
            'config_nudging_tau_qv': str(args.tau_qv),
            # Relaxing density would add or remove mass from the column
            'config_nudging_tau_rho': '0.0',
            'config_nudging_geostrophic': logical(geostrophic),
            'config_ls_advection': logical(args.advection),
            'config_ls_subsidence': logical(args.subsidence),
            # Here nudging stands in for large-scale motion, so the
            # convection schemes should see it
            'config_nudging_in_cu_forcing': '.true.'},
        'physics': physics}

    def edit_atm_namelist(text):
        """Set the options of namelist.atmosphere.

        Parameters
        ----------
        text : str
            Contents of the default file.

        Returns
        -------
        str
            The edited contents.
        """
        text += '&single_column\n/\n'
        return set_namelist_options(text, atm_options, 'namelist')

    edit(os.path.join(atm_in, 'namelist.atmosphere'),
         os.path.join(case, 'namelist.atmosphere'),
         edit_atm_namelist)

    attributes = [
        ('input', 'filename_template', 'scm.init.nc'),
        ('restart', 'output_interval', '10_00:00:00'),
        ('output', 'output_interval', f'{args.output_hours:02d}:00:00'),
        ('output', 'filename_interval', 'none'),
        ('output', 'filename_template', 'history.nc'),
        ('output', 'clobber_mode', 'overwrite'),
        ('diagnostics', 'output_interval', 'none'),
        ('lbc_in', 'filename_template', 'scm_forcing.nc'),
        ('lbc_in', 'filename_interval', 'none'),
        ('lbc_in', 'input_interval', '1_00:00:00')]

    def edit_atm_streams(text):
        """Set the stream attributes in streams.atmosphere.

        Parameters
        ----------
        text : str
            Contents of the default file.

        Returns
        -------
        str
            The edited contents.
        """
        for stream, attr, value in attributes:
            text = set_stream_attribute(text, stream, attr, value,
                                        'streams.atmosphere')
        return text

    edit(os.path.join(atm_in, 'streams.atmosphere'),
         os.path.join(case, 'streams.atmosphere'), edit_atm_streams)
    for name in STREAM_LISTS:
        name = 'stream_list.atmosphere.' + name
        shutil.copyfile(os.path.join(atm_in, name), os.path.join(case, name))
    with open(os.path.join(case, 'stream_list.atmosphere.output'), 'a') as f:
        f.write(''.join(name + '\n' for name in EXTRA_OUTPUT))
        if land:
            f.write(''.join(name + '\n' for name in LAND_OUTPUT))

    print(f'Single-column case set up in {case}. Next, in that directory:')
    print('  1. ./init_atmosphere_model')
    print('  2. ./write_scm_forcing.py scm.init.nc')
    print('  3. ./atmosphere_model')
    print('  4. ./extract_scm_column.py history.nc -o column.nc')


if __name__ == '__main__':
    sys.exit(main())
