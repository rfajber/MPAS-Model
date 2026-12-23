#!/usr/bin/env python3
"""Check that the columns of a single-column run agree, and extract one.

    ./extract_scm_column.py history.nc -o column.nc

The columns of a single-column run start out identical and should stay so. For
each field on cells, this finds the largest difference between columns at any
time and level, relative to the largest magnitude of the field, and fails if
it exceeds --tol. The first column is then written out, without the mesh. The
wind on edges is left out; use uReconstructZonal and uReconstructMeridional.
"""

import argparse
import sys

import netCDF4
import numpy as np

MESH = ('xCell', 'yCell', 'zCell', 'indexToCellID', 'cellsOnCell',
        'edgesOnCell', 'verticesOnCell', 'nEdgesOnCell', 'areaCell')
# These can be zero but for round-off when the columns agree. Differences are
# taken relative to at least these magnitudes.
SCALES = {'divergence': 1.0e-4, 'w': 1.0e-2, 'uReconstructZonal': 1.0,
          'uReconstructMeridional': 1.0}


def column_spread(values, axis, floor=0.0):
    """Largest difference between columns relative to the largest magnitude.

    Parameters
    ----------
    values : ndarray
        Field to check.
    axis : int
        Axis that runs over cells.
    floor : float, optional
        Smallest magnitude to compare the differences with.

    Returns
    -------
    float
        The relative spread, or 0 for a field that is zero everywhere. NaN
        if the field holds values that are not finite.
    """
    if not np.all(np.isfinite(values)):
        return np.nan
    scale = max(np.abs(values).max(), floor)
    if scale == 0.0:
        return 0.0
    return np.ptp(values, axis=axis).max() / scale


def main(argv=None):
    """Check the columns and write the first one.

    Parameters
    ----------
    argv : list of str, optional
        Arguments to use in place of those of the process.

    Returns
    -------
    int
        0 if the columns agree, and 1 if they do not.
    """
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('history', help='history file')
    p.add_argument('-o', '--output', help='file to write the column to')
    p.add_argument('--tol', type=float, default=1e-5,
                   help='largest relative spread allowed (default '
                   '%(default)s)')
    args = p.parse_args(argv)

    spreads = {}
    out = None
    with netCDF4.Dataset(args.history) as nc:
        if args.output:
            out = netCDF4.Dataset(args.output, 'w')
        for name, var in nc.variables.items():
            on_cells = 'nCells' in var.dimensions
            mesh_only = {'nEdges', 'nVertices'} & set(var.dimensions)
            if name in MESH or mesh_only:
                continue
            values = var[:]
            dims = var.dimensions
            if on_cells:
                axis = dims.index('nCells')
                if var.dtype.kind == 'f':
                    spreads[name] = column_spread(
                        np.asarray(values), axis, SCALES.get(name, 0.0))
                values = np.take(values, 0, axis=axis)
                dims = dims[:axis] + dims[axis + 1:]
            if out is not None:
                for dim, size in zip(dims, np.shape(values)):
                    if dim not in out.dimensions:
                        out.createDimension(dim, size)
                new = out.createVariable(name, var.dtype, dims)
                new[:] = values
                new.setncatts({k: var.getncattr(k) for k in var.ncattrs()
                               if k != '_FillValue'})
    if out is not None:
        out.close()

    bad = {k: s for k, s in spreads.items() if not s <= args.tol}
    worst = sorted(spreads, key=lambda k: -np.nan_to_num(spreads[k], nan=9e9))
    print('Largest relative differences between columns:')
    for name in worst[:5]:
        print(f'  {name:24s} {spreads[name]:.2e}')
    if bad:
        print(f'{len(bad)} fields exceed the tolerance of {args.tol}: the run '
              'is not acting as a single column')
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
