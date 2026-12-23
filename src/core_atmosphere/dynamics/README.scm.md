# Running MPAS-Atmosphere as a single column

A single-column run uses the full dynamical core and physics on a small, doubly
periodic, planar mesh of hexagons in which every cell holds the same column. The
user gives one latitude and longitude, which set the insolation, the local time,
and the Coriolis parameter. The surface is ocean, with a fixed or slab
temperature. Everything that horizontal gradients would do is prescribed.


## Quick start

Build both cores, then from `scripts/` (needs Python with `numpy` and `netCDF4`):

```
./setup_scm_case.py --lat 15 --lon 0 --case-dir /path/to/my_scm
cd /path/to/my_scm
./init_atmosphere_model
./write_scm_forcing.py scm.init.nc
./atmosphere_model
./extract_scm_column.py history.nc -o column.nc
```

`setup_scm_case.py --help` lists the options. The defaults are a 4 x 4 mesh, 60
levels up to 30 km, the RCEMIP sounding for a 300-K SST, a 5 m/s zonal wind, and
the `mesoscale_reference` suite. `--dx` (60 km) sets both the mesh spacing and
`config_len_disp`, the grid spacing that the scale-aware physics assumes.

If the two cores were built in separate trees, give the second with
`--init-root`.


## Pieces

| Piece | Where |
| --- | --- |
| Mesh, namelists, streams | `scripts/setup_scm_case.py` |
| Initial state from a sounding | `config_init_case = 14`, `&single_column` in `namelist.init_atmosphere` |
| Columns kept identical | `config_single_column`, `mpas_atm_single_column.F` |
| Geostrophic wind, advection, subsidence | `mpas_atm_nudging.F` |
| Forcing file | `scripts/write_scm_forcing.py`, read by the `lbc_in` stream |
| Slab ocean and Q-flux | `config_slab_ocean`, `config_slab_qflux` |


## Sounding file

Lines that start with `#` are skipped. The first line of data is the surface
pressure in Pa. Each further line holds height (m), potential temperature (K),
water vapor mixing ratio (kg/kg), and zonal and meridional wind (m/s), in order
of increasing height.


## Keeping the columns identical

Identical columns do not stay identical by themselves. Round-off differs from
cell to cell, and moist instability amplifies it: with full physics over a 300-K
ocean at 60-km spacing, the spread in potential temperature was 1e-12 K for the
first 6 hours, 0.9 K at 12 hours, and 3 K at 15 hours. From then on the domain
is a 16-cell three-dimensional model with convection of its own.

`config_single_column = .true.`, which the setup script turns on, replaces the
state by its horizontal mean once per time step. The columns are then identical
to the last bit. `extract_scm_column.py` checks this for each run.


## Large-scale forcing

All options are in the `nudging` record, need `config_apply_nudging = .true.`,
and read the `lbc_in` stream.

| Option | Setup flag | Effect |
| --- | --- | --- |
| `config_nudging_tau_u`, `_theta`, `_qv` | `--tau-u` etc. | Relaxation toward target profiles |
| `config_nudging_geostrophic` | on unless `--no-geostrophic` | Pressure gradient force that balances the target wind |
| `config_ls_advection` | `--advection` | Adds `theta_adv` and `qv_adv` |
| `config_ls_subsidence` | `--subsidence` | Adds `-w d/dz` of theta, qv, and wind |
| `config_nudging_in_cu_forcing` | always on | Convection schemes count nudging as large-scale forcing |

By default only the wind is relaxed, over 6 hours, together with the geostrophic
force. Profiles are given to `write_scm_forcing.py` as text tables:

```
z      w       theta_adv
0      0.0    -1.0e-5
2000  -0.005  -1.0e-5
15000  0.0     0.0
```

`--profile 0:a.txt --profile 48:b.txt` makes the forcing vary linearly from one
to the other over 48 hours. To resolve changes shorter than a day, first shorten
the `input_interval` of `lbc_in` in `streams.atmosphere`.

* **Wind relaxation is not a substitute for the geostrophic force.** The model
  applies the Coriolis force to the full wind. At 30 degrees with a 6-hour
  timescale and no geostrophic force, relaxation alone settles at 54% of the
  target speed, turned by 58 degrees.
* **Do not relax density.** `config_nudging_tau_rho` is set to 0, since relaxing
  it would add and remove mass.
* **`u_init` and `v_init` must be zero** with `config_nudging_geostrophic`, and
  init case 14 sets them so. The dynamics treats them as a constant geostrophic
  wind, and the two forces would add.
* **The column expands and contracts.** Heating lifts the air above it, so the
  resolved vertical velocity is not zero. A prescribed heating therefore changes
  theta by the expected amount at fixed *mass* (or pressure), not at fixed height.
* **Subsidence is not in the model's `w`.** The convection schemes also take `w`
  as an input, for example in the closures of Grell-Freitas. They see the
  prescribed tendencies, but not the prescribed velocity.


## Slab ocean

`--slab` replaces the fixed SST. `--slab-qflux` is a constant heating of the slab
in W/m2; a negative value stands for heat that the ocean carries away. A column
has no other way to export energy, so a tropical column without a Q-flux or a
drying and cooling tendency will drift warm. See
[README.slab_ocean.md](../physics/README.slab_ocean.md).


## Tests

Run with gfortran 13 and MPICH on the 4 x 4 mesh, in double precision unless
noted. "Original" is the code before single-column support was added.

| Test | Result |
| --- | --- |
| Inertial oscillation at 30 degrees, 5 m/s away from a geostrophic wind | Period 23.935 h, as expected; departs from the exact solution by 0.015% of the amplitude in 2 days |
| Same with 6-hour relaxation | Decays to 1.78% in 24 h; exact is 1.83%, and the 300-s time step explains the difference |
| Prescribed advection of theta and qv, no physics, 1 day | -1.00 to -1.01 K at fixed mass (expected -1.00); qv within 0.1% |
| Subsidence of 5 mm/s on linear profiles, 1 day | theta, qv, and wind within 1% |
| Ascent of 5 mm/s on linear profiles, 1 day | theta, qv, and wind within 6% |
| Advection that changes over 24 h, 2 days | Applied tendency follows the linear ramp and then stays constant |
| Friction at the equator, 6 h | Surface wind slows from (10, 4) to (6.2, 2.5) m/s without turning; the original gives (10.1, -28.7) |
| Fixed SST, full physics, 10 days | Columns identical to the last bit; also with 2 MPI tasks, which match 1 task exactly, and in single precision |
| `convection_permitting` suite, 3 km, 12 h | Runs; columns identical |
| Slab, 3 days, with and without a -50 W/m2 Q-flux | Energy budget closes to 1e-10 W/m2, and to 0.015 W/m2 in single precision |
| Restart after 12 h, fixed SST and slab | Identical to an uninterrupted run |
| Longitude 0 and 90 E | Surface sunlight peaks at 12 and 06 UTC |
| New options off, no physics, nudging on | Identical to the original |
| New options off, full physics | Identical to the original for 1 h and within round-off for 12 h; the unconstrained columns then diverge |

The upper and lower six levels or so are left out of the advection and vertical
motion comparisons.

A single column with full physics is sensitive: round-off alone changed
individual levels by 1 to 2 K after a day, and the slab temperature by 0.06 K
after 3 days. Compare averages over long runs or ensembles, not single
realizations.


## Limitations

* Ocean surfaces only. There is no land surface or prescribed surface flux.
* Subsidence uses first-order upwind differences, which diffuse with a
  coefficient of `|w| dz / 2`. It does not act on condensate or number
  concentrations.
* OpenACC builds stop with an error if the new options are on.
* Runs longer than 10 days and the CMake build have not been tested.
* The `convection_permitting` suite needs the Thompson tables that
  `build_tables` makes, in the top directory of the MPAS tree.


## Related fixes in the shared code

* `init_dirs_forphys` now takes east and north as the x and y directions on
  planar meshes. It used the directions on a sphere at the cell's latitude and
  longitude, so the physics' wind tendencies pointed the wrong way: in a test at
  the equator, surface friction accelerated the wind to 29 m/s in 6 hours. This
  changes the results of any planar run with physics that affects the wind.
* Not changed: where `u_init` and `v_init` are projected onto edges, the term in
  `v_init` has the wrong sign, in both the dynamics and the idealized LES case
  (init case 10). It matters only when `v_init` is not zero.
