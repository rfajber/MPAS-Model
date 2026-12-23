# Running MPAS-Atmosphere as a single column

A single-column run uses the full dynamical core and physics on a small, doubly
periodic, planar mesh of hexagons in which every cell holds the same column. The
user gives one latitude and longitude, which set the insolation, the local time,
and the Coriolis parameter. The surface is ocean, with a fixed or slab
temperature, or land, with an interactive land surface scheme. Everything that horizontal gradients would do is prescribed.


Contents: [Build](#build) | [Quick start](#quick-start) |
[Setup options](#setup-options) | [Example](#example-a-forced-slab-ocean-column) |
[Output](#output) | [Restarting](#restarting) | [Pieces](#pieces) |
[Sounding file](#sounding-file) |
[Identical columns](#keeping-the-columns-identical) |
[Large-scale forcing](#large-scale-forcing) | [Slab ocean](#slab-ocean) |
[Land surface](#land-surface) |
[Tests](#tests) | [Limitations](#limitations) |
[Related fixes](#related-fixes-in-the-shared-code)


## Build

Build both cores in the top directory of the MPAS tree. `PNETCDF` must point to
a PnetCDF library built with the same MPI library as MPAS. For gfortran:

```
make -j4 gnu CORE=atmosphere AUTOCLEAN=true
make -j4 gnu CORE=init_atmosphere AUTOCLEAN=true
```

`AUTOCLEAN=true` lets the second core be built in the same tree as the first; both
executables remain. Rebuild both cores when coming from a branch without
single-column support, because the Registry of each has changed. For the
`convection_permitting` suite, also run `./build_tables` once in that directory.

The scripts need Python 3 with `numpy` and `netCDF4`. The mesh is generated, so
no mesh file has to be downloaded.


## Quick start

From `scripts/`:

```
./setup_scm_case.py --lat 15 --lon 0 --case-dir /path/to/my_scm
cd /path/to/my_scm
./init_atmosphere_model
./write_scm_forcing.py scm.init.nc
./atmosphere_model
./extract_scm_column.py history.nc -o column.nc
```

This runs 10 days of radiative-convective equilibrium over a 300-K ocean, which
took about 2.5 minutes on one core. One MPI task is enough for 16 cells.

The forcing step is needed in every run, even without large-scale forcing: the
file it writes also holds the target and geostrophic wind.


## Setup options

`--lat`, `--lon`, and `--case-dir` are required. `setup_scm_case.py --help` gives
the full list.

| Option | Default | Meaning |
| --- | --- | --- |
| `--start`, `--days` | `2000-03-21_00:00:00`, 10 | Start (UTC) and length of the run |
| `--dt` | 300 | Time step, s; shorten it along with `--dx` |
| `--output-hours` | 1 | Hours between output |
| `--nx`, `--ny` | 4, 4 | Cells per row, and rows; `ny` must be even |
| `--dx` | 60000 | Mesh spacing, m; also sets `config_len_disp`, the grid spacing that the scale-aware physics assumes |
| `--nlevels`, `--ztop`, `--dz-surface` | 60, 30000, 50 | Number of levels, model top (m), and thickness of the lowest layer (m) |
| `--surface` | `ocean` | `ocean` or `land`; the options for land are [below](#land-surface) |
| `--sst` | 300 | Sea surface temperature, K; the initial value with `--slab`, and the initial skin temperature over land |
| `--sounding` | RCEMIP sounding for `--sst` | Initial profiles from a file |
| `--u`, `--v` | 5, 0 | Uniform wind of the default sounding, m/s; ignored with `--sounding` |
| `--slab`, `--slab-depth`, `--slab-qflux` | off, 2.5, 0 | Slab ocean, its depth (m), and its Q-flux (W/m2) |
| `--physics-suite` | `mesoscale_reference` | Also `convection_permitting` or `none` |
| `--tau-u`, `--tau-theta`, `--tau-qv` | 21600, 0, 0 | Relaxation times, s; 0 turns relaxation off |
| `--no-geostrophic` | | Leave out the geostrophic force |
| `--advection`, `--subsidence` | off | Large-scale forcing |
| `--mpas-root`, `--init-root` | this repository | Trees in which the cores were built, if elsewhere |

Anything else can be changed in the namelist and streams files of the case
directory before running.


## Example: a forced slab-ocean column

A column in the tropics whose slab ocean exports 50 W/m2, with subsidence and
advective cooling in the troposphere. Write the profiles to `forcing.txt`:

```
z      w       theta_adv
0      0.0    -1.0e-5
2000  -0.005  -1.0e-5
15000  0.0     0.0
```

Then set up and run the case:

```
./setup_scm_case.py --lat 15 --lon 0 --days 2 --slab --slab-qflux -50 \
    --advection --subsidence --case-dir /path/to/forced
cd /path/to/forced
./init_atmosphere_model
./write_scm_forcing.py scm.init.nc --profile /path/to/forcing.txt
./atmosphere_model
./extract_scm_column.py history.nc -o column.nc
```

The profiles have an effect only if the matching flags, here `--advection` and
`--subsidence`, were given at setup. These numbers illustrate the format and are
not a tuned case.


## Output

`history.nc` holds all cells. `column.nc` holds the first one, without the mesh,
after a check that the columns agree. Useful fields:

| Field | Meaning |
| --- | --- |
| `theta`, `qv`, `qc`, `pressure`, `zgrid` | State, and heights of the layer interfaces |
| `uReconstructZonal`, `uReconstructMeridional` | Wind |
| `w` | Resolved vertical velocity; does not include prescribed subsidence |
| `rainc`, `rainnc` | Accumulated rain from the convection scheme and the microphysics, mm |
| `sst`, `hfx`, `lh`, `swdnb`, `swupb`, `lwdnb`, `lwupb` | Surface temperature and energy fluxes |
| `slab_energy_input` | Accumulated energy taken up by the slab, J/m2 |
| `nudging_dtheta`, `nudging_dqv` | Tendencies from relaxation |
| `ls_dtheta`, `ls_dqv` | Tendencies from prescribed advection and subsidence |
| `rthdynten`, `rqvdynten` | Large-scale forcing seen by the convection scheme |


## Restarting

Restart files are written every 10 days; change the `output_interval` of the
`restart` stream in `streams.atmosphere` if needed. To restart, set in
`namelist.atmosphere`:

- `config_do_restart = true`
- `config_start_time` to the time of the restart file
- `config_run_duration` to the remaining time

**Rename `history.nc` first**, because the restarted run overwrites it. Keep the
original `scm_forcing.nc`: `write_scm_forcing.py` counts the hours of its profiles
from `config_start_time`, so running it again after this change would shift them.
Choose `--days` long enough at setup for the forcing file to cover the whole run.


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
force. Profiles are given to `write_scm_forcing.py` as text tables like the one in
the example above. The first line names the columns:

| Column | Meaning |
| --- | --- |
| `z` | Height, m; required, and increasing |
| `theta`, `qv` | Targets for relaxation, K and kg/kg |
| `u`, `v` | Target wind and geostrophic wind, m/s |
| `w` | Large-scale vertical velocity, m/s |
| `theta_adv`, `qv_adv` | Large-scale tendencies, K/s and kg/kg/s |

Columns that are left out take the initial profile, or zero for `w` and the
tendencies. Values are interpolated in height, and held constant beyond the first
and last heights.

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


## Land surface

```
./setup_scm_case.py --surface land --lat 40 --lon 0 --days 2 \
    --start 2010-07-01_00:00:00 --sounding /path/to/sounding.txt \
    --case-dir /path/to/my_land
```

The remaining steps are those of the [quick start](#quick-start). **Give a
sounding.** The default one is tropical ocean air, which over land soon makes
clouds and rain.

| Option | Default | Meaning |
| --- | --- | --- |
| `--lsm` | `noah` | Land surface scheme: `noah` or `noahmp` |
| `--vegetation` | 10, grassland | MODIS land use category, 1 to 20; not 13 (urban), 15 (ice), or 17 (water) |
| `--soil` | 6, loam | STATSGO soil category, 1 to 19; not 14 (water) or 16 (ice) |
| `--green-fraction` | from `VEGPARM.TBL` | Green vegetation cover, percent, rounded to a whole number |
| `--albedo` | from `VEGPARM.TBL` | Snow-free albedo; `noah` only |
| `--soil-wetness` | 0.5 | Initial soil moisture: 0 is the wilting point and 1 is field capacity |
| `--skin-temperature` | `--sst` | Initial skin temperature, K |
| `--soil-temperature` | skin temperature | Initial soil temperature, K |
| `--deep-soil-temperature` | that of the lowest layer | Fixed temperature below the soil, K |

`--soil-wetness` and `--soil-temperature` take one value, or four from the top
layer down. The layers are 0.1, 0.3, 0.6, and 1 m thick. The categories are listed
in `VEGPARM.TBL` (under `MODIFIED_IGBP_MODIS_NOAH`) and `SOILPARM.TBL` in the case
directory. The options become `config_scm_*` in `namelist.init_atmosphere`, where
soil moisture is a volumetric water content.

* **The latitude and longitude do not select a real surface.** They set only the
  insolation, local time, and Coriolis parameter. Vegetation and soil are what the
  options say.
* **Initial soil moisture controls the result.** On a clear July day at 40 N,
  going from `--soil-wetness 0` to `1` lowered the maximum skin temperature from 55
  to 35 C and the maximum boundary layer height from 3400 to 1470 m. The deep
  layers take months or longer to forget their initial state.
* **The energy budget is not closed.** Both schemes hold the temperature below the
  soil fixed, which makes it a source or sink of heat. Water that drains from the
  soil is lost.
* **The choice of scheme matters.** On the same day the maximum latent heat flux
  was 467 W/m2 with Noah and 152 W/m2 with Noah-MP, for the same soil moisture.
* **Noah-MP takes less from the options.** It computes the albedo from its own
  parameters, and takes the leaf area from a monthly table.
* **The sign of `grdflx` differs.** The heat flux into the soil by day is negative
  in Noah and positive in Noah-MP.
* The greenness and albedo do not vary with the season. There is no snow at the
  start, but it can fall.

Land runs also write `sfc_albedo`, `z0`, `lai`, `grdflx`, `canwat`, `smstot`,
`sfcrunoff`, `udrunoff`, and `noahres` to `history.nc`, beside the soil state
`tslb`, `smois`, and `sh2o`, and `skintemp`. Ignore `sst` over land.


## Tests

Run with gfortran 13 and MPICH on the 4 x 4 mesh, in double precision unless
noted. "Original" is the code before single-column support was added. The clear day
over land is 1 July at 40 N, from the default sounding with 45% of its water vapor.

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
| Land, Noah and Noah-MP, 10 days | Columns identical to the last bit; also for 18 h in single precision, and for 1 day with 2 MPI tasks (Noah), which match 1 task exactly |
| Land, restart after 12 h, both schemes | Identical to an uninterrupted run |
| Land, water budget of soil and canopy over 1 rainy day | Closes to 0.0025 mm with Noah and 1e-5 mm with Noah-MP, for about 4.5 mm of rain |
| Land, clear day, time steps of 30, 60, 120, and 300 s | Noah: maximum skin temperature within 0.1 K, latent heat flux within 1 W/m2. Noah-MP, 30 and 300 s only: 0.7 K and 4 W/m2, and sensible heat flux 10% lower at 300 s |
| Land, 8 other vegetation categories and 5 other soils, clear day | Run for 18 h; maximum skin temperature 37 to 49 C |
| Land, frozen soil at 268 K, 60 N, both schemes | Runs for 18 h; the top layer thaws |
| New options off, no physics, nudging on | Identical to the original |
| New options off, full physics | Identical to the original for 1 h and within round-off for 12 h; the unconstrained columns then diverge |

The upper and lower six levels or so are left out of the advection and vertical
motion comparisons.

A single column with full physics is sensitive: round-off alone changed
individual levels by 1 to 2 K after a day, and the slab temperature by 0.06 K
after 3 days. Compare averages over long runs or ensembles, not single
realizations.


## Limitations

* Surface fluxes cannot be prescribed. Land has no terrain, urban area, land ice, or
  initial snow.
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
