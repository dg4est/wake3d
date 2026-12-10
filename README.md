```shell
__/\\\______________/\\\_____/\\\\\\\\\_____/\\\________/\\\__/\\\\\\\\\\\\\\\_____/\\\\\\\\\\___/\\\\\\\\\\\\____
 _\/\\\_____________\/\\\___/\\\\\\\\\\\\\__\/\\\_____/\\\//__\/\\\///////////____/\\\///////\\\_\/\\\////////\\\__
  _\/\\\_____________\/\\\__/\\\/////////\\\_\/\\\__/\\\//_____\/\\\______________\///______/\\\__\/\\\______\//\\\_
   _\//\\\____/\\\____/\\\__\/\\\_______\/\\\_\/\\\\\\//\\\_____\/\\\\\\\\\\\_____________/\\\//___\/\\\_______\/\\\_
    __\//\\\__/\\\\\__/\\\___\/\\\\\\\\\\\\\\\_\/\\\//_\//\\\____\/\\\///////_____________\////\\\__\/\\\_______\/\\\_
     ___\//\\\/\\\/\\\/\\\____\/\\\/////////\\\_\/\\\____\//\\\___\/\\\_______________________\//\\\_\/\\\_______\/\\\_
      ____\//\\\\\\//\\\\\_____\/\\\_______\/\\\_\/\\\_____\//\\\__\/\\\______________/\\\______/\\\__\/\\\_______/\\\__
       _____\//\\\__\//\\\______\/\\\_______\/\\\_\/\\\______\//\\\_\/\\\\\\\\\\\\\\\_\///\\\\\\\\\/___\/\\\\\\\\\\\\/__
        ______\///____\///_______\///________\///__\///________\///__\///////////////____\/////////_____\////////////___
```

## Getting Started

WAKE3D is written in C++20 and needs CMake 3.20+ and an MPI C++ compiler. On
Derecho, build everything (wake3d, the solvers, TIOGA, Ascent) in the same
environment:

```shell
module restore wake3d
./configure.sh -go            # release build: builds/wake3d_release, install/wake3d_release
./configure.sh -go --debug    # debug build
./configure.sh -go --sanitize # debug build with AddressSanitizer/LeakSanitizer/UBSan
```

or with CMake directly:

```shell
cmake -S . -B build -DCMAKE_CXX_COMPILER=mpicxx [-DWAKE3D_SANITIZE=ON]
cmake --build build -j
./build/bin/wake3d_unit_tests
```

Run with `mpiexec -n <ranks> wake3d.mpi [input.wake3d]`.

### Input file

The input format is unchanged: one `key: value` per line, text after `#` is a
comment, and values may be separated by spaces or commas. The input file is
read once by rank 0 and broadcast, and it is re-read during the run when it is
modified (`regrid_interval`, `plot_interval`, `number_time_steps`, `ncyc`,
`variable_ncyc_flag` and the overset verbosity keys).

Changes from the C driver:

* Unknown keywords (for example the typo `retart_counter:`) and repeated
  keywords are reported at startup. A value that is not a number where one is
  expected is an error.
* `regrid_interval: 0` and `plot_interval: 0` mean "never" (they used to
  divide by zero).
* `overset_verbose_flag: <mask>` with a positive mask is now used as the TIOGA
  verbosity mask (it used to be ignored); `-1` still turns everything on.
* A rank that belongs to no group (more ranks than the groups add up to) is an
  error.
* `solver_shutdown: 0|1` (default 1): call the solver's optional
  `driver_interface_shutdown` at the end of the run, so that the solver frees
  its memory. TIOGA's memory is freed with `tioga_delete_`.
* `visit_so_file:` is ignored: VisIt Libsim support was removed. In-situ
  visualization now uses Ascent (`insitu_so_file:`, see below).
* The driver's exchanges between near-body and off-body ranks (IGBP gathers,
  p4est point search) only involve the ranks whose grids overlap, and the
  input file is no longer read or checked by every rank.

### Abutting meshes (composite bodies)

Meshes that share a boundary, instead of overlapping, are registered with
TIOGA as one composite body: for example a tower mesh whose base stands on
the off-body ground plane, or two blocks that meet at a face. TIOGA then
searches their cells with a wider tolerance, so that points lying on the
shared boundary find a donor, and it does not report their wall nodes there
as holes. The C driver had this hard-coded (two body tags, tolerance 1e-6);
here it is read from the input file:

```
number_composite_bodies: 1      # default 0: none
composite0: 2 3 4               # <n> <group> ... : the n groups of body 0
composite_dominance0: 0 0       # optional, one per group: 1 = its cells always win as donors
composite_search_tol0: 1.0e-6   # optional donor search tolerance (default 1.0e-6)
```

Every mesh (body tag) of a listed group belongs to the body. TIOGA applies
the tolerance to a donor cell's interpolation weights, so it is relative to
the cell size, and as a distance in its bounding-box search. This needs a TIOGA with `tioga_register_composite_body_`
(searchTol and dominance flags); the driver stops with an error otherwise.

## In-situ visualization (Ascent)

`libwake3d_insitu.so` sends every rank's mesh and solution to
[Ascent](https://github.com/Alpine-DAV/ascent) while the simulation runs, and
writes slices, isosurfaces, clipped regions and whole volumes as Blueprint
HDF5 extracts (VisIt's Blueprint reader, ParaView) and as rendered images.
Build it with Ascent installed (on Derecho:
`codes/ascent-install/view`, built by spack from `codes/ascent-env`):

```shell
module restore wake3d
cmake -S . -B build -DCMAKE_C_COMPILER=mpicc -DCMAKE_CXX_COMPILER=mpicxx \
      -DWAKE3D_INSITU=ON -DCMAKE_PREFIX_PATH=<ascent install>
```

and turn it on in `input.wake3d`:

```
insitu_so_file: <build>/lib/libwake3d_insitu.so
insitu_input_file: input.insitu      # optional; the default is input.insitu
```

**All in-situ settings are in their own file**, `input.insitu` (see
`example/input.insitu`), in the same `key: value` style. The file is checked
at every time step and re-read when it changes, so geometries can be added,
removed or changed while the simulation runs; a change is read once the file
is a second old. An edit with an error is reported with its line number and
the previous settings are kept (so is a deleted file); a missing file at the
start means no visualization until it is created.

The settings follow FUN3D's sampling geometries: global settings (output
directory, `gamma`, overset blanking, high-order refinement, default
variables), then any number of `geometry: <type>` sections (`volume`,
`plane`, `isosurface`, `threshold`, `box`, `sphere`, and `actions` for an
Ascent actions file), each with its own `frequency` (`-1`: last step only),
step range, variables and outputs. Every geometry runs as its own Ascent
execution, so one that fails or finds nothing (a contour value outside the
field) does not stop the others. Visualization errors never stop the
simulation.

Variables: the conservative variables (`density`, `momentum`, `energy`),
`velocity`, `pressure`, `mach`, `iblank` (per cell: 1 field, -1 fringe, 0
hole), `group` and `rank` (the wake3d group and MPI rank of each cell: Ascent
renumbers the domains it writes), `vorticity` and `qcriterion` (computed by
Ascent), and the solver's raw fields `field0`, `field1`, ...
Overset hole cells (and, with `blanking: hole_fringe`, fringe cells) are left
out. High-order cells (dg4est) are sampled at uniformly spaced points of
their natural coordinates through the solver's `create_donor_frac` callback
and split into linear sub-cells (`high_order_refinement`, default the
polynomial degree).

The C interface is `insitu/include/wake3d_insitu.h`.

### Regression tests

`tests/regression/setup_cases.sh` sets up four 2D cases (cylinder, cylinder
with AMR and IGBP regrids, cylinder with `regrid_surface`, isentropic vortex);
`tests/regression/run_regression.pbs` runs them with two drivers and
`tests/regression/compare.sh` compares the TIOGA statistics and every output
file of the two runs.

## Two-dimensional overset

`dimension: 2` in `input.wake3d` (default 3) runs 2D meshes. Every group's solver
must then be 2D, and TIOGA must provide `tioga_init_dim_`. wake3d initializes TIOGA
with it and registers the 2D grids as triangles and quadrilaterals.

### Solver mesh interface

A solver describes its mesh with three calls, the same in 2D and 3D:

```c
/* mesh shape: body tag, space dimension (2 or 3), nodes, wall and outer
 * boundary nodes, number of cell blocks */
void driver_interface_get_mesh(int *body_tag, int *dim, int *nnode,
                               int *nwbc, int *nobc, int *ncell_types);

/* cell block k = 1..ncell_types: vertices per cell, number of cells,
 * cell nodes (1-based, nv per cell) */
void driver_interface_get_cells(int *k, int *nv, int *ncell, int **conn);

/* solution, coordinates (dim per node), node iblank, boundary nodes,
 * cell iblank and the five high-order callbacks (NULL if not high order) */
void driver_interface_get_pointers(double **soln, double **xgeom, int **iblank,
                                   int **iwbcnode, int **iobcnode, int **iblank_cell,
                                   void **corn, void **crrn, void **dit,
                                   void **cdf, void **crc);
```

A solver lists only the cell types it has, one block per type. The vertex count
and the dimension give the type: in 2D 3 is a triangle and 4 a quadrilateral
(counterclockwise); in 3D 4, 5, 6 and 8 are tetrahedra, pyramids, prisms and
hexahedra. In 2D the high-order callbacks take and return 2 coordinates per point.

A solver without these calls is read through `driver_interface_get_data` and
`driver_interface_set_pointers` and is taken to be 3D. A solver whose dimension
differs from `dimension:` stops the run.

`number_fields:` sets the number of solution fields exchanged per point (default
`dimension + 2`, the compressible flow variables). `atm_group` and the VisIt
extraction are 3D only.

`example/overset2d/setup_case.py` sets up two cases with dg4est 2D in both groups
(a Cartesian off-body grid and an unstructured near-body grid): a cylinder, and
an isentropic vortex convecting out of a near-body block (dg4est reports the error
against the exact solution; `--single` gives the background grid alone for
comparison):

```shell
python3 example/overset2d/setup_case.py cylinder run_cyl --dg4est <dg4est source> \
    --dg4est-lib <dir of libdg4est2d.so> --tioga-lib <dir of libtioga.so> -p 2
cd run_cyl && mpiexec -n 4 <wake3d.mpi> input.wake3d
```

## Off-body refinement around the near-body surfaces

By default the off-body solver refines its grid around the inter-grid boundary
points of the near-body grids, which wake3d gathers from the solvers. With

```
regrid_surface: 1
```

in `input.wake3d` it refines around the near-body outer (overset) boundary
surfaces instead, in 2D and 3D:

* Each near-body rank extracts the faces of its partition whose nodes are all
  outer boundary nodes (segments in 2D), with a spacing `h` per node: the mean
  length of its face edges. They are registered with TIOGA as a coupling mesh.
* The off-body solver (dg4est, through `driver_interface_surface_regrid`) asks,
  once per refinement pass, for the distance from its cell centers to the
  surface and the spacing there: a TIOGA nearest-projection mapping, collective
  over all ranks. A cell within `regrid_point_scale * h` of the surface is refined
  to `max_amr_level`, one within `regrid_point_scale * regrid_point_scale_cf * h`
  to `max_amr_level - 1`; passes repeat until no cell is refined, and the cells of
  these bands are not coarsened. dg4est needs `regrid_points: 1`.

It needs a TIOGA with coupling meshes (`tioga_register_coupling_mesh_`) and an
off-body solver with `driver_interface_surface_regrid`; wake3d stops at startup
otherwise.
