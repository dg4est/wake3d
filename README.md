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
* `group<g>: <solver> <ranks> [name]`: an optional name after the two numbers,
  in double quotes or not (`group0: 0 108 "turbine 1, blade 1"`), is shown with
  the group's timing lines and in the timing summary. It may contain commas and
  spaces, but not `#` (the start of a comment) or a double quote.
* Solver and output times: after the per-group lines (`Grp[g][solver] SOLVER:
  ... WAIT: ...`), one line per solver over all its groups gives the slowest
  group with its slowest rank, the fastest group and the mean, and the range of
  WAIT times. `group_timing_groups:` chooses which groups also print their own
  lines: `all`, `none`, or a list of groups (`group_timing_groups: 0 4 40`).
  Without the key every group prints while there are at most 16 groups, and
  none above, so a large farm's log stays readable.

### Abutting meshes (composite bodies)

Meshes that share a boundary, instead of overlapping, are registered with
TIOGA as one composite body: for example a tower mesh whose base stands on
the off-body ground plane. TIOGA then searches their cells with a wider
tolerance, so that points lying on the shared boundary find a donor. A TIOGA
with one hole map for abutting meshes also closes a body at the ground it
stands on (a flat side of the off-body domain; not on terrain). Two blocks that
meet at a face cut holes as one body then, but exchange no data across that
face: they need a sliding interface.

The C driver had this hard-coded (two body tags, tolerance 1e-6); here it is read from the input file, and the default tolerance is 1e-5:

```
number_composite_bodies: 1      # default 0: none
composite0: 2 3 4               # <n> <group> ... : the n groups of body 0
composite_dominance0: 0 0       # optional, one per group: 1 = its cells always win as donors
composite_search_tol0: 1.0e-5   # optional donor search tolerance (default 1.0e-5)
```

Every mesh (body tag) of a listed group belongs to the body. TIOGA applies
the tolerance to a donor cell's interpolation weights, so it is relative to
the cell size (older versions also use it as a distance in the search). It must exceed the
gap between the meshes divided by the height of the cells there: a tower base that
is level only to 3e-7 left false holes and orphan points at its foot with 1e-6, in
cells less than about 0.3 high. This needs a TIOGA with `tioga_register_composite_body_`
(searchTol and dominance flags); the driver stops with an error otherwise.

### Bodies that go into the ground

On sloped or curved ground a body cannot stand on the background mesh's
boundary. Let it go a little below the surface instead; its mesh need not be
closed there:

```
number_buried_bases: 1           # default 0: none
buried_base0: 5 -z               # <group> <direction> [<depth>]
```

`direction` is the coordinate axis into the ground: `-z` (or `-3`) is down in
z. It is `x`, `y` or `z` with an optional sign (`+z` and `z` are the same), or
the axis number -3..3 (not 0). TIOGA finds
how deep the body's wall goes and prints it. The whole open edge of the wall
must be below the ground, by a cell or two at least; the run stops with an error
if it is not. The edge may be uneven. With `depth`, the last `depth` of the wall
is taken to be in the ground all around instead, and the base may be uneven by a
little less than half of it; TIOGA warns if the wall is not that deep. Every
mesh of the group must reach into the ground. The body's nodes in the ground are
holes. Such a group is not part of a composite body, and the background mesh
must end at the ground. Around the point where the wall enters the ground,
interpolation is of first order: keep the cells there small. This needs a TIOGA
with `tioga_set_buried_base_`; the driver stops with an error otherwise.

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

Every visualized step logs where its time goes (the slowest rank's seconds):
preparing the mesh data, each geometry, the total, and the mean total so far:

    [insitu] step 40: mesh data 0.210, vorticity 0.950, picture 0.730; total 1.892 sec (mean 1.885 over 2)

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

## Sliding interfaces

A sliding interface joins two near-body bodies that move against each other
while the run evolves, such as a wind turbine blade pitching in its hub. It
needs a TIOGA with `tioga_register_sliding_interface_`. The two bodies are
treated as one body for hole cutting, so walls that are open where the bodies
meet (the blade root, the hub socket) still cut the off-body grid.

Each interface is one line in `input.wake3d`:

```
number_sliding_interfaces: 1
# mode    layers master  group body boundary   group body boundary
sliding0: overlap 1      1       1     3    1          2     1    3   # blade 3 root | hub socket 3
```

* `abutting`: the bodies meet at the interface and do not interpolate from
  each other there. (TIOGA does not yet transfer the solution across an
  abutting interface: the solver must do it.)
* `overlap`: each body reaches a little past the interface. Its interface nodes,
  and `layers - 1` node layers inside them, become receptors (iblank -1) served
  only by the other body, through the usual data update; no solver change is
  needed.
* `master`: the side (1 or 2) whose surface is the reference for the transfer.
* Each side names a body by its group, its body tag in that group's solver, and
  the solver's id of the sliding boundary, so replicated blades and a hub with
  one socket per blade can be paired.

The solver reports its sliding boundaries with two optional calls:

```c
/* the number of sliding boundaries on this rank */
void driver_interface_get_sliding_count(int *nsets);
/* boundary k = 1..nsets: its id in the solver's mesh and its nodes on this
 * rank (1-based; nnodes may be 0) */
void driver_interface_get_sliding_nodes(int *k, int *id, int *nnodes, int **nodes);
```

A side that no rank reports nodes for stops the run. With `mesh_motion: 1` the
connectivity, and the band receptors with it, is recomputed after every step;
band nodes that find no donor are reported. The driver tests in
`tests/sliding` run a fake solver (`tests/fake_solver.cpp`: a sphere split into
a pitching blade half and a hub half in a background grid) through the driver;
configure with `-DWAKE3D_TEST_TIOGA_LIB=<libtioga.so>` to build them.

## Exchange at faces

A high-order grid receives the solution at all solution points of its receptor
cells. It can receive at the flux points of its overset faces (between a field
cell and a receptor cell) instead, which takes fewer points and leaves the
receptor cells unused:

```
overset_exchange: face           # default: volume
```

This applies to every high-order grid; other grids keep their receptor nodes. The
solver's numerical flux then takes the received state as the state outside of the
face. The run stops if TIOGA or a high-order solver cannot do it. The solver needs
one optional call, made at every registration, which returns the callbacks of
TIOGA's `tioga_set_face_callbacks_` (NULL if its settings do not allow it):

```c
void driver_interface_get_face_callbacks(void (**count_faces)(int *, int *),
                                         void (**get_faces)(int *, int *, double *),
                                         void (**set_face_values)(int *, int *, int *, int *, double *),
                                         void (**cells_with_data)(int *));
```

Receptor cells have no current solution in this mode. When the connectivity is
repeated (motion, regridding), a receptor cell can become a field cell:
`cells_with_data` tells TIOGA which cells have one, and the next data update fills
the others once at their solution points. TIOGA warns if such a cell has no donor.

A solver with viscous terms can also take the donors' solution gradients at these
points, through a second optional call that returns the callbacks of TIOGA's
`tioga_set_face_gradient_callbacks_`: the derivatives of its donor weights, which it
gives to others, and the function that takes the gradients (NULL: not wanted).
Without them a solver has only its own gradients at the face.

```c
void driver_interface_get_face_gradient_callbacks(
    void (**donor_gradients)(int *cell, double *xyz, double *rst, int *nweights, double *gradients),
    void (**set_face_gradients)(int *, int *, int *, int *, double *));
```

While TIOGA decides which cells receive, some receptor cells give way and the faces
move. A solver can list all faces that may become overset faces (those of a receptor
cell next to a receptor or a field cell) through a third optional call, with the
callbacks of TIOGA's `tioga_set_candidate_face_callbacks_`. TIOGA then searches for
their donors once instead of again after every move; the result is the same. A
face's points must be bit for bit the same in both lists.

```c
void driver_interface_get_candidate_face_callbacks(void (**count_faces)(int *, int *),
                                                   void (**get_faces)(int *, int *, double *));
```

With the default exchange (`volume`) receptor cells do have a solution, but a hole
does not, and it can become a field cell without having been a receptor cell first.
A solver that returns `cells_with_data` through this optional call (and a TIOGA with
`tioga_set_cells_with_data_callback_`) gets such cells filled in the same way:

```c
void driver_interface_get_cells_with_data_callback(void (**cells_with_data)(int *));
```

Low-order (node-based) solvers need nothing for this: TIOGA itself remembers which
of their nodes were holes and fills those that become field nodes, as long as the
mesh keeps its connectivity. The turbulence exchange below fills the same nodes. A
solver that stores older time levels should reset them at such a node.

## Coupling in time

By default the grids exchange once, at the start of a step, and every solver keeps
the received values constant until the next one. The coupling is then first order in
time, whatever the order of the solvers. Two other modes let each solver, with its
own time scheme and its own smaller steps, take received values at the times of its
stages:

```
overset_coupling: extrapolate    # lagged (default) | extrapolate | iterate
overset_time_samples: 2          # solutions in time each value is made from: 2 (second order), 3 or 4
overset_window_iterations: 1     # iterate: repetitions of every step
window_repeat0: 0                # iterate: group 0 keeps its first result (default 1: repeat)
overset_coupling3: lagged        # group 3's receptors keep the values at the start of a step
```

* `extrapolate`: the donors keep their solutions at the starts of the last steps and
  send them all in one exchange, which needs no more messages than `lagged`.
* `iterate`: after the step, the solutions at its end are exchanged as well and the
  step is repeated, interpolating in time. It costs one more solve per repetition.
  One repetition is normally enough. With `window_repeat<g>: 0` a group with an
  explicit solver keeps its first result and only the implicit ones repeat; these
  continue their iterations from where they were.
* `overset_coupling<g>: lagged`: group g is coupled as with `lagged`, both ways, while
  the others extrapolate or iterate: its receptors keep the values at the start of each
  step, and so do the receptors it is the donor of (its samples carry the flag 64; a
  receiver holds a point whose interpolated flag is above 1.5; dg4est: overset faces).
  The exchange is the same for all groups. It is not needed for a tower on terrain:
  its load swung (up to 17 %) with a TIOGA without `tioga_dataupdate_levels_` (see
  below); with it, extrapolating every group gave the tower 0.8 % and the blades 0.3 %
  from the iterated loads, against 1.0 % and 0.4 % with the tower lagged.

The donors keep the samples, so the receivers can change with motion and regridding.
The first steps of a run use the solutions there are: the first one is as `lagged`,
which leaves an error of second order with more than 2 samples as well. A restart
continues with the earlier solutions from the restart files, if every solver has them
(the log says how many); if not, it starts like a new run, and the loads ring for some
steps. The turbulence variables are exchanged once per step in all modes. Every
solver must be unsteady (`tacc<g>: 1`) and have four calls:

```c
/* before driver_interface_initialize: samples in time (with the one at the end of the
 * step), and whether steps will be repeated */
void driver_interface_set_time_samples(int *nsamples, int *repeat);
/* q(nvar, 3*nsamples, node): the solution at the start of this step, of the one before, ...,
 * then rows c and d (below); end: that at the end of this step alone (nsamples is 1) */
void driver_interface_send_samples(int *end, int *nvar, int *nsamples, double **q);
/* q now holds the received values; the first nvalid samples are of different times */
void driver_interface_receive_samples(int *end, int *nvar, int *nsamples, int *nvalid);
/* the next driver_interface_unsteady_update repeats the last one */
void driver_interface_repeat_window();
```

and may have a fifth one, for restarts:

```c
/* after initialize and set_time_samples: solutions at the starts of earlier steps that the
 * restart files had (they are the older samples of the first send_samples) */
void driver_interface_get_time_samples(int *nsamples);
```

A sample follows its node. After the rows `q` of all samples come two more sets of
rows, which are interpolated with them:

* `c`: what a receiver at rest adds to the sample: `-d . grad(q)`, the donor's gradient;
* `d`: where the node was at the sample's time, from where it is now (3 values), and
  as 4th value 1 from an implicit solver, 0 from an explicit one.

A solver at rest sends zeros for the motion and uses `q + c`. A receiver that moves uses
`q + (d_own - d) . grad(q)` with its own gradient. For meshes that move together, such as
a blade and its hub, the difference is zero, and gradients across boundary layers do
not matter.

The three sets of rows go to TIOGA as sets of `nsamples` time levels
(`tioga_dataupdate_levels_`). A donor node that is itself a receptor, as in the
chained stencils next to the ground of a buried mesh, gives every level its newest
one: it holds the receiver's own data of this update, and extrapolating that made
the load of a tower on terrain swing by up to 17 %, from a disturbance at its foot.

Two NSU3D meshes stay lagged with each other in every mode: sound crosses their overlap
many times in a step, and a blade and its hub diverged when they extrapolated each
other's solution, or repeated the step with the one at its end (also with half of the
change). NSU3D's receptors with an implicit donor keep the value at the start of the
step, on the moving node. The coupling in time acts between NSU3D and an explicit dg4est.

## Turbulence variables

The data update exchanges the flow variables (`number_fields:`). A solver keeps
its turbulence variables apart from them, and its receptor nodes keep the
turbulence values they had, unless its group asks for them:

```
accept_turbulence0: 1            # group 0's receptors take their donors' turbulence variables
turbulence_value0: 1.0e-3        # optional, one value per variable: where the donor has none
```

* A donor gives its values if it runs the same model. Spalart-Allmaras (4) and
  DES (7) count as one model; nothing is converted between different models.
* With any other donor (another model, laminar, LES) the receptor takes
  `turbulence_value<g>`, or keeps its own value if that is not given. If some
  nodes of that donor cell are receptors themselves, served by a grid that runs
  the model, the receptor takes their values instead.
* Groups that share a model must use the same reference values, as for the flow
  variables. `turbulence_value<g>` is in the solver's variables.
* A group whose solver has no turbulence variables cannot accept them: the run
  stops. A group gives its values to others whether or not it accepts any.

The solver needs one optional call. It is asked again before every exchange, and
the receptor values are written to its array:

```c
/* model equations (0: none), values stored per node (>= equations), model id
 * (4 SA, 5 k-omega, 6 SST, 7 DES), values in the node order of the solution */
void driver_interface_get_turb_data(int *nvar, int *stride, int *model, double **values);
```

Only solvers with values at nodes take part; high-order groups give and take none.
The first exchange prints how many receptors were served.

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
