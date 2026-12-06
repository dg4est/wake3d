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

Configure and build WAKE3D
```shell
Usage: ./configure.sh <OPTIONS> <COMPILER OPTIONS>
 
  [OPTION]:
    --help     -h      displays this help message
    --clean    -c      removes build directory: builds/wake3d_{}
    --release  -opt    compile the project in optimized mode
    --debug    -deb    compile the project in debug mode
 
  [COMPILER OPTIONS]:
     CC=<arg>     cc=<arg>    sets the C compiler
    CXX=<arg>    cxx=<arg>    sets the C++ compiler
 
      C_FLAGS=<arg>    c_flags=<arg>    sets the C compiler flags
    CXX_FLAGS=<arg>  cxx_flags=<arg>    sets the C++ compiler flags
 
  Recommended Options:
    Default (-go): ./configure.sh -go
     sets CC=mpicc CXX=mpicxx
  
    Intel MPI (-impi): ./configure.sh -impi
     sets CC=mpiicc CXX=mpiicpc
```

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
