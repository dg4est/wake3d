/**
 * \file   wake3d_insitu.h
 * \brief  C interface of the wake3d in-situ visualization library
 *         (libwake3d_insitu.so, Ascent backend). The driver loads it with
 *         dlopen when input.wake3d has "insitu_so_file:".
 *
 * Every function is collective over the communicator given to
 * wake3d_insitu_initialize. Errors in the visualization never stop the
 * simulation: the functions report them and return nonzero.
 *
 * The in-situ settings live in their own file (default input.insitu). It is
 * checked at every wake3d_insitu_execute and re-read when it changes, so the
 * visualization can be changed while the simulation runs; an edit with an
 * error is reported and the previous settings are kept.
 */
#ifndef WAKE3D_INSITU_H
#define WAKE3D_INSITU_H

#ifdef __cplusplus
extern "C" {
#endif

#define WAKE3D_INSITU_ABI_VERSION 1

/** Number of cell types and their order in wake3d_insitu_mesh::ncell/conn. */
#define WAKE3D_INSITU_NCELL_TYPES 6 /* tri, quad, tet, pyramid, prism, hex */

/** A rank's mesh and solution. Nothing is copied: the arrays must stay valid
 *  until the next wake3d_insitu_set_mesh (their values may change between
 *  calls, e.g. the solution every step and the coordinates with mesh motion). */
typedef struct wake3d_insitu_mesh {
  int dim;        /**< 2 or 3 */
  int nfield;     /**< solution fields: conservative variables (dim+2) first */
  int group;      /**< wake3d group of this rank */
  int body_tag;   /**< global body tag */
  const char *solver_name;

  int nnode;
  const double *xyz;         /**< dim per node, in the solver's frame */
  double translation[3];     /**< added to xyz for output (the group's frame) */
  const double *soln;        /**< low order: nfield per node;
                                  high order: indexed by create_donor_frac */
  const int *iblank;         /**< per node (1 field, 0 hole, -1 fringe); may be NULL */
  const int *iblank_cell;    /**< per cell: high-order solvers only, else NULL */

  int ncell[WAKE3D_INSITU_NCELL_TYPES];
  const int *conn[WAKE3D_INSITU_NCELL_TYPES]; /**< 1-based nodes, VTK/CGNS order */

  /** High-order solvers (iblank_cell != NULL). Cells are numbered 1.. in the
   *  order of the blocks above. create_donor_frac returns the nfrac weights of
   *  the cell's modes at natural coordinates rst in [-1,1]^dim, and index, the
   *  1-based position of the cell's first mode in soln (mode m, field f at
   *  soln[index-1 + m*nfield + f]). donor_inclusion_test returns the natural
   *  coordinates of a point in a cell. These are the solver's TIOGA callbacks. */
  void (*create_donor_frac)(int *cell, double *xyz, int *nfrac, int *index, double *frac, double *rst,
                            int *dimfrac);
  void (*donor_inclusion_test)(int *cell, double *xyz, int *pass, double *rst);
} wake3d_insitu_mesh;

/** WAKE3D_INSITU_ABI_VERSION of the library. */
int wake3d_insitu_abi_version(void);

/** Starts the library on the Fortran handle of an MPI communicator.
 *  input_file: the in-situ input file; relative paths in it (output
 *  directory, Ascent actions file) are relative to its directory. The file
 *  may be missing: visualization then starts when it is created. */
int wake3d_insitu_initialize(int fortran_comm, const char *input_file);

/** The rank's mesh, after every change of the mesh topology (regrid). */
int wake3d_insitu_set_mesh(const wake3d_insitu_mesh *mesh);

/** Called at every time step: re-reads the input file if it changed and runs
 *  the visualizations due at this step. final_step: 1 at the last step (for
 *  "frequency: -1"). */
int wake3d_insitu_execute(int step, int final_step);

/** Stops the library and frees everything. */
void wake3d_insitu_finalize(void);

#ifdef __cplusplus
}
#endif
#endif
