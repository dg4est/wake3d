//
//  defs.h
//  cdriver
//
//  Created by Michael Brazell on 1/6/17.
//  Copyright © 2017 Michael J. Brazell. All rights reserved.
//

#ifndef defs_h
#define defs_h

#define buff_size 1024
#include <mpi.h>
#include <sys/stat.h>

/* OVERSET STAT/TIMING MASKS */
#define MASK_STAT_OUTPUT   0b00000001 // total receptors/holes
#define MASK_STAT_HOLEMAP  0b00000010 // adaptive hole map stats
#define MASK_TIME_REGISTER 0b00000100 // register grid data timing
#define MASK_TIME_PROFILE  0b00001000 // mesh profile timing
#define MASK_TIME_CONN     0b00010000 // connectivity timing
#define MASK_TIME_CONNHIGH 0b00100000 // high-order connectivity timing
#define MASK_TIME_UPDATE   0b01000000 // data update timing

/* outer boundary condition points for tagging on the off-body */
typedef struct obc {
  int nobc;   /**< number of obc points */
  double *x;  /**< x location of points */
  double *y;  /**< y location of points */
  double *z;  /**< z location of points */
  double *dx; /**< mesh size at points */
} obc_t;

/** intergrid boundary points for tagging on the off-body */
typedef struct igbp {

  /** variables that come from get igbp */
  int n_lcl;       /**< number of igbp on proc */
  int *index;      /**< index of igbp node on proc */
  double *dx_lcl;  /**< mesh size pointer on proc */

  /** variables that get accumulated and copied to all procs */
  int n;           /**< number of igbp on all procs */
  double *x;       /**< x location of igbp copied on all procs */
  double *y;       /**< y location of igbp copied on all procs */
  double *z;       /**< z location of igbp copied on all procs */
  double *dx;      /**< mesh size of igbp copied on all procs */

} igbp_t;

/* a struct to store flow solver function pointers and mesh */
typedef struct flow_solver {

  char solver_so_file[buff_size];
  char solver_so_name[buff_size];
  void *group_handle;
  int receptor_only_flag;
  int tacc_flag;

  /* mandatory callback functions */
  void (*initialize_group_mpi)(int *group_comm);
  void (*initialize)(void);
  void (*unsteady_update)(int *ncyc);
  void (*steady_update)(int *ncyc);
  void (*set_pointers)(double**,double**,int**,int**,int**,int**,int**,int**,int**,int**,void**,void**,void**,
                        void(**create_donor_frac)(int*, double*, int*, int*, double*, double*, int*),void**);
  void (*get_data)(int*,int*,int*,int*,int*,int*,int*,int*);

  /* mesh interface for any dimension, used in place of get_data and set_pointers
   * when the solver provides all three (required in 2D):
   *   get_mesh(body_tag, dim, nnode, nwbc, nobc, ncell_types)
   *   get_cells(k, nv, ncell, conn)   cell block k = 1..ncell_types
   *   get_pointers(soln, xgeom, iblank, iwbcnode, iobcnode, iblank_cell, 5 callbacks) */
  void (*get_mesh)(int*,int*,int*,int*,int*,int*);
  void (*get_cells)(int*,int*,int*,int**);
  void (*get_pointers)(double**,double**,int**,int**,int**,int**,void**,void**,void**,
                       void(**create_donor_frac)(int*, double*, int*, int*, double*, double*, int*),void**);
  void (*output_solution)(int *t);

  /* these routines are not required and are initialized with null
   they are pointed to functions in .so if they exist
   to use these check for null first */
  void (*regrid)(void);
  void (*get_igbp_data)(int *, int **, double **);
  void (*igbp_regrid)(int,double*,double*,double*,double*);
  /** optional (off-body solver): regrid around the driver's surface; query(n, x, dist, h) */
  void (*surface_regrid)(void (*query)(int*,double*,double*,double*));
  void (*real2ghost)(void);
  void (*iblank_check)(void);
  void (*point_inclusion)(int *npoint, double *x, int *cell_id);
  void (*bounding_box_intersection)(int *nbb, double *bb_xlo, double *bb_xhi, int *bb_flag);
  void (*iblank_flipper)(void);
  void (*basis_and_derivative)(int *pdegree,int *numpnts,double *xi,double *phi, double *dphidxi);
  void (*extract_points)(int *npts,double *pts,int *nvar,char **var_names,double **extract_data);

  /* pointers to data inside flow solvers (xgeom: dim coordinates per node) */
  double* soln;
  double* xgeom;
  int* iblank;
  int* iwbcnode;
  int* iobcnode;
  int* ndc4;
  int* ndc5;
  int* ndc6;
  int* ndc8;
  int* ndc_tri;   /**< 2D: triangle nodes, 3 per triangle, counterclockwise */
  int* ndc_quad;  /**< 2D: quadrilateral nodes, 4 per quadrilateral, counterclockwise */
  int* iblank_cell;
  double translation[3];
  double *xgeom_translated;

  /* node and cell resolution to force tioga to connect */
  double* node_res;
  double* cell_res;

  /* function pointers */
  void (*count_receptor_nodes);
  void (*create_receptor_nodes);
  void (*donor_inclusion_test);
  void (*create_donor_frac)(int*, double*, int*, int*, double*, double*, int*);
  void (*convert_to_receptor_coefficients);

  /* static data that may need to get updated */
  int nnode;
  int nwbc;
  int nobc;
  int ntet;
  int nprism;
  int npyramid;
  int nhex;
  int ntri;       /**< 2D: number of triangles */
  int nquad;      /**< 2D: number of quadrilaterals */
  int body_tag;

  int ncell_types;
  int kstride4;
  int kstride5;
  int kstride6;
  int kstride8;

  igbp_t *igbp;
  obc_t *obc;

} flow_solver_t;

/* tioga struct to store function pointers and files */
typedef struct tioga {

  /** names of shared object files */
  char tioga_so_file[buff_size]; /**< filename for the shared object file for tioga */
  void *group_handle; /**< handle name for the shared object save for closing dynamic library later */

  /** tioga mandatory function pointers */
  void (*init)(MPI_Comm); /**< initializes tioga and sets mpi communicator */
  void (*init_dim)(MPI_Comm,int*); /**< initializes tioga for 2D or 3D meshes (tioga_init_dim_) */

  /* optional: coupling meshes and mappings (regrid_surface) */
  void (*register_coupling_mesh)(int*,int*,int*,double*,int*,...);
  void (*define_mapping)(int*,int*,int*,int*,int*);
  void (*compute_mappings)(void);
  void (*map_data)(int*,double*,double*,int*,char*);
  void (*registergrid_data)(int*,int*,double*,int*,int*,int*,int*,int*,int*,...); /**< sends the body tag, nodes, and connectivities to tioga */
  void (*register_composite_body)(int *compid,int *bodyids,int *nbodies,double *searchTol);
  void (*preprocess_grids)(void); /**< performs precossing steps in tioga */
  void (*performconnectivity)(void); /**< performs connecitivity with all grids */
  void (*dataupdate)(double *q,int *nvar,char *itype); /**< passes the solution between grids */

  /** tioga mandatory function pointers for high-order */
  void (*setcelliblank)(int*); /**< gives the location of a the cell iblank array */
  void (*set_highorder_callback)(void*,void*,void*,void*,void*); /**< gives tioga access to high-order callback functions */
  void (*performconnectivity_highorder)(void); /**< performs a high order connectivity */

  /** function pointers for p4est search callback function for tioga */
  void (*set_p4est_search_callback)(void*,void*); /**< gives two new callback functions for tioga to use in p4est */
  void (*set_p4est)(void); /**< sets p4est groups for tioga */

  /** other tioga function pointers that could be used */
  void (*tioga_delete)(); /**< deletes a tioga object */
  void (*getdonorcount)();
  void (*getdonorinfo)();
  void (*setresolutions)(double *nres, double *cres); /**< allows a user specified resolution to be used */
  void (*setsymmetry)();
  void (*setcomposite)(int *ncomp); /**< set the number of composite bodies */
  void (*writeoutputfiles)();
  void (*setverbose)(int *verbose); /**< set verbosity flag: [0] OFF, [1] ON */

} tioga_t;

typedef struct visit {

  int visit_flag;

  /** names of shared object files */
  char visit_so_file[buff_size];
  void *group_handle;

  int nnode;
  int ntetra,npyr,nprism,nhex;
  int *tetra,*pyr,*prism,*hex;
  double *coord;
//  double *soln;
  double *vm;
  double *omega;
  double *qcriterion;
//  double *soln_tur;
  int *iblank;

  int nvar, narray;
  int *mvar;
  char **varName;
  double **var;

  double *node_flag;
  void (*visit_extract_ini)(int, int, int, int, int, int*, int*, int*, int*,
                            double*, int*, int, char**, int, int*, double**, double*, MPI_Comm);
  void (*visit_extract_this)(int , double,
                             int, int, int, int, int, int*, int*, int*, int*,
                             double*, int*, int, char**, int, int*, double**, double*);

} visit_t;


/* the main global storage struct that holds everything including flow solvers and tioga */
typedef struct driver {

  char input_file[buff_size]; /** input file name */
  time_t input_file_mod_time; /** input file modification time */

  /** input file variables */
  int dim;                    /**< space dimension of all meshes: 2 or 3 (input "dimension:", default 3) */
  int number_groups;          /**< total number of groups */
  int number_solver_so_files; /**< total number of solvers */
  int regrid_interval;        /**< interval between time steps to perform a regrid */
  int plot_interval;          /**< interval between time steps to output plots and restart files */
  int restart_counter;        /**< restarts the driver enter 0 for no restart and a positive integer for restart */
  int atm_group;              /**< identifies the atmospheric solver group since it looks like a node based finite volume solver */
  int number_time_steps;      /**< number of time steps to perform in the simulation */
  int off_body_group;         /**< identifies the off body group */
  int ncyc;                   /**< near-body sub-iteration count */
  int overset_verbose;        /**< set overset verbosity flag */

  /** group identification for all procs */
  int *group_solver_id;       /**< solver id for each group */
  int *group_num_procs;       /**< number of procs for each group */

  /** local group identification */
  int group_range[1][3];      /**< procs range for this group */
  int group;                  /**< my local group number indexing from 0 */
  int group_base1;            /**< my local group number indexing from 1 */
  int global_body_tag;        /**< my global mesh body tag number indexing from 1 used for replicate in nsu3d */

  /** mpi stuff for all procs */
  MPI_Comm mpicomm;
  int rank;                   /**< mpi rank across all cores */
  int rank_master_flag;       /**< if master rank then flag=1,else=0 */
  int num_procs;              /**< total number of processors */

  /** mpi stuff for this group */
  int group_rank;             /**< group rank */
  int group_master_flag;      /**< if group master rank then flag=1,else=0 */
  MPI_Group mpi_group;        /**< a mpi group that goes along with the group number */
  MPI_Comm group_comm;        /**< mpi communicator for the group */

  /** high order code identification */
  int high_order_group_flag;  /**< high order group flag: not high order=0, high order=1 */
  int high_order_mode_flag;   /**< if no groups are high order then don't call some tioga routines, if any groups high order then mode=1 else =0 */

  /** p4est code identification */
  int p4est_group_flag;       /**< if a group is a p4est codem then 1, else 0 */

  /** off body code identification */
  int off_body_group_flag;    /**< if a group is an off body group then = 1, else 0 */
  int off_body_mode_flag;     /**< if any group is an off body group then mode = 1, else = 0 */

//  MPI_Comm near_body_comm;
//  MPI_Comm off_body_comm;
//  int num_near_body_procs;
//  int num_off_body_procs;

  /** atmospheric code identification */
  int atm_group_flag;         /**< atm group flag: not atm=0, atm=1 */
  int atm_mode_flag;          /**< if any groups are atm then mode flag = 1, else 0 */
  int atm_compressed;
  int atm_nhex;

  /** number of field variables: dim+2 unless set by "number_fields:" */
  int nfield;                 /** the number of field variables */

  int *recvmap;
  int *sendmap;

  /** pointers to more data structs */
  flow_solver_t *flow;        /**< a pointer to an array of flow solver data structs  */
  tioga_t *tioga;             /**< a pointer to an array of tioga data structs */
  visit_t *visit;             /**< a pointer to an array of visit data structs */

  int spin_test;
  int increase_ncyc_flag;
  int mesh_motion;            /**< 1: near-body mesh moves inside the flow solver; refresh coords + overset connectivity every step */
  int regrid_surface;         /**< 1: the off-body solver regrids around the near-body outer boundary surfaces */

} driver_t;

#endif /* defs_h */
