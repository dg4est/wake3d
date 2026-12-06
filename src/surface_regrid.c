/**
 * \file    surface_regrid.c
 * \author  akirby
 *
 * \brief   Off-body regridding driven by the near-body outer boundary surfaces.
 *
 * With regrid_surface: 1 the off-body solver (dg4est) refines its grid around
 * the outer (overset) boundary surfaces of the near-body grids instead of
 * around their inter-grid boundary points. Every near-body rank extracts the
 * faces of its partition whose nodes are all outer boundary nodes (segments in
 * 2D), with a spacing h per node (the mean edge length of its faces), and
 * registers them with TIOGA as coupling mesh 1. During its regrid the off-body
 * solver asks, once per refinement pass, for the distance from its quadrant
 * centers (coupling mesh 2) to that surface and the spacing there: a nearest-
 * projection mapping of the surface coordinates and h onto the centers. The
 * mapping is collective over all ranks, so the near-body ranks answer each
 * query until the off-body ranks report that they are done.
 */

/* system header files */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* header files */
#include "driver.h"
#include "alloc.h"

extern driver_t *d;

#define SURFACE_MESH 1   /* coupling mesh: near-body outer boundary faces */
#define POINT_MESH   2   /* coupling mesh: off-body quadrant centers */
#define SURFACE_MAP  1   /* mapping: surface -> centers */

/* this rank's part of the surface */
static int s_nnode = 0;            /* surface nodes */
static double *s_xyz = NULL;       /* their coordinates (dim each) */
static double *s_val = NULL;       /* mapped values: coordinates and h (dim+1 each) */
static int s_nface[2] = {0,0};     /* faces by type: 2D segments | 3D triangles, quadrilaterals */
static int *s_face[2] = {NULL,NULL};
static int s_defined = 0;

/* faces of the cell types, vertices in cyclic order (-1: unused) */
typedef struct { int nv; int nf; int f[6][4]; } cell_faces_t;
static const cell_faces_t tri_faces  = {3,3,{{0,1,-1,-1},{1,2,-1,-1},{2,0,-1,-1}}};
static const cell_faces_t quad_faces = {4,4,{{0,1,-1,-1},{1,2,-1,-1},{2,3,-1,-1},{3,0,-1,-1}}};
static const cell_faces_t tet_faces  = {4,4,{{0,1,2,-1},{0,3,1,-1},{1,3,2,-1},{0,2,3,-1}}};
static const cell_faces_t pyr_faces  = {5,5,{{0,1,2,3},{0,4,1,-1},{1,4,2,-1},{3,2,4,-1},{0,3,4,-1}}};
static const cell_faces_t pri_faces  = {6,5,{{0,1,2,-1},{0,3,4,1},{1,4,5,2},{0,2,5,3},{3,5,4,-1}}};
static const cell_faces_t hex_faces  = {8,6,{{0,1,2,3},{0,4,5,1},{1,5,6,2},{2,6,7,3},{0,3,7,4},{4,7,6,5}}};

static int face_nv(const cell_faces_t *c,int f){
  return (c->f[f][2] < 0) ? 2 : (c->f[f][3] < 0) ? 3 : 4;
}

/* appends the faces of ncell cells (conn: 1-based, c->nv per cell) whose
 * nodes are all on the outer boundary: face nodes (0-based) by face size */
static void collect_faces(const cell_faces_t *c,int ncell,const int *conn,const char *onobc,
                          int *nf,int **faces,int *cap){
  int e,f,k;
  if(conn == NULL) return;
  for(e = 0; e < ncell; e++){
    for(f = 0; f < c->nf; f++){
      const int nv = face_nv(c,f);
      int all = 1;
      for(k = 0; k < nv; k++) all &= onobc[conn[c->nv*e + c->f[f][k]] - 1];
      if(!all) continue;
      const int t = (nv == 4) ? 1 : 0; /* 2D: segments in slot 0; 3D: triangles 0, quadrilaterals 1 */
      if(nf[t] == cap[t]){
        cap[t] = cap[t] ? 2*cap[t] : 1024;
        int *grown = my_alloc(int,4*cap[t]);
        if(faces[t]){ memcpy(grown,faces[t],4*nf[t]*sizeof(int)); my_free(faces[t]); }
        faces[t] = grown;
      }
      for(k = 0; k < nv; k++) faces[t][nv*nf[t]+k] = conn[c->nv*e + c->f[f][k]] - 1;
      nf[t]++;
    }
  }
}

static void surface_free(){
  int t;
  if(s_xyz) my_free(s_xyz);
  if(s_val) my_free(s_val);
  for(t = 0; t < 2; t++){ if(s_face[t]) my_free(s_face[t]); s_face[t] = NULL; s_nface[t] = 0; }
  s_xyz = s_val = NULL;
  s_nnode = 0;
}

/* this rank's outer boundary faces, renumbered to their nodes */
static void surface_build(){
  flow_solver_t *f = d->flow;
  const int dim = d->dim;
  int i,k,t;

  surface_free();
  if(d->off_body_group_flag || f->nobc <= 0) return;

  char *onobc = my_alloc(char,f->nnode);
  for(i = 0; i < f->nnode; i++) onobc[i] = 0;
  for(i = 0; i < f->nobc; i++) onobc[f->iobcnode[i]-1] = 1;

  int nf[2] = {0,0}, cap[2] = {0,0};
  int *faces[2] = {NULL,NULL};
  if(dim == 2){
    collect_faces(&tri_faces, f->ntri, f->ndc_tri, onobc,nf,faces,cap);
    collect_faces(&quad_faces,f->nquad,f->ndc_quad,onobc,nf,faces,cap);
  } else {
    collect_faces(&tet_faces,f->ntet,    f->ndc4,onobc,nf,faces,cap);
    collect_faces(&pyr_faces,f->npyramid,f->ndc5,onobc,nf,faces,cap);
    collect_faces(&pri_faces,f->nprism,  f->ndc6,onobc,nf,faces,cap);
    collect_faces(&hex_faces,f->nhex,    f->ndc8,onobc,nf,faces,cap);
  }
  my_free(onobc);

  /* the nodes of the faces, and their spacing: mean length of their face edges */
  int *local = my_alloc(int,f->nnode);
  double *hsum = my_alloc(double,f->nnode);
  int *hcount = my_alloc(int,f->nnode);
  for(i = 0; i < f->nnode; i++){ local[i] = -1; hsum[i] = 0.0; hcount[i] = 0; }
  for(t = 0; t < 2; t++){
    const int nv = (dim == 2) ? 2 : 3 + t;
    for(i = 0; i < nf[t]; i++){
      const int *fn = &faces[t][nv*i];
      for(k = 0; k < nv; k++){
        const int a = fn[k], b = fn[(k+1)%nv];
        if(nv == 2 && k == 1) break; /* a segment has one edge */
        double len2 = 0.0;
        int j;
        for(j = 0; j < dim; j++){
          const double dx = f->xgeom_translated[dim*a+j] - f->xgeom_translated[dim*b+j];
          len2 += dx*dx;
        }
        const double len = sqrt(len2);
        hsum[a] += len; hcount[a]++;
        hsum[b] += len; hcount[b]++;
      }
      for(k = 0; k < nv; k++) if(local[fn[k]] < 0) local[fn[k]] = s_nnode++;
    }
  }
  s_xyz = my_alloc(double,dim*(s_nnode > 0 ? s_nnode : 1));
  s_val = my_alloc(double,(dim+1)*(s_nnode > 0 ? s_nnode : 1));
  for(i = 0; i < f->nnode; i++){
    const int n = local[i];
    if(n < 0) continue;
    for(k = 0; k < dim; k++){
      s_xyz[dim*n+k] = f->xgeom_translated[dim*i+k];
      s_val[(dim+1)*n+k] = f->xgeom_translated[dim*i+k];
    }
    s_val[(dim+1)*n+dim] = hcount[i] ? hsum[i]/hcount[i] : 0.0;
  }
  /* face nodes: 1-based surface node numbers */
  for(t = 0; t < 2; t++){
    const int nv = (dim == 2) ? 2 : 3 + t;
    s_nface[t] = nf[t];
    s_face[t] = faces[t];
    for(i = 0; i < nv*nf[t]; i++) s_face[t][i] = local[s_face[t][i]] + 1;
  }
  my_free(local);
  my_free(hsum);
  my_free(hcount);
}

static void surface_register(){
  tioga_t *tg = d->tioga;
  int id = SURFACE_MESH;
  int cell_dim = d->dim - 1;
  if(d->dim == 2){
    int ntypes = 1, nv = 2;
    tg->register_coupling_mesh(&id,&cell_dim,&s_nnode,s_xyz,&ntypes,&nv,&s_nface[0],s_face[0]);
  } else {
    int ntypes = 2, nv3 = 3, nv4 = 4;
    tg->register_coupling_mesh(&id,&cell_dim,&s_nnode,s_xyz,&ntypes,&nv3,&s_nface[0],s_face[0],
                               &nv4,&s_nface[1],s_face[1]);
  }
  if(!s_defined){
    int map = SURFACE_MAP, from = SURFACE_MESH, to = POINT_MESH, method = 1, constraint = 0;
    tg->define_mapping(&map,&from,&to,&method,&constraint);
    s_defined = 1;
  }
}

/* one query, collective over all ranks: n points (dim each, may be 0) */
static void query_points(int n,double *x,double *dist,double *h){
  tioga_t *tg = d->tioga;
  const int dim = d->dim;
  const int nvar = dim + 1;
  int id = POINT_MESH, cell_dim = 0, ntypes = 0, map = SURFACE_MAP;
  int i,k;
  char row[] = "row";

  tg->register_coupling_mesh(&id,&cell_dim,&n,x,&ntypes);
  tg->compute_mappings();
  double *q = my_alloc(double,nvar*(n > 0 ? n : 1));
  for(i = 0; i < nvar*n; i++) q[i] = 1.0e300; /* no surface anywhere: far away */
  int nv = nvar;
  tg->map_data(&map,s_val,q,&nv,row);
  for(i = 0; i < n; i++){
    double s = 0.0;
    for(k = 0; k < dim; k++){
      const double dx = q[nvar*i+k] - x[dim*i+k];
      s += dx*dx;
    }
    dist[i] = sqrt(s);
    h[i] = (q[nvar*i+dim] < 1.0e299) ? q[nvar*i+dim] : 0.0;
  }
  my_free(q);
}

/* 1 while any rank still has a query to make */
static int query_round(int active){
  MPI_Allreduce(MPI_IN_PLACE,&active,1,MPI_INT,MPI_MAX,d->mpicomm);
  return active;
}

/* the off-body solver's query (its ranks call it together) */
static void surface_query(int *n,double *x,double *dist,double *h){
  query_round(1);
  query_points(*n,x,dist,h);
}

void driver_surface_regrid(){
  MPI_Barrier(d->mpicomm);
  double t1 = MPI_Wtime();
    surface_build();
    surface_register();
    MPI_Barrier(d->mpicomm);
  double t2 = MPI_Wtime();    /* regrid: the off-body ranks query, the others answer */
    int nquery = 0;
    if(d->off_body_group_flag){
      flow_surface_regrid(surface_query);
      query_round(0);
    } else {
      while(query_round(0)){
        query_points(0,NULL,NULL,NULL);
        nquery++;
      }
    }
    MPI_Barrier(d->mpicomm);
  double t3 = MPI_Wtime();    /* register + connect grids */
    flow_set_pointers();
    tioga_register_and_connect(0);
    MPI_Barrier(d->mpicomm);
  double t4 = MPI_Wtime();

  MPI_Allreduce(MPI_IN_PLACE,&nquery,1,MPI_INT,MPI_MAX,d->mpicomm);
  if (d->rank_master_flag) {
    LINEBREAK;
    printf(" [wake3d] REGRID/OVERSET TIMINGS (sec):\n");
    printf("          SURFACE: %f\n",t2-t1);
    printf("          REGRID:  %f (%d surface queries)\n",t3-t2,nquery);
    printf("          OVERSET: %f\n",t4-t3);
  }
}

/* regrid_surface: 1 needs TIOGA's coupling meshes, and the off-body solver's
 * driver_interface_surface_regrid */
void surface_regrid_check(){
  if(!d->regrid_surface) return;
  int ok = d->tioga->register_coupling_mesh && d->tioga->define_mapping &&
           d->tioga->compute_mappings && d->tioga->map_data;
  if(d->off_body_group_flag && d->flow->surface_regrid == NULL) ok = 0;
  MPI_Allreduce(MPI_IN_PLACE,&ok,1,MPI_INT,MPI_MIN,d->mpicomm);
  if(!ok){
    if(d->rank_master_flag)
      printf("\033[1;31m[wake3d] ERROR: regrid_surface: 1 needs tioga_register_coupling_mesh_ (TIOGA) and "
             "driver_interface_surface_regrid (off-body solver)\033[0m\n");
    MPI_Abort(d->mpicomm,1);
  }
}
