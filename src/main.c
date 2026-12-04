//
//  main.c
//  cdriver
//
//  Created by Michael Brazell on 1/4/17.
//  Copyright © 2017 Michael J. Brazell. All rights reserved.
//

#include <stdio.h>
#include "driver.h"
#include "defs.h"

/* global storage pointer */
driver_t *d;

int main(int argc, char **argv) {
    double ts,te;

    driver_initialize(argc, argv);

    /* total run time (time steps + solution output), synchronized across ranks */
    MPI_Barrier(d->mpicomm);
    ts = MPI_Wtime();
        (d->spin_test) ? spin_test() : driver_go();
    MPI_Barrier(d->mpicomm);
    te = MPI_Wtime();

    if(d->rank_master_flag){
        printf(" [wake3d] Total runtime: %f sec (%f hrs)\n",te-ts,(te-ts)/3600.);
        fflush(stdout);
    }

    driver_finalize();
    return 0;
}
