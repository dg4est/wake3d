#!/bin/bash
# Runs the wake3d driver on the fake solver's split sphere: group0 the
# background (1 rank), group1 the blade half (2 ranks), group2 the hub half
# (1 rank), joined by sliding interface 0.
#
# usage: run_case.sh <wake3d.mpi> <fake solver .so> <libtioga.so> <mpiexec> <dir> <mode> <rows> [boundary id]
#   mode: overlap or abutting; rows: cell rows each half reaches past z = 0;
#   boundary id: the hub's boundary id named in the input (default 1; another
#   id makes the driver stop with an error).
set -e
exe=$1 solver=$2 tioga=$3 mpiexec=$4 dir=$5 mode=$6 rows=$7 hubid=${8:-1}
rm -rf "$dir"
mkdir -p "$dir"/group0 "$dir"/group1 "$dir"/group2
cd "$dir"
cat > input.wake3d <<EOF
number_groups: 3
number_solver_so_files: 1
so0: $solver
tioga_so_file: $tioga
group0: 0 1
group1: 0 2
group2: 0 1
mesh_motion: 1
number_time_steps: 8
regrid_interval: 0
plot_interval: 0
number_sliding_interfaces: 1
sliding0: $mode 1 1   1 1 1   2 1 $hubid    # blade root | hub socket
EOF
printf 'kind background\n' > group0/fake_solver.input
printf 'kind blade\nmode %s\nrows %s\nspin 0.4\npitch_amplitude_deg 30\n' "$mode" "$rows" > group1/fake_solver.input
printf 'kind hub\nmode %s\nrows %s\nspin 0.4\n' "$mode" "$rows" > group2/fake_solver.input
"$mpiexec" -n 4 "$exe" input.wake3d
