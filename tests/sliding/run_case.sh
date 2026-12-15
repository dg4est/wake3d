#!/bin/bash
# Runs the wake3d driver on the fake solver's split sphere: group0 the
# background (1 rank), group1 the blade half (2 ranks), group2 the hub half
# (1 rank), joined by sliding interface 0.
#
# usage: run_case.sh <wake3d.mpi> <fake solver .so> <libtioga.so> <mpiexec> <dir> <mode> <rows> [boundary id] [turbulence] [coupling] [restart]
#   mode: overlap or abutting; rows: cell rows each half reaches past z = 0;
#   boundary id: the hub's boundary id named in the input (default 1; another
#   id makes the driver stop with an error).
#   turbulence: both (both halves run model 5 and accept; default: none),
#   models (the blade's model is not the hub's, and only the blade accepts) or
#   missing (the background, which has no model, accepts: stops with an error)
#   coupling: overset_coupling (default lagged); iterate: the background keeps its result
#   restart: the groups restart with 2, 1 and 2 earlier solutions (the driver may use 1)
set -e
exe=$1 solver=$2 tioga=$3 mpiexec=$4 dir=$5 mode=$6 rows=$7 hubid=${8:-1} turb=${9:-none} coupling=${10:-lagged} restart=${11:-}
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
turbulence() { printf 'turbulence %s\nturbulence_expect %s\n' "$2" "$3" >> group$1/fake_solver.input; }
accept() { printf 'accept_turbulence%s: 1\nturbulence_value%s: 7 8\n' "$1" "$1" >> input.wake3d; }
case $turb in
  both) turbulence 1 5 exchange; turbulence 2 5 exchange; accept 1; accept 2 ;;
  models) turbulence 1 4 prescribed; turbulence 2 5 own; accept 1 ;;
  missing) accept 0 ;;
esac
if [ $coupling != lagged ]; then
  printf 'overset_coupling: %s\noverset_time_samples: 3\nwindow_repeat0: 0\n' $coupling >> input.wake3d
  printf 'window_repeat 0\n' >> group0/fake_solver.input
fi
if [ -n "$restart" ]; then
  printf 'restart_counter: 5\n' >> input.wake3d
  i=0
  for n in 2 1 2; do printf 'restored %s 1\n' $n >> group$i/fake_solver.input; i=$((i+1)); done
fi
"$mpiexec" -n 4 "$exe" input.wake3d
