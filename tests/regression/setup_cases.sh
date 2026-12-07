#!/bin/bash
# Sets up the 2D regression cases for one driver build.
#   setup_cases.sh <run root> [steps]
# Cases: cyl (no regrid), cyl_amr (IGBP regrid every 20 steps, AMR off-body),
#        cyl_surf (regrid_surface), vortex (error norm vs. exact solution).
set -e
ROOT=$1; STEPS=${2:-60}
HERE="$(cd "$(dirname "$0")" && pwd)"
CODES="$(cd "$HERE/../../.." && pwd)"
SETUP="$HERE/../../example/overset2d/setup_case.py"
DG4EST_LIB=${DG4EST_LIB:-$CODES/dg4est/builds/dg4est_release/lib}  # override to test another dg4est build
ARGS="--dg4est $CODES/dg4est --dg4est-lib $DG4EST_LIB --tioga-lib $CODES/tioga/build"
mkdir -p "$ROOT"

python3 "$SETUP" cylinder "$ROOT/cyl" $ARGS --steps $STEPS
python3 "$SETUP" vortex "$ROOT/vortex" $ARGS --steps $STEPS

amr() {  # off-body AMR refined around the near-body points
  sed -i -e 's/^max_amr_level:.*/max_amr_level: 2/' -e 's/^regrid_points:.*/regrid_points: 1/' \
         -e 's/^regrid_features:.*/regrid_features: 0/' -e 's/^regrid_interval:.*/regrid_interval: 1/' \
         "$1/group0/input.dg4est.v3"
  sed -i 's/^regrid_interval:.*/regrid_interval: 20/' "$1/input.wake3d"
}
python3 "$SETUP" cylinder "$ROOT/cyl_amr" $ARGS --steps $STEPS; amr "$ROOT/cyl_amr"
python3 "$SETUP" cylinder "$ROOT/cyl_surf" $ARGS --steps $STEPS; amr "$ROOT/cyl_surf"
echo "regrid_surface: 1" >> "$ROOT/cyl_surf/input.wake3d"
