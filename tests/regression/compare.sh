#!/bin/bash
# Compares the old and new runs of every regression case:
#   TIOGA statistics (receptors, holes, orphans), every solver output file, and
#   the non-timing columns of dg4est's history_istep.dat (time, dt, residuals).
# Skipped: timing/memory statistics, and dg4est checkpoints (dg4est.bin holds
# raw structs with heap pointers, so it differs between any two runs).
#   compare.sh <run root>
ROOT=$1; status=0
for c in $(ls "$ROOT/new"); do
  o="$ROOT/old/$c"; n="$ROOT/new/$c"
  if [ ! -s "$o/log.txt" ] || [ ! -s "$n/log.txt" ]; then
    printf "%-10s MISSING log (case not run)\n" "$c"; status=1; continue
  fi
  s1=$(grep -E 'total receptors|total holes|orphan points|mapping' "$o/log.txt" | md5sum)
  s2=$(grep -E 'total receptors|total holes|orphan points|mapping' "$n/log.txt" | md5sum)
  [ "$s1" == "$s2" ] && stats=same || { stats=DIFFER; status=1; }
  nfiles=0; ndiff=0
  while IFS= read -r f; do
    nfiles=$((nfiles+1))
    cmp -s "$o/$f" "$n/$f" || { ndiff=$((ndiff+1)); [ $ndiff -le 3 ] && echo "    differs: $f"; }
  done < <(cd "$o" && find group* -type f ! -name 'log*' ! -name '*.err' ! -name 'core*' ! -name 'dg4est.bin' ! \( -path '*/statistics/*' ! -name '*norm*' \) | sort)
  for h in $(cd "$o" && find group* -name history_istep.dat); do
    nfiles=$((nfiles+1))
    cmp -s <(awk 'NR>2{print $1,$2,$3,$4,$5,$6,$9,$10,$11}' "$o/$h") \
           <(awk 'NR>2{print $1,$2,$3,$4,$5,$6,$9,$10,$11}' "$n/$h") \
      || { ndiff=$((ndiff+1)); echo "    differs: $h (residual history)"; }
  done
  [ $ndiff -gt 0 ] && status=1
  printf "%-10s tioga stats: %-6s  output files: %d/%d identical\n" "$c" "$stats" $((nfiles-ndiff)) $nfiles
done
exit $status
