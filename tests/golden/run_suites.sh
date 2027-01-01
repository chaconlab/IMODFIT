#!/bin/bash
# Run the golden-output regression suites against the GCC binaries in bin/.
#
# Usage: tests/golden/run_suites.sh <out_dir> [imodfit]
#   (no suite name = imodfit; iMOD and iMORPH suites live in the IMOD repository)
#
# Each suite runs fixed commands with fixed seeds on the repository's own
# test inputs and leaves its outputs in <out_dir>/<case>/.
R=$(cd "$(dirname "$0")/../.." && pwd); B=$R/bin
[ -n "$1" ] || { echo "Usage: $0 <out_dir> [imodfit]"; exit 2; }
mkdir -p "$1"; O=$(cd "$1" && pwd); shift
[ $# -gt 0 ] || set -- imodfit
rc=0
for s in "$@"; do case $s in
imodfit) T=$R/imodfit_test
  # --filter pins the map filtration method (1=Fourier, 2=kernel). By default
  # imodfit picks the faster one with a timing test, so output depends on load.
  for fl in 1 2; do D=$O/imodfit_filter$fl; mkdir -p $D; cd $D; cp $T/1sx4A.pdb $T/1oel.ccp4 .
    $B/imodfit_gcc 1sx4A.pdb 1oel.ccp4 10 0 -t --seed 7 -i 1500 --filter $fl -o f >run.out 2>&1 || rc=1
  done ;;
*) echo "unknown suite: $s"; exit 2 ;;
esac; done
[ $rc = 0 ] || echo "WARNING: at least one command exited non-zero"
exit $rc
