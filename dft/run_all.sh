#!/bin/zsh
# Run every input in inputs/ one at a time, 4 processes, low priority.
# Finished runs are skipped, so the script can be stopped and restarted.
# LaCrO3 and YCrO3 alternate, so a partial set covers both compounds.
# Run from dft/:  ./run_all.sh
Q=$PWD/../.qe/env-mpich/bin
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 FI_PROVIDER=tcp HWLOC_SYNTHETIC="pack:1 core:12 pu:1"  # MPI start-up hangs on this Mac without the synthetic topology
mkdir -p tmp outputs
for n in {000..034}; do
  for c in LaCrO3 YCrO3; do
    id=${c}_$n
    grep -q "JOB DONE" outputs/$id.out 2>/dev/null && continue
    nice -n 10 $Q/mpiexec -np 4 $Q/pw.x -nk 2 -in inputs/$id.in > outputs/$id.out 2> outputs/$id.err
    echo "$(date '+%F %T') $id $(grep -E 'PWSCF.*WALL' outputs/$id.out | sed 's/.*CPU *//')" >> outputs/progress.log
  done
done
