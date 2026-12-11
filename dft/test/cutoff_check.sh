#!/bin/zsh
# Cutoff check on one rattled LaCrO3 frame at a 2x2x2 k-grid: 60/480 Ry against 75/600 Ry.
# One run at a time, 4 processes, low priority. Run from dft/.
Q=$PWD/../.qe/env-mpich/bin
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 FI_PROVIDER=tcp HWLOC_SYNTHETIC="pack:1 core:12 pu:1"
mkdir -p tmp
for v in "60:480" "75:600"; do
  wfc=${v%%:*}; rho=${v#*:}; tag="k222_${wfc}Ry"
  sed -e "s/^  [0-9]* [0-9]* [0-9]* 0 0 0$/  2 2 2 0 0 0/" -e "s/ecutwfc = .*/ecutwfc = $wfc/" -e "s/ecutrho = .*/ecutrho = $rho/" \
      -e "s/LaCrO3_025'/cut_$tag'/" inputs/LaCrO3_025.in > test/cut_$tag.in
  nice -n 10 $Q/mpiexec -np 4 $Q/pw.x -nk 2 -in test/cut_$tag.in > test/cut_$tag.out 2> test/cut_$tag.err
  echo "$tag: $(grep -E 'PWSCF.*WALL' test/cut_$tag.out)"
done
