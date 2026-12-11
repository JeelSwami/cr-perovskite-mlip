#!/bin/zsh
# Independent check of the PAW runs: same frames, GBRV ultrasoft pseudopotentials
# (pseudo_gbrv/, from www.physics.rutgers.edu/gbrv). Per compound: relaxed cell,
# six volume frames, five 0.03 Å rattles. Cutoff 40/200 Ry (GBRV recommendation),
# or 55/275 Ry if one frame differs by more than 0.01 eV/Å between the two.
# Run from dft/. Outputs in gbrv/.
Q=$PWD/../.qe/env-mpich/bin
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 FI_PROVIDER=tcp HWLOC_SYNTHETIC="pack:1 core:12 pu:1"
mkdir -p tmp gbrv

run() {  # run <frame id> <ecutwfc> <ecutrho> <output tag>
  grep -q "JOB DONE" gbrv/$4.out 2>/dev/null && return
  sed -e "s/ecutwfc = 60/ecutwfc = $2/" -e "s/ecutrho = 480/ecutrho = $3/" \
      -e "s#'./pseudo'#'./pseudo_gbrv'#" -e "s#tmp/$1#tmp/gbrv_$4#" \
      -e "s/La.pbe-spfn-kjpaw_psl.1.0.0.UPF/la_pbe_v1.uspp.F.UPF/" -e "s/Y.pbe-spn-kjpaw_psl.1.0.0.UPF/y_pbe_v1.4.uspp.F.UPF/" \
      -e "s/Cr.pbe-spn-kjpaw_psl.1.0.0.UPF/cr_pbe_v1.5.uspp.F.UPF/" -e "s/O.pbe-n-kjpaw_psl.1.0.0.UPF/o_pbe_v1.2.uspp.F.UPF/" \
      inputs/$1.in > gbrv/$4.in
  nice -n 10 $Q/mpiexec -np 4 $Q/pw.x -nk 2 -in gbrv/$4.in > gbrv/$4.out 2> gbrv/$4.err
  echo "$(date '+%F %T') $4 $(grep -E 'PWSCF.*WALL' gbrv/$4.out | sed 's/.*CPU *//')" >> gbrv/progress.log
}

run YCrO3_015 40 200 YCrO3_015
run YCrO3_015 55 275 cutoff_55Ry
if ../.venv/bin/python test/compare_forces.py gbrv/cutoff_55Ry.out gbrv/YCrO3_015.out > gbrv/cutoff_check.txt 2>/dev/null &&
   ../.venv/bin/python -c "
from ase.io import read
import numpy as np, sys
f = lambda p: read(p, format='espresso-out').get_forces()
sys.exit(0 if np.abs(f('gbrv/cutoff_55Ry.out') - f('gbrv/YCrO3_015.out')).max() <= 0.01 else 1)" 2>/dev/null
then EW=40; ER=200; else EW=55; ER=275; cp gbrv/cutoff_55Ry.out gbrv/YCrO3_015.out; fi
echo "cutoff used: $EW / $ER Ry" >> gbrv/cutoff_check.txt
for n in 015 000 001 002 003 004 005 006 016 017 018 019; do
  for c in YCrO3 LaCrO3; do run ${c}_$n $EW $ER ${c}_$n; done
done
