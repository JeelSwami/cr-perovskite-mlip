#!/bin/zsh
# 1. k-grid test on LaCrO3_025: 3x2x3 against 4x3x4 (60 Ry), one run at a time.
# 2. If no force component differs by more than 0.01 eV/Å, switch all inputs to the coarser grid.
# 3. Run the 70 inputs (run_all.sh), then score the models.
# Run from dft/.
Q=$PWD/../.qe/env-mpich/bin
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 FI_PROVIDER=tcp HWLOC_SYNTHETIC="pack:1 core:12 pu:1"
mkdir -p tmp
for k in "3 2 3" "4 3 4"; do
  tag="k${k// /}_60Ry"
  sed -e "s/^  [0-9]* [0-9]* [0-9]* 0 0 0$/  $k 0 0 0/" -e "s/LaCrO3_025'/kgrid_$tag'/" inputs/LaCrO3_025.in > test/kgrid_$tag.in
  nice -n 10 $Q/mpiexec -np 4 $Q/pw.x -nk 2 -in test/kgrid_$tag.in > test/kgrid_$tag.out 2> test/kgrid_$tag.err
  echo "$tag: $(grep -E 'PWSCF.*WALL' test/kgrid_$tag.out)"
done
../.venv/bin/python - <<'PY' 2>/dev/null
import glob, re
import numpy as np
from ase.io import read
f = lambda t: read(f"test/kgrid_k{t}_60Ry.out", format="espresso-out").get_forces()
d = np.abs(f("323") - f("434"))
ok = d.max() <= 0.01
msg = f"3x2x3 vs 4x3x4: force diff mean {d.mean():.4f}, max {d.max():.4f} eV/A -> {'use 3x2x3' if ok else 'keep 4x3x4'}"
open("test/kgrid_decision.txt", "w").write(msg + "\n")
print(msg)
if ok:  # one k-point fewer along every axis
    for p in glob.glob("inputs/*.in"):
        s = open(p).read()
        s = re.sub(r"^  (\d+) (\d+) (\d+) 0 0 0$", lambda m: "  %d %d %d 0 0 0" % tuple(int(x) - 1 for x in m.groups()), s, flags=re.M)
        open(p, "w").write(s)
PY
./run_all.sh
cd .. && .venv/bin/python score_dft.py 2>/dev/null | grep -E "finished runs|n= ?[0-9]"
