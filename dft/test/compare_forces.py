"""Compare forces of pw.x outputs against a reference output. Usage: compare_forces.py ref.out other.out ..."""
import sys

import numpy as np
from ase.io import read

ref = read(sys.argv[1], format="espresso-out")
F0 = ref.get_forces()
print(f"reference {sys.argv[1]}: mean |F| = {np.abs(F0).mean():.4f}, max |F| = {np.abs(F0).max():.4f} eV/Å")
for name in sys.argv[2:]:
    a = read(name, format="espresso-out")
    d = a.get_forces() - F0
    ds = (a.get_stress() - ref.get_stress()) * 160.21766
    print(f"{name}: force diff mean {np.abs(d).mean():.4f}, max {np.abs(d).max():.4f} eV/Å; "
          f"stress diff max {np.abs(ds).max():.3f} GPa; energy diff {(a.get_potential_energy() - ref.get_potential_energy()) / len(a) * 1000:.2f} meV/atom")
