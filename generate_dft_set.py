"""Generate distorted LaCrO3 and YCrO3 cells and Quantum ESPRESSO inputs.

Base structure: Pnma cell relaxed with MACE-MatPES-PBE (cell and positions).
Per compound, 35 frames:
  1  relaxed cell
  6  isotropic volume change of -6, -4, -2, +2, +4, +6 %
  8  random strain (each component up to 3 %) plus 0.05 Å Gaussian rattle
  20 Gaussian rattle, 5 each at sigma = 0.03, 0.06, 0.10, 0.15 Å
Writes dft/inputs/<id>.in and dft/frames.extxyz. Usage: python generate_dft_set.py
"""
import os

import numpy as np
from ase.io import write

from benchmark import axes, calculator, relax, start_structure

SEED = 20261210
COMPOUNDS = {"LaCrO3": ("CrLaO3", "cfg6-fxt"), "YCrO3": ("CrO3Y", "tCp_GgwT")}

# PBE PAW files from pslibrary 1.0.0. Replace with the files used in the thesis
# if they differ. The names have not been checked against a download.
PSEUDO = {"La": "La.pbe-spfn-kjpaw_psl.1.0.0.UPF", "Y": "Y.pbe-spn-kjpaw_psl.1.0.0.UPF",
          "Cr": "Cr.pbe-spn-kjpaw_psl.1.0.0.UPF", "O": "O.pbe-n-kjpaw_psl.1.0.0.UPF"}
MASS = {"La": 138.905, "Y": 88.906, "Cr": 51.996, "O": 15.999}
ECUTWFC, ECUTRHO = 60, 480  # Ry. Needs a convergence test for forces and stress.
K_LENGTH = 16.0             # k-points per axis = round(K_LENGTH / axis length in Å)
MIN_DISTANCE = 1.5          # Å, frames with a closer pair are redrawn


def g_type_signs(atoms):
    """+1/-1 per Cr so that all six nearest Cr neighbours have the opposite sign."""
    ia, ib, _ = axes(atoms)
    frac = atoms.get_scaled_positions()
    return {i: (-1) ** int(round(2 * frac[i, ia]) + round(2 * frac[i, ib]))
            for i, s in enumerate(atoms.symbols) if s == "Cr"}


def frames_for(base, rng):
    def distorted(strain, sigma):
        while True:
            s = base.copy()
            s.set_cell(base.cell[:] @ (np.eye(3) + strain), scale_atoms=True)
            s.positions += rng.normal(0, sigma, s.positions.shape) if sigma else 0
            d = s.get_all_distances(mic=True)
            if d[np.triu_indices(len(s), 1)].min() > MIN_DISTANCE:
                return s

    yield "eq", {}, base.copy()
    for dv in (-6, -4, -2, 2, 4, 6):
        yield "volume", {"dV_percent": dv}, distorted(np.eye(3) * ((1 + dv / 100) ** (1 / 3) - 1), 0)
    for _ in range(8):
        e = rng.uniform(-0.03, 0.03, (3, 3))
        yield "strain_rattle", {"max_strain": 0.03, "sigma": 0.05}, distorted((e + e.T) / 2, 0.05)
    for sigma in (0.03, 0.06, 0.10, 0.15):
        for _ in range(5):
            yield "rattle", {"sigma": sigma}, distorted(np.zeros((3, 3)), sigma)


def pw_input(atoms, name, signs):
    species = [s for s in ("La", "Y") if s in atoms.symbols] + ["Cr1", "Cr2", "O"]
    labels = [("Cr1" if signs[i] > 0 else "Cr2") if s == "Cr" else s for i, s in enumerate(atoms.symbols)]
    k = [max(1, int(round(K_LENGTH / L))) for L in atoms.cell.lengths()]
    lines = [
        "&CONTROL", "  calculation = 'scf'", f"  prefix = '{name}'", "  pseudo_dir = './pseudo'",
        f"  outdir = './tmp/{name}'", "  tprnfor = .true.", "  tstress = .true.", "  disk_io = 'none'", "/",
        "&SYSTEM", "  ibrav = 0", f"  nat = {len(atoms)}", f"  ntyp = {len(species)}",
        f"  ecutwfc = {ECUTWFC}", f"  ecutrho = {ECUTRHO}", "  nspin = 2",
        f"  starting_magnetization({species.index('Cr1') + 1}) = 0.5",
        f"  starting_magnetization({species.index('Cr2') + 1}) = -0.5",
        "  occupations = 'smearing'", "  smearing = 'gaussian'", "  degauss = 0.005", "/",
        "&ELECTRONS", "  conv_thr = 1.0d-8", "  mixing_beta = 0.3", "  electron_maxstep = 200", "/",
        "ATOMIC_SPECIES",
        *[f"  {s} {MASS[s.rstrip('12')]} {PSEUDO[s.rstrip('12')]}" for s in species],
        "CELL_PARAMETERS angstrom", *["  %.8f %.8f %.8f" % tuple(v) for v in atoms.cell[:]],
        "ATOMIC_POSITIONS angstrom",
        *["  %-3s %.8f %.8f %.8f" % (l, *p) for l, p in zip(labels, atoms.positions)],
        "K_POINTS automatic", "  %d %d %d 0 0 0" % tuple(k), "",
    ]
    return "\n".join(lines)


def main():
    rng = np.random.default_rng(SEED)
    calc = calculator("mace", "mace-matpes-pbe-0")
    os.makedirs("dft/inputs", exist_ok=True)
    everything = []
    for name, (formula, entry) in COMPOUNDS.items():
        base = relax(start_structure(formula, entry), calc, cell=True)
        base.calc = None
        base.set_constraint()
        signs = g_type_signs(base)
        for n, (kind, params, atoms) in enumerate(frames_for(base, rng)):
            fid = f"{name}_{n:03d}"
            atoms.info = {"id": fid, "kind": kind, **params}
            atoms.set_initial_magnetic_moments([3.0 * signs.get(i, 0) for i in range(len(atoms))])
            open(f"dft/inputs/{fid}.in", "w").write(pw_input(atoms, fid, signs))
            everything.append(atoms)
    write("dft/frames.extxyz", everything)
    print(len(everything), "frames written")


if __name__ == "__main__":
    main()
