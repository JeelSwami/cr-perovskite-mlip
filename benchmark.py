"""Zero-shot check of pretrained potentials against published DFT for ACrO3.

Protocol A repeats the paper: cell shape fixed at the published b/a and c/a,
lattice parameter a scanned, internal positions relaxed at each a.
Protocol B relaxes cell and positions freely.
Usage: python benchmark.py
"""
import json
import warnings

import numpy as np
from ase import Atoms
from ase.filters import FrechetCellFilter
from ase.optimize import LBFGS
from ase.constraints import FixSymmetry

warnings.filterwarnings("ignore")

MODELS = {
    "mace-mp medium-mpa-0": ("mace", "medium-mpa-0"),
    "mace-matpes-pbe-0": ("mace", "mace-matpes-pbe-0"),
    "chgnet 0.3.0": ("chgnet", "0.3.0"),
}
A_SCAN = np.arange(5.30, 5.901, 0.05)
FMAX = 0.01


def calculator(kind, name):
    if kind == "mace":
        from mace.calculators import mace_mp
        return mace_mp(model=name, device="cpu", default_dtype="float64")
    from chgnet.model import CHGNet
    from chgnet.model.dynamics import CHGNetCalculator
    return CHGNetCalculator(model=CHGNet.load(model_name=name), use_device="cpu")


def start_structure(formula, entry_prefix):
    runs = json.load(open("data/nomad/pnma_runs.json"))[formula]
    run = next(r for r in runs if r["entry_id"].startswith(entry_prefix))["run"]
    at = run["system"][-1]["atoms"]
    return Atoms(at["labels"], positions=np.array(at["positions"]) * 1e10,
                 cell=np.array(at["lattice_vectors"]) * 1e10, pbc=True)


def axes(atoms):
    """Indices of the cell axes the paper calls a, b, c (b > a > c)."""
    order = np.argsort(atoms.cell.lengths())
    return order[1], order[2], order[0]


def reshape(atoms, a, r):
    """Copy of atoms with cell lengths a, a*b/a, a*c/a at the published ratios."""
    ia, ib, ic = axes(atoms)
    s = atoms.copy()
    new = s.cell.lengths()
    new[[ia, ib, ic]] = a, a * r["b"] / r["a"], a * r["c"] / r["a"]
    s.set_cell(s.cell[:] * (new / s.cell.lengths())[:, None], scale_atoms=True)
    return s


def relax(atoms, calc, cell=False):
    atoms = atoms.copy()
    atoms.calc = calc
    atoms.set_constraint(FixSymmetry(atoms, symprec=1e-3))
    LBFGS(FrechetCellFilter(atoms) if cell else atoms, logfile=None).run(fmax=FMAX, steps=500)
    return atoms


def geometry(atoms):
    ia, ib, ic = axes(atoms)
    cr = [i for i, s in enumerate(atoms.symbols) if s == "Cr"]
    ox = [i for i, s in enumerate(atoms.symbols) if s == "O"]
    ax_d, eq_d, ax_ang, eq_ang = [], [], [], []
    for o in ox:
        vecs = atoms.get_distances(o, cr, mic=True, vector=True)
        near = np.argsort(np.linalg.norm(vecs, axis=1))[:2]
        v1, v2 = vecs[near]
        ang = np.degrees(np.arccos(v1 @ v2 / np.linalg.norm(v1) / np.linalg.norm(v2)))
        frac = np.abs(np.linalg.solve(atoms.cell.T, v1) * atoms.cell.lengths())
        axial = np.argmax(frac) == ib
        (ax_d if axial else eq_d).extend(np.linalg.norm([v1, v2], axis=1))
        (ax_ang if axial else eq_ang).append(ang)
    eq = np.unique(np.round(eq_d, 4))
    L = atoms.cell.lengths()
    return {"a": float(L[ia]), "b": float(L[ib]), "c": float(L[ic]), "CrO_axial": float(np.mean(ax_d)),
            "CrO_eq": [float(eq.min()), float(eq.max())],
            "CrOCr_axial": float(np.mean(ax_ang)), "CrOCr_eq": float(np.mean(eq_ang))}


def main():
    ref = json.load(open("reference.json"))
    out = {}
    for formula, key in (("CrLaO3", "LaCrO3"), ("CrO3Y", "YCrO3")):
        r = ref[key]
        start = start_structure(formula, r["start_entry"])
        for label, (kind, name) in MODELS.items():
            calc = calculator(kind, name)
            energies, last = [], start
            for a in A_SCAN:
                last = relax(reshape(last, a, r), calc)
                energies.append(float(last.get_potential_energy()))
            coef = np.polyfit(A_SCAN, energies, 4)
            fine = np.linspace(A_SCAN[0], A_SCAN[-1], 6001)
            a_min = float(fine[np.argmin(np.polyval(coef, fine))])
            fixed = relax(reshape(last, a_min, r), calc)
            free = relax(start, calc, cell=True)
            res = {"fixed_shape": geometry(fixed), "free_cell": geometry(free),
                   "scan": {"a": A_SCAN.tolist(), "E": energies}}
            if kind == "chgnet":
                m = calc.model.predict_structure(
                    __import__("pymatgen.io.ase", fromlist=["x"]).AseAtomsAdaptor.get_structure(fixed)
                )["m"]
                res["Cr_moment"] = float(np.mean([abs(x) for x, sym in zip(m, fixed.symbols) if sym == "Cr"]))
            out.setdefault(key, {})[label] = res
            g, f = res["fixed_shape"], res["free_cell"]
            print(f"{key:7s} {label:22s} fixed-shape a={g['a']:.4f} (DFT {r['a']})  "
                  f"Cr-O ax={g['CrO_axial']:.4f} ({r['CrO_axial']})  "
                  f"angle ax={g['CrOCr_axial']:.2f} ({r['CrOCr_axial']}) eq={g['CrOCr_eq']:.2f} ({r['CrOCr_eq']})  "
                  f"| free a,b,c={f['a']:.4f},{f['b']:.4f},{f['c']:.4f}"
                  + (f"  | Cr moment={res['Cr_moment']:.2f}" if "Cr_moment" in res else ""), flush=True)
    json.dump(out, open("results/zero_shot.json", "w"), indent=1)


if __name__ == "__main__":
    main()
