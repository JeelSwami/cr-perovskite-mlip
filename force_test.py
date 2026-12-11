"""Force errors of pretrained potentials on open DFT frames from NOMAD.

Reads data/nomad/frames.json (see fetch_nomad.py). Frames whose DFT forces
vanish by symmetry and exact duplicates are dropped. Results are grouped by
source, because the sources differ in functional and in whether the models
were trained on them. Writes results/force_test.json.
"""
import json
import warnings
from collections import defaultdict

import numpy as np
from ase import Atoms

from benchmark import MODELS, calculator

warnings.filterwarnings("ignore")
SYMMETRY_ZERO = 1e-4  # eV/Å


def source(e):
    """(label, relation of this source to the models' training data)."""
    xc = "".join(e["xc"])
    u = e["hubbard_u_eV"]
    if e["author"] == "Materials Project":
        return "Materials Project, PBE+U 3.7", "training data of MACE-MP and CHGNet"
    if "Alexandria PBE" in e["datasets"]:
        return "Alexandria PBE, PBE+U 3.7", "may be in MACE-MP (sAlex); not in CHGNet"
    if "SCAN" in xc:
        return "Alexandria, SCAN", "independent, other functional"
    if "PBE_SOL" in xc:
        return "Alexandria, PBEsol", "independent, other functional"
    if e["author"] == "Aakash Naik":
        return "LOBSTER database, PBE+U 3.7", "new calculation on Materials Project structures"
    if e["author"] == "Johannes Döhn":
        return "Döhn et al., PBE+U 3.7", "independent, same functional as MACE-MP and CHGNet"
    if e["author"] == "Bo Zhao":
        return "Zhao et al., PBE+U (Cr U = 2 to 3)", "independent, other U"
    if e["author"] == "Blake Dallmann":
        return "Dallmann et al., functional not recorded", "independent"
    return f"{e['author']}, PBE without U", "independent, same functional as MACE-MatPES"


def main():
    groups, seen = defaultdict(list), set()
    for e in json.load(open("data/nomad/frames.json")):
        for f in e["frames"]:
            F = np.array(f["forces"])
            key = (tuple(f["symbols"]), np.round(f["positions"], 4).tobytes(), np.round(F, 4).tobytes())
            if np.abs(F).max() < SYMMETRY_ZERO or key in seen:
                continue
            seen.add(key)
            groups[source(e)].append((e["formula"], Atoms(f["symbols"], positions=f["positions"], cell=f["cell"], pbc=True), F))

    pred = {}
    for label, (kind, name) in MODELS.items():
        calc = calculator(kind, name)
        for key, frames in groups.items():
            for i, (_, atoms, _) in enumerate(frames):
                atoms.calc = calc
                pred[label, key, i] = np.array(atoms.get_forces(), dtype=float)

    out = []
    for key, frames in sorted(groups.items()):
        dft = np.concatenate([F for _, _, F in frames])
        row = {"source": key[0], "relation": key[1], "frames": len(frames),
               "formulas": sorted({f for f, _, _ in frames}),
               "dft_mean_abs_force": float(np.abs(dft).mean()), "dft_max_abs_force": float(np.abs(dft).max())}
        for label in MODELS:
            p = np.concatenate([pred[label, key, i] for i in range(len(frames))])
            row[label] = {"force_mae": float(np.abs(p - dft).mean()),
                          "force_rmse": float(np.sqrt(((p - dft) ** 2).mean()))}
        out.append(row)
        print(f"{row['source']:42s} n={row['frames']:3d} |F_dft|={row['dft_mean_abs_force']:.3f} max={row['dft_max_abs_force']:.2f}  "
              + "  ".join(f"{m.split()[0]}: {row[m]['force_mae']:.3f}" for m in MODELS) + f"   [{row['relation']}]")
    json.dump(out, open("results/force_test.json", "w"), indent=1)


if __name__ == "__main__":
    main()
