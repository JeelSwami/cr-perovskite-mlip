"""Score pretrained potentials on the finished pw.x runs in dft/outputs/.

Forces: MAE per component. Energies: error of E - E(relaxed cell) per atom,
so the different energy zeros of the codes cancel. Grouped by compound and
kind of distortion. Writes results/dft_test.json. Usage: python score_dft.py
"""
import glob
import json
import os
import warnings
from collections import defaultdict

import numpy as np
from ase.io import read

from benchmark import MODELS, calculator

warnings.filterwarnings("ignore")


def main():
    kinds = {a.info["id"]: a.info["kind"] + (f" {a.info['sigma']}" if a.info["kind"] == "rattle" else "")
             for a in read("dft/frames.extxyz", ":")}
    frames = {}
    for path in sorted(glob.glob("dft/outputs/*.out")):
        if "JOB DONE" in open(path).read():
            frames[os.path.basename(path)[:-4]] = read(path, format="espresso-out")
    print(len(frames), "finished runs")

    dft = {i: (a.get_forces(), a.get_potential_energy() / len(a)) for i, a in frames.items()}
    pred = {}
    for label, (kind, name) in MODELS.items():
        calc = calculator(kind, name)
        for i, a in frames.items():
            b = a.copy()
            b.calc = calc
            pred[label, i] = (np.array(b.get_forces(), dtype=float), float(b.get_potential_energy()) / len(b))

    groups = defaultdict(list)
    for i in frames:
        compound = i.split("_")[0]
        groups[compound, "all"].append(i)
        groups[compound, kinds[i]].append(i)

    out = []
    for (compound, kind), ids in sorted(groups.items()):
        F = np.concatenate([dft[i][0] for i in ids])
        row = {"compound": compound, "kind": kind, "frames": len(ids),
               "dft_mean_abs_force": float(np.abs(F).mean()), "dft_max_abs_force": float(np.abs(F).max())}
        eq = f"{compound}_000"
        for label in MODELS:
            P = np.concatenate([pred[label, i][0] for i in ids])
            row[label] = {"force_mae": float(np.abs(P - F).mean()), "force_rmse": float(np.sqrt(((P - F) ** 2).mean()))}
            if eq in frames and kind != "eq":
                err = [(pred[label, i][1] - pred[label, eq][1]) - (dft[i][1] - dft[eq][1]) for i in ids if i != eq]
                row[label]["rel_energy_mae_meV_atom"] = float(np.abs(err).mean() * 1000)
        out.append(row)
        print(f"{compound:7s} {kind:14s} n={len(ids):2d} |F_dft|={row['dft_mean_abs_force']:.3f}  "
              + "  ".join(f"{m.split()[0]}: F {row[m]['force_mae']:.3f}"
                          + (f" E {row[m]['rel_energy_mae_meV_atom']:.1f}" if "rel_energy_mae_meV_atom" in row[m] else "")
                          for m in MODELS))
    json.dump(out, open("results/dft_test.json", "w"), indent=1)


if __name__ == "__main__":
    main()
