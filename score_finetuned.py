"""Compare the pretrained and fine-tuned MatPES-PBE models on the held-out frames.

Force MAE, force slope (1 = right stiffness) and error of E - E(relaxed cell)
per atom, per compound. Writes results/finetune_test.json.
Usage: python score_finetuned.py [fine-tuned model, default finetune/matpes-pbe-ft.model] [output json] [data folder, default dft]
"""
import json
import os
import sys
import warnings

import numpy as np
from ase.io import read
from mace.calculators import MACECalculator

warnings.filterwarnings("ignore")


def main():
    tuned = sys.argv[1] if len(sys.argv) > 1 else "finetune/matpes-pbe-ft.model"
    models = {"pretrained": os.path.expanduser("~/.cache/mace/MACEmatpespbeomatftmodel"), "fine-tuned": tuned}
    data = sys.argv[3] if len(sys.argv) > 3 else "dft"
    test = read(f"{data}/test.extxyz", ":")
    eq = {a.info["id"][:-4]: a for a in read(f"{data}/train.extxyz", ":") if a.info["id"].endswith("_000")}
    out = []
    for name, path in models.items():
        calc = MACECalculator(model_paths=path, device="cpu", default_dtype="float64")

        def predict(a):
            b = a.copy()
            b.calc = calc
            return np.array(b.get_forces()), float(b.get_potential_energy())

        for compound in ("LaCrO3", "YCrO3"):
            frames = [a for a in test if a.info["id"].startswith(compound)]
            e0 = predict(eq[compound])[1]
            F, P, dE = [], [], []
            for a in frames:
                f, e = predict(a)
                F.append(a.arrays["REF_forces"])
                P.append(f)
                dE.append(((e - e0) - (a.info["REF_energy"] - eq[compound].info["REF_energy"])) / len(a))
            F, P = np.concatenate(F), np.concatenate(P)
            row = {"model": name, "compound": compound, "frames": len(frames),
                   "dft_mean_abs_force": float(np.abs(F).mean()),
                   "force_mae": float(np.abs(P - F).mean()),
                   "force_slope": float((F * P).sum() / (F * F).sum()),
                   "rel_energy_mae_meV_atom": float(np.abs(dE).mean() * 1000)}
            out.append(row)
            print(f"{name:10s} {compound:7s} n={len(frames)} |F_dft|={row['dft_mean_abs_force']:.3f}  "
                  f"F MAE {row['force_mae']:.3f}  slope {row['force_slope']:.2f}  E {row['rel_energy_mae_meV_atom']:.1f}")
    json.dump(out, open(sys.argv[2] if len(sys.argv) > 2 else "results/finetune_test.json", "w"), indent=1)


if __name__ == "__main__":
    main()
