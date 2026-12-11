"""Compare the PAW runs (dft/outputs) with the GBRV ultrasoft runs (dft/gbrv)
on the same frames, and score the pretrained models against both.

Per compound: force agreement of the two DFT sets, Birch-Murnaghan volume and
bulk modulus from the seven volume frames, and model force slope and MAE on
the five 0.03 Å rattles. Writes results/gbrv_check.json.
Usage: python gbrv_compare.py
"""
import json
import warnings

import numpy as np
from ase.eos import EquationOfState
from ase.io import read

from benchmark import MODELS, calculator

warnings.filterwarnings("ignore")
VOLUME, RATTLE = range(7), range(15, 20)


def slope(F, P):
    return float((F * P).sum() / (F * F).sum())


def eos(frames, energies):
    V = np.array([a.get_volume() for a in frames])
    o = np.argsort(V)
    v0, _, B = EquationOfState(V[o], np.array(energies)[o], eos="birchmurnaghan").fit()
    return round(float(v0), 1), round(float(B) * 160.2177)


def main():
    calcs = {label: calculator(kind, name) for label, (kind, name) in MODELS.items()}
    out = {}
    for c in ("LaCrO3", "YCrO3"):
        sets = {s: {n: read(f"dft/{d}/{c}_{n:03d}.out", format="espresso-out") for n in [*VOLUME, *RATTLE]}
                for s, d in (("paw", "outputs"), ("gbrv", "gbrv"))}
        F = {s: np.concatenate([sets[s][n].get_forces() for n in RATTLE]) for s in sets}
        d = np.abs(F["gbrv"] - F["paw"])
        row = {"rattle_frames": {"paw_mean_abs_force": float(np.abs(F["paw"]).mean()),
                                 "gbrv_minus_paw_mae": float(d.mean()), "gbrv_minus_paw_max": float(d.max()),
                                 "gbrv_vs_paw_slope": slope(F["paw"], F["gbrv"])},
               "eos_V0_A3_B_GPa": {s: eos([sets[s][n] for n in VOLUME], [sets[s][n].get_potential_energy() for n in VOLUME])
                                   for s in sets}}
        print(f"{c}: GBRV - PAW forces on rattles: MAE {d.mean():.4f}, max {d.max():.4f} eV/Å, "
              f"slope {row['rattle_frames']['gbrv_vs_paw_slope']:.3f}; EOS {row['eos_V0_A3_B_GPa']}")
        for label, calc in calcs.items():
            pred, E = [], []
            for n in [*VOLUME, *RATTLE]:
                b = sets["paw"][n].copy()
                b.calc = calc
                (E if n in VOLUME else pred).append(float(b.get_potential_energy()) if n in VOLUME else np.array(b.get_forces(), dtype=float))
            P = np.concatenate(pred)
            row[label] = {"eos_V0_A3_B_GPa": eos([sets["paw"][n] for n in VOLUME], E)}
            for s in sets:
                row[label][f"vs_{s}"] = {"force_slope": slope(F[s], P), "force_mae": float(np.abs(P - F[s]).mean())}
            print(f"  {label:22s} slope vs PAW {row[label]['vs_paw']['force_slope']:.2f}, vs GBRV {row[label]['vs_gbrv']['force_slope']:.2f}; "
                  f"MAE {row[label]['vs_paw']['force_mae']:.3f} / {row[label]['vs_gbrv']['force_mae']:.3f}; EOS {row[label]['eos_V0_A3_B_GPa']}")
        out[c] = row
    json.dump(out, open("results/gbrv_check.json", "w"), indent=1)


if __name__ == "__main__":
    main()
