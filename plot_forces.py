"""Force error (model minus DFT) against the DFT force component on the held-out
frames, for the pretrained and the fine-tuned MatPES-PBE model. A model that is
too soft shows as a falling line. Writes results/force_error.png.
Usage: python plot_forces.py [fine-tuned model, default finetune/matpes-pbe-ft.model]
"""
import os
import sys
import warnings

import matplotlib
import numpy as np
from ase.io import read
from mace.calculators import MACECalculator

matplotlib.use("Agg")
import matplotlib.pyplot as plt

warnings.filterwarnings("ignore")
INK, MUTED = "#191919", "#666666"


def main():
    tuned = sys.argv[1] if len(sys.argv) > 1 else "finetune/matpes-pbe-ft.model"
    models = [("Pretrained", os.path.expanduser("~/.cache/mace/MACEmatpespbeomatftmodel"), "#257de0"),
              ("Fine-tuned", tuned, "#f47230")]
    test = read("dft/test.extxyz", ":")
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.4), sharex=True, sharey=True, layout="constrained")
    lim = np.ceil(max(np.abs(a.arrays["REF_forces"]).max() for a in test)) + 1
    for name, path, color in models:
        calc = MACECalculator(model_paths=path, device="cpu", default_dtype="float64")
        for ax, compound in zip(axes, ("LaCrO3", "YCrO3")):
            F, P = [], []
            for a in test:
                if a.info["id"].startswith(compound):
                    b = a.copy()
                    b.calc = calc
                    F.append(a.arrays["REF_forces"].ravel())
                    P.append(np.array(b.get_forces()).ravel())
            F, P = np.concatenate(F), np.concatenate(P)
            ax.scatter(F, P - F, s=10, color=color, alpha=0.6, linewidths=0,
                       label=f"{name}: MAE {np.abs(P - F).mean():.3f} eV/Å, slope {(F * P).sum() / (F * F).sum():.2f}")
    for ax, compound in zip(axes, ("LaCrO₃", "YCrO₃")):
        ax.axhline(0, color=MUTED, lw=1, zorder=0)
        ax.set(xlim=(-lim, lim), ylim=(-1.9, 2.2))
        ax.set_title(f"{compound}, 7 held-out frames", color=INK, fontsize=11, loc="left")
        ax.set_xlabel("DFT force component (eV/Å)", color=INK)
        ax.legend(loc="upper left", frameon=False, fontsize=8.5, handletextpad=0.2, markerscale=1.6)
        ax.grid(color="#e6e6e6", lw=0.6)
        ax.set_axisbelow(True)
        ax.tick_params(colors=MUTED)
        for s in ax.spines.values():
            s.set_color("#cccccc")
    axes[0].set_ylabel("Model minus DFT (eV/Å)", color=INK)
    fig.suptitle("MACE-MatPES-PBE force error against the PBE reference, before and after fine-tuning on 56 frames",
                 color=INK, fontsize=11.5, x=0.01, ha="left")
    fig.savefig("results/force_error.png", dpi=200)


if __name__ == "__main__":
    main()
