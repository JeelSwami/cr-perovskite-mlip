"""Split the finished pw.x runs into training and held-out frames for fine-tuning.

Held out: 7 frames per compound, at least one of every kind of distortion.
QE and VASP total energies have different zeros, so each compound's DFT
energies are shifted by one constant that makes the relaxed-cell frame equal
to the pretrained model's energy for it. Energy differences are unchanged.
Stress is not written (not converged at 60 Ry). Usage: python finetune_data.py
"""
import glob
import os

from ase.io import read, write

from benchmark import calculator

TEST = {5, 13, 14, 19, 24, 29, 34}  # volume, 2 strain+rattle, one per rattle size


def main():
    calc = calculator("mace", "mace-matpes-pbe-0")
    sets = {"train": [], "test": []}
    for compound in ("LaCrO3", "YCrO3"):
        frames = {}
        for path in sorted(glob.glob(f"dft/outputs/{compound}_*.out")):
            if "JOB DONE" in open(path).read():
                frames[int(path[-7:-4])] = read(path, format="espresso-out")
        eq = frames[0].copy()
        eq.calc = calc
        shift = frames[0].get_potential_energy() - float(eq.get_potential_energy())
        for n, a in frames.items():
            b = a.copy()
            b.info = {"id": f"{compound}_{n:03d}", "REF_energy": a.get_potential_energy() - shift}
            b.arrays["REF_forces"] = a.get_forces()
            sets["test" if n in TEST else "train"].append(b)
        print(f"{compound}: {len(frames)} frames, energy shift {shift:.3f} eV per cell")
    for name, frames in sets.items():
        write(f"dft/{name}.extxyz", frames)
        print(name, len(frames))


if __name__ == "__main__":
    main()
