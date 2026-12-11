"""Split the finished pw.x runs into training and held-out frames for fine-tuning.

Held out: 7 frames per compound, at least one of every kind of distortion.
QE and VASP total energies have different zeros, so each compound's DFT
energies are shifted by one constant that makes the relaxed-cell frame equal
to the pretrained model's energy for it. Energy differences are unchanged.
Stress is not written (not converged at 60 Ry).
Usage: python finetune_data.py [seed] [output directory, default dft]. With a
seed the 7 held-out frames per compound are drawn at random, with the same
number of each kind.
"""
import glob
import random
import sys

from ase.io import read, write

from benchmark import calculator

TEST = {5, 13, 14, 19, 24, 29, 34}  # volume, 2 strain+rattle, one per rattle size
KINDS = [(range(1, 7), 1), (range(7, 15), 2), (range(15, 20), 1), (range(20, 25), 1), (range(25, 30), 1), (range(30, 35), 1)]


def main():
    calc = calculator("mace", "mace-matpes-pbe-0")
    sets = {"train": [], "test": []}
    rng = random.Random(int(sys.argv[1])) if len(sys.argv) > 1 else None
    for compound in ("LaCrO3", "YCrO3"):
        test = {n for ids, k in KINDS for n in rng.sample(list(ids), k)} if rng else TEST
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
            sets["test" if n in test else "train"].append(b)
        print(f"{compound}: {len(frames)} frames, held out {sorted(test)}, energy shift {shift:.3f} eV per cell")
    out = sys.argv[2] if len(sys.argv) > 2 else "dft"
    for name, frames in sets.items():
        write(f"{out}/{name}.extxyz", frames)
        print(name, len(frames))


if __name__ == "__main__":
    main()
