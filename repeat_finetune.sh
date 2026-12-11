#!/bin/zsh
# Repeat the fine-tune with five seeds, each with its own random held-out split
# (7 frames per compound, same number of each kind). The five runs go in
# parallel on two threads each and stop after the 60 first-stage epochs, which
# is where the scored model of the main run comes from. Scores go to
# results/repeats/, the summary to results/finetune_repeats.json.
# Run from the repository root. About 15 minutes on a 12-core CPU.
mkdir -p results/repeats
export OMP_NUM_THREADS=2
for s in 1 2 3 4 5; do
  (
    d=finetune/seed_$s
    mkdir -p $d
    .venv/bin/python finetune_data.py $s $d 2>/dev/null | grep "held out" > results/repeats/seed_$s.split
    SEED=$s OUT=$d DATA=$d EPOCHS=60 ./finetune.sh > $d/log.txt 2>&1
    .venv/bin/python score_finetuned.py $d/matpes-pbe-ft.model results/repeats/seed_$s.json $d > /dev/null 2>&1
  ) &
done
wait
.venv/bin/python - <<'PY'
import glob, json
import numpy as np
runs = [json.load(open(p)) for p in sorted(glob.glob("results/repeats/seed_*.json"))]
out = []
for i, row in enumerate(runs[0]):
    r = {"model": row["model"], "compound": row["compound"], "runs": len(runs)}
    for k in ("force_mae", "force_slope", "rel_energy_mae_meV_atom"):
        v = np.array([run[i][k] for run in runs])
        r[k] = {"mean": float(v.mean()), "std": float(v.std(ddof=1)), "min": float(v.min()), "max": float(v.max())}
    out.append(r)
    print(r["model"], r["compound"], *(f"{k} {r[k]['mean']:.3f} ± {r[k]['std']:.3f} ({r[k]['min']:.3f} to {r[k]['max']:.3f})"
                                        for k in ("force_mae", "force_slope", "rel_energy_mae_meV_atom")))
json.dump(out, open("results/finetune_repeats.json", "w"), indent=1)
PY
