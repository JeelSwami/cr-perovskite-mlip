# cr-perovskite-mlip

Three pretrained interatomic potentials (MACE-MP, MACE-MatPES-PBE, CHGNet)
tested against new DFT calculations for the orthorhombic perovskites LaCrO3
and YCrO3, and one of them fine-tuned where it failed. The compounds are those
of Swami, Dixit and Tiwari, Mod. Phys. Lett. B (2024),
doi:10.1142/S0217984923502287 (arXiv:2308.04090).

## Result

MACE-MatPES-PBE, the one model trained on the functional used here, is too
soft for both compounds. Its forces follow the DFT forces closely but are too
small, and its bulk moduli are 20 to 30 % low. Fine-tuning it on 56 DFT frames
removes the error on 14 held-out frames.

![Force error of MACE-MatPES-PBE against DFT on the held-out frames, before and after fine-tuning](results/force_error.png)

Held-out frames, 7 per compound. The mean absolute DFT force component on
them is 0.85 eV/Å.

| Model | Compound | Force MAE (eV/Å) | Force slope | Energy error (meV/atom) |
|---|---|---|---|---|
| Pretrained | LaCrO3 | 0.159 | 0.89 | 22.6 |
| Pretrained | YCrO3 | 0.256 | 0.78 | 42.1 |
| Fine-tuned | LaCrO3 | 0.027 | 1.00 | 1.0 |
| Fine-tuned | YCrO3 | 0.030 | 1.03 | 1.0 |

The force slope is the least-squares slope of predicted against DFT force
components through the origin. A slope below 1 means the model is too soft.
The energy error is for E minus E of the relaxed-cell frame.

The same over five repeats, each with its own training seed and its own
random held-out split (mean ± standard deviation of the five):

| Model | Compound | Force MAE (eV/Å) | Force slope | Energy error (meV/atom) |
|---|---|---|---|---|
| Pretrained | LaCrO3 | 0.158 ± 0.007 | 0.86 ± 0.01 | 25.9 ± 2.3 |
| Pretrained | YCrO3 | 0.269 ± 0.010 | 0.79 ± 0.02 | 44.5 ± 3.3 |
| Fine-tuned | LaCrO3 | 0.023 ± 0.001 | 0.99 ± 0.01 | 1.3 ± 0.7 |
| Fine-tuned | YCrO3 | 0.028 ± 0.002 | 0.99 ± 0.01 | 1.0 ± 0.2 |

The three models without fine-tuning, on the 28 distorted frames per compound
and on the seven volume frames:

| | DFT | MACE-MP | MACE-MatPES-PBE | CHGNet |
|---|---|---|---|---|
| LaCrO3 force slope | 1 | 1.10 | 0.87 | 0.97 |
| YCrO3 force slope | 1 | 1.13 | 0.79 | 1.03 |
| LaCrO3 bulk modulus (GPa) | 182 | 170 | 145 | 143 |
| YCrO3 bulk modulus (GPa) | 195 | 198 | 135 | 153 |

A second set of DFT runs with different pseudopotentials gives the same
forces (within about 1 %) and the same bulk moduli, so the softening is not
a pseudopotential artefact.

## Limits

1. The held-out frames are distortions of the same two cells as the training
   frames. The fine-tuning result shows that 56 frames are enough to fit
   these two compounds. It says nothing about other chromites or about
   La1-xCaxCrO3.
2. The error bars come from five repeats that all draw on the same 70 frames.
   They measure the spread over seed and split, not over new structures.
3. Both DFT sets use Quantum ESPRESSO. An error common to the code is not
   excluded, and nothing is compared with VASP or with experiment.
4. MACE-MP and CHGNet were trained on PBE+U (U = 3.7 eV on Cr) and the
   reference is plain PBE, so the tables do not rank those two models.
5. None of the models takes the magnetic order as input. MACE has no spin
   input and CHGNet predicts moment sizes only. They cannot give the
   G-AFM/FM energy differences or the AFM insulator to FM half-metal to AFM
   metal sequence of La1-xCaxCrO3 (doi:10.1002/pssb.202300065), and
   fine-tuning does not change that.
6. Stress is not converged in the DFT set and is not used, so cell relaxation
   with the fine-tuned model is not validated.
7. The fine-tuned model was not tested on the original training domain of
   MACE-MatPES-PBE, so how much general accuracy it lost is unknown.

## Models

| Model | Training data |
|---|---|
| MACE-MP `medium-mpa-0` | MPtrj + sAlex, VASP PBE+U (Cr U = 3.7 eV) |
| MACE `mace-matpes-pbe-0` | MatPES, VASP PBE without U |
| CHGNet `0.3.0` | MPtrj, VASP PBE+U (Cr U = 3.7 eV) |

## Reproduce

```bash
uv venv --python 3.12 .venv && uv pip install --python .venv/bin/python -r requirements.txt
```

`requirements.txt` pins the versions the numbers here were produced with.
The scripts run from the repository root, in the order of the sections below.
The DFT outputs are in the repository, so everything except the DFT runs
themselves works without Quantum ESPRESSO.

```bash
.venv/bin/python score_dft.py
```

```bash
.venv/bin/python finetune_data.py && ./finetune.sh && .venv/bin/python score_finetuned.py && .venv/bin/python plot_forces.py
```

```bash
./repeat_finetune.sh
```

## The DFT set (2026-12-11)

```bash
.venv/bin/python generate_dft_set.py
```

This writes 70 Quantum ESPRESSO single-point inputs to `dft/inputs/` and the
same structures to `dft/frames.extxyz`. Per compound there are 35 frames of
the 20-atom Pnma cell: the relaxed cell, six volume changes (±2, ±4, ±6 %),
eight random strains up to 3 % with a 0.05 Å rattle, and twenty rattled cells
(σ = 0.03, 0.06, 0.10, 0.15 Å). The random seed is fixed in the script.

Settings, all in the header of `generate_dft_set.py`:

| Setting | Value | Status |
|---|---|---|
| Functional | PBE, no Hubbard U | same functional as MACE-MatPES-PBE and the paper's GGA runs |
| Magnetic order | G-type AFM, `nspin = 2`, species Cr1/Cr2 | checked in the inputs and in all 70 outputs (two Cr up, two down) |
| Pseudopotentials | pslibrary 1.0.0 PAW | fetched by `dft/fetch_pseudo.sh`; not the thesis files |
| Cutoffs | 60 / 480 Ry | tested against 75 / 600 Ry, see below |
| k-grid | 3×2×3 along a, b, c (b long) | tested against 4×3×4, see below; coarser than the paper's 6×6×6 |
| Smearing | Gaussian, 0.005 Ry | |
| Base cell | relaxed with MACE-MatPES-PBE | not a DFT-relaxed cell |

### Convergence tests

Both on one frame, LaCrO3 with a 0.10 Å rattle (`LaCrO3_025`, forces up to
4.5 eV/Å). Files are in `dft/test/`.

| Test | Largest force difference | Mean force difference | Other |
|---|---|---|---|
| 60 Ry against 75 Ry (2×2×2 grid) | 0.005 eV/Å | 0.002 eV/Å | stress differs by 0.4 GPa |
| 3×2×3 against 4×3×4 (60 Ry) | 0.0085 eV/Å | 0.0017 eV/Å | |

Forces are converged to about 0.01 eV/Å. Stress is not converged at 60 Ry,
so it is neither scored nor used in training. YCrO3 was not tested separately.

### Running Quantum ESPRESSO on macOS

QE 7.6 from conda-forge, MPICH build, installed with micromamba into `.qe/`
(not in the repository). The OpenMPI build hung at start-up on this machine.
The MPICH build needs the environment variables set in `dft/run_all.sh`:
`HWLOC_SYNTHETIC` (without it `MPI_Init` hangs), and `OMP_NUM_THREADS=1`,
`VECLIB_MAXIMUM_THREADS=1`, `FI_PROVIDER=tcp` to keep one thread per process.

```bash
cd dft && ./fetch_pseudo.sh && ./run_all.sh
```

`fetch_pseudo.sh` downloads the eight pseudopotential files and checks their
SHA-256 sums. They are not in the repository.

It runs the inputs one at a time on four processes and skips finished ones.
A LaCrO3 frame takes about 9 minutes and a YCrO3 frame about 4.5 minutes on
an Apple M-series Mac mini. Outputs are in `dft/outputs/`.

### What the DFT gives

All 70 runs converged. Checked for every output: the structure equals the
generated frame, forces sum to zero, and the forces read by the scoring script
equal the raw pw.x values converted by hand.

| | LaCrO3 | YCrO3 |
|---|---|---|
| Kohn-Sham gap, relaxed-cell frame | 1.49 eV | 1.55 eV |
| Cr moment inside the PAW sphere | 2.23 μB | 2.23 μB |
| Volume at the energy minimum (cell shape fixed) | 239.6 Å³ | 222.2 Å³ |
| Bulk modulus from the same fit | 182 GPa | 195 GPa |

The moment is integrated over a small sphere and is not comparable with the
2.90 μB of the paper. The volume and bulk modulus come from a Birch-Murnaghan
fit to the seven volume frames, which keep the MACE-relaxed cell shape and
internal positions, so they are not fully relaxed DFT values.

Sixty frames are insulating. In ten frames with 0.10 or 0.15 Å rattles the
gap closes, and three of those carry a net moment of 0.2 to 0.95 μB per cell.
The k-grid test was done on an insulating frame, so forces in these ten are
less certain than the 0.01 eV/Å above.

### Zero-shot scores

```bash
.venv/bin/python score_dft.py
```

Force MAE in eV/Å per component. Energy error in meV/atom, for E minus E of
the relaxed-cell frame, so the energy zeros of the codes cancel. Numbers are
in `results/dft_test.json`.

| Compound | Frames | n | DFT mean \|F\| | MACE-MP F / E | MatPES-PBE F / E | CHGNet F / E |
|---|---|---|---|---|---|---|
| LaCrO3 | volume | 6 | 0.046 | 0.072 / 15.2 | 0.036 / 5.7 | 0.063 / 12.1 |
| LaCrO3 | strain + rattle | 8 | 0.580 | 0.122 / 11.3 | 0.153 / 15.4 | 0.140 / 17.9 |
| LaCrO3 | rattle 0.03 Å | 5 | 0.294 | 0.104 / 3.4 | 0.096 / 4.4 | 0.110 / 4.8 |
| LaCrO3 | rattle 0.06 Å | 5 | 0.706 | 0.162 / 6.7 | 0.182 / 19.3 | 0.169 / 15.5 |
| LaCrO3 | rattle 0.10 Å | 5 | 1.172 | 0.255 / 4.8 | 0.242 / 39.8 | 0.221 / 29.9 |
| LaCrO3 | rattle 0.15 Å | 5 | 2.161 | 0.427 / 36.4 | 0.239 / 74.9 | 0.366 / 43.0 |
| LaCrO3 | all | 35 | 0.761 | 0.178 / 12.9 | 0.151 / 25.0 | 0.169 / 20.0 |
| YCrO3 | volume | 6 | 0.063 | 0.076 / 19.3 | 0.058 / 15.1 | 0.069 / 15.0 |
| YCrO3 | strain + rattle | 8 | 0.647 | 0.159 / 7.2 | 0.266 / 25.1 | 0.128 / 14.6 |
| YCrO3 | rattle 0.03 Å | 5 | 0.421 | 0.110 / 2.0 | 0.205 / 8.9 | 0.100 / 1.9 |
| YCrO3 | rattle 0.06 Å | 5 | 0.725 | 0.166 / 4.4 | 0.302 / 28.2 | 0.138 / 8.4 |
| YCrO3 | rattle 0.10 Å | 5 | 1.355 | 0.312 / 29.1 | 0.377 / 72.7 | 0.233 / 12.1 |
| YCrO3 | rattle 0.15 Å | 5 | 2.304 | 0.405 / 53.7 | 0.385 / 127.9 | 0.352 / 12.7 |
| YCrO3 | all | 35 | 0.847 | 0.194 / 18.2 | 0.254 / 43.5 | 0.161 / 11.2 |

Force slope (least-squares slope of predicted against DFT force components
through the origin; below 1 means the model is too soft) and bulk modulus
from the seven volume frames:

| | DFT | MACE-MP | MatPES-PBE | CHGNet |
|---|---|---|---|---|
| LaCrO3 force slope, 28 distorted frames | 1 | 1.10 | 0.87 | 0.97 |
| YCrO3 force slope, 28 distorted frames | 1 | 1.13 | 0.79 | 1.03 |
| LaCrO3 force slope, rattle 0.03 Å | 1 | 0.86 | 0.71 | 0.74 |
| YCrO3 force slope, rattle 0.03 Å | 1 | 1.08 | 0.53 | 0.88 |
| LaCrO3 bulk modulus (GPa) | 182 | 170 | 145 | 143 |
| YCrO3 bulk modulus (GPa) | 195 | 198 | 135 | 153 |
| LaCrO3 volume at minimum (Å³) | 239.6 | 246.2 | 237.2 | 245.7 |
| YCrO3 volume at minimum (Å³) | 222.2 | 228.7 | 216.3 | 228.9 |

Reading:

1. MACE-MatPES-PBE is the only model trained on the functional used here, and
   it is the one with a systematic error. Its forces follow the DFT forces
   closely (correlation 0.99) but are too small, most of all for YCrO3 near
   equilibrium (slope 0.53), and its bulk moduli are 20 to 30 % low. Its
   YCrO3 energy error grows to 128 meV/atom at the 0.15 Å rattle.
2. The softening does not come from the pseudopotentials: a second set of
   runs with GBRV ultrasoft pseudopotentials gives the same forces and bulk
   moduli (next section). Both sets use Quantum ESPRESSO, so an error common
   to the code is not excluded, and nothing here is compared with experiment.
3. MACE-MP and CHGNet were trained on PBE+U (U = 3.7 eV on Cr), and the
   reference here is plain PBE. Their errors include that difference, for
   example their 3 % larger volumes, so this table does not rank them.
4. On the relaxed-cell frames the MatPES-PBE error equals the DFT force
   itself, because those frames are that model's own minimum.

### Independent check with other pseudopotentials

```bash
cd dft && ./gbrv_check.sh && cd .. && .venv/bin/python gbrv_compare.py
```

Twelve frames per compound (the relaxed cell, the six volume frames and the
five 0.03 Å rattles) were recomputed with GBRV ultrasoft pseudopotentials
(from www.physics.rutgers.edu/gbrv) in place of the
pslibrary PAW ones. Everything else is unchanged except the cutoff, 40 / 200
Ry, which differs from 55 / 275 Ry by at most 0.003 eV/Å in the forces of one
frame. All 24 runs converged to the same insulating G-type AFM state. Outputs
are in `dft/gbrv/`, numbers in `results/gbrv_check.json`.

| | LaCrO3 | YCrO3 |
|---|---|---|
| Force difference GBRV - PAW on the rattles, mean (eV/Å) | 0.007 | 0.002 |
| Same, largest component (eV/Å) | 0.032 | 0.013 |
| Slope of GBRV against PAW forces | 1.009 | 0.999 |
| Volume at minimum, PAW / GBRV (Å³) | 239.6 / 239.8 | 222.2 / 222.1 |
| Bulk modulus, PAW / GBRV (GPa) | 182 / 182 | 195 / 195 |
| MatPES-PBE force slope against PAW / GBRV | 0.71 / 0.70 | 0.53 / 0.53 |
| MACE-MP force slope against PAW / GBRV | 0.86 / 0.84 | 1.08 / 1.08 |
| CHGNet force slope against PAW / GBRV | 0.74 / 0.73 | 0.88 / 0.88 |

The two pseudopotential sets agree to about 1 % in the forces and to the
last digit in the bulk modulus, so the MatPES-PBE softening is the same
against either reference. The open VASP PBE frames (see the earlier check on open DFT data) cannot add
to this: their only frames with non-zero forces are a cubic 5-atom
LaCrO3 cell, where the MatPES-PBE slope is 0.93.

## Fine-tuning (2026-12-11)

```bash
.venv/bin/python finetune_data.py && ./finetune.sh && .venv/bin/python score_finetuned.py
```

`finetune_data.py` holds out 7 frames per compound (one volume frame, two
strain + rattle, one of each rattle size) and writes the other 56 to
`dft/train.extxyz`. QE and VASP total energies have different zeros, so each
compound's DFT energies are shifted by one constant that makes the
relaxed-cell frame equal to the pretrained model's energy for it. Energy
differences are unchanged.

`finetune.sh` runs `mace_run_train` from the pretrained model: all weights
trainable, energies and forces only, 100 epochs, learning rate 0.001, batch
size 4, CPU, float64. Five of the 56 frames are used for validation. It takes
about 16 minutes. The log is `results/finetune.log`; the model itself is not
in the repository. The scores below use `matpes-pbe-ft.model`, the best model
of the first 60 epochs. The model after the energy-weighted last 40 epochs
(`_stagetwo`) is slightly worse on the held-out frames (force MAE 0.034 and
0.036 eV/Å).

Held-out frames (`results/finetune_test.json`):

| Model | Compound | n | Force MAE (eV/Å) | Force slope | Energy error (meV/atom) |
|---|---|---|---|---|---|
| Pretrained | LaCrO3 | 7 | 0.159 | 0.89 | 22.6 |
| Pretrained | YCrO3 | 7 | 0.256 | 0.78 | 42.1 |
| Fine-tuned | LaCrO3 | 7 | 0.027 | 1.00 | 1.0 |
| Fine-tuned | YCrO3 | 7 | 0.030 | 1.03 | 1.0 |

The DFT mean |F| on these frames is 0.85 eV/Å. With the fine-tuned model the
fit to the seven volume frames gives 240.3 Å³ and 179 GPa for LaCrO3 and
223.6 Å³ and 191 GPa for YCrO3, against 239.6 / 182 and 222.2 / 195 from DFT.
Six of those seven frames per compound were in the training set, so this is
a consistency check, not a test.

### Repeats

```bash
./repeat_finetune.sh
```

Five more fine-tunes, each with a different training seed (1 to 5) and a
different random held-out split: 7 frames per compound, with the same number
of each kind of distortion as in the main run. They run in parallel and stop
after the 60 first-stage epochs, which is where the scored model of the main
run comes from. The pretrained model is scored on each split too, so its
numbers vary as well. The held-out frame numbers are in
`results/repeats/seed_*.split`, the scores per seed in
`results/repeats/seed_*.json` and the summary in
`results/finetune_repeats.json`.

Across the five repeats the fine-tuned force MAE lies between 0.022 and 0.029
eV/Å and the force slope between 0.98 and 1.01. The pretrained force MAE lies
between 0.147 and 0.275 eV/Å and its slope between 0.76 and 0.87.

The limits of this result are listed at the top.

PBE+U frames would be needed to test MACE-MP and CHGNet on their own
functional. The Hubbard correction in Quantum ESPRESSO is not the same as in
VASP, so that comparison would carry its own offset.

## Earlier check: published values (2026-12-10)

```bash
.venv/bin/python benchmark.py
```

About three minutes on CPU. Output goes to `results/zero_shot.json`.

Reference values are in `reference.json`, read from the preprint: Quantum
ESPRESSO, PBE, PAW, G-type AFM, Pnma. The paper says lattice parameter a was
optimised. So the benchmark does the same thing: it fixes the cell shape at
the published b/a and c/a ratios, scans a from 5.30 to 5.90 Å, relaxes the
internal positions at each point and takes the minimum ("fixed shape"). A second run relaxes the cell
freely ("free cell").

Starting structures are the Materials Project Pnma entries, downloaded from
NOMAD (`data/nomad/pnma_runs.json`, entry ids inside, CC BY 4.0).

### Results

Fixed shape, DFT value in the header row:

| | a (Å) | Cr-O axial (Å) | Cr-O-Cr axial (°) | Cr-O-Cr equatorial (°) |
|---|---|---|---|---|
| **LaCrO3, published DFT** | 5.6093 | 2.0254 | 159.51 | 159.25 |
| MACE-MP | 5.6167 | 2.0272 | 153.62 | 153.56 |
| MACE-MatPES-PBE | 5.5398 | 1.9885 | 156.48 | 156.04 |
| CHGNet | 5.6154 | 2.0283 | 153.24 | 154.11 |
| **YCrO3, published DFT** | 5.5564 | 2.0449 | 145.43 | 147.40 |
| MACE-MP | 5.4810 | 2.0310 | 143.00 | 145.22 |
| MACE-MatPES-PBE | 5.3768 | 1.9855 | 144.21 | 145.47 |
| CHGNet | 5.4837 | 2.0322 | 142.96 | 145.36 |

Free cell (a, b, c in Å):

| | LaCrO3 | YCrO3 |
|---|---|---|
| Published DFT | 5.6093, 7.8846, 5.5646 | 5.5564, 7.8102, 5.5124 |
| MACE-MP | 5.6256, 7.8973, 5.5665 | 5.6154, 7.6757, 5.3198 |
| MACE-MatPES-PBE | 5.5430, 7.7807, 5.5000 | 5.5277, 7.5257, 5.2024 |
| CHGNet | 5.6197, 7.8929, 5.5680 | 5.6215, 7.6720, 5.3226 |

CHGNet Cr moments: 3.00 μB (LaCrO3), 2.97 μB (YCrO3). Published: 2.90 and
2.94 μB at U = 0, 3.18 and 3.21 μB at U = 4.3 eV.

### How to read this

1. LaCrO3 is not an independent test for the two MPtrj models. The published
   cell is within 0.1% of the Materials Project PBE+U entry
   (5.6081, 7.8792, 5.5613 Å), which is in their training data. They reproduce
   a and the Cr-O bond length to 0.15%.
2. The remaining differences (the Cr-O-Cr angles of LaCrO3 and the YCrO3
   cell) are still being checked against the original calculation files.
   Until that is done they do not count as model errors.

So this check shows no model failure that fine-tuning could fix.

## Earlier check: open DFT data (2026-12-10)

```bash
.venv/bin/python fetch_nomad.py
```

```bash
.venv/bin/python force_test.py
```

`fetch_nomad.py` downloads every NOMAD entry for LaCrO3, YCrO3 and CaCrO3
(181 entries, all space groups, CC BY 4.0). 161 carry forces, 463 frames in
total. After dropping frames whose forces vanish by symmetry and exact
duplicates, 221 frames remain. Entry ids are in `data/nomad/frames.json`,
entries without forces in `data/nomad/skipped.json`.

Force MAE per component in eV/Å. Results are split by source because the
sources differ in functional and in whether a model was trained on them.

| Source (compounds) | Relation to training data | Frames | DFT mean abs. force | MACE-MP | MACE-MatPES-PBE | CHGNet |
|---|---|---|---|---|---|---|
| Döhn et al., PBE+U 3.7 (Ca) | independent, same functional as MACE-MP and CHGNet | 12 | 0.003 | 0.026 | 0.088 | 0.019 |
| Zongguo Wang, PBE without U (La) | independent, same functional as MACE-MatPES | 24 | 0.025 | 0.005 | 0.004 | 0.012 |
| Dallmann et al., functional not recorded (La) | independent | 13 | 0.015 | 0.024 | 0.016 | 0.013 |
| Zhao et al., PBE+U (Cr U = 2 to 3) (Ca, La, Y) | independent, other U | 6 | 0.047 | 0.078 | 0.051 | 0.070 |
| Alexandria, PBEsol (Ca, La, Y) | independent, other functional | 102 | 0.021 | 0.089 | 0.026 | 0.093 |
| Alexandria, SCAN (Ca, La, Y) | independent, other functional | 5 | 0.026 | 0.077 | 0.031 | 0.077 |
| LOBSTER database, PBE+U 3.7 (La, Y) | new calculation on Materials Project structures | 2 | 0.057 | 0.015 | 0.050 | 0.024 |
| Alexandria PBE, PBE+U 3.7 (Y) | may be in MACE-MP (sAlex); not in CHGNet | 29 | 0.017 | 0.017 | 0.031 | 0.025 |
| Materials Project, PBE+U 3.7 (Ca, La, Y) | training data of MACE-MP and CHGNet | 28 | 0.060 | 0.030 | 0.050 | 0.029 |

How to read this:

1. The frames are relaxation steps and single points near equilibrium. The
   mean DFT force is 0.003 to 0.06 eV/Å and the largest single component is
   1.06 eV/Å. Many errors are as large as the forces themselves, so this test
   says little about distorted structures.
2. On independent data with a matching functional the errors are small:
   0.02 to 0.03 eV/Å for MACE-MP and CHGNet on the Döhn CaCrO3 set, 0.004
   for MACE-MatPES on the PBE set. That is at or below the 0.03 to 0.07 eV/Å
   these models usually report.
3. The larger errors follow the functional. The PBE+U models are worst on
   PBEsol and SCAN frames (0.08 to 0.09), where the PBE model without U does
   well (0.03). The PBE model is worst on PBE+U frames (0.09 on Döhn).
   That is a mismatch between references, not a model failure.
4. Groups with 2 to 6 frames are too small to rank models.
5. The DFT magnetic state of each frame was not checked. The models take no
   spin input.

Again no failure that fine-tuning would fix. A meaningful force test needs
frames far from equilibrium (rattled cells, strained cells, MD snapshots),
computed with one fixed functional. No open source found here has them for
these compounds, which is why the DFT set above was computed.

## Data and licence

The code is under the MIT licence (`LICENSE`). The files in `data/nomad/`
come from NOMAD (https://nomad-lab.eu) under CC BY 4.0; the entry ids and
authors are inside the files. The pseudopotentials are not redistributed
here: `dft/fetch_pseudo.sh` downloads the pslibrary 1.0.0 files from
pseudopotentials.quantum-espresso.org and the GBRV files from
www.physics.rutgers.edu/gbrv.
