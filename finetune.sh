#!/bin/zsh
# Fine-tune MACE-MatPES-PBE on the training frames (energies and forces, no stress).
# Run from the repository root after finetune_data.py. Output in finetune/.
# From epoch 60 the loss weights the energy more (MACE "stage two" defaults).
# EPOCHS, SWA and OUT can be overridden for a quick test; SEED, DATA (folder
# with train.extxyz and test.extxyz) and OMP_NUM_THREADS for repeats.
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
.venv/bin/mace_run_train \
  --name=matpes-pbe-ft --work_dir=${OUT:-finetune} --seed=${SEED:-1} \
  --foundation_model=$HOME/.cache/mace/MACEmatpespbeomatftmodel \
  --multiheads_finetuning=False --E0s=foundation \
  --train_file=${DATA:-dft}/train.extxyz --valid_fraction=0.1 --test_file=${DATA:-dft}/test.extxyz \
  --energy_key=REF_energy --forces_key=REF_forces \
  --loss=weighted --energy_weight=1 --forces_weight=10 --compute_stress=False \
  --lr=0.001 --batch_size=4 --max_num_epochs=${EPOCHS:-100} --ema --ema_decay=0.99 --swa --start_swa=${SWA:-60} \
  --device=cpu --default_dtype=float64
