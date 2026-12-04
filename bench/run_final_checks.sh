#!/bin/sh
# After the final defaults were set: (1) regenerate the planted designs and rerun the planted
# checks; (2) seed replicates of hemosim and scVI on human H5N1, the closest comparison, to see
# how much of the difference between them is noise.
PY=$HOME/sparsim-data/.venv/bin/python; H=$HOME/sparsim-data/hemosim-build/hemosim; B=$HOME/sparsim-data/bench
sc() { OMP_NUM_THREADS=3 VECLIB_MAXIMUM_THREADS=3 $PY -W ignore score.py $1 $2 2>&1 | tail -1 | cut -c1-140; }
M=$B/blood_full/hemosim_model
$H simulate --model $M --out $B/blood_full/sim_planted_estimated --design planted --treatment sepsis --effects estimated --donors 3 --cells-per-donor 5000 --threads 6 > /dev/null 2>&1
$H simulate --model $M --out $B/blood_full/sim_planted_shuffled --design planted --treatment sepsis --effects shuffled --donors 6 --cells-per-donor 3000 --threads 6 > /dev/null 2>&1
OMP_NUM_THREADS=3 VECLIB_MAXIMUM_THREADS=3 $PY -W ignore planted_check.py 2>&1 | tail -22
for b in human_h5n1 human_h5n1_1k; do
  for s in 1 2 3 4 5; do
    $H simulate --model $B/$b/hemosim_model --out $B/$b/sim_hemosim_s$s --seed $s --threads 6 > /dev/null 2>&1; sc $b hemosim_s$s
  done
done
for b in human_h5n1 human_h5n1_1k; do
  for s in 1 2 3; do
    SCVI_SEED=$s OMP_NUM_THREADS=2 $PY -W ignore run_scvi.py $b default mps 128 scvi_default_s$s > $B/$b/log_scvi_default_s$s.txt 2>&1; sc $b scvi_default_s$s
  done
done
