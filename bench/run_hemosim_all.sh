#!/bin/sh
# hemosim (the generative simulator) on every benchmark: fit on the fit half, simulate the replicate design,
# score against the held-out half. Then seed replicates on human H5N1, more cells than the reference on the
# tuning subsamples, each paper's own measures, and treatment effects.
#   sh run_hemosim_all.sh [stage ...]     stages: main seeds over papers de   (default: all)
PY=$HOME/sparsim-data/.venv/bin/python; H=${HEMOSIM:-$HOME/sparsim-data/hemosim-build/hemosim}; B=$HOME/sparsim-data/bench
export OMP_NUM_THREADS=3 VECLIB_MAXIMUM_THREADS=3
stages=${*:-main seeds over papers de}
ctrl() { if [ -f $B/$1/meta.json ]; then $PY -c "import json;print(json.load(open('$B/$1/meta.json'))['control'])"; else echo control; fi; }
sc() { $PY -W ignore score.py $1 $2 2>&1 | tail -1 | cut -c1-200; }
run() {  # benchmark, method name, seed, cells per reference cell
  n=$(($(wc -l < $B/$1/A/obs.tsv) - 1))
  $H fit --in $B/$1/A --out $B/$1/model_$2 --condition condition --control $(ctrl $1) --threads 6 --seed $3 2> $B/$1/log_fit_$2.txt || { echo "fit failed: $1 $2"; return; }
  $H simulate --model $B/$1/model_$2 --out $B/$1/sim_$2 --threads 6 --seed $3 --n-cells $((n * $4)) 2> $B/$1/log_sim_$2.txt || { echo "simulate failed: $1 $2"; return; }
  sc $1 $2
}
for st in $stages; do case $st in
  main) for b in human_h5n1 human_flu_abx human_sle human_timecourse blood_compact human_h5n1_1k human_h5n1_2k blood_compact_1k blood_mid blood_full human_sle_small human_timecourse_small blood_small; do run $b hemosim 1 1; done ;;
  seeds) for b in human_h5n1 human_h5n1_1k; do for s in 1 2 3 4 5; do run $b hemosim_s$s $s 1; done; done ;;
  over) for b in human_sle_small human_timecourse_small blood_small; do for k in 1 2 4; do run $b hemosim_over$k 1 $k; done; done
        $PY -W ignore oversample_grouped.py 2>&1 | tail -12 ;;
  papers) for b in human_h5n1 human_flu_abx blood_compact human_h5n1_1k human_h5n1_2k blood_compact_1k; do $PY -W ignore paper_metrics.py $b hemosim 2>&1 | tail -1; done
          $PY -W ignore paper_metrics_report.py 2>&1 | tail -3 ;;
  de) for b in human_h5n1 human_flu_abx human_sle human_timecourse blood_compact; do $PY -W ignore de_effects.py $b hemosim 2>&1 | tail -1 | cut -c1-200; done ;;
esac; done
