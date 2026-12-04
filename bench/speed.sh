#!/bin/sh
# Speed of hemosim. Run on an idle machine: everything here is timed by wall clock.
#   sh speed.sh            fit + simulate per benchmark (6 threads), then 100k cells on 1 thread and 1M cells on 8 threads
# Output: one line per timing, "label <tab> seconds <tab> peak GB", also written to results/speed.tsv
H=${HEMOSIM:-$HOME/sparsim-data/hemosim-build/hemosim}; B=$HOME/sparsim-data/bench; PY=$HOME/sparsim-data/.venv/bin/python
OUT="$(cd "$(dirname "$0")/.." && pwd)/results/speed.tsv"; S=$B/speed_scratch; mkdir -p $S; : > "$OUT"
ctrl() { if [ -f $B/$1/meta.json ]; then $PY -c "import json;print(json.load(open('$B/$1/meta.json'))['control'])"; else echo control; fi; }
t() {  # label, command...
  label=$1; shift
  /usr/bin/time -l "$@" > /dev/null 2> $S/time.txt || { echo "$label	FAILED"; tail -3 $S/time.txt; return; }
  awk -v l="$label" '/ real / {s=$1} /maximum resident set size/ {m=$1} END {printf "%s\t%.1f\t%.2f\n", l, s, m/1073741824}' $S/time.txt | tee -a "$OUT"
}
uptime | sed 's/.*load/load/'
for b in blood_compact blood_compact_1k blood_mid blood_full human_sle human_timecourse human_flu_abx human_h5n1 human_h5n1_1k human_h5n1_2k; do
  n=$(($(wc -l < $B/$b/A/obs.tsv) - 1))
  t "fit $b" $H fit --in $B/$b/A --out $S/model --condition condition --control $(ctrl $b) --threads 6
  t "simulate $b ($n cells)" $H simulate --model $S/model --out $S/sim --threads 6
done
t "fit blood_full" $H fit --in $B/blood_full/A --out $S/model --condition condition --control control --threads 6
t "simulate 100000 cells, 1 thread" $H simulate --model $S/model --out $S/sim --n-cells 100000 --threads 1
t "simulate 1000000 cells, 8 threads" $H simulate --model $S/model --out $S/sim --n-cells 1000000 --threads 8
du -sh $S/sim | awk '{print "size of the 1M-cell output\t" $1}' | tee -a "$OUT"
t "experiment, 2 x 6 donors x 5000 cells, 8 threads" $H simulate --model $S/model --out $S/sim --design experiment --treatment sepsis --donors 6 --cells-per-donor 5000 --threads 8
rm -rf "$HOME/sparsim-data/bench/speed_scratch"
uptime | sed 's/.*load/load/'
