"""Refresh hemosim's stored correlation spectra and the two spectrum figures, then the score table and figure.
The stored spectra under results/spectra/*__hemosim*.csv predate the generative simulator (they were the resampler's)."""
import subprocess, sys
import spectrum as SP
from paths import RESULTS

for f in SP.SPECTRA.glob("*__hemosim*.csv"): f.unlink()
for bench in ["blood_compact", "human_h5n1", "human_flu_abx"]:
    A, oA, B, oB = SP.load(bench)
    per = SP.score_one(bench, "hemosim", A, oA, B, oB)
    print(bench, "hemosim spectrum rmse per cell type:", {k: round(v, 3) for k, v in (per or {}).items()})
for bench in ["blood_compact", "human_h5n1"]: SP.figure(bench)
subprocess.run([sys.executable, "-W", "ignore", "report.py"], check=True, stdout=subprocess.DEVNULL)
print("wrote benchmark_scores.csv and benchmark_compact.png")
