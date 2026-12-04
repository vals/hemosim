from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT)); sys.path.insert(0, str(ROOT.parent / "scripts"))
WORK = Path.home() / "sparsim-data"
BENCH = WORK / "bench"
BIN = WORK / "hemosim-build" / "hemosim"
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)
SEED = 20261201
CONDITION = {"SC": "control", "SM": "sepsis", "SA": "sepsis_ART"}
