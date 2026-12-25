"""Rebuild every table in results/ and every figure from the Nastran output in this repository.

    python analysis/run_all.py          about two minutes

Nastran is not needed: its output files are in nastran/output/.
"""
import runpy
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPTS = ["independent_check.py",                        # first: modes.py and static_load.py use its tables
           "wing_model.py", "modes.py", "flutter.py", "flutter_mode.py", "divergence.py", "kick.py", "shake.py",
           "network.py", "static_load.py"]

if __name__ == "__main__":
    sys.path.insert(0, str(HERE))
    start = time.time()
    for name in SCRIPTS:
        t = time.time()
        print(f"\n=== {name}")
        runpy.run_path(str(HERE / name), run_name="__main__")
        print(f"=== {name} done in {time.time() - t:.0f} s")
    print(f"\nall done in {time.time() - start:.0f} s")
