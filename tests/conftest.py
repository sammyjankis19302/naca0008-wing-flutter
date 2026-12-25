"""Let the tests import the packages and the analysis scripts from any folder."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
for folder in (ROOT, ROOT / "analysis", ROOT / "nastran"):
    sys.path.insert(0, str(folder))
