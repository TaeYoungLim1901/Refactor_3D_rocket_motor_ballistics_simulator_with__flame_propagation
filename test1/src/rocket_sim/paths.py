"""Filesystem anchors resolved relative to this source file, so file I/O never
depends on the process's current working directory.

Anchoring on ``Path(__file__)`` (rather than ``Path.cwd()`` or a hardcoded
absolute path) is what lets the project be zipped up, dropped on another
machine, and run from any launch directory without path conflicts.
"""

from pathlib import Path

# .../<project root>/src/rocket_sim/paths.py
PACKAGE_ROOT = Path(__file__).resolve().parent          # .../src/rocket_sim
PROJECT_ROOT = PACKAGE_ROOT.parent.parent               # .../<project root>

# Default location for simulation artifacts (phi snapshots, metadata, exported
# animations). Callers may still override with an explicit path.
OUTPUTS_DIR = PROJECT_ROOT / "outputs"
