"""Regenerate the 3D regression goldens in tests/golden/.

    python tools/gen_3d_baseline.py            # all cases
    python tools/gen_3d_baseline.py <case>...  # named cases only

Only run this from a step that INTENTIONALLY changes 3D physics, and report
the resulting deltas (max |dPc|, |dF|, burn time) in that step's commit
message -- the goldens exist so an unintended change fails loudly. Case
definitions live in tests/baseline_cases.py, shared with the test.
"""

import sys
from pathlib import Path

import numpy as np

_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(_ROOT / "src"))
sys.path.insert(0, str(_ROOT / "tests"))

from baseline_cases import CASES, CHANNELS, run_case  # noqa: E402

GOLDEN_DIR = _ROOT / "tests" / "golden"

# %.17g round-trips an IEEE-754 double exactly, so the goldens support the
# bit-identical (rtol=1e-12) comparison the regression test makes.
_FMT = "%.17g"


def write_case(name):
    result = run_case(name)
    table = np.column_stack([getattr(result, ch) for ch in CHANNELS])
    path = GOLDEN_DIR / f"{name}.csv"
    np.savetxt(path, table, delimiter=",", fmt=_FMT, header=",".join(CHANNELS),
               comments="")
    print(f"{name}: {table.shape[0]} rows -> {path}")
    return table


def main(argv):
    names = argv[1:] or list(CASES)
    unknown = [n for n in names if n not in CASES]
    if unknown:
        raise SystemExit(f"unknown case(s): {', '.join(unknown)}")
    GOLDEN_DIR.mkdir(parents=True, exist_ok=True)
    for name in names:
        write_case(name)


if __name__ == "__main__":
    main(sys.argv)
