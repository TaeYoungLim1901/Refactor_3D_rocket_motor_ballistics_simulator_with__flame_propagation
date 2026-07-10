"""Golden-file regression for the 3D level-set + chamber-ODE path.

Locks the headless run_simulation() output of the GUI-default BATES case
(with and without the igniter) to committed CSVs. Any physics change --
intended or not -- shows up here as a numeric diff.

Both cases run to burnout (68 macro steps) in ~5 s each on the reference
machine, so the full case is compared; no truncation is needed.

Regenerate with `python tools/gen_3d_baseline.py` ONLY from a step that
intentionally changes physics, and quantify the deltas in the commit
message (docs/MASTER_PLAN.md, Step 0.3).
"""

from pathlib import Path

import numpy as np
import pytest

from baseline_cases import CASES, CHANNELS, run_case

GOLDEN_DIR = Path(__file__).parent / "golden"

# Bit-identical in practice; 1e-12 absorbs nothing but %.17g text round-trip
# (which is itself exact) -- it is a tripwire, not a tolerance.
RTOL = 1e-12


@pytest.mark.parametrize("name", sorted(CASES))
def test_matches_golden(name):
    golden = np.genfromtxt(GOLDEN_DIR / f"{name}.csv", delimiter=",", names=True)
    result = run_case(name)

    assert len(golden) == len(result.t), (
        f"{name}: {len(result.t)} steps vs {len(golden)} in the golden")
    for channel in CHANNELS:
        np.testing.assert_allclose(
            getattr(result, channel), golden[channel], rtol=RTOL,
            err_msg=f"{name}: channel {channel} deviates from the golden")
