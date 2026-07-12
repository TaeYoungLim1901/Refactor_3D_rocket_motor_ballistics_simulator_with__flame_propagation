"""Bake the shipped thermochem reference tables (Step 6.4b).

Runs live CEA (rocketcea) for every recipe in ext/thermochem.RECIPES over
1..12 MPa and writes src/rocket_sim/data/thermochem/<name>.json -- the
offline fallback `points_for` uses when rocketcea is not importable
(PyInstaller decision deferred to 8.1). Rerun only when a recipe card
changes; the outputs are committed.

    venv\\Scripts\\python.exe tools\\gen_thermochem.py
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from rocket_sim.ext import thermochem  # noqa: E402

PRESSURES = [1.0e6 * p for p in (1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0)]


def main():
    for name, recipe in thermochem.RECIPES.items():
        points = thermochem.cea_points(recipe, PRESSURES)
        path = thermochem.save_reference(name, points)
        mid = points[len(points) // 2]
        print(f"{path.name}: {len(points)} points; @{mid.pc / 1e6:.0f} MPa "
              f"T0={mid.t0:.1f} K, gamma={mid.gamma:.4f}, "
              f"M_eff={mid.m_eff:.2f} g/mol, c*={mid.cstar:.1f} m/s")


if __name__ == "__main__":
    main()
