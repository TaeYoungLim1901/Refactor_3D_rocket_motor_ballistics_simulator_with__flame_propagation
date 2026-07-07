# rocket_sim

3D level-set burnback tracking and internal ballistics simulator for KNSB solid rocket motors.

## Quick start (Windows, no setup)

Double-click **`run_simulator.bat`** (or run it from a terminal). On first launch
it creates a local `venv`, installs the pinned dependencies from
`requirements.txt`, and starts the GUI. Subsequent launches reuse the existing
`venv` and start immediately. The whole project folder is self-contained and can
be copied to any machine — nothing is hardcoded to an absolute path.

## Manual / developer setup

```
py -3.13 -m venv .venv
.venv\Scripts\Activate.ps1
pip install -e .[test]
```

## Usage

- Phase 1 CLI harness: `rocket-sim-cli --shape bates --ignition core_only`
- Phase 2 standalone viewer: `rocket-sim-viewer --shape bates --ignition core_only`
- Phase 4 GUI: `rocket-sim-gui`

See `docs/assumptions.md` for physical constants, unit conventions, and modeling assumptions.
