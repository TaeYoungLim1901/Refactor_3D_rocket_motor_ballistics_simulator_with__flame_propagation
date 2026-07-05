# rocket_sim

3D level-set burnback tracking and internal ballistics simulator for KNSB solid rocket motors.

## Setup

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
