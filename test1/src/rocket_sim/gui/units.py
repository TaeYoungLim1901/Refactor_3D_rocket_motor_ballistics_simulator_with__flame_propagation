"""Display units (Step 5.4): SI inside, the user's units at the surface.

Everything numerical in this project is SI and stays SI -- the engines, the
motor document, the .rsim format, the goldens. Units exist only at the GUI
boundary: what a spin box SHOWS, what a plot axis is labelled, what the stats
panel prints. openMotor works the same way, and the user asked for its
imperial option ("in 차원의 단위").

One `UnitPreferences` instance (`preferences`, module singleton) holds the
selection per quantity and emits `changed` when it moves; widgets that render
units subscribe. The selection persists to a small YAML in the user's config
directory -- NOT in the motor document, because units are a preference of the
person, not a property of the motor.

`LengthSpin` is the input-side mechanism: a QDoubleSpinBox whose stored value
is ALWAYS millimeters (so every existing `* MM` boundary and every adapter
keeps meaning what it meant), while the displayed text is rendered in the
active length unit. Switching units re-renders; it never touches the stored
value, so a round trip through a unit switch is exact.
"""

from pathlib import Path

import platformdirs
import yaml
from PySide6.QtCore import QObject, Signal
from PySide6.QtGui import QValidator
from PySide6.QtWidgets import QDoubleSpinBox

# quantity -> unit key -> SI units per display unit (length in meters, etc.).
# The psi factor is openMotor's own 6895 (SimSettings uses it too), so a psi
# figure here matches one read off openMotor exactly.
QUANTITIES = {
    "length": {"m": 1.0, "mm": 1.0e-3, "in": 0.0254},
    "pressure": {"Pa": 1.0, "MPa": 1.0e6, "psi": 6895.0},
    "force": {"N": 1.0, "lbf": 4.4482216152605},
    "mass": {"kg": 1.0, "g": 1.0e-3, "lb": 0.45359237},
}
_DEFAULTS = {"length": "mm", "pressure": "MPa", "force": "N", "mass": "g"}

# Display decimals for a length spin, per unit (an inch needs finer steps).
_LENGTH_DECIMALS = {"mm": 2, "in": 3, "m": 4}
_LENGTH_STEP_MM = {"mm": 1.0, "in": 25.4 * 0.05, "m": 1.0}


def config_path():
    return Path(platformdirs.user_config_dir("rocket_sim")) / "preferences.yaml"


class UnitPreferences(QObject):
    changed = Signal()

    def __init__(self):
        super().__init__()
        self._selected = dict(_DEFAULTS)

    def unit(self, quantity):
        return self._selected[quantity]

    def si_per_unit(self, quantity):
        return QUANTITIES[quantity][self._selected[quantity]]

    def from_si(self, quantity, si_value):
        return si_value / self.si_per_unit(quantity)

    def label(self, quantity):
        return self._selected[quantity]

    # Areas follow the length unit; there is no separate preference.
    def area_label(self):
        return {"mm": "cm²", "in": "in²", "m": "m²"}[self._selected["length"]]

    def area_from_si(self, si_value):
        per = {"mm": 1.0e-4, "in": 0.0254**2, "m": 1.0}[self._selected["length"]]
        return si_value / per

    def set_units(self, mapping):
        """Adopt {quantity: unit} for the given quantities; one changed signal.
        Unknown units raise -- the dialog's combos cannot produce them, so this
        guards hand-edited preference files."""
        for quantity, unit in mapping.items():
            if unit not in QUANTITIES[quantity]:
                raise ValueError(f"unknown {quantity} unit {unit!r}")
        before = dict(self._selected)
        self._selected.update(mapping)
        if self._selected != before:
            self.changed.emit()

    def load(self, path=None):
        """Adopt the persisted selection; a missing or unreadable file keeps
        the defaults (first launch)."""
        path = Path(path) if path is not None else config_path()
        try:
            data = yaml.safe_load(path.read_text(encoding="utf-8"))
        except (OSError, yaml.YAMLError):
            return
        if not isinstance(data, dict):
            return
        known = {q: u for q, u in data.items()
                 if q in QUANTITIES and u in QUANTITIES[q]}
        self.set_units(known)

    def save(self, path=None):
        path = Path(path) if path is not None else config_path()
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(yaml.safe_dump(dict(self._selected)), encoding="utf-8")


preferences = UnitPreferences()


def fmt_length_m(meters, precision=None):
    """A length in meters as display text, '60 mm' / '2.362 in' style."""
    if precision is None:
        precision = _LENGTH_DECIMALS[preferences.unit("length")]
    value = preferences.from_si("length", meters)
    return f"{value:.{precision}f} {preferences.label('length')}"


class LengthSpin(QDoubleSpinBox):
    """A length input that STORES millimeters and DISPLAYS the active unit.

    Every consumer keeps reading `.value()` as millimeters -- the adapters,
    the summaries, the sketches -- so unit switching cannot corrupt a motor.
    Only textFromValue/valueFromText translate, exactly once, at the glass.
    """

    def __init__(self, lo_mm, hi_mm, default_mm, decimals=2):
        super().__init__()
        # Storage precision: fine enough that one display step in ANY unit
        # (0.05 in = 1.27 mm) survives the round trip.
        self.setDecimals(max(decimals, 3))
        self.setRange(lo_mm, hi_mm)
        self.setValue(default_mm)
        self._apply_unit()
        # A bound-method connection auto-disconnects when the spin dies, so
        # per-dialog GrainForm spins do not accumulate on the singleton.
        preferences.changed.connect(self._apply_unit)

    def _mm_per_unit(self):
        return QUANTITIES["length"][preferences.unit("length")] / 1.0e-3

    def _apply_unit(self):
        unit = preferences.unit("length")
        self.setSingleStep(_LENGTH_STEP_MM[unit])
        # setSuffix always refreshes the visible text through textFromValue,
        # which is what re-renders the number after a unit switch.
        self.setSuffix(f" {unit}")

    def textFromValue(self, value_mm):
        unit = preferences.unit("length")
        return f"{value_mm / self._mm_per_unit():.{_LENGTH_DECIMALS[unit]}f}"

    def valueFromText(self, text):
        cleaned = text.removesuffix(self.suffix()).strip().replace(",", ".")
        try:
            return float(cleaned) * self._mm_per_unit()
        except ValueError:
            return self.value()

    def validate(self, text, pos):
        cleaned = text.removesuffix(self.suffix()).strip()
        if cleaned in ("", "-", ".", "-."):
            return QValidator.State.Intermediate, text, pos
        try:
            float(cleaned.replace(",", "."))
        except ValueError:
            return QValidator.State.Invalid, text, pos
        return QValidator.State.Acceptable, text, pos
