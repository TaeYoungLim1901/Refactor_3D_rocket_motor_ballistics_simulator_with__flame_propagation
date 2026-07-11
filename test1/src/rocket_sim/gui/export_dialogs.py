"""Result-export dialogs (Step 5.5): CSV channel/grain selection, .eng fields.

Both dialogs only COLLECT choices; the writing lives in Qt-free fileio
modules (csv_export.py, eng.py) and the file dialog in main_window, so every
piece is testable headlessly: construct the dialog, poke its widgets, read
`selection()` / `values()`.
"""

from PySide6.QtWidgets import (
    QCheckBox, QDialog, QDialogButtonBox, QDoubleSpinBox, QFormLayout,
    QGroupBox, QLineEdit, QVBoxLayout,
)

from rocket_sim.fileio.csv_export import grain_count
from rocket_sim.gui.units import LengthSpin


class CsvExportDialog(QDialog):
    """Which channels, which grains. Everything starts checked; time is
    always exported and therefore not offered as a choice."""

    def __init__(self, channels, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Export results CSV")
        layout = QVBoxLayout(self)

        channel_group = QGroupBox("Channels")
        channel_layout = QVBoxLayout(channel_group)
        self._channel_checks = {}
        for name in channels:
            if name == "time":
                continue
            check = QCheckBox(name)
            check.setChecked(True)
            channel_layout.addWidget(check)
            self._channel_checks[name] = check
        layout.addWidget(channel_group)

        self._grain_checks = []
        grains = grain_count(channels)
        if grains > 1:
            grain_group = QGroupBox("Grains (per-grain channels)")
            grain_layout = QVBoxLayout(grain_group)
            for g in range(grains):
                check = QCheckBox(f"Grain {g + 1}")
                check.setChecked(True)
                grain_layout.addWidget(check)
                self._grain_checks.append(check)
            layout.addWidget(grain_group)

        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok
            | QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def selection(self):
        """(include, grains) for csv_export.save. grains is None when the
        table is single-grain (no boxes shown -- nothing to deselect)."""
        include = [name for name, check in self._channel_checks.items()
                   if check.isChecked()]
        if not self._grain_checks:
            return include, None
        grains = [g for g, check in enumerate(self._grain_checks)
                  if check.isChecked()]
        return include, grains


class EngExportDialog(QDialog):
    """Header fields of a RASP .eng block. The designation is prefilled from
    the run (editable -- it is a label, not physics); diameter/length prefill
    from the chamber, since the .eng describes the MOTOR envelope a flight
    simulator needs, which the propellant grain does not know."""

    def __init__(self, designation, diameter_mm, length_mm, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Export RASP .eng")
        layout = QVBoxLayout(self)
        form = QFormLayout()

        self.name_edit = QLineEdit(designation)
        self.manufacturer_edit = QLineEdit("rocket_sim")
        self.diameter_spin = LengthSpin(1.0, 1000.0, diameter_mm)
        self.length_spin = LengthSpin(1.0, 10000.0, length_mm)
        self.hardware_mass_spin = QDoubleSpinBox()
        self.hardware_mass_spin.setRange(0.0, 1000.0)
        self.hardware_mass_spin.setDecimals(3)
        self.hardware_mass_spin.setSuffix(" kg")
        self.append_check = QCheckBox("Append to an existing .eng file")

        form.addRow("Designation", self.name_edit)
        form.addRow("Manufacturer", self.manufacturer_edit)
        form.addRow("Motor diameter", self.diameter_spin)
        form.addRow("Motor length", self.length_spin)
        form.addRow("Hardware mass", self.hardware_mass_spin)
        layout.addLayout(form)
        layout.addWidget(self.append_check)

        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok
            | QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def values(self):
        """Keyword arguments for eng.save (minus path/time/force)."""
        return {
            "name": self.name_edit.text().strip() or "N/A",
            "manufacturer": self.manufacturer_edit.text().strip() or "rocket_sim",
            "diameter_m": self.diameter_spin.value() * 1.0e-3,
            "length_m": self.length_spin.value() * 1.0e-3,
            "hardware_mass_kg": self.hardware_mass_spin.value(),
            "append": self.append_check.isChecked(),
        }
