"""Unit preferences dialog (Step 5.4): pick a unit per quantity.

Edits the module singleton `units.preferences` on OK and persists it; Cancel
leaves everything untouched. Inputs re-render immediately (LengthSpin
subscribes to the singleton); plots and statistics pick the new units up on
the next run, and the dialog says so rather than pretending otherwise.
"""

from PySide6.QtWidgets import (
    QComboBox, QDialog, QDialogButtonBox, QFormLayout, QLabel, QVBoxLayout)

from rocket_sim.gui import units

_ROWS = (("length", "Length"), ("pressure", "Pressure"),
         ("force", "Force"), ("mass", "Mass"))


class PreferencesDialog(QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Preferences")
        layout = QVBoxLayout(self)
        form = QFormLayout()
        layout.addLayout(form)

        self._combos = {}
        for quantity, label in _ROWS:
            combo = QComboBox()
            combo.addItems(units.QUANTITIES[quantity])
            combo.setCurrentText(units.preferences.unit(quantity))
            form.addRow(label, combo)
            self._combos[quantity] = combo

        note = QLabel("Inputs re-render immediately; plots and statistics use "
                      "the new units from the next run.")
        note.setWordWrap(True)
        layout.addWidget(note)

        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok
                                   | QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(self._apply_and_accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)

    def _apply_and_accept(self):
        units.preferences.set_units(
            {q: combo.currentText() for q, combo in self._combos.items()})
        units.preferences.save()
        self.accept()
