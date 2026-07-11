"""Modal editors for list-held objects (Step 5.2): today, one grain.

The motor panel's grain LIST holds GrainSpecs; adding or editing one opens a
GrainDialog wrapping a GrainForm. Validation runs on OK -- an invalid geometry
keeps the dialog open with the message, matching how the old single-grain panel
refused to configure.
"""

from PySide6.QtWidgets import QDialog, QDialogButtonBox, QMessageBox, QVBoxLayout

from rocket_sim.gui.grain_forms import GrainForm


class GrainDialog(QDialog):
    """Edit one grain modally. Use the `edit_grain` helper."""

    def __init__(self, grain=None, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Edit grain" if grain is not None else "Add grain")
        layout = QVBoxLayout(self)
        self.form = GrainForm()
        if grain is not None:
            self.form.set_grain(grain)
        layout.addWidget(self.form)

        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok
            | QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(self._validate_and_accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)
        self.result_grain = None

    def _validate_and_accept(self):
        try:
            self.result_grain = self.form.grain()
        except ValueError as exc:
            QMessageBox.warning(self, "Invalid grain", str(exc))
            return
        self.accept()


def edit_grain(parent, grain=None):
    """Run the dialog; returns the edited GrainSpec, or None on cancel."""
    dialog = GrainDialog(grain, parent)
    if dialog.exec() == QDialog.DialogCode.Accepted:
        return dialog.result_grain
    return None
