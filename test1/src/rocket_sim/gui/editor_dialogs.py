"""Modal editors for the motor panel's lists (Step 5.2).

Two kinds, matching the two kinds of thing in the panel:

  * `GrainDialog` edits ONE grain by value: the form is loaded from a
    GrainSpec copy, validation runs on OK, and Cancel discards -- list entries
    are values, so copy-in/copy-out is natural.
  * `ComponentDialog` shows one of the PERSISTENT component forms (nozzle,
    propellant, chamber, ignition, simulation). Those widgets ARE the panel's
    state -- the same objects to_motor_config reads and the dirty tracking
    watches -- so edits apply live and the only button is Close. That keeps
    every 5.1 contract (widget attributes, _watch registration) intact while
    the forms move off the panel face into dialogs.
"""

from PySide6.QtWidgets import QDialog, QDialogButtonBox, QMessageBox, QVBoxLayout

from rocket_sim.gui.grain_forms import GrainForm


class ComponentDialog(QDialog):
    """A persistent dialog around one component form. Create once, `exec()` on
    every Edit; the wrapped widget lives as long as the panel does."""

    def __init__(self, title, widget, parent=None):
        super().__init__(parent)
        self.setWindowTitle(title)
        layout = QVBoxLayout(self)
        layout.addWidget(widget)
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        buttons.rejected.connect(self.reject)
        buttons.clicked.connect(lambda *_: self.accept())
        layout.addWidget(buttons)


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
