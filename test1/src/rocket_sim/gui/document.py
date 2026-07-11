"""The open-document controller: what File > New/Open/Save/Import is.

One `MotorDocument` sits between the menu bar and the motor panel. It owns the
current file path and the unsaved-changes flag, runs the file dialogs, and
routes a load through the panel's `apply_motor_config` and a save through its
`to_motor_config`. The panel knows nothing about files; the file formats
(`fileio/`) know nothing about Qt. This is the only place the two meet.

Two file kinds:
  * `.rsim` -- our own document, a superset. New/Open/Save/Save As.
  * `.ric`  -- openMotor interop. Import/Export only, and each warns about what
    the other tool cannot represent (`fileio/ric.py` returns those alerts). An
    import is a foreign motor, so it opens UNTITLED: the next Save writes .rsim.

`dirty` tracks edits since the last save/load, distinct from the panel's own
`_is_modified` (which only asks whether the next Start must reconfigure). The
window title carries the filename and a `*` while dirty.
"""

from pathlib import Path

from PySide6.QtCore import QObject, Signal
from PySide6.QtWidgets import QFileDialog, QMessageBox

from rocket_sim.alerts import has_errors
from rocket_sim.fileio import ric, rsim
from rocket_sim.motor import default_motor

_RSIM_FILTER = "rocket_sim motor (*.rsim)"
_RIC_FILTER = "openMotor motor (*.ric)"


class MotorDocument(QObject):
    """Wraps the motor panel with New/Open/Save/Import/Export. `dialog_parent` is
    the widget file dialogs and message boxes anchor to (the main window)."""

    changed = Signal()   # path or dirty flag moved; the window retitles

    def __init__(self, panel, dialog_parent):
        super().__init__()
        self._panel = panel
        self._parent = dialog_parent
        self._path = None
        self._dirty = False
        panel.config_changed.connect(self._on_edited)

    # -- state the window shows ------------------------------------------------

    @property
    def path(self):
        return self._path

    @property
    def dirty(self):
        return self._dirty

    def title(self):
        name = Path(self._path).name if self._path else "Untitled"
        return f"{'*' if self._dirty else ''}{name}"

    def _on_edited(self):
        if not self._dirty:
            self._dirty = True
            self.changed.emit()

    def _loaded(self, path):
        """Applying a config edits widgets, which sets dirty via config_changed;
        a freshly loaded document is clean, so clear it afterward."""
        self._path = path
        self._dirty = False
        self.changed.emit()

    # -- operations (each returns True on success) -----------------------------

    def new(self):
        if not self._confirm_discard():
            return False
        self._panel.apply_motor_config(default_motor())
        self._loaded(None)
        return True

    def open(self):
        if not self._confirm_discard():
            return False
        path, _ = QFileDialog.getOpenFileName(
            self._parent, "Open motor", "", _RSIM_FILTER)
        if not path:
            return False
        try:
            config = rsim.load(path)
        except (OSError, ValueError, KeyError) as exc:
            QMessageBox.warning(self._parent, "Open failed", str(exc))
            return False
        return self._apply_loaded(config, path)

    def save(self):
        if self._path is None:
            return self.save_as()
        return self._write_rsim(self._path)

    def save_as(self):
        path, _ = QFileDialog.getSaveFileName(
            self._parent, "Save motor as", self._path or "motor.rsim", _RSIM_FILTER)
        if not path:
            return False
        if not path.lower().endswith(".rsim"):
            path += ".rsim"
        return self._write_rsim(path)

    def import_ric(self):
        if not self._confirm_discard():
            return False
        path, _ = QFileDialog.getOpenFileName(
            self._parent, "Import openMotor .ric", "", _RIC_FILTER)
        if not path:
            return False
        try:
            config = ric.load(path)
        except (OSError, ValueError, KeyError) as exc:
            QMessageBox.warning(self._parent, "Import failed", str(exc))
            return False
        # A foreign motor opens untitled: Save will write our own .rsim, not
        # overwrite the .ric with a lossy re-export.
        return self._apply_loaded(config, None)

    def export_ric(self):
        config = self._panel.to_motor_config()
        if config is None:
            return False        # invalid params; get_config showed the dialog
        path, _ = QFileDialog.getSaveFileName(
            self._parent, "Export as openMotor .ric", "motor.ric", _RIC_FILTER)
        if not path:
            return False
        if not path.lower().endswith(".ric"):
            path += ".ric"
        try:
            alerts = ric.save(config, path)
        except (OSError, ValueError) as exc:
            QMessageBox.warning(self._parent, "Export failed", str(exc))
            return False
        # ric.save never returns ERROR alerts (a refused star is a WARNING with
        # the grain still written under our own key), but report whatever it
        # says openMotor will not understand.
        messages = [str(a) for a in alerts]
        if messages:
            QMessageBox.information(
                self._parent, "Exported with notes",
                "The .ric was written. openMotor notes:\n\n" + "\n".join(messages))
        return True

    # -- shared helpers --------------------------------------------------------

    def _apply_loaded(self, config, path):
        """Load unconditionally, report problems as notes. This used to REFUSE
        a document with validation errors -- which trapped the user's own file:
        anything saved in an unrunnable state (say, two grains on the 3D
        engine) could never be reopened to fix it. Validation gates RUNNING
        (MainWindow checks at Start); a file the panel can display always
        opens. Only a structurally unreadable document (a grain type no form
        edits) still refuses, via apply_motor_config's ValueError."""
        try:
            warnings = self._panel.apply_motor_config(config)
        except ValueError as exc:
            QMessageBox.warning(self._parent, "Cannot open motor", str(exc))
            return False
        self._loaded(path)
        problems = [str(a) for a in config.validate() if has_errors([a])]
        notes = problems + warnings
        if notes:
            QMessageBox.information(
                self._parent, "Opened with notes",
                ("This motor cannot run until fixed:\n\n" if problems else "")
                + "\n".join(notes))
        return True

    def _write_rsim(self, path):
        config = self._panel.to_motor_config()
        if config is None:
            return False        # invalid params; get_config showed the dialog
        try:
            rsim.save(config, path)
        except OSError as exc:
            QMessageBox.warning(self._parent, "Save failed", str(exc))
            return False
        self._path = path
        self._dirty = False
        self.changed.emit()
        return True

    def _confirm_discard(self):
        """Before New/Open/Import throw away unsaved edits, offer to save."""
        if not self._dirty:
            return True
        answer = QMessageBox.question(
            self._parent, "Unsaved changes",
            "The current motor has unsaved changes. Save them first?",
            QMessageBox.Save | QMessageBox.Discard | QMessageBox.Cancel,
            QMessageBox.Save)
        if answer == QMessageBox.Cancel:
            return False
        if answer == QMessageBox.Save:
            return self.save()
        return True
