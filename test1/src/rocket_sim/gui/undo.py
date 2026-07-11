"""Undo/Redo for the motor editor (Step 5.5).

Snapshot-based, not command-based: every quiet moment after an edit burst the
panel is serialized to a MotorConfig and pushed; undo/redo re-apply a snapshot
through `apply_motor_config`. Commands would need one class per widget and the
grain list; snapshots reuse the two adapters that already exist and cannot
drift from them.

Two consequences shape the implementation:

  * spin boxes emit valueChanged per keystroke, so pushes are DEBOUNCED
    (COALESCE_MS of quiet); typing "123" is one undo step, not three;
  * `to_motor_config` can refuse mid-edit states (chamber shorter than the
    stack, say) with a dialog -- snapshots use `quiet=True` and simply skip
    invalid moments, so the history only ever holds runnable-or-saveable
    states and undoing can never land on an invalid one.

Applying a snapshot fires `config_changed` (dirty flags move exactly as if
the user had edited -- the document shows `*`, the next Start reconfigures);
the `_applying` guard keeps that echo from being captured as a new edit.
"""

from PySide6.QtCore import QObject, QTimer, Signal

COALESCE_MS = 400
MAX_DEPTH = 100          # snapshots are small dataclasses; this is generous


class UndoStack(QObject):
    changed = Signal()   # can_undo/can_redo may have moved; menus re-enable

    def __init__(self, panel):
        super().__init__()
        self._panel = panel
        self._stack = []
        self._index = -1
        self._applying = False
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(COALESCE_MS)
        self._timer.timeout.connect(self._capture)
        panel.config_changed.connect(self._on_edited)
        self.reset()

    # -- state ------------------------------------------------------------------

    def can_undo(self):
        return self._index > 0

    def can_redo(self):
        return self._index < len(self._stack) - 1

    def reset(self):
        """Adopt the panel's current state as the whole history -- after
        New/Open/Import, whose result is a baseline, not an edit."""
        self._timer.stop()
        snapshot = self._panel.to_motor_config(quiet=True)
        self._stack = [] if snapshot is None else [snapshot]
        self._index = len(self._stack) - 1
        self.changed.emit()

    # -- capture ------------------------------------------------------------------

    def _on_edited(self):
        if not self._applying:
            self._timer.start()      # restart: coalesce the burst

    def flush(self):
        """Capture any pending edit NOW (undo/redo call this first, so an
        edit made moments ago is what gets undone, not its predecessor)."""
        if self._timer.isActive():
            self._timer.stop()
            self._capture()

    def _capture(self):
        snapshot = self._panel.to_motor_config(quiet=True)
        if snapshot is None:                      # mid-edit invalid state
            return
        if self._stack and snapshot == self._stack[self._index]:
            return                                # no effective change
        del self._stack[self._index + 1:]         # a new edit kills redo
        self._stack.append(snapshot)
        if len(self._stack) > MAX_DEPTH:
            del self._stack[0]
        self._index = len(self._stack) - 1
        self.changed.emit()

    # -- apply ------------------------------------------------------------------

    def undo(self):
        self.flush()
        if self.can_undo():
            self._index -= 1
            self._apply()

    def redo(self):
        self.flush()
        if self.can_redo():
            self._index += 1
            self._apply()

    def _apply(self):
        self._applying = True
        try:
            self._panel.apply_motor_config(self._stack[self._index])
        finally:
            self._applying = False
        self.changed.emit()
