"""Snapshot Undo/Redo (Step 5.5), offscreen.

The stack watches MotorPanel.config_changed, debounces bursts, snapshots via
to_motor_config(quiet=True) and re-applies via apply_motor_config. flush() is
the synchronous stand-in for the debounce timer firing, so none of these
tests need to pump the event loop.
"""

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PySide6.QtWidgets import QApplication

from rocket_sim import grain_shapes
from rocket_sim.gui.motor_panel import MotorPanel
from rocket_sim.gui.undo import UndoStack
from rocket_sim.motor import GrainSpec


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


@pytest.fixture
def panel_stack(app):
    panel = MotorPanel()
    return panel, UndoStack(panel)


def test_an_edit_is_undoable_and_redoable(panel_stack):
    panel, stack = panel_stack
    before = panel.throat_diameter.value()
    assert not stack.can_undo()          # baseline only

    panel.throat_diameter.setValue(9.0)
    stack.flush()
    assert stack.can_undo() and not stack.can_redo()

    stack.undo()
    assert panel.throat_diameter.value() == pytest.approx(before)
    assert not stack.can_undo() and stack.can_redo()
    # undoing IS an edit as far as the run/document are concerned
    assert panel.is_modified()

    stack.redo()
    assert panel.throat_diameter.value() == pytest.approx(9.0)


def test_a_burst_of_edits_is_one_undo_step(panel_stack):
    """Spin boxes emit valueChanged per keystroke; the debounce makes typing
    one step. Two programmatic edits with no flush between behave the same."""
    panel, stack = panel_stack
    before = panel.throat_diameter.value()
    panel.throat_diameter.setValue(8.0)
    panel.throat_diameter.setValue(9.5)
    stack.flush()
    stack.undo()
    assert panel.throat_diameter.value() == pytest.approx(before)
    assert not stack.can_undo()          # ONE step, not two


def test_undo_pending_edit_is_captured_first(panel_stack):
    """Ctrl+Z right after typing must undo THAT edit, not its predecessor:
    undo() flushes the pending capture before stepping back."""
    panel, stack = panel_stack
    before = panel.throat_diameter.value()
    panel.throat_diameter.setValue(9.0)
    stack.undo()                          # no explicit flush
    assert panel.throat_diameter.value() == pytest.approx(before)
    stack.redo()
    assert panel.throat_diameter.value() == pytest.approx(9.0)


def test_a_new_edit_kills_the_redo_branch(panel_stack):
    panel, stack = panel_stack
    panel.throat_diameter.setValue(9.0)
    stack.flush()
    stack.undo()
    assert stack.can_redo()
    panel.exit_diameter.setValue(20.0)
    stack.flush()
    assert not stack.can_redo()


def test_grain_list_mutations_undo(panel_stack):
    panel, stack = panel_stack
    panel._grains.append(GrainSpec.from_params("bates",
        grain_shapes.BatesGrainParams(0.030, 0.010, 0.050)))
    panel._refresh_grain_list()
    panel.chamber_length.setValue(200.0)  # keep the state snapshot-valid
    panel._mark_modified()                # what _add_grain does
    stack.flush()
    assert len(panel._grains) == 2

    stack.undo()
    assert len(panel._grains) == 1
    stack.redo()
    assert len(panel._grains) == 2


def test_invalid_mid_edit_states_are_not_snapshots(panel_stack):
    """A chamber shorter than the stack cannot be serialized; the moment is
    skipped, and undo can therefore never land on an invalid state."""
    panel, stack = panel_stack
    panel.chamber_length.setValue(10.0)   # shorter than the 100 mm grain
    stack.flush()
    assert not stack.can_undo()           # nothing was captured

    panel.chamber_length.setValue(150.0)  # valid again
    stack.flush()
    assert stack.can_undo()               # captured against the baseline


def test_reset_restarts_history_at_the_current_state(panel_stack):
    panel, stack = panel_stack
    panel.throat_diameter.setValue(9.0)
    stack.flush()
    assert stack.can_undo()
    stack.reset()                         # what a document load does
    assert not stack.can_undo() and not stack.can_redo()


def test_applying_a_snapshot_is_not_captured_as_an_edit(panel_stack):
    """apply_motor_config fires config_changed; the _applying guard must keep
    that echo out of the history or every undo would push a new entry."""
    panel, stack = panel_stack
    panel.throat_diameter.setValue(9.0)
    stack.flush()
    depth = len(stack._stack)
    stack.undo()
    stack.redo()
    assert len(stack._stack) == depth
