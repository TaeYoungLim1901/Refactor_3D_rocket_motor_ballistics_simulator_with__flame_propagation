"""Propellant library editor (Step 5.4).

Left: every propellant -- the read-only built-ins (openMotor's twenty plus the
legacy KNSB, transcribed data) and the user's own. Right: name, density, the
tab table (one Saint-Robert fit per pressure band, openMotor's model), and a
live r(P) preview drawn from exactly the numbers in the table.

Built-ins cannot be edited or deleted -- they are the reference data parity
rests on. "New from selected" clones one into the user library to start from.
Save validates through the same PropellantTab/Propellant constructors the
engines use, so nothing can be saved that could not be simulated, and writes
the whole user library to disk (fileio/propellants.py).

The pressure columns and the preview axis follow the unit preferences; the
stored numbers are SI like everything else.
"""

from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDialog, QDialogButtonBox, QDoubleSpinBox, QFormLayout, QHBoxLayout,
    QLabel, QLineEdit, QListWidget, QMessageBox, QPushButton, QTableWidget,
    QTableWidgetItem, QVBoxLayout,
)

from rocket_sim.fileio import propellants as propellant_io
from rocket_sim.gui import units
from rocket_sim.propellant import BUILTIN_PROPELLANTS, Propellant, PropellantTab

# Tab-table columns: (header, si-per-display for pressure columns or None)
_COLUMNS = ("min P", "max P", "a [m/(s·Pa^n)]", "n", "k (γ)", "T0 [K]",
            "M [g/mol]")


class PropellantEditor(QDialog):
    """Modal library editor. After exec(), read `.library_changed` to know
    whether the user library was saved (the motor panel then reloads)."""

    def __init__(self, user_propellants, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Propellant library")
        self.resize(900, 520)
        self.library_changed = False
        # name -> Propellant for the user's entries; edited in place, written
        # wholesale on Save.
        self._user = {p.name: p for p in user_propellants}
        self._current = None          # name of the selection being edited

        root = QHBoxLayout(self)

        # -- left: the library ------------------------------------------------
        left = QVBoxLayout()
        self.listing = QListWidget()
        self.listing.currentTextChanged.connect(self._on_selected)
        left.addWidget(self.listing, stretch=1)
        self.clone_button = QPushButton("New from selected")
        self.delete_button = QPushButton("Delete")
        self.clone_button.clicked.connect(self._clone_selected)
        self.delete_button.clicked.connect(self._delete_selected)
        left.addWidget(self.clone_button)
        left.addWidget(self.delete_button)
        root.addLayout(left, stretch=0)

        # -- right: the fields -------------------------------------------------
        right = QVBoxLayout()
        form = QFormLayout()
        self.name_edit = QLineEdit()
        form.addRow("Name", self.name_edit)
        self.density_spin = QDoubleSpinBox()
        self.density_spin.setRange(100.0, 30000.0)
        self.density_spin.setDecimals(4)
        self.density_spin.setSuffix(" kg/m³")
        form.addRow("Density", self.density_spin)
        # Two-phase / temperature sensitivity (Step 6.2); defaults are no-ops.
        self.psi_spin = QDoubleSpinBox()
        self.psi_spin.setRange(0.0, 0.99)
        self.psi_spin.setDecimals(3)
        self.psi_spin.setSingleStep(0.01)
        self.psi_spin.setToolTip(
            "Condensed-phase mass fraction of the exhaust (K2CO3 for KN "
            "propellants). ONLY for tabs whose k/T0/M are GAS-phase "
            "properties: the built-in tabs are already equilibrium mixture "
            "properties, so layering psi on them double-counts the solids.")
        form.addRow("Condensed fraction ψ", self.psi_spin)
        self.cs_spin = QDoubleSpinBox()
        self.cs_spin.setRange(0.0, 10000.0)
        self.cs_spin.setDecimals(1)
        self.cs_spin.setSuffix(" J/(kg·K)")
        form.addRow("Condensed-phase C_s", self.cs_spin)
        self.sigma_spin = QDoubleSpinBox()
        self.sigma_spin.setRange(0.0, 0.05)
        self.sigma_spin.setDecimals(5)
        self.sigma_spin.setSingleStep(0.001)
        self.sigma_spin.setSuffix(" 1/K")
        self.sigma_spin.setToolTip(
            "Burn-rate temperature sensitivity σp: a' = a·exp(σp·(Tg − Tref)). "
            "The grain temperature Tg is set on the motor's Propellant "
            "component; 0 disables the effect.")
        form.addRow("Temp. sensitivity σp", self.sigma_spin)
        self.tref_spin = QDoubleSpinBox()
        self.tref_spin.setRange(200.0, 350.0)
        self.tref_spin.setDecimals(2)
        self.tref_spin.setSuffix(" K")
        self.tref_spin.setValue(293.15)
        form.addRow("Reference temp. T_ref", self.tref_spin)
        right.addLayout(form)

        self.table = QTableWidget(0, len(_COLUMNS))
        self.table.setHorizontalHeaderLabels(list(_COLUMNS))
        self.table.itemChanged.connect(lambda *_: self._redraw_preview())
        right.addWidget(self.table, stretch=1)

        row_buttons = QHBoxLayout()
        self.add_tab_button = QPushButton("Add tab")
        self.remove_tab_button = QPushButton("Remove tab")
        self.add_tab_button.clicked.connect(self._add_tab_row)
        self.remove_tab_button.clicked.connect(self._remove_tab_row)
        row_buttons.addWidget(self.add_tab_button)
        row_buttons.addWidget(self.remove_tab_button)
        row_buttons.addStretch(1)
        self.save_button = QPushButton("Save to library")
        self.save_button.clicked.connect(self._save_current)
        row_buttons.addWidget(self.save_button)
        right.addLayout(row_buttons)

        self._preview_fig = Figure(figsize=(4.6, 2.2))
        self.preview_canvas = FigureCanvasQTAgg(self._preview_fig)
        self.preview_canvas.setFixedHeight(190)
        self._preview_ax = self._preview_fig.add_subplot(111)
        right.addWidget(self.preview_canvas)
        self.status = QLabel("")
        self.status.setWordWrap(True)
        right.addWidget(self.status)

        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        buttons.rejected.connect(self.reject)
        buttons.clicked.connect(lambda *_: self.accept())
        right.addWidget(buttons)
        root.addLayout(right, stretch=1)

        self._pressure_header()
        self._refresh_listing()

    # -- library listing ---------------------------------------------------------

    def _refresh_listing(self, select=None):
        self.listing.blockSignals(True)
        self.listing.clear()
        names = ([f"{name}  (built-in)" for name in sorted(BUILTIN_PROPELLANTS)]
                 + sorted(self._user))
        self.listing.addItems(names)
        self.listing.blockSignals(False)
        target = select or (self.listing.item(0).text() if names else None)
        if target is not None:
            matches = self.listing.findItems(target, Qt.MatchFlag.MatchExactly)
            self.listing.setCurrentItem(
                matches[0] if matches else self.listing.item(0))

    @staticmethod
    def _strip_tag(text):
        return text.removesuffix("  (built-in)")

    def _selected_propellant(self):
        text = self.listing.currentItem().text() if self.listing.currentItem() else ""
        name = self._strip_tag(text)
        if name in self._user:
            return self._user[name], False
        if name in BUILTIN_PROPELLANTS:
            return BUILTIN_PROPELLANTS[name], True
        return None, True

    def _on_selected(self, *_):
        propellant, builtin = self._selected_propellant()
        if propellant is None:
            return
        self._current = propellant.name
        self._load_fields(propellant)
        for widget in (self.name_edit, self.density_spin, self.table,
                       self.psi_spin, self.cs_spin, self.sigma_spin,
                       self.tref_spin,
                       self.add_tab_button, self.remove_tab_button,
                       self.save_button):
            widget.setEnabled(not builtin)
        self.delete_button.setEnabled(not builtin)
        self.status.setText("Built-in propellants are read-only reference "
                            "data; clone one to edit." if builtin else "")

    # -- fields <-> Propellant -----------------------------------------------------

    def _pressure_header(self):
        unit = units.preferences.label("pressure")
        self.table.setHorizontalHeaderLabels(
            [f"min P [{unit}]", f"max P [{unit}]"] + list(_COLUMNS[2:]))

    def _load_fields(self, propellant):
        self.name_edit.setText(propellant.name)
        self.density_spin.setValue(propellant.density)
        self.psi_spin.setValue(propellant.psi)
        self.cs_spin.setValue(propellant.cs)
        self.sigma_spin.setValue(propellant.sigma_p)
        self.tref_spin.setValue(propellant.t_ref)
        per = units.preferences.si_per_unit("pressure")
        self.table.blockSignals(True)
        self.table.setRowCount(len(propellant.tabs))
        for row, tab in enumerate(propellant.tabs):
            values = (tab.min_pressure / per, tab.max_pressure / per,
                      tab.a, tab.n, tab.k, tab.t, tab.m)
            for column, value in enumerate(values):
                self.table.setItem(row, column, QTableWidgetItem(repr(value)))
        self.table.blockSignals(False)
        self._redraw_preview()

    def _tabs_from_table(self):
        """The table as PropellantTab objects; raises ValueError with the
        row/column named when a cell does not parse."""
        per = units.preferences.si_per_unit("pressure")
        tabs = []
        for row in range(self.table.rowCount()):
            raw = []
            for column in range(self.table.columnCount()):
                item = self.table.item(row, column)
                try:
                    raw.append(float(item.text()) if item else 0.0)
                except ValueError:
                    raise ValueError(
                        f"tab {row + 1}, column {column + 1}: "
                        f"{item.text()!r} is not a number") from None
            tabs.append(PropellantTab(raw[0] * per, raw[1] * per, raw[2],
                                      raw[3], raw[4], raw[5], raw[6]))
        return tuple(tabs)

    def _build_propellant(self):
        name = self.name_edit.text().strip()
        if not name:
            raise ValueError("the propellant needs a name")
        if name in BUILTIN_PROPELLANTS:
            raise ValueError(f"{name!r} is a built-in; pick another name")
        return Propellant(name=name, density=self.density_spin.value(),
                          tabs=self._tabs_from_table(),
                          psi=self.psi_spin.value(), cs=self.cs_spin.value(),
                          sigma_p=self.sigma_spin.value(),
                          t_ref=self.tref_spin.value())

    # -- actions --------------------------------------------------------------------

    def _clone_selected(self):
        source, _ = self._selected_propellant()
        if source is None:
            return
        name = f"{source.name} (copy)"
        suffix = 2
        while name in self._user or name in BUILTIN_PROPELLANTS:
            name = f"{source.name} (copy {suffix})"
            suffix += 1
        clone = Propellant(name=name, density=source.density, tabs=source.tabs,
                           psi=source.psi, cs=source.cs,
                           sigma_p=source.sigma_p, t_ref=source.t_ref)
        self._user[name] = clone
        self._write_library()
        self._refresh_listing(select=name)

    def _delete_selected(self):
        propellant, builtin = self._selected_propellant()
        if propellant is None or builtin:
            return
        del self._user[propellant.name]
        self._write_library()
        self._refresh_listing()

    def _save_current(self):
        try:
            propellant = self._build_propellant()
        except ValueError as exc:
            QMessageBox.warning(self, "Cannot save propellant", str(exc))
            return
        # A rename retires the old entry rather than leaving both behind.
        if self._current in self._user and self._current != propellant.name:
            del self._user[self._current]
        self._user[propellant.name] = propellant
        self._current = propellant.name
        self._write_library()
        self._refresh_listing(select=propellant.name)
        self.status.setText(f"Saved {propellant.name!r}.")

    def _write_library(self):
        propellant_io.save_user_propellants(list(self._user.values()))
        self.library_changed = True

    def _add_tab_row(self):
        row = self.table.rowCount()
        self.table.insertRow(row)
        # Continue from the previous tab's ceiling so the ranges chain.
        per = units.preferences.si_per_unit("pressure")
        start = 0.0
        if row > 0 and self.table.item(row - 1, 1) is not None:
            try:
                start = float(self.table.item(row - 1, 1).text())
            except ValueError:
                start = 0.0
        defaults = (start, start + 10.0e6 / per, 1.0e-5, 0.3, 1.2, 1600.0, 40.0)
        self.table.blockSignals(True)
        for column, value in enumerate(defaults):
            self.table.setItem(row, column, QTableWidgetItem(repr(value)))
        self.table.blockSignals(False)
        self._redraw_preview()

    def _remove_tab_row(self):
        row = self.table.currentRow()
        if row >= 0:
            self.table.removeRow(row)
            self._redraw_preview()

    # -- preview -----------------------------------------------------------------------

    def _redraw_preview(self):
        """r(P) from exactly the table's numbers, one segment per tab, so a
        typo shows up as a visibly broken curve before Save does."""
        ax = self._preview_ax
        ax.clear()
        unit = units.preferences.label("pressure")
        per = units.preferences.si_per_unit("pressure")
        ax.set_xlabel(f"P [{unit}]")
        ax.set_ylabel("r [mm/s]")
        try:
            tabs = self._tabs_from_table()
            for tab in tabs:
                if tab.max_pressure <= tab.min_pressure:
                    continue
                steps = 60
                pressures = [tab.min_pressure
                             + (tab.max_pressure - tab.min_pressure) * i / steps
                             for i in range(steps + 1)]
                ax.plot([p / per for p in pressures],
                        [tab.burn_rate(p) * 1e3 for p in pressures],
                        color="tab:blue")
        except ValueError:
            ax.text(0.5, 0.5, "table has non-numeric cells", ha="center",
                    va="center", transform=ax.transAxes, color="tab:red",
                    fontsize=8)
        self._preview_fig.tight_layout()
        self.preview_canvas.draw_idle()
