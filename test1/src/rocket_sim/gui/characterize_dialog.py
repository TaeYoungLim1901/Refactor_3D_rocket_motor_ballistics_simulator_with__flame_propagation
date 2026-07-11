"""Test-data mapping and propellant characterization dialogs (Step 6.1).

`ColumnMapDialog` turns a loaded `testdata.Table` into an SI `TestData`: the
user says which column is time/pressure/force and in what unit. It is shared
by the Results overlay and the characterization dialog -- one mapping UI, one
set of unit factors.

`CharacterizeDialog` runs the two fits of ext/characterize.py against the
CURRENT motor (throat, Cd, propellant, grain stack -- read once through
to_motor_config), shows eta_cstar / a / n / R^2, and can write the fit into
the user propellant library as a new entry (never overwriting the source
propellant: a characterization is a claim about one motor's data, reviewed
before it replaces anything). Fixed engineering units in the fields (MPa, mm,
s, g) -- these are lab-notebook numbers, not motor geometry.
"""

import math

from PySide6.QtWidgets import (
    QComboBox, QDialog, QDialogButtonBox, QDoubleSpinBox, QFileDialog,
    QFormLayout, QGroupBox, QHBoxLayout, QLabel, QMessageBox, QPushButton,
    QTableWidget, QTableWidgetItem, QVBoxLayout,
)

from rocket_sim.ext import characterize
from rocket_sim.fileio.propellants import (
    load_user_propellants, save_user_propellants)
from rocket_sim.fileio.testdata import TestData, load_table
from rocket_sim.propellant import BUILTIN_PROPELLANTS, Propellant, PropellantTab

_TIME_UNITS = (("s", 1.0), ("ms", 1.0e-3))
_PRESSURE_UNITS = (("MPa", 1.0e6), ("psi", 6895.0), ("bar", 1.0e5), ("Pa", 1.0))
_FORCE_UNITS = (("N", 1.0), ("lbf", 4.4482216152605), ("kgf", 9.80665))
_NONE = "(none)"


def _unit_combo(units):
    combo = QComboBox()
    for label, factor in units:
        combo.addItem(label, factor)
    return combo


class ColumnMapDialog(QDialog):
    """Which column is which, in what unit. Pressure and force are each
    optional (an overlay may be thrust-only), but not both."""

    def __init__(self, table, name, parent=None):
        super().__init__(parent)
        self.setWindowTitle(f"Map columns -- {name}")
        self._table = table
        self._name = name
        form = QFormLayout()

        self.time_combo = QComboBox()
        self.time_combo.addItems(table.headers)
        self.time_unit = _unit_combo(_TIME_UNITS)
        self.pressure_combo = QComboBox()
        self.pressure_combo.addItems([_NONE] + table.headers)
        self.pressure_unit = _unit_combo(_PRESSURE_UNITS)
        self.force_combo = QComboBox()
        self.force_combo.addItems([_NONE] + table.headers)
        self.force_unit = _unit_combo(_FORCE_UNITS)

        # a lab file usually goes (time, pressure, ...): prefill that order
        if len(table.headers) > 1:
            self.pressure_combo.setCurrentIndex(2)

        for label, combo, unit in (("Time", self.time_combo, self.time_unit),
                                   ("Pressure", self.pressure_combo, self.pressure_unit),
                                   ("Force", self.force_combo, self.force_unit)):
            row = QHBoxLayout()
            row.addWidget(combo, stretch=1)
            row.addWidget(unit)
            form.addRow(label, row)

        layout = QVBoxLayout(self)
        layout.addWidget(QLabel(f"{len(table.columns[0])} samples, "
                                f"{len(table.headers)} columns"))
        layout.addLayout(form)
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok
                                   | QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(self._validate_and_accept)
        buttons.rejected.connect(self.reject)
        layout.addWidget(buttons)
        self.result_data = None

    def _validate_and_accept(self):
        if (self.pressure_combo.currentText() == _NONE
                and self.force_combo.currentText() == _NONE):
            QMessageBox.warning(self, "No data columns",
                                "Map at least pressure or force.")
            return
        table = self._table
        t_scale = self.time_unit.currentData()
        time = [v * t_scale for v in table.column(self.time_combo.currentText())]

        def series(combo, unit):
            if combo.currentText() == _NONE:
                return None
            scale = unit.currentData()
            return [v * scale for v in table.column(combo.currentText())]

        self.result_data = TestData(
            name=self._name, time=time,
            pressure=series(self.pressure_combo, self.pressure_unit),
            force=series(self.force_combo, self.force_unit))
        self.accept()


def load_test_data(parent, title="Load test data"):
    """File dialog -> load_table -> ColumnMapDialog. Returns TestData or
    None; parse errors get a message box here."""
    path, _ = QFileDialog.getOpenFileName(
        parent, title, "", "Data files (*.csv *.txt *.dat);;All files (*)")
    if not path:
        return None
    try:
        table = load_table(path)
    except (OSError, ValueError) as exc:
        QMessageBox.warning(parent, "Cannot read test data", str(exc))
        return None
    from pathlib import Path
    dialog = ColumnMapDialog(table, Path(path).name, parent)
    if dialog.exec():
        return dialog.result_data
    return None


class CharacterizeDialog(QDialog):
    """Fit a/n (and eta_cstar) from test data against the CURRENT motor."""

    def __init__(self, panel, config, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Characterize propellant")
        self._panel = panel
        self._config = config
        self._test_data = None
        self._fit = None            # last SaintRobertFit, single or multi
        self._eta = None            # last single-test eta_cstar

        # motor constants the fits need, read once
        from rocket_sim.regression2d import regression_for
        self._regressions = [
            regression_for(g.type, g.to_params(), g.inhibited_ends,
                           config.settings.map_dim)
            for g in config.grains]
        self._at = config.nozzle.throat_area
        self._cd = config.rsim.cd
        self._propellant = config.propellant
        volume = sum(reg.volume(0.0) for reg in self._regressions)
        m_p_estimate = self._propellant.density * volume

        layout = QVBoxLayout(self)
        layout.addWidget(QLabel(
            f"Motor: At = {self._at * 1e6:.2f} mm², Cd = {self._cd:.3f}, "
            f"propellant {self._propellant.name!r} "
            f"(ρ = {self._propellant.density:.0f} kg/m³)"))

        data_group = QGroupBox("Test data")
        data_layout = QHBoxLayout(data_group)
        self.load_button = QPushButton("Load CSV...")
        self.load_button.clicked.connect(self._load)
        self.data_label = QLabel("no test data loaded")
        data_layout.addWidget(self.load_button)
        data_layout.addWidget(self.data_label, stretch=1)
        layout.addWidget(data_group)

        single_group = QGroupBox("Single-test fit (pressure integration)")
        single_form = QFormLayout(single_group)
        self.prop_mass_spin = QDoubleSpinBox()
        self.prop_mass_spin.setRange(0.1, 1.0e6)
        self.prop_mass_spin.setDecimals(1)
        self.prop_mass_spin.setSuffix(" g")
        self.prop_mass_spin.setValue(m_p_estimate * 1e3)
        self.prop_mass_spin.setToolTip(
            "MEASURED loaded propellant mass. Prefilled with the grain "
            "stack's geometric mass; weigh the real grain for a real eta.")
        single_form.addRow("Propellant mass", self.prop_mass_spin)
        self.single_button = QPushButton("Fit from Pc(t)")
        self.single_button.clicked.connect(self._fit_single)
        self.single_button.setEnabled(False)
        single_form.addRow(self.single_button)
        self.single_result = QLabel("-")
        self.single_result.setWordWrap(True)
        single_form.addRow(self.single_result)
        layout.addWidget(single_group)

        multi_group = QGroupBox("Multi-test fit (one row per static test)")
        multi_layout = QVBoxLayout(multi_group)
        self.rows = QTableWidget(0, 3)
        self.rows.setHorizontalHeaderLabels(
            ["P̄ [MPa]", "web burned [mm]", "t_b [s]"])
        self.rows.horizontalHeader().setStretchLastSection(True)
        multi_layout.addWidget(self.rows)
        row_buttons = QHBoxLayout()
        self.add_row_button = QPushButton("Add row")
        self.add_row_button.clicked.connect(lambda: self._add_row("", "", ""))
        self.row_from_data_button = QPushButton("Row from loaded data")
        self.row_from_data_button.clicked.connect(self._row_from_data)
        self.row_from_data_button.setEnabled(False)
        self.remove_row_button = QPushButton("Remove row")
        self.remove_row_button.clicked.connect(
            lambda: self.rows.removeRow(self.rows.currentRow()))
        self.multi_button = QPushButton("Fit rows")
        self.multi_button.clicked.connect(self._fit_multi)
        for b in (self.add_row_button, self.row_from_data_button,
                  self.remove_row_button, self.multi_button):
            row_buttons.addWidget(b)
        multi_layout.addLayout(row_buttons)
        self.multi_result = QLabel("-")
        self.multi_result.setWordWrap(True)
        multi_layout.addWidget(self.multi_result)
        layout.addWidget(multi_group)

        bottom = QHBoxLayout()
        self.write_button = QPushButton("Write fit to propellant library...")
        self.write_button.clicked.connect(self._write_to_library)
        self.write_button.setEnabled(False)
        self.apply_eta_button = QPushButton("Apply η_c* to motor")
        self.apply_eta_button.clicked.connect(self._apply_eta)
        self.apply_eta_button.setEnabled(False)
        close_button = QPushButton("Close")
        close_button.clicked.connect(self.accept)
        bottom.addWidget(self.write_button)
        bottom.addWidget(self.apply_eta_button)
        bottom.addStretch(1)
        bottom.addWidget(close_button)
        layout.addLayout(bottom)

    # -- data -----------------------------------------------------------------

    def _load(self):
        data = load_test_data(self, "Load static-test data")
        if data is not None:
            self.set_test_data(data)

    def set_test_data(self, data):
        """Adopt one test's series (the Load button's body; tests call it
        directly)."""
        if data.pressure is None:
            QMessageBox.warning(self, "No pressure column",
                                "Characterization needs measured pressure.")
            return
        self._test_data = data
        p_avg, t_burn = characterize.average_pressure(data.time, data.pressure)
        self.data_label.setText(
            f"{data.name}: {len(data.time)} samples, "
            f"t_b = {t_burn:.3f} s, P̄ = {p_avg / 1e6:.3f} MPa")
        self.single_button.setEnabled(True)
        self.row_from_data_button.setEnabled(True)

    # -- fits -----------------------------------------------------------------

    def _tab_at(self, pressure):
        """Thermochemistry (k, T0, M -> c*_ideal) at the relevant pressure."""
        return self._propellant.get_tab(pressure)

    def _stack_burning_area(self, web):
        return sum(reg.burning_area(web) for reg in self._regressions)

    def _fit_single(self):
        data = self._test_data
        p_avg, _ = characterize.average_pressure(data.time, data.pressure)
        tab = self._tab_at(p_avg)
        try:
            eta = characterize.cstar_efficiency(
                data.time, data.pressure, self._at,
                self.prop_mass_spin.value() * 1e-3, tab.c_star_ideal)
            pressures, rates, web = characterize.single_test_rates(
                data.time, data.pressure, self._stack_burning_area,
                throat_area=self._at, cd=self._cd,
                rho_p=self._propellant.density,
                c_star_ideal=tab.c_star_ideal, eta_cstar=eta)
            fit = characterize.fit_saint_robert(pressures, rates)
        except ValueError as exc:
            QMessageBox.warning(self, "Fit failed", str(exc))
            return
        self._fit, self._eta = fit, eta
        self.single_result.setText(
            f"η_c* = {eta:.4f}   a = {fit.a:.4e} (m/s)/Paⁿ   n = {fit.n:.4f}\n"
            f"R² = {fit.r_squared:.5f} over "
            f"{fit.p_min / 1e6:.2f}–{fit.p_max / 1e6:.2f} MPa "
            f"({fit.samples} samples; integrated web {web * 1e3:.2f} mm)")
        self.write_button.setEnabled(True)
        self.apply_eta_button.setEnabled(0.5 <= eta <= 1.0)

    def _add_row(self, p, w, t):
        row = self.rows.rowCount()
        self.rows.insertRow(row)
        for col, text in enumerate((p, w, t)):
            self.rows.setItem(row, col, QTableWidgetItem(str(text)))

    def _row_from_data(self):
        data = self._test_data
        p_avg, t_burn = characterize.average_pressure(data.time, data.pressure)
        self._add_row(f"{p_avg / 1e6:.4f}", "", f"{t_burn:.4f}")

    def _fit_multi(self):
        points = []
        try:
            for row in range(self.rows.rowCount()):
                cells = [self.rows.item(row, col) for col in range(3)]
                if any(c is None or not c.text().strip() for c in cells):
                    raise ValueError(f"row {row + 1} is incomplete")
                p_avg = float(cells[0].text()) * 1e6
                web = float(cells[1].text()) * 1e-3
                t_burn = float(cells[2].text())
                points.append(characterize.multi_test_point(p_avg, web, t_burn))
            fit = characterize.fit_saint_robert(*zip(*points))
        except ValueError as exc:
            QMessageBox.warning(self, "Fit failed", str(exc))
            return
        self._fit = fit
        self.multi_result.setText(
            f"a = {fit.a:.4e} (m/s)/Paⁿ   n = {fit.n:.4f}   "
            f"R² = {fit.r_squared:.5f} over "
            f"{fit.p_min / 1e6:.2f}–{fit.p_max / 1e6:.2f} MPa "
            f"({fit.samples} tests)")
        self.write_button.setEnabled(True)

    # -- outputs ----------------------------------------------------------------

    def _library_name(self, existing):
        base = f"{self._propellant.name} (fit)"
        name, k = base, 2
        while name in existing or name in BUILTIN_PROPELLANTS:
            name = f"{base} {k}"
            k += 1
        return name

    def build_fit_propellant(self, existing_names):
        """The fitted law as a new single-tab propellant: a/n from the fit
        over its measured range, thermochemistry (k, T0, M) and density
        copied from the source at the range's midpoint -- characterization
        measures ballistics, not thermochemistry."""
        fit = self._fit
        source = self._tab_at(0.5 * (fit.p_min + fit.p_max))
        return Propellant(
            name=self._library_name(existing_names),
            density=self._propellant.density,
            tabs=(PropellantTab(
                min_pressure=fit.p_min, max_pressure=fit.p_max,
                a=fit.a, n=fit.n, k=source.k, t=source.t, m=source.m),),
            # 6.2 physics fields travel with the source, like density does.
            psi=self._propellant.psi, cs=self._propellant.cs,
            sigma_p=self._propellant.sigma_p, t_ref=self._propellant.t_ref)

    def _write_to_library(self):
        try:
            library = load_user_propellants()
            new = self.build_fit_propellant({p.name for p in library})
            save_user_propellants(library + [new])
        except ValueError as exc:
            QMessageBox.warning(self, "Cannot write library", str(exc))
            return
        self._panel.reload_user_propellants()
        QMessageBox.information(
            self, "Written",
            f"Saved {new.name!r} to the propellant library.\n"
            f"Valid {new.tabs[0].min_pressure / 1e6:.2f}–"
            f"{new.tabs[0].max_pressure / 1e6:.2f} MPa; select it in the "
            "Propellant component to run with the fitted law.")

    def _apply_eta(self):
        self._panel.cstar_eff.setValue(self._eta)
        QMessageBox.information(
            self, "Applied",
            f"c* efficiency set to {self._eta:.4f} on the Nozzle component "
            "(undoable; takes effect next run).")
