"""Motor statistics tab: integrated performance metrics + raw-history CSV export.

MainWindow accumulates the per-step SI history (t [s], Pc [Pa], F [N],
Ab [m^2]) and hands it to update_stats() when a run finishes. All metrics are
computed here from that raw history:

    I_t   = int F dt            (trapezoid)         [N*s]
    I_sp  = I_t / (m_prop * g0)                     [s]
    P_avg = int Pc dt / (t_end - t_0), same for F_avg
    P_max = max Pc, F_max = max F, burn time = t_end - t_0

CSV export writes the raw SI columns untouched -- it doubles as the
regression baseline for the later thermodynamics patches (plan Step 5).
"""

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QFileDialog,
    QFormLayout,
    QLabel,
    QMessageBox,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from rocket_sim.constants import G0

_PLACEHOLDER_TEXT = "Run a simulation to see statistics."

# (key, row label) -- display order in the form.
_FIELDS = [
    ("burn_time", "Burn time"),
    ("total_impulse", "Total impulse"),
    ("specific_impulse", "Specific impulse"),
    ("m_prop", "Propellant mass"),
    ("p_max", "Max chamber pressure"),
    ("p_avg", "Avg chamber pressure"),
    ("f_max", "Max thrust"),
    ("f_avg", "Avg thrust"),
]


class StatsPanel(QWidget):
    def __init__(self):
        super().__init__()
        self._history = None

        layout = QVBoxLayout(self)
        self._status = QLabel(_PLACEHOLDER_TEXT)
        self._status.setAlignment(Qt.AlignmentFlag.AlignCenter)
        layout.addWidget(self._status)

        form = QFormLayout()
        self._labels = {}
        for key, row_label in _FIELDS:
            value_label = QLabel("--")
            value_label.setTextInteractionFlags(
                Qt.TextInteractionFlag.TextSelectableByMouse)
            form.addRow(row_label + ":", value_label)
            self._labels[key] = value_label
        layout.addLayout(form)

        self._export_btn = QPushButton("Export CSV...")
        self._export_btn.setEnabled(False)
        self._export_btn.clicked.connect(self._on_export_clicked)
        layout.addWidget(self._export_btn)
        layout.addStretch(1)

    def clear(self):
        """Back to the pre-run placeholder state (called on Reset)."""
        self._history = None
        self._status.setText(_PLACEHOLDER_TEXT)
        for label in self._labels.values():
            label.setText("--")
        self._export_btn.setEnabled(False)

    def update_stats(self, history, m_prop=None):
        """history: dict of equal-length lists -- t [s], pc [Pa], thrust [N],
        ab [m^2] -- raw SI values straight from the worker payloads."""
        t = np.asarray(history["t"], dtype=float)
        if t.size < 2:
            return
        pc = np.asarray(history["pc"], dtype=float)
        thrust = np.asarray(history["thrust"], dtype=float)
        ab = np.asarray(history["ab"], dtype=float)
        self._history = {"t": t, "pc": pc, "thrust": thrust, "ab": ab}

        burn_time = t[-1] - t[0]
        # np.trapezoid: this venv is NumPy 2.x, where np.trapz was removed.
        total_impulse = np.trapezoid(thrust, t)
        p_avg = np.trapezoid(pc, t) / burn_time
        f_avg = total_impulse / burn_time

        self._labels["burn_time"].setText(f"{burn_time:.3f} s")
        self._labels["total_impulse"].setText(f"{total_impulse:.2f} N·s")
        self._labels["p_max"].setText(f"{pc.max() / 1e6:.3f} MPa")
        self._labels["p_avg"].setText(f"{p_avg / 1e6:.3f} MPa")
        self._labels["f_max"].setText(f"{thrust.max():.2f} N")
        self._labels["f_avg"].setText(f"{f_avg:.2f} N")
        if m_prop is not None and m_prop > 0.0:
            isp = total_impulse / (m_prop * G0)
            self._labels["specific_impulse"].setText(f"{isp:.1f} s")
            self._labels["m_prop"].setText(f"{m_prop * 1e3:.1f} g")
        else:
            self._labels["specific_impulse"].setText("--")
            self._labels["m_prop"].setText("--")

        self._status.setText("Simulation complete.")
        self._export_btn.setEnabled(True)

    def _on_export_clicked(self):
        if self._history is None:
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export motor data", "motor_data.csv", "CSV files (*.csv)")
        if not path:
            return
        try:
            self.write_csv(path)
        except OSError as exc:
            QMessageBox.warning(self, "Export failed", str(exc))

    def write_csv(self, path):
        """Write the stored raw SI history as a 4-column CSV. Split from the
        dialog callback so headless tests can drive it directly."""
        h = self._history
        np.savetxt(
            path,
            np.column_stack([h["t"], h["pc"], h["thrust"], h["ab"]]),
            delimiter=",",
            header="time_s,chamber_pressure_pa,thrust_n,burn_area_m2",
            comments="",
        )
