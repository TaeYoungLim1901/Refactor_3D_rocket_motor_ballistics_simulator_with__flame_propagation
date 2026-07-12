"""Motor statistics tab: openMotor-style performance metrics + CSV export.

MainWindow accumulates the per-step SI history (t [s], Pc [Pa], F [N],
Ab [m^2]) plus a meta dict of configure-time facts (At, epsilon, chamber
volume, grain length, initial aft port area, peak port mass flux) and hands
both to update_stats() when a run finishes.

    I_t   = int F dt            (trapezoid)         [N*s]
    I_sp  = I_t / (m_prop * g0)                     [s]
    Kn    = Ab / At; volume loading = V_prop/V_chamber
    Cf_delivered = I_t / (At * int Pc dt)   (time-averaged F/(Pc At))
    Cf_ideal     = isentropic Cf evaluated at P_avg (nozzle.py)
    designation  = impulse class letter (A = 1.25..2.5 N*s, doubling) + F_avg

CSV export writes the raw SI columns untouched -- it doubles as the
regression baseline for physics patches (note: row 0 is the t=0 initial
sample since the start-boundary fix).
"""

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from rocket_sim import nozzle
from rocket_sim.constants import G0, GAMMA, KNSB_RHO_P, P_AMBIENT
from rocket_sim.ext import hardware
from rocket_sim.gui import units

_PLACEHOLDER_TEXT = "Run a simulation to see statistics."

# (key, row label) -- display order; split into two side-by-side columns.
_FIELDS_LEFT = [
    ("designation", "Motor designation"),
    ("total_impulse", "Impulse"),
    ("specific_impulse", "Delivered ISP"),
    ("burn_time", "Burn time"),
    ("m_prop", "Propellant mass"),
    ("grain_length", "Propellant length"),
    ("volume_loading", "Volume loading"),
    ("port_throat", "Port/throat ratio"),
]
_FIELDS_RIGHT = [
    ("p_avg", "Average pressure"),
    ("p_max", "Peak pressure"),
    ("f_avg", "Average thrust"),
    ("f_max", "Peak thrust"),
    ("kn_init", "Initial Kn"),
    ("kn_peak", "Peak Kn"),
    ("cf_ideal", "Ideal thrust coefficient"),
    ("cf_delivered", "Delivered thrust coefficient"),
    ("g_peak", "Peak mass flux"),
    ("sliver_mass", "Sliver mass written off"),
    # Hardware sizing (Step 6.3); populated only when a case wall is set.
    ("meop", "MEOP"),
    ("case_wall", "Case wall (vs minimum)"),
    ("case_mass", "Case tube mass"),
    ("mass_fraction", "Propellant mass fraction"),
]

# Total-impulse class letters: A = (1.25, 2.5] N*s, doubling per letter.
_IMPULSE_CLASSES = "ABCDEFGHIJKLMNOPQRST"


def _impulse_class(total_impulse):
    if total_impulse <= 0.0:
        return "-"
    upper = 2.5
    for letter in _IMPULSE_CLASSES:
        if total_impulse <= upper:
            return letter
        upper *= 2.0
    return ">" + _IMPULSE_CLASSES[-1]


class StatsPanel(QWidget):
    def __init__(self):
        super().__init__()
        self._history = None

        layout = QVBoxLayout(self)
        self._status = QLabel(_PLACEHOLDER_TEXT)
        self._status.setAlignment(Qt.AlignmentFlag.AlignCenter)
        layout.addWidget(self._status)

        self._labels = {}
        columns = QHBoxLayout()
        for fields in (_FIELDS_LEFT, _FIELDS_RIGHT):
            form = QFormLayout()
            for key, row_label in fields:
                value_label = QLabel("--")
                value_label.setTextInteractionFlags(
                    Qt.TextInteractionFlag.TextSelectableByMouse)
                form.addRow(row_label + ":", value_label)
                self._labels[key] = value_label
            columns.addLayout(form)
        layout.addLayout(columns)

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

    def update_stats(self, history, m_prop=None, meta=None):
        """history: dict of equal-length lists -- t [s], pc [Pa], thrust [N],
        ab [m^2] -- raw SI values straight from the worker payloads.
        meta: configure-time facts (see module docstring); optional so the
        basic metrics still show if a caller omits it."""
        t = np.asarray(history["t"], dtype=float)
        if t.size < 2:
            return
        pc = np.asarray(history["pc"], dtype=float)
        thrust = np.asarray(history["thrust"], dtype=float)
        ab = np.asarray(history["ab"], dtype=float)
        self._history = {"t": t, "pc": pc, "thrust": thrust, "ab": ab}
        meta = meta or {}

        burn_time = t[-1] - t[0]
        # np.trapezoid: this venv is NumPy 2.x, where np.trapz was removed.
        total_impulse = np.trapezoid(thrust, t)
        pc_integral = np.trapezoid(pc, t)
        p_avg = pc_integral / burn_time
        f_avg = total_impulse / burn_time

        prefs = units.preferences
        pressure_unit = prefs.label("pressure")
        force_unit = prefs.label("force")
        # The designation letter is defined on N·s; the displayed impulse and
        # everything else follow the unit preferences (Step 5.4).
        self._labels["designation"].setText(
            f"{_impulse_class(total_impulse)}{max(f_avg, 0.0):.0f}")
        self._labels["burn_time"].setText(f"{burn_time:.3f} s")
        self._labels["total_impulse"].setText(
            f"{prefs.from_si('force', total_impulse):.2f} {force_unit}·s")
        self._labels["p_max"].setText(
            f"{prefs.from_si('pressure', pc.max()):.3f} {pressure_unit}")
        self._labels["p_avg"].setText(
            f"{prefs.from_si('pressure', p_avg):.3f} {pressure_unit}")
        self._labels["f_max"].setText(
            f"{prefs.from_si('force', thrust.max()):.2f} {force_unit}")
        self._labels["f_avg"].setText(
            f"{prefs.from_si('force', f_avg):.2f} {force_unit}")
        if m_prop is not None and m_prop > 0.0:
            isp = total_impulse / (m_prop * G0)
            self._labels["specific_impulse"].setText(f"{isp:.1f} s")
            self._labels["m_prop"].setText(
                f"{prefs.from_si('mass', m_prop):.2f} {prefs.label('mass')}")
        else:
            self._labels["specific_impulse"].setText("--")
            self._labels["m_prop"].setText("--")

        # gamma and rho_p follow the selected propellant (its tab at the mean
        # operating pressure); the constants are only a headless fallback.
        propellant = meta.get("propellant")
        gamma = propellant.get_tab(p_avg).k if propellant else GAMMA
        rho_p = propellant.density if propellant else KNSB_RHO_P

        at = meta.get("at")
        if at:
            # Kn from the as-simulated ignited burn area (with partial
            # ignition the t=0 value reflects only the seeded surface).
            self._labels["kn_init"].setText(f"{ab[0] / at:.1f}")
            self._labels["kn_peak"].setText(f"{ab.max() / at:.1f}")
            self._labels["cf_delivered"].setText(
                f"{total_impulse / (at * pc_integral):.3f}")
            epsilon = meta.get("epsilon")
            if epsilon and p_avg > P_AMBIENT:
                pe = nozzle.exit_pressure_ratio(epsilon, gamma) * p_avg
                cf_ideal = nozzle.thrust_coefficient(
                    p_avg, pe, P_AMBIENT, epsilon, gamma)
                self._labels["cf_ideal"].setText(f"{cf_ideal:.3f}")
            port0 = meta.get("port_area0")
            if port0 is not None:
                self._labels["port_throat"].setText(f"{port0 / at:.2f}")
        v_ch = meta.get("chamber_volume")
        if v_ch and m_prop:
            loading = (m_prop / rho_p) / v_ch * 100.0
            self._labels["volume_loading"].setText(f"{loading:.1f} %")
        gl = meta.get("grain_length")
        if gl:
            self._labels["grain_length"].setText(units.fmt_length_m(gl))
        g_peak = meta.get("g_peak")
        if g_peak:
            self._labels["g_peak"].setText(f"{g_peak:.1f} kg/(m²·s)")
        # Propellant the 3D engine wrote off as structurally-failed slivers
        # (thin isolated fragments break up in a real chamber instead of
        # burning at their own tiny surface -- deliberate physics, see
        # ballistics.GrainState3D.consume_slivers). On thin-fin shapes this
        # reaches ~9% of the load and is most of why the 3D impulse sits
        # below the 0D engines', which burn every sliver -- the user must
        # SEE that, not discover it in a Delivered-ISP discrepancy. Hidden
        # ("--") when zero or on the 0D engines, where the concept does not
        # exist.
        sliver = meta.get("sliver_mass")
        if sliver and m_prop:
            self._labels["sliver_mass"].setText(
                f"{prefs.from_si('mass', sliver):.2f} {prefs.label('mass')} "
                f"({100.0 * sliver / m_prop:.1f}% of load)")

        # Hardware sizing rows (Step 6.3): the same size_case the post-run
        # warning uses, so the row and the alert cannot disagree.
        hw = meta.get("hardware")
        if hw:
            report = hardware.size_case(
                pc.max(), hardware.MATERIALS[hw["material"]], hw["wall"],
                hw["margin"], hw["safety_factor"], hw["bore"], hw["length"])
            self._labels["meop"].setText(
                f"{prefs.from_si('pressure', report.meop):.3f} {pressure_unit}"
                f"  (burst ~{prefs.from_si('pressure', report.burst):.1f} "
                f"{pressure_unit})")
            verdict = "OK" if report.ok else "UNDERSIZED"
            if not report.thin_wall:
                verdict += ", t/D > 0.1 (thin-wall formula out of range)"
            self._labels["case_wall"].setText(
                f"{units.fmt_length_m(report.wall)} "
                f"(min {units.fmt_length_m(report.t_min)}) — {verdict}")
            self._labels["case_mass"].setText(
                f"{prefs.from_si('mass', report.case_mass):.2f} "
                f"{prefs.label('mass')} (tube only)")
            if m_prop:
                fraction = m_prop / (m_prop + report.case_mass) * 100.0
                self._labels["mass_fraction"].setText(f"{fraction:.1f} %")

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
