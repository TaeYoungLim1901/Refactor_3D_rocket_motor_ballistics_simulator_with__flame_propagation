"""Bottom panel: live-updating Pc-t, F-t, and Ab-t Matplotlib plots.

The three curves share the same time axis and are appended to in lockstep
(one append() per macro step), so the burn-area A_b(t) plot is explicitly
synchronised with chamber pressure and thrust. That synchronisation is the
point of the third plot: it lets the propellant's form function be read off
directly against Pc/F -- a flat A_b(t) is a neutral grain, a rising one is
progressive, a falling one is regressive -- and validated against the
pressure/thrust it produces.
"""

from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from PySide6.QtWidgets import QVBoxLayout, QWidget

# m^2 -> cm^2 for display: burning areas for these small KNSB motors are on
# the order of tens to a few hundred cm^2, which reads far more naturally
# than the raw 1e-3..1e-2 m^2 figures.
M2_TO_CM2 = 1.0e4


class PlotPanel(QWidget):
    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)

        self.figure = Figure(figsize=(9, 6))
        self.canvas = FigureCanvasQTAgg(self.figure)
        layout.addWidget(self.canvas)

        # 2-over-1 layout (Pc and F on top, Ab centered below) with each axes
        # box held at a 3:2 width:height ratio -- a full-tab 1x3 row made the
        # plots tall and skinny once the panel moved into its own tab.
        gs = self.figure.add_gridspec(2, 2)
        self.ax_p = self.figure.add_subplot(gs[0, 0])
        self.ax_f = self.figure.add_subplot(gs[0, 1])
        self.ax_ab = self.figure.add_subplot(gs[1, :])
        for ax in (self.ax_p, self.ax_f, self.ax_ab):
            ax.set_box_aspect(2.0 / 3.0)
        self.ax_p.set_title("Chamber pressure")
        self.ax_p.set_xlabel("t [s]")
        self.ax_p.set_ylabel("Pc [MPa]")
        self.ax_f.set_title("Thrust")
        self.ax_f.set_xlabel("t [s]")
        self.ax_f.set_ylabel("F [N]")
        self.ax_ab.set_title("Burn area")
        self.ax_ab.set_xlabel("t [s]")
        self.ax_ab.set_ylabel("Ab [cm^2]")
        self.figure.tight_layout()

        (self.line_p,) = self.ax_p.plot([], [])
        (self.line_f,) = self.ax_f.plot([], [])
        (self.line_ab,) = self.ax_ab.plot([], [], color="tab:green")

        self.t_data = []
        self.pc_data = []
        self.f_data = []
        self.ab_data = []

    def reset(self):
        self.t_data.clear()
        self.pc_data.clear()
        self.f_data.clear()
        self.ab_data.clear()
        self.line_p.set_data([], [])
        self.line_f.set_data([], [])
        self.line_ab.set_data([], [])
        self.canvas.draw_idle()

    def append(self, t, pc_pa, thrust_n, ab_m2):
        self.t_data.append(t)
        self.pc_data.append(pc_pa / 1.0e6)
        self.f_data.append(thrust_n)
        self.ab_data.append(ab_m2 * M2_TO_CM2)

        self.line_p.set_data(self.t_data, self.pc_data)
        self.line_f.set_data(self.t_data, self.f_data)
        self.line_ab.set_data(self.t_data, self.ab_data)

        for ax in (self.ax_p, self.ax_f, self.ax_ab):
            ax.relim()
            ax.autoscale_view()

        self.canvas.draw_idle()
