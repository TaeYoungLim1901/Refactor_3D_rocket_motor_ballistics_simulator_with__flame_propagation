"""Bottom panel: live-updating P-t and F-t Matplotlib plots."""

from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from PySide6.QtWidgets import QVBoxLayout, QWidget


class PlotPanel(QWidget):
    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)

        self.figure = Figure(figsize=(6, 2.5))
        self.canvas = FigureCanvasQTAgg(self.figure)
        layout.addWidget(self.canvas)

        self.ax_p, self.ax_f = self.figure.subplots(1, 2)
        self.ax_p.set_title("Chamber pressure")
        self.ax_p.set_xlabel("t [s]")
        self.ax_p.set_ylabel("Pc [MPa]")
        self.ax_f.set_title("Thrust")
        self.ax_f.set_xlabel("t [s]")
        self.ax_f.set_ylabel("F [N]")
        self.figure.tight_layout()

        (self.line_p,) = self.ax_p.plot([], [])
        (self.line_f,) = self.ax_f.plot([], [])

        self.t_data = []
        self.pc_data = []
        self.f_data = []

    def reset(self):
        self.t_data.clear()
        self.pc_data.clear()
        self.f_data.clear()
        self.line_p.set_data([], [])
        self.line_f.set_data([], [])
        self.canvas.draw_idle()

    def append(self, t, pc_pa, thrust_n):
        self.t_data.append(t)
        self.pc_data.append(pc_pa / 1.0e6)
        self.f_data.append(thrust_n)

        self.line_p.set_data(self.t_data, self.pc_data)
        self.line_f.set_data(self.t_data, self.f_data)

        for ax in (self.ax_p, self.ax_f):
            ax.relim()
            ax.autoscale_view()

        self.canvas.draw_idle()
