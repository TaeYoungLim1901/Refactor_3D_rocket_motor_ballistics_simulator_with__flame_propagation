"""GUI entry point. Runs numba JIT warmup before showing the window so the
first simulation tick isn't stalled by compilation."""

import sys

from PySide6.QtWidgets import QApplication

from rocket_sim import levelset
from rocket_sim.gui.main_window import MainWindow


def main():
    levelset.numba_warmup()
    app = QApplication(sys.argv)
    window = MainWindow()
    window.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
