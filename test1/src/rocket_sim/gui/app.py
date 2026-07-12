"""GUI entry point. Runs numba JIT warmup before showing the window so the
first simulation tick isn't stalled by compilation.

This is also the frozen exe's entry point (packaging/rocket_sim.spec), so it
carries `--selftest`: the packaged build has no other way to be checked without
a human clicking through it. See rocket_sim/selftest.py.
"""

import sys

from PySide6.QtWidgets import QApplication

from rocket_sim import levelset
from rocket_sim.gui.main_window import MainWindow


def main():
    if "--selftest" in sys.argv[1:]:
        from rocket_sim import selftest
        sys.exit(selftest.run_selftest())
    levelset.numba_warmup()
    app = QApplication(sys.argv)
    window = MainWindow()
    window.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
