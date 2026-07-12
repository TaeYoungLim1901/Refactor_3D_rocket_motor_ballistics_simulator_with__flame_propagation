"""GUI entry point. Runs numba JIT warmup before showing the window so the
first simulation tick isn't stalled by compilation.

This is also the frozen exe's entry point (packaging/rocket_sim.spec), so it
carries `--selftest`: the packaged build has no other way to be checked without
a human clicking through it. See rocket_sim/selftest.py.
"""

import sys
from pathlib import Path

from PySide6.QtGui import QIcon
from PySide6.QtWidgets import QApplication

from rocket_sim import levelset
from rocket_sim.gui.main_window import MainWindow


def main():
    if "--selftest" in sys.argv[1:]:
        from rocket_sim import selftest
        sys.exit(selftest.run_selftest())
    levelset.numba_warmup()
    app = QApplication(sys.argv)
    # Title-bar / Alt-Tab / running-taskbar icon, and the only icon a
    # source-tree run has at all -- none of those read the exe resource
    # (that one, set in rocket_sim.spec, covers Explorer and pinned
    # shortcuts). Both files come from tools/make_icon.py; QIcon on a
    # missing file degrades to a null icon rather than raising.
    app.setWindowIcon(QIcon(
        str(Path(__file__).resolve().parents[1] / "data" / "icon.png")))
    window = MainWindow()
    window.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
