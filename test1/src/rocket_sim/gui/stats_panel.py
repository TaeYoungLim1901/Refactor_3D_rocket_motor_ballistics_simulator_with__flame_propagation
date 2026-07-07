"""Motor statistics tab.

Step 2 skeleton -- a placeholder until Step 3 fills it with integrated
performance metrics (total/specific impulse, peak/average chamber pressure and
thrust, burn time) plus CSV export of the raw SI history.
"""

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QLabel, QVBoxLayout, QWidget


class StatsPanel(QWidget):
    def __init__(self):
        super().__init__()
        layout = QVBoxLayout(self)
        self._placeholder = QLabel("Run a simulation to see statistics.")
        self._placeholder.setAlignment(Qt.AlignmentFlag.AlignCenter)
        layout.addWidget(self._placeholder)
