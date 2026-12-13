"""Results panel (integrated reflectivity summary)."""

from PySide6.QtGui import QFont
from PySide6.QtWidgets import QGroupBox, QVBoxLayout, QLabel, QPlainTextEdit


class ResultsPanel(QGroupBox):
    def __init__(self, parent=None):
        super().__init__("Results", parent)
        lay = QVBoxLayout(self)

        label_font = QFont()
        label_font.setPointSize(12)
        label_font.setBold(True)
        details_font = QFont()
        details_font.setPointSize(11)

        self.label = QLabel("Integrated reflectivity: —")
        self.label.setFont(label_font)
        lay.addWidget(self.label)
        self.details = QPlainTextEdit()
        self.details.setReadOnly(True)
        self.details.setFont(details_font)
        self.details.setMaximumBlockCount(200)
        self.details.setPlaceholderText(
            "Integrated reflectivity and parameters will appear here.")
        lay.addWidget(self.details)
        self.setMinimumHeight(120)

    def set_results(self, r_int, params):
        self.label.setText(f"Integrated reflectivity: {r_int:.6g} nm")
        lines = [
            f"model         : {params['model']}",
            f"materials     : {params['sym1']}/{params['sym2']}",
            f"beta          : {params['beta']}",
            f"theta         : {params['theta_deg']} deg",
            f"polarization  : {params['polarization']}",
            f"q0            : {params['q0']} nm^-1",
            f"p             : {params['p']} nm^-1",
            f"rho           : {params['rho']}",
            f"wavelength    : {params['lam_min']} .. {params['lam_max']} nm",
            f"points        : {params['n_points']}",
            f"overlays      : {', '.join(params['overlays']) or '-'}",
            f"integral R    : {r_int:.6g} nm",
        ]
        self.details.setPlainText("\n".join(lines))
