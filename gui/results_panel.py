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

        self.label = QLabel("∫R dλ = —")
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
        self.label.setText(f"∫R dλ = {r_int:.6g} nm")
        lines = [
            f"model: {params['model']}",
            f"materials: {params['sym1']}/{params['sym2']}",
            f"β: {params['beta']:.3f}",
            f"θ: {params['theta_deg']:.2f} deg",
            f"polarization: {params['polarization']}",
            f"q₀: {params['q0']:.3f} nm⁻¹",
            f"p: {params['p']:.6g} nm⁻¹",
            f"ρ: {params['rho']:.3f}",
            f"λ: {params['lam_min']:.4f}–{params['lam_max']:.4f} nm",
            f"points: {params['n_points']}",
            f"overlays: {', '.join(params['overlays']) if params['overlays'] else 'none'}",
        ]
        self.details.setPlainText("\n".join(lines))
