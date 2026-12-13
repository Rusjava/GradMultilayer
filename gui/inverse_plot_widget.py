"""Multi-axes plot for the inverse-problem (design) tab."""

import numpy as np
from matplotlib.backends.backend_qtagg import (
    FigureCanvasQTAgg, NavigationToolbar2QT)
from matplotlib.figure import Figure
from PySide6.QtWidgets import QVBoxLayout, QWidget


class InversePlotWidget(QWidget):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.figure = Figure(figsize=(7, 8), tight_layout=True)
        self.canvas = FigureCanvasQTAgg(self.figure)
        self.toolbar = NavigationToolbar2QT(self.canvas, self)

        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.toolbar)
        lay.addWidget(self.canvas)

        self.ax_r = self.figure.add_subplot(311)
        self.ax_q = self.figure.add_subplot(312)
        self.ax_d = self.figure.add_subplot(313)

    def set_data(self, result, wavelength_mode):
        self.figure.clear()
        self.ax_r = self.figure.add_subplot(311)
        self.ax_q = self.figure.add_subplot(312)
        self.ax_d = self.figure.add_subplot(313)

        # 1. target vs achieved reflectivity
        if wavelength_mode:
            x = result["lam"]
            self.ax_r.set_xlabel("Wavelength λ (nm)")
        else:
            x = result["theta"]
            self.ax_r.set_xlabel("Grazing angle θ (deg)")
        self.ax_r.plot(x, result["R_target"], "--", color="gray",
                       label="target")
        self.ax_r.plot(x, result["R_achieved"], "-", color="#1f77b4",
                       label="achieved (matrix)")
        self.ax_r.set_ylabel("Reflectivity R")
        self.ax_r.set_ylim(bottom=0.0)
        self.ax_r.legend()
        self.ax_r.grid(True, alpha=0.3)

        # 2. q(z) inverse-period profile
        self.ax_q.plot(result["z"], result["q"], "-", color="#2ca02c")
        self.ax_q.set_xlabel("Depth z (nm)")
        self.ax_q.set_ylabel("q (nm⁻¹)")
        self.ax_q.grid(True, alpha=0.3)

        # 3. layer thicknesses
        if len(result["d"]) > 0:
            self.ax_d.plot(np.arange(1, len(result["d"]) + 1), result["d"],
                           "-", color="#d62728")
        self.ax_d.set_xlabel("Layer number n")
        self.ax_d.set_ylabel("dₙ (nm)")
        self.ax_d.grid(True, alpha=0.3)

        self.canvas.draw_idle()

    def close(self):
        try:
            import matplotlib.pyplot as plt
            plt.close(self.figure)
        except Exception:
            pass
