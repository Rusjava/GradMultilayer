"""Matplotlib plot widget (embedded in Qt)."""

import numpy as np
from matplotlib.backends.backend_qtagg import (
    FigureCanvasQTAgg, NavigationToolbar2QT)
from matplotlib.figure import Figure
from PySide6.QtWidgets import QVBoxLayout, QWidget

CURVE_STYLE = {
    "analytic": ("solid", "#1f77b4"),
    "wkb": ("--", "#d62728"),
    "matrix": (":", "#000000"),
    "perturbation": ("-.", "#2ca02c"),
}

CURVE_LABEL = {
    "analytic": "analytic",
    "wkb": "WKB",
    "matrix": "matrix method",
    "perturbation": "perturbation",
}


class PlotWidget(QWidget):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.figure = Figure(figsize=(7, 5), tight_layout=True)
        self.canvas = FigureCanvasQTAgg(self.figure)
        self.toolbar = NavigationToolbar2QT(self.canvas, self)

        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(self.toolbar)
        lay.addWidget(self.canvas)

        self.ax = self.figure.add_subplot(111)
        self.ax.set_xlabel("Wavelength λ (nm)")
        self.ax.set_ylabel("Reflectivity R")
        self.ax.grid(True, alpha=0.3)

    def close(self):
        """Release the matplotlib figure/canvas (breaks their reference cycle)."""
        try:
            import matplotlib.pyplot as plt
            plt.close(self.figure)
        except Exception:
            pass

    def set_data(self, lam, results):
        self.ax.clear()
        for name, R in results.items():
            style, color = CURVE_STYLE.get(name, ("-", "C0"))
            label = CURVE_LABEL.get(name, name)
            self.ax.plot(lam, R, linestyle=style, color=color, label=label)
        self.ax.set_xlabel("Wavelength λ (nm)")
        self.ax.set_ylabel("Reflectivity R")
        self.ax.set_ylim(bottom=0.0)
        if len(results) > 1:
            self.ax.legend()
        self.ax.grid(True, alpha=0.3)
        self.canvas.draw_idle()
