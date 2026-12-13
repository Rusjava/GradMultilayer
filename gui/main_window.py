"""Main application window."""

import numpy as np
from PySide6.QtCore import Qt, QThread, Signal
from PySide6.QtGui import QAction
from PySide6.QtWidgets import (
    QMainWindow, QWidget, QHBoxLayout, QVBoxLayout, QMessageBox, QSplitter,
)

from xrayml import engine, qmodels
from .params_panel import ParamsPanel
from .plot_widget import PlotWidget
from .results_panel import ResultsPanel
from .help_dialog import HelpDialog
from . import export


class ComputeWorker(QThread):
    """Runs the (potentially slow) reflectivity computation off the UI thread."""

    finished_ok = Signal(dict)
    failed = Signal(str)

    def __init__(self, params, parent=None):
        super().__init__(parent)
        self.params = params

    def run(self):
        try:
            p = self.params
            lam = np.linspace(p["lam_min"], p["lam_max"], p["n_points"])
            results, r_int = engine.compute(
                model=p["model"],
                lam_nm=lam,
                theta_deg=p["theta_deg"],
                beta=p["beta"],
                sym1=p["sym1"], rho1=p["rho1"],
                sym2=p["sym2"], rho2=p["rho2"],
                q0=p["q0"], p=p["p"], rho=p["rho"],
                polarization=p["polarization"],
                overlays=p["overlays"],
                n_layers=p["n_layers"],
            )
            self.finished_ok.emit({"lam": lam, "results": results,
                                   "r_int": r_int, "params": p})
        except Exception as exc:  # noqa: BLE001 - surface any error to the UI
            self.failed.emit(str(exc))


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("Graded Multilayer Reflectivity")
        self.resize(1200, 760)
        self._worker = None

        self.params = ParamsPanel()
        self.plot = PlotWidget()
        self.results = ResultsPanel()

        splitter = QSplitter(Qt.Horizontal)
        splitter.addWidget(self.params)
        right = QWidget()
        rl = QVBoxLayout(right)
        rl.setContentsMargins(0, 0, 0, 0)
        rl.addWidget(self.plot, 1)
        rl.addWidget(self.results)
        splitter.addWidget(right)
        splitter.setSizes([360, 840])

        central = QWidget()
        lay = QVBoxLayout(central)
        lay.setContentsMargins(6, 6, 6, 6)
        lay.addWidget(splitter)
        self.setCentralWidget(central)

        self._build_menu()
        self.params.compute_requested.connect(self._on_compute)
        self.params.export_requested.connect(self._on_export)

        self.statusBar().showMessage("Ready")

    # -- menu ------------------------------------------------------------
    def _build_menu(self):
        file_menu = self.menuBar().addMenu("&File")

        act_export_img = QAction("Save &image...", self)
        act_export_img.triggered.connect(self._on_export_image)
        file_menu.addAction(act_export_img)

        act_export_data = QAction("Save &data...", self)
        act_export_data.triggered.connect(self._on_export_data)
        file_menu.addAction(act_export_data)

        file_menu.addSeparator()
        act_quit = QAction("&Quit", self)
        act_quit.setShortcut("Ctrl+Q")
        act_quit.triggered.connect(self.close)
        file_menu.addAction(act_quit)

        help_menu = self.menuBar().addMenu("&Help")
        act_help = QAction("&Contents", self)
        act_help.setShortcut("F1")
        act_help.triggered.connect(self._on_help)
        help_menu.addAction(act_help)

        act_about = QAction("&About", self)
        act_about.triggered.connect(self._on_about)
        help_menu.addAction(act_about)

    # -- compute ---------------------------------------------------------
    def _on_compute(self):
        try:
            params = self.params.collect()
        except ValueError as exc:
            QMessageBox.warning(self, "Invalid input", str(exc))
            return

        self.statusBar().showMessage("Computing...")
        self.params.set_busy(True)

        self._cleanup_worker()
        self._worker = ComputeWorker(params)
        self._worker.finished_ok.connect(self._on_finished)
        self._worker.failed.connect(self._on_failed)
        self._worker.start()

    def _on_finished(self, payload):
        self.params.set_busy(False)
        self.statusBar().showMessage("Done")
        self.plot.set_data(payload["lam"], payload["results"])
        self.results.set_results(payload["r_int"], payload["params"])
        self._last = payload
        self._cleanup_worker()

    def _on_failed(self, message):
        self.params.set_busy(False)
        self.statusBar().showMessage("Computation failed")
        QMessageBox.critical(self, "Error", message)
        self._cleanup_worker()

    def _cleanup_worker(self):
        """Break the QThread reference cycle so it can be garbage collected."""
        worker = getattr(self, "_worker", None)
        if worker is not None:
            try:
                worker.finished_ok.disconnect()
                worker.failed.disconnect()
            except (RuntimeError, TypeError):
                pass
            # Only defer deletion once the thread has actually stopped.
            if not worker.isRunning():
                worker.deleteLater()
            else:
                worker.finished.connect(worker.deleteLater)
            self._worker = None

    def closeEvent(self, event):
        self._cleanup_worker()
        self.plot.close()
        super().closeEvent(event)

    # -- export ----------------------------------------------------------
    def _on_export(self):
        self._on_export_image()

    def _on_export_image(self):
        if not getattr(self, "_last", None):
            QMessageBox.information(self, "Nothing to save",
                                    "Run a computation first.")
            return
        export.save_figure(self.plot.figure, self)

    def _on_export_data(self):
        if not getattr(self, "_last", None):
            QMessageBox.information(self, "Nothing to save",
                                    "Run a computation first.")
            return
        export.save_data(self._last["lam"], self._last["results"],
                         self._last["params"], self)

    # -- help ------------------------------------------------------------
    def _on_help(self):
        HelpDialog(self).exec()

    def _on_about(self):
        QMessageBox.about(
            self, "About",
            "Graded Multilayer Reflectivity\n\n"
            "Reimplements the X-ray reflectivity theory of\n"
            "R. M. Feshchenko, J. Russ. Laser Res. 43, 148 (2022)\n"
            "for the tanh, linear and cubic-root graded models.")
