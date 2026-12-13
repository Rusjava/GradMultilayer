"""Main application window."""

import numpy as np
from PySide6.QtCore import Qt, QThread, Signal
from PySide6.QtGui import QAction, QFont
from PySide6.QtWidgets import (
    QMainWindow, QWidget, QVBoxLayout, QMessageBox, QSplitter, QTabWidget,
    QPlainTextEdit, QGroupBox,
)

from xrayml import engine, inverse
from .params_panel import ParamsPanel
from .plot_widget import PlotWidget
from .results_panel import ResultsPanel
from .inverse_panel import InversePanel
from .inverse_plot_widget import InversePlotWidget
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


class InverseWorker(QThread):
    """Runs the inverse-problem (design) solve off the UI thread."""

    finished_ok = Signal(dict)
    failed = Signal(str)

    def __init__(self, params, parent=None):
        super().__init__(parent)
        self.params = params

    def run(self):
        try:
            p = self.params
            target_fn = inverse.TARGET_SHAPES[p["shape"]]
            if p["wavelength_mode"]:
                target = lambda x: target_fn(x, p["lam_min"], p["lam_max"],
                                             p["level"])
                result = inverse.design_wavelength(
                    target, p["lam_min"], p["lam_max"], p["n_points"],
                    p["theta_fixed"], p["beta"],
                    p["sym1"], p["rho1"], p["sym2"], p["rho2"],
                    branch=p["branch"], polarization=p["polarization"],
                    max_layers=p["max_layers"])
            else:
                target = lambda x: target_fn(x, p["theta_min"], p["theta_max"],
                                             p["level"])
                result = inverse.design_angle(
                    target, p["theta_min"], p["theta_max"], p["n_points"],
                    p["lam_fixed"], p["beta"],
                    p["sym1"], p["rho1"], p["sym2"], p["rho2"],
                    branch=p["branch"], polarization=p["polarization"],
                    max_layers=p["max_layers"])
            result["wavelength_mode"] = p["wavelength_mode"]
            result["params"] = p
            self.finished_ok.emit(result)
        except Exception as exc:  # noqa: BLE001
            self.failed.emit(str(exc))


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("Graded Multilayer Reflectivity")
        self.resize(1240, 820)
        self._worker = None
        self._inv_worker = None

        # -- direct-problem tab ------------------------------------------
        self.params = ParamsPanel()
        self.plot = PlotWidget()
        self.results = ResultsPanel()

        direct_splitter = QSplitter(Qt.Horizontal)
        direct_splitter.addWidget(self.params)
        direct_right = QWidget()
        drl = QVBoxLayout(direct_right)
        drl.setContentsMargins(0, 0, 0, 0)
        drl.addWidget(self.plot, 1)
        drl.addWidget(self.results)
        direct_splitter.addWidget(direct_right)
        direct_splitter.setSizes([360, 880])

        # -- inverse-problem tab ------------------------------------------
        self.inv_panel = InversePanel()
        self.inv_plot = InversePlotWidget()
        self.inv_results = QGroupBox("Result")
        inv_res_lay = QVBoxLayout(self.inv_results)
        self.inv_text = QPlainTextEdit()
        self.inv_text.setReadOnly(True)
        inv_font = QFont()
        inv_font.setPointSize(11)
        self.inv_text.setFont(inv_font)
        self.inv_text.setPlaceholderText(
            "Designed multilayer summary will appear here.")
        self.inv_text.setMinimumHeight(90)
        inv_res_lay.addWidget(self.inv_text)

        inv_splitter = QSplitter(Qt.Horizontal)
        inv_splitter.addWidget(self.inv_panel)
        inv_right = QWidget()
        irl = QVBoxLayout(inv_right)
        irl.setContentsMargins(0, 0, 0, 0)
        irl.addWidget(self.inv_plot, 1)
        irl.addWidget(self.inv_results)
        inv_splitter.addWidget(inv_right)
        inv_splitter.setSizes([360, 880])

        # -- tabs ---------------------------------------------------------
        self.tabs = QTabWidget()
        self.tabs.addTab(direct_splitter, "Direct problem")
        self.tabs.addTab(inv_splitter, "Inverse problem")
        self.setCentralWidget(self.tabs)

        self._build_menu()
        self.params.compute_requested.connect(self._on_compute)
        self.params.export_requested.connect(self._on_export)
        self.inv_panel.solve_requested.connect(self._on_solve_inverse)
        self.inv_panel.export_requested.connect(self._on_export_inverse)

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

    # -- direct problem --------------------------------------------------
    def _on_compute(self):
        try:
            params = self.params.collect()
        except ValueError as exc:
            QMessageBox.warning(self, "Invalid input", str(exc))
            return

        self.statusBar().showMessage("Computing...")
        self.params.set_busy(True)

        self._cleanup_worker("_worker")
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
        self._cleanup_worker("_worker")

    def _on_failed(self, message):
        self.params.set_busy(False)
        self.statusBar().showMessage("Computation failed")
        QMessageBox.critical(self, "Error", message)
        self._cleanup_worker("_worker")

    # -- inverse problem -------------------------------------------------
    def _on_solve_inverse(self):
        try:
            params = self.inv_panel.collect()
        except ValueError as exc:
            QMessageBox.warning(self, "Invalid input", str(exc))
            return

        self.statusBar().showMessage("Solving inverse problem...")
        self.inv_panel.set_busy(True)

        self._cleanup_worker("_inv_worker")
        self._inv_worker = InverseWorker(params)
        self._inv_worker.finished_ok.connect(self._on_inverse_finished)
        self._inv_worker.failed.connect(self._on_inverse_failed)
        self._inv_worker.start()

    def _on_inverse_finished(self, result):
        self.inv_panel.set_busy(False)
        self.statusBar().showMessage("Done")
        self.inv_plot.set_data(result, result["wavelength_mode"])
        self._inv_text_summary(result)
        self._last_inv = result
        self._cleanup_worker("_inv_worker")

    def _on_inverse_failed(self, message):
        self.inv_panel.set_busy(False)
        self.statusBar().showMessage("Inverse solve failed")
        QMessageBox.critical(self, "Error", message)
        self._cleanup_worker("_inv_worker")

    def _inv_text_summary(self, r):
        lines = [
            f"layers: {len(r['d'])}",
            f"total depth: {r['z'][-1]:.2f} nm",
            f"q range: {r['q'].min():.4f}–{r['q'].max():.4f} nm⁻¹",
            f"R_target peak: {r['R_target'].max():.4g}",
            f"R_achieved peak: {r['R_achieved'].max():.4g}",
        ]
        if len(r["d"]):
            lines.append(f"d range: {r['d'].min():.4f}–{r['d'].max():.4f} nm")
        self.inv_text.setPlainText("\n".join(lines))

    # -- worker cleanup --------------------------------------------------
    def _cleanup_worker(self, attr):
        worker = getattr(self, attr, None)
        if worker is not None:
            try:
                worker.finished_ok.disconnect()
                worker.failed.disconnect()
            except (RuntimeError, TypeError):
                pass
            if not worker.isRunning():
                worker.deleteLater()
            else:
                worker.finished.connect(worker.deleteLater)
            setattr(self, attr, None)

    def closeEvent(self, event):
        self._cleanup_worker("_worker")
        self._cleanup_worker("_inv_worker")
        self.plot.close()
        self.inv_plot.close()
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

    def _on_export_inverse(self):
        if not getattr(self, "_last_inv", None):
            QMessageBox.information(self, "Nothing to save",
                                    "Solve the inverse problem first.")
            return
        export.save_figure(self.inv_plot.figure, self)
        export.save_inverse_data(self._last_inv, self)

    # -- help ------------------------------------------------------------
    def _on_help(self):
        HelpDialog(self).exec()

    def _on_about(self):
        from xrayml import __version__
        QMessageBox.about(
            self, "About",
            "Graded Multilayer Reflectivity\n"
            f"Version {__version__}\n\n"
            "Reimplements the X-ray reflectivity theory of\n"
            "R. M. Feshchenko, J. Russ. Laser Res. 43, 148 (2022)\n"
            "for the tanh, linear and cubic-root graded models,\n"
            "plus the inverse (design) problem.\n\n"
            "Licensed under the GNU General Public License v3.0.\n\n"
            "This Python application was created with AI assistance.")
