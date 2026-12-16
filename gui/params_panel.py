"""Parameters input panel (left-hand side)."""

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QWidget, QFormLayout, QComboBox, QDoubleSpinBox, QSpinBox, QGroupBox,
    QVBoxLayout, QRadioButton, QButtonGroup, QCheckBox, QPushButton,
    QHBoxLayout, QLineEdit, QLabel,
)

from xrayml import engine
from xrayml.optical import MATERIAL_PAIRS


class ParamsPanel(QWidget):
    compute_requested = Signal()
    export_requested = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setMinimumWidth(340)

        outer = QVBoxLayout(self)

        # -- material pair -------------------------------------------------
        mat_group = QGroupBox("Material pair")
        mat_form = QFormLayout(mat_group)
        self.pair = QComboBox()
        self.pair.addItems(list(MATERIAL_PAIRS))  # Cr/C first (paper default)
        self.pair.currentTextChanged.connect(self._on_pair_changed)
        mat_form.addRow("Preset", self.pair)

        self.sym1 = QLineEdit("Cr")
        self.rho1 = QDoubleSpinBox()
        self.rho1.setRange(0.1, 30.0)
        self.rho1.setDecimals(3)
        self.rho1.setValue(7.19)
        mat_form.addRow("Material 1", self.sym1)
        mat_form.addRow("Density 1 (g/cm³)", self.rho1)

        self.sym2 = QLineEdit("C")
        self.rho2 = QDoubleSpinBox()
        self.rho2.setRange(0.1, 30.0)
        self.rho2.setDecimals(3)
        self.rho2.setValue(2.26)
        mat_form.addRow("Material 2", self.sym2)
        mat_form.addRow("Density 2 (g/cm³)", self.rho2)
        outer.addWidget(mat_group)

        # -- beam ----------------------------------------------------------
        beam_group = QGroupBox("Beam")
        beam_form = QFormLayout(beam_group)
        self.beta = QDoubleSpinBox()
        self.beta.setRange(0.01, 0.99)
        self.beta.setDecimals(3)
        self.beta.setSingleStep(0.01)
        self.beta.setValue(0.4)
        beam_form.addRow("β (d₁/(d₁+d₂))", self.beta)

        self.theta = QDoubleSpinBox()
        self.theta.setRange(0.1, 90.0)
        self.theta.setDecimals(2)
        self.theta.setValue(90.0)
        self.theta.setSuffix("°")
        beam_form.addRow("Angle θ (90° = normal)", self.theta)

        pol_box = QWidget()
        pol_lay = QHBoxLayout(pol_box)
        pol_lay.setContentsMargins(0, 0, 0, 0)
        self.pol_s = QRadioButton("s")
        self.pol_p = QRadioButton("p")
        self.pol_s.setChecked(True)
        pol_group = QButtonGroup(self)
        pol_group.addButton(self.pol_s)
        pol_group.addButton(self.pol_p)
        pol_lay.addWidget(self.pol_s)
        pol_lay.addWidget(self.pol_p)
        pol_lay.addStretch(1)
        beam_form.addRow("Polarization", pol_box)
        outer.addWidget(beam_group)

        # -- scan range ----------------------------------------------------
        range_group = QGroupBox("Wavelength range")
        range_form = QFormLayout(range_group)
        self.lam_min = QDoubleSpinBox()
        self.lam_min.setRange(0.01, 100.0)
        self.lam_min.setDecimals(4)
        self.lam_min.setValue(4.4)
        self.lam_min.setSuffix(" nm")
        self.lam_max = QDoubleSpinBox()
        self.lam_max.setRange(0.01, 100.0)
        self.lam_max.setDecimals(4)
        self.lam_max.setValue(5.0)
        self.lam_max.setSuffix(" nm")
        range_form.addRow("λ min", self.lam_min)
        range_form.addRow("λ max", self.lam_max)

        self.n_points = QSpinBox()
        self.n_points.setRange(10, 5000)
        self.n_points.setValue(500)
        range_form.addRow("Points", self.n_points)

        self.auto_range = QPushButton("Auto range for model")
        self.auto_range.clicked.connect(self._auto_range)
        range_form.addRow(self.auto_range)
        outer.addWidget(range_group)

        # -- model ---------------------------------------------------------
        model_group = QGroupBox("Model & q(z) parameters")
        model_form = QFormLayout(model_group)
        self.model = QComboBox()
        self.model.addItems(["tanh", "linear", "cuberoot"])
        model_form.addRow("Model", self.model)

        self.q0 = QDoubleSpinBox()
        self.q0.setRange(0.01, 50.0)
        self.q0.setDecimals(3)
        self.q0.setValue(1.4)
        self.q0.setSuffix(" nm⁻¹")
        model_form.addRow("q₀", self.q0)

        self.p = QDoubleSpinBox()
        self.p.setRange(1e-6, 1.0)
        self.p.setDecimals(6)
        self.p.setSingleStep(1e-4)
        self.p.setValue(1e-3)
        self.p.setSuffix(" nm⁻¹")
        model_form.addRow("p", self.p)

        self.rho = QDoubleSpinBox()
        self.rho.setRange(0.01, 10.0)
        self.rho.setDecimals(3)
        self.rho.setValue(1.58)
        model_form.addRow("ρ (offset)", self.rho)
        self.model.currentTextChanged.connect(self._on_model_changed)
        outer.addWidget(model_group)

        # -- overlays ------------------------------------------------------
        ov_group = QGroupBox("Comparison overlays")
        ov_lay = QVBoxLayout(ov_group)
        self.ov_wkb = QCheckBox("WKB approximation")
        self.ov_matrix = QCheckBox("Matrix method")
        self.ov_perturb = QCheckBox("Perturbation (purtref)")
        ov_lay.addWidget(self.ov_wkb)
        ov_lay.addWidget(self.ov_matrix)
        ov_lay.addWidget(self.ov_perturb)

        self.n_layers = QSpinBox()
        self.n_layers.setRange(10, 2000)
        self.n_layers.setValue(200)
        ov_lay.addWidget(QLabel("Matrix layers:"))
        ov_lay.addWidget(self.n_layers)
        outer.addWidget(ov_group)

        # -- actions -------------------------------------------------------
        btn_lay = QHBoxLayout()
        self.compute_btn = QPushButton("Compute")
        self.compute_btn.clicked.connect(self.compute_requested)
        self.export_btn = QPushButton("Save...")
        self.export_btn.clicked.connect(self.export_requested)
        btn_lay.addWidget(self.compute_btn)
        btn_lay.addWidget(self.export_btn)
        outer.addLayout(btn_lay)

        outer.addStretch(1)
        self._on_pair_changed(self.pair.currentText())
        self._on_model_changed(self.model.currentText())

    # -- helpers ----------------------------------------------------------
    def _on_pair_changed(self, label):
        if label in MATERIAL_PAIRS:
            s1, r1, s2, r2 = MATERIAL_PAIRS[label]
            self.sym1.setText(s1)
            self.rho1.setValue(r1)
            self.sym2.setText(s2)
            self.rho2.setValue(r2)

    def _on_model_changed(self, model):
        # The linear and cubic-root closed forms assume rho = 1; disable the
        # offset field for those models and force its value to 1.
        applies = model == "tanh"
        self.rho.setEnabled(applies)
        if not applies:
            if not hasattr(self, "_rho_tanh"):
                self._rho_tanh = self.rho.value()
            self.rho.setValue(1.0)
        elif hasattr(self, "_rho_tanh"):
            self.rho.setValue(self._rho_tanh)

    def _auto_range(self):
        try:
            p = self.collect()
        except ValueError:
            return
        lo, hi = engine.default_lam_range(p["model"], p["q0"], p["p"],
                                          p["rho"], p["theta_deg"])
        self.lam_min.setValue(round(lo, 5))
        self.lam_max.setValue(round(hi, 5))

    def set_busy(self, busy):
        self.compute_btn.setEnabled(not busy)
        self.compute_btn.setText("Computing..." if busy else "Compute")

    def collect(self):
        if self.lam_min.value() >= self.lam_max.value():
            raise ValueError("λ min must be smaller than λ max")
        overlays = []
        if self.ov_wkb.isChecked():
            overlays.append("wkb")
        if self.ov_perturb.isChecked():
            overlays.append("perturbation")
        if self.ov_matrix.isChecked():
            overlays.append("matrix")
        return {
            "model": self.model.currentText(),
            "sym1": self.sym1.text().strip(),
            "rho1": self.rho1.value(),
            "sym2": self.sym2.text().strip(),
            "rho2": self.rho2.value(),
            "beta": self.beta.value(),
            "theta_deg": self.theta.value(),
            "polarization": "s" if self.pol_s.isChecked() else "p",
            "lam_min": self.lam_min.value(),
            "lam_max": self.lam_max.value(),
            "n_points": self.n_points.value(),
            "q0": self.q0.value(),
            "p": self.p.value(),
            "rho": (1.0 if self.model.currentText() in ("linear", "cuberoot")
                    else self.rho.value()),
            "overlays": overlays,
            "n_layers": self.n_layers.value(),
        }
