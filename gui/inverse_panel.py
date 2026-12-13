"""Inputs panel for the inverse-problem (design) tab."""

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QWidget, QFormLayout, QComboBox, QDoubleSpinBox, QSpinBox, QGroupBox,
    QVBoxLayout, QRadioButton, QButtonGroup, QCheckBox, QPushButton,
    QHBoxLayout, QLineEdit, QLabel,
)

from xrayml.optical import MATERIAL_PAIRS


class InversePanel(QWidget):
    solve_requested = Signal()
    export_requested = Signal()

    TARGET_SHAPES = [
        ("flat", 0.06),
        ("triangle", 0.10),
        ("double_hump", 0.20),
        ("semicircle", 0.10),
    ]

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setMinimumWidth(340)

        outer = QVBoxLayout(self)

        # -- material pair -------------------------------------------------
        mat_group = QGroupBox("Material pair")
        mat_form = QFormLayout(mat_group)
        self.pair = QComboBox()
        self.pair.addItems(list(MATERIAL_PAIRS))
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

        # -- beam / beta ---------------------------------------------------
        beam_group = QGroupBox("Beam")
        beam_form = QFormLayout(beam_group)
        self.beta = QDoubleSpinBox()
        self.beta.setRange(0.01, 0.99)
        self.beta.setDecimals(3)
        self.beta.setSingleStep(0.01)
        self.beta.setValue(0.38)
        beam_form.addRow("β (d₁/(d₁+d₂))", self.beta)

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

        # -- independent variable & range ----------------------------------
        var_group = QGroupBox("Independent variable")
        var_form = QFormLayout(var_group)
        self.var_lam = QRadioButton("Wavelength λ (Eq. 46)")
        self.var_theta = QRadioButton("Grazing angle θ (Eq. 47)")
        self.var_lam.setChecked(True)
        var_grp = QButtonGroup(self)
        var_grp.addButton(self.var_lam)
        var_grp.addButton(self.var_theta)
        self.var_lam.toggled.connect(self._on_var_changed)
        var_form.addRow(self.var_lam)
        var_form.addRow(self.var_theta)

        self.lam_min = QDoubleSpinBox()
        self.lam_min.setRange(0.01, 100.0)
        self.lam_min.setDecimals(4)
        self.lam_min.setValue(0.078)
        self.lam_min.setSuffix(" nm")
        self.lam_max = QDoubleSpinBox()
        self.lam_max.setRange(0.01, 100.0)
        self.lam_max.setDecimals(4)
        self.lam_max.setValue(0.108)
        self.lam_max.setSuffix(" nm")
        var_form.addRow("λ min", self.lam_min)
        var_form.addRow("λ max", self.lam_max)

        self.theta_fixed = QDoubleSpinBox()
        self.theta_fixed.setRange(0.1, 90.0)
        self.theta_fixed.setDecimals(2)
        self.theta_fixed.setValue(1.0)
        self.theta_fixed.setSuffix("°")
        var_form.addRow("Fixed angle θ", self.theta_fixed)

        self.theta_min = QDoubleSpinBox()
        self.theta_min.setRange(0.05, 90.0)
        self.theta_min.setDecimals(2)
        self.theta_min.setValue(0.5)
        self.theta_min.setSuffix("°")
        self.theta_max = QDoubleSpinBox()
        self.theta_max.setRange(0.05, 90.0)
        self.theta_max.setDecimals(2)
        self.theta_max.setValue(3.0)
        self.theta_max.setSuffix("°")
        var_form.addRow("θ min", self.theta_min)
        var_form.addRow("θ max", self.theta_max)

        self.lam_fixed = QDoubleSpinBox()
        self.lam_fixed.setRange(0.01, 100.0)
        self.lam_fixed.setDecimals(3)
        self.lam_fixed.setValue(0.1)
        self.lam_fixed.setSuffix(" nm")
        var_form.addRow("Fixed wavelength λ", self.lam_fixed)

        self.n_points = QSpinBox()
        self.n_points.setRange(20, 5000)
        self.n_points.setValue(300)
        var_form.addRow("Steps", self.n_points)
        outer.addWidget(var_group)

        # -- target & branch ----------------------------------------------
        tgt_group = QGroupBox("Target reflectivity")
        tgt_form = QFormLayout(tgt_group)
        self.shape = QComboBox()
        for name, _ in self.TARGET_SHAPES:
            self.shape.addItem(name.replace("_", " "))
        self.shape.currentIndexChanged.connect(self._on_shape_changed)
        tgt_form.addRow("Shape", self.shape)

        self.level = QDoubleSpinBox()
        self.level.setRange(0.01, 0.5)
        self.level.setDecimals(3)
        self.level.setSingleStep(0.01)
        self.level.setValue(0.06)
        tgt_form.addRow("Peak reflectivity", self.level)

        self.branch = QComboBox()
        self.branch.addItems(["increasing q(z)", "decreasing q(z)"])
        tgt_form.addRow("Branch", self.branch)

        self.max_layers = QSpinBox()
        self.max_layers.setRange(10, 10000)
        self.max_layers.setValue(2000)
        tgt_form.addRow("Max layers", self.max_layers)
        outer.addWidget(tgt_group)

        # -- actions -------------------------------------------------------
        btn_lay = QHBoxLayout()
        self.solve_btn = QPushButton("Solve")
        self.solve_btn.clicked.connect(self.solve_requested)
        self.export_btn = QPushButton("Save...")
        self.export_btn.clicked.connect(self.export_requested)
        btn_lay.addWidget(self.solve_btn)
        btn_lay.addWidget(self.export_btn)
        outer.addLayout(btn_lay)

        outer.addStretch(1)
        self._on_pair_changed(self.pair.currentText())
        self._on_var_changed(True)

    def _on_pair_changed(self, label):
        if label in MATERIAL_PAIRS:
            s1, r1, s2, r2 = MATERIAL_PAIRS[label]
            self.sym1.setText(s1)
            self.rho1.setValue(r1)
            self.sym2.setText(s2)
            self.rho2.setValue(r2)

    def _on_var_changed(self, lam_checked):
        # lambda mode: show lam range + fixed angle; hide theta range + fixed lam
        self.lam_min.setEnabled(lam_checked)
        self.lam_max.setEnabled(lam_checked)
        self.theta_fixed.setEnabled(lam_checked)
        self.theta_min.setEnabled(not lam_checked)
        self.theta_max.setEnabled(not lam_checked)
        self.lam_fixed.setEnabled(not lam_checked)

    def _on_shape_changed(self, idx):
        if 0 <= idx < len(self.TARGET_SHAPES):
            self.level.setValue(self.TARGET_SHAPES[idx][1])

    def set_busy(self, busy):
        self.solve_btn.setEnabled(not busy)
        self.solve_btn.setText("Solving..." if busy else "Solve")

    def collect(self):
        wavelength_mode = self.var_lam.isChecked()
        if wavelength_mode:
            if self.lam_min.value() >= self.lam_max.value():
                raise ValueError("λ min must be smaller than λ max")
        else:
            if self.theta_min.value() >= self.theta_max.value():
                raise ValueError("θ min must be smaller than θ max")

        shape_name = self.TARGET_SHAPES[self.shape.currentIndex()][0]
        return {
            "wavelength_mode": wavelength_mode,
            "sym1": self.sym1.text().strip(),
            "rho1": self.rho1.value(),
            "sym2": self.sym2.text().strip(),
            "rho2": self.rho2.value(),
            "beta": self.beta.value(),
            "polarization": "s" if self.pol_s.isChecked() else "p",
            "lam_min": self.lam_min.value(),
            "lam_max": self.lam_max.value(),
            "theta_fixed": self.theta_fixed.value(),
            "theta_min": self.theta_min.value(),
            "theta_max": self.theta_max.value(),
            "lam_fixed": self.lam_fixed.value(),
            "n_points": self.n_points.value(),
            "shape": shape_name,
            "level": self.level.value(),
            "branch": "increasing" if self.branch.currentIndex() == 0 else "decreasing",
            "max_layers": self.max_layers.value(),
        }
