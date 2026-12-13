"""Export results as image or text/data files."""

import numpy as np
from PySide6.QtWidgets import QFileDialog


def save_figure(figure, parent):
    path, _ = QFileDialog.getSaveFileName(
        parent, "Save image", "reflectivity.png",
        "PNG image (*.png);;SVG vector (*.svg);;PDF document (*.pdf)")
    if path:
        figure.savefig(path, dpi=150, bbox_inches="tight")


def save_data(lam, results, params, parent):
    path, _ = QFileDialog.getSaveFileName(
        parent, "Save data", "reflectivity.csv",
        "CSV file (*.csv);;Text file (*.txt)")
    if not path:
        return

    header = (
        "# Graded multilayer reflectivity\n"
        f"# model={params['model']}  materials={params['sym1']}/{params['sym2']}"
        f"  beta={params['beta']}  theta={params['theta_deg']}deg"
        f"  pol={params['polarization']}\n"
        f"# q0={params['q0']}  p={params['p']}  rho={params['rho']}\n"
    )

    cols = [np.asarray(lam, dtype=float)]
    names = ["lambda_nm"]
    for name, R in results.items():
        cols.append(np.asarray(R, dtype=float))
        names.append(f"R_{name}")

    table = np.column_stack(cols)
    delim = "," if path.lower().endswith(".csv") else "\t"
    with open(path, "w") as fh:
        fh.write(header)
        fh.write(delim.join(names) + "\n")
        np.savetxt(fh, table, delimiter=delim,
                   fmt=["%.8g"] + ["%.8e"] * len(results))
