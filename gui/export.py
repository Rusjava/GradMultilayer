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


def save_inverse_data(result, parent):
    """Save the inverse-design result: R(target/achieved), q(z) and layers."""
    path, _ = QFileDialog.getSaveFileName(
        parent, "Save inverse result", "design.csv",
        "CSV file (*.csv);;Text file (*.txt)")
    if not path:
        return

    delim = "," if path.lower().endswith(".csv") else "\t"
    wl = result.get("wavelength_mode", True)

    with open(path, "w") as fh:
        fh.write("# Inverse problem design result\n")
        fh.write("# %s\n" % ("wavelength domain" if wl else "angle domain"))

        # reflectivity: x, R_target, R_achieved
        x = result["lam"] if wl else result["theta"]
        xname = "lambda_nm" if wl else "theta_deg"
        fh.write(delim.join([xname, "R_target", "R_achieved"]) + "\n")
        np.savetxt(fh, np.column_stack([x, result["R_target"],
                                        result["R_achieved"]]),
                   delimiter=delim, fmt=["%.8g", "%.8e", "%.8e"])

        # q(z) profile
        fh.write("#\n# z_nm, q_inv_nm\n")
        np.savetxt(fh, np.column_stack([result["z"], result["q"]]),
                   delimiter=delim, fmt=["%.8g", "%.8g"])

        # layer thicknesses
        if len(result["d"]):
            fh.write("#\n# d_nm (bilayer thicknesses)\n")
            np.savetxt(fh, np.asarray(result["d"]).reshape(-1, 1),
                       delimiter=delim, fmt=["%.8g"])
