"""Application entry point.

Run with:  python run.py
"""

import sys
import warnings


def main():
    from PySide6.QtCore import QLocale
    from PySide6.QtWidgets import QApplication
    from gui.main_window import MainWindow

    # Force "." as the decimal separator regardless of the system locale.
    QLocale.setDefault(QLocale.c())

    # matplotlib 3.11 probes the deprecated ``AA_UseHighDpiPixmaps`` enum
    # (matplotlib/backends/backend_qt.py) which Qt 6.12 flags. Suppress it.
    # This must run AFTER the imports above: scipy/matplotlib install a
    # catch-all ``once`` filter that would otherwise take precedence over ours.
    warnings.filterwarnings("ignore", message=".*AA_UseHighDpiPixmaps.*")

    app = QApplication(sys.argv)
    app.setApplicationName("Graded Multilayer Reflectivity")
    window = MainWindow()
    window.show()
    rc = app.exec()

    # Explicit teardown so no Qt objects leak into interpreter shutdown.
    window.close()
    window.deleteLater()
    app.processEvents()
    return rc


if __name__ == "__main__":
    sys.exit(main())
