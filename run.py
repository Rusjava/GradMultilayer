"""Application entry point.

Run with:  python run.py
"""

import sys


def main():
    from PySide6.QtCore import QLocale
    from PySide6.QtWidgets import QApplication
    from gui.main_window import MainWindow

    # Force "." as the decimal separator regardless of the system locale.
    QLocale.setDefault(QLocale.c())

    app = QApplication(sys.argv)
    app.setApplicationName("Graded Multilayer Reflectivity")
    window = MainWindow()
    window.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
