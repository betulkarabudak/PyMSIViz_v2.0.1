import sys
import os
from PyQt5.QtWidgets import QApplication
from PyQt5.QtGui import QFont

ROOT_DIR = os.path.dirname(os.path.abspath(__file__))
if ROOT_DIR not in sys.path:
    sys.path.insert(0, ROOT_DIR)

from ui.main_window import MainWindow


def main():
    # Detect existing QApplication instance (handles Spyder / Anaconda / IPython seamlessly)
    app = QApplication.instance()
    is_new_app = False
    if app is None:
        app = QApplication(sys.argv)
        is_new_app = True

    app.setStyle("Fusion")
    if sys.platform.startswith("win"):
        app.setFont(QFont("Segoe UI", 10))
    else:
        app.setFont(QFont("", 10))

    win = MainWindow()
    win.show()

    # When executed inside Spyder or interactive console, avoid hard sys.exit to keep kernel alive
    in_interactive = hasattr(sys, "ps1") or "IPython" in sys.modules or "spyder" in sys.modules
    if is_new_app and not in_interactive:
        sys.exit(app.exec_())
    else:
        app.exec_()


if __name__ == "__main__":
    main()
