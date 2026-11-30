from PyQt5.QtCore import QThread, pyqtSignal


class LoadImzMLThread(QThread):
    result = pyqtSignal(object)
    error = pyqtSignal(str)

    def __init__(self, filename):
        super().__init__()
        self.filename = filename

    def run(self):
        try:
            from core.msi_tasks import task_load_imzml_safe
            payload = task_load_imzml_safe(self.filename)
            self.result.emit(payload)
        except Exception as e:
            self.error.emit(str(e))

