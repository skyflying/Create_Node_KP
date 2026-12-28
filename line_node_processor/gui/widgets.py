"""Small input widgets shared by the pages."""
import os

from PySide6.QtCore import Qt, QThread, Signal
from PySide6.QtWidgets import QComboBox, QFileDialog, QHBoxLayout, QLineEdit, QPushButton, QSizePolicy, QWidget

from ..engine import Cancelled, Feedback, JobError
from ..i18n import tr


class FileEdit(QWidget):
    """Path box with a browse button; files can be dropped on it."""
    changed = Signal(str)
    last_dir = ""

    def __init__(self, title, pattern="", folder=False, parent=None):
        super().__init__(parent)
        self.title, self.pattern, self.folder = title, pattern, folder
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self.edit, self.button = QLineEdit(), QPushButton(tr("Browse…"))
        self.edit.setClearButtonEnabled(True)
        row = QHBoxLayout(self)
        row.setContentsMargins(0, 0, 0, 0)
        row.addWidget(self.edit, 1)
        row.addWidget(self.button)
        self.button.clicked.connect(self._browse)
        self.edit.editingFinished.connect(self._typed)
        self.edit.textChanged.connect(lambda t: None if t else self._typed())
        self._last = ""
        self.setAcceptDrops(True)
        self.edit.setAcceptDrops(False)
        self.setFocusProxy(self.edit)

    def path(self):
        return self.edit.text().strip().strip('"')

    def set_path(self, path):
        self.edit.setText(path or "")
        self._typed()

    def _typed(self):
        p = self.path()
        if p != self._last:
            self._last = p
            self.changed.emit(p)

    def _browse(self):
        start = self.path() or FileEdit.last_dir
        if self.folder:
            p = QFileDialog.getExistingDirectory(self, self.title, start)
        else:
            p, _ = QFileDialog.getOpenFileName(self, self.title, start, f"{self.title} ({self.pattern});;{tr('All files')} (*)")
        if p:
            FileEdit.last_dir = p if self.folder else os.path.dirname(p)
            self.set_path(p)

    def dragEnterEvent(self, e):
        if e.mimeData().hasUrls():
            e.acceptProposedAction()

    def dropEvent(self, e):
        files = [u.toLocalFile() for u in e.mimeData().urls() if u.isLocalFile()]
        if files:
            self.set_path(files[0])


class FieldCombo(QComboBox):
    """Field names, with an empty first entry shown as `none`."""

    def __init__(self, none="–", parent=None):
        super().__init__(parent)
        self.none = none
        self.set_fields([])

    def set_fields(self, names, prefer=()):
        old = self.field()
        self.blockSignals(True)
        self.clear()
        self.addItem(self.none, "")
        for n in names:
            self.addItem(n, n)
        pick = old if old in names else next((n for n in names if n.casefold() in prefer), "")
        self.setCurrentIndex(max(0, self.findData(pick)))
        self.blockSignals(False)

    def field(self):
        return self.currentData(Qt.ItemDataRole.UserRole) or ""

    def set_field(self, name):
        self.setCurrentIndex(max(0, self.findData(name)))


class Worker(QThread, Feedback):
    """Runs one job; everything reaches the window through signals."""
    message = Signal(str, bool)
    percent = Signal(int)
    succeeded = Signal(object)
    failed = Signal(str, str)       # text, details
    stopped = Signal()

    def __init__(self, fn, parent=None):
        super().__init__(parent)
        self.fn, self._stop, self._shown = fn, False, -1

    def info(self, text):
        self.message.emit(text, False)

    def warning(self, text):
        self.message.emit(text, True)

    def progress(self, percent):
        if int(percent) != self._shown:
            self._shown = int(percent)
            self.percent.emit(self._shown)

    def cancelled(self):
        return self._stop

    def cancel(self):
        self._stop = True

    def run(self):
        try:
            result = self.fn(self)
        except Cancelled:
            self.stopped.emit()
        except JobError as e:
            self.failed.emit(str(e), "")
        except Exception as e:
            import traceback
            self.failed.emit(f"{type(e).__name__}: {e}", traceback.format_exc())
        else:
            self.succeeded.emit(result)
