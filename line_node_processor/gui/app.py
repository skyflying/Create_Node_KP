"""Main window."""
import csv
import os
import sys

from PySide6.QtCore import QLibraryInfo, QSettings, Qt, QTimer, QTranslator, QUrl
from PySide6.QtGui import QAction, QActionGroup, QDesktopServices, QGuiApplication, QIcon, QImage
from PySide6.QtWidgets import (QAbstractItemView, QApplication, QCheckBox, QComboBox, QDoubleSpinBox, QFileDialog, QFormLayout, QFrame, QHBoxLayout, QLabel,
                               QLineEdit, QListWidget, QMainWindow, QMessageBox, QPlainTextEdit, QProgressBar, QPushButton, QScrollArea, QSizePolicy, QSpinBox, QSplitter,
                               QStackedWidget, QTableWidget, QTableWidgetItem, QTabWidget, QToolTip, QVBoxLayout, QWidget)

from .. import __author__, __version__
from ..core.kp import format_kp
from ..data import TABLE_FILTER, VECTOR_FILTER, DataError, crs_label, layer_names, parse_crs, plain, read_layer, read_table
from ..engine import JobError, LookupSettings, NodeSettings, ReportSettings, RouteSettings, load_routes, profile_runs, run_batch, run_lookup, run_nodes
from ..i18n import set_language, tr
from ..raster import Raster
from .mapview import MapView, empty_message
from .profile import ProfileWidget
from .widgets import FieldCombo, FileEdit, Worker

ICON = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "icon.ico")
RASTER_FILTER = "*.tif *.tiff *.vrt *.asc *.img *.bag"
MAX_SAMPLES = 5000
TOOLS = ("nodes", "kp2points", "points2kp", "cut", "batch")


def _page():
    w, f = QWidget(), QFormLayout()
    box = QVBoxLayout(w)
    box.addLayout(f)
    box.addStretch(1)
    f.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
    f.setVerticalSpacing(9)
    return w, f


def _scroll(w):
    s = QScrollArea()
    s.setWidgetResizable(True)
    s.setFrameShape(QFrame.Shape.NoFrame)
    s.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
    s.setWidget(w)
    return s


def _row(*items):
    w = QWidget()
    w.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Fixed)
    h = QHBoxLayout(w)
    h.setContentsMargins(0, 0, 0, 0)
    for i in items:
        h.addWidget(i)
    h.addStretch(1)
    return w


def _metres(value=0.0, low=0.0, high=1e7, decimals=3):
    s = QDoubleSpinBox()
    s.setRange(low, high)
    s.setDecimals(decimals)
    s.setSuffix(" m")
    s.setValue(value)
    return s


def _check(text, on=False):
    c = QCheckBox(text)
    c.setChecked(on)
    return c


def _notes(height=64, hint=""):
    t = QPlainTextEdit()
    t.setMaximumHeight(height)
    t.setTabChangesFocus(True)
    t.setPlaceholderText(hint)
    return t


class MainWindow(QMainWindow):
    def __init__(self, settings=None):
        super().__init__()
        self.settings = settings or QSettings("LineNodeProcessor", "Line Node Processor")
        self.setWindowTitle(f"Line Node Processor {__version__}")
        self.setWindowIcon(QIcon(ICON))
        self.setAcceptDrops(True)
        self.data = self.worker = None
        self.routes, self.samples, self.names, self.cache = [], [], [], {}
        self.folder = ""

        self.tabs = QTabWidget()
        self.tabs.addTab(_scroll(self._route_page()), tr("Route"))
        self.tabs.addTab(_scroll(self._tool_page()), tr("Tool"))
        self.tabs.addTab(_scroll(self._output_page()), tr("Outputs"))
        left = QWidget()
        box = QVBoxLayout(left)
        box.addWidget(self.tabs, 1)
        self.status = QLabel(wordWrap=True)
        self.progress = QProgressBar()
        self.progress.setVisible(False)
        self.btn_open, self.btn_run = QPushButton(tr("Open folder")), QPushButton(tr("Run"))
        self.btn_open.setVisible(False)
        self.btn_run.setMinimumHeight(34)
        self.btn_run.setDefault(True)
        self.btn_open.clicked.connect(lambda: QDesktopServices.openUrl(QUrl.fromLocalFile(self.folder)))
        self.btn_run.clicked.connect(self._run_or_cancel)
        box.addWidget(self.status)
        box.addWidget(self.progress)
        buttons = QHBoxLayout()
        buttons.addWidget(self.btn_open)
        buttons.addWidget(self.btn_run, 1)
        box.addLayout(buttons)
        split = QSplitter()
        split.addWidget(left)
        split.addWidget(self._view())
        split.setStretchFactor(1, 1)
        split.setSizes([430, 850])
        split.setChildrenCollapsible(False)
        self.setCentralWidget(split)
        self._menu()

        self._sampler = QTimer(self, singleShot=True, interval=120)
        self._sampler.timeout.connect(self._sample)
        self._rebuild_later = QTimer(self, singleShot=True, interval=200)
        self._rebuild_later.timeout.connect(self._rebuild)
        self._restore()
        self._connect()
        self.map.set_routes([], empty_message())
        self._sync()
        self._sample()
        self.resize(1300, 820)

    # ---- pages -------------------------------------------------------
    def _route_page(self):
        w, f = _page()
        self.lines = FileEdit(tr("Line files"), VECTOR_FILTER)
        self.layer = QComboBox()
        self.crs = QLineEdit(placeholderText="EPSG:3826")
        self.crs.setToolTip(tr("Only needed when the file has no coordinate system."))
        self.group, self.order = FieldCombo(tr("(None, one route per line)")), FieldCombo(tr("(Layer order)"))
        self.continuous = _check(tr("KP runs continuously through each group"))
        self.restart = _check(tr("Restart KP at every part of a multipart line"))
        self.kp_start = _metres(0, -1e8, 1e8)
        self.reverse = _check(tr("Reverse KP direction"))
        self.dem = FileEdit(tr("Elevation raster"), RASTER_FILTER)
        self.band = QSpinBox(minimum=1, maximum=999)
        self.earlier = QListWidget()
        self.earlier.setMaximumHeight(70)
        self.earlier.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        add, remove = QPushButton(tr("Add…")), QPushButton(tr("Remove"))
        add.clicked.connect(self._add_earlier)
        remove.clicked.connect(lambda: self._remove(self.earlier))
        self.route_form = f
        f.addRow(tr("Line file"), self.lines)
        f.addRow(tr("Layer"), self.layer)
        f.addRow(tr("Coordinate system"), self.crs)
        f.addRow(tr("Group by"), self.group)
        f.addRow("", self.continuous)
        f.addRow(tr("Join order"), self.order)
        f.addRow("", self.restart)
        f.addRow(tr("Start KP"), self.kp_start)
        f.addRow("", self.reverse)
        f.addRow(tr("Elevation raster"), self.dem)
        f.addRow(tr("Elevation band"), self.band)
        f.addRow(tr("Earlier rasters"), self.earlier)
        f.addRow("", _row(add, remove))
        self.earlier.setToolTip(tr("Difference = elevation raster − earlier raster, band 1"))
        return w

    def _tool_page(self):
        w = QWidget()
        box = QVBoxLayout(w)
        self.tool = QComboBox()
        for key, text in zip(TOOLS, ("Create KP nodes", "KP to points", "Points to KP and DCC", "Cut lines by KP range", "Create KP nodes for many files")):
            self.tool.addItem(tr(text), key)
        self.stack = QStackedWidget()
        for page in (self._nodes_page(), self._kp_page(False), self._points_page(), self._kp_page(True), self._batch_page()):
            self.stack.addWidget(page)
        self.tool.currentIndexChanged.connect(self.stack.setCurrentIndex)
        box.addWidget(self.tool)
        box.addWidget(self.stack, 1)
        return w

    def _nodes_page(self):
        w, f = _page()
        self.step = _metres(10)
        self.step.setSpecialValueText(tr("Vertices only"))
        self.vertices = _check(tr("Keep original vertices"), True)
        self.align = _check(tr("Place interval nodes on round KP values"), True)
        self.decimals = QSpinBox(minimum=0, maximum=6, value=3)
        self.attributes = _check(tr("Keep original attributes"), True)
        self.analysis = _check(tr("Add slope, turn angle and bend radius"))
        self.window_length = _metres(10, 0.01, 1e5, 2)
        self.window_length.setToolTip(tr("Length on each side of a node for slope and bend radius (m)"))
        f.addRow(tr("Interval"), self.step)
        f.addRow("", self.vertices)
        f.addRow("", self.align)
        f.addRow(tr("Decimal places"), self.decimals)
        f.addRow("", self.attributes)
        f.addRow("", self.analysis)
        f.addRow(tr("Length each side"), self.window_length)
        return w

    def _kp_page(self, cut):
        w, f = _page()
        text = _notes(90, "0+500 - 1+200" if cut else "0+500, 1+200, KP 3+250.5")
        table = FileEdit(tr("Tables"), TABLE_FILTER)
        kp, last, route = FieldCombo(), FieldCombo(), FieldCombo(tr("(All routes)"))
        unit = QComboBox()
        unit.addItems(["m", "km"])
        f.addRow(tr("KP ranges") if cut else tr("KP list"), text)
        f.addRow(tr("Or a table"), table)
        f.addRow(tr("From KP field") if cut else tr("KP field"), kp)
        f.addRow(tr("To KP field") if cut else tr("DCC field"), last)
        f.addRow(tr("Route name field"), route)
        f.addRow(tr("Unit of plain KP numbers"), unit)
        hint = QLabel(tr("Commas separate items, so type 1200 or 1+200, not 1,200."), wordWrap=True)
        hint.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Maximum)
        f.addRow("", hint)

        def load(path):
            names = self._table_fields(path)
            kp.set_fields(names, ("kp", "kp_from", "from", "start"))
            last.set_fields(names, ("kp_to", "to", "end") if cut else ("dcc",))
            route.set_fields(names)
        table.changed.connect(load)
        setattr(self, "cut_page" if cut else "kp_page", (text, table, kp, last, route, unit))
        return w

    def _points_page(self):
        w, f = _page()
        self.points = FileEdit(tr("Point files"), VECTOR_FILTER)
        self.points_crs = QLineEdit(placeholderText="EPSG:3826")
        self.points_crs.setToolTip(tr("Only needed when the file has no coordinate system."))
        self.points_route = FieldCombo(tr("(Nearest route)"))
        self.max_distance = _metres(0)
        self.max_distance.setSpecialValueText(tr("No limit"))
        self.points.changed.connect(lambda p: self.points_route.set_fields(self._table_fields(p)))
        f.addRow(tr("Point file"), self.points)
        f.addRow(tr("Coordinate system"), self.points_crs)
        f.addRow(tr("Route name field"), self.points_route)
        f.addRow(tr("Largest distance"), self.max_distance)
        return w

    def _batch_page(self):
        w = QWidget()
        box = QVBoxLayout(w)
        box.addWidget(QLabel(tr("Uses the Route, Create KP nodes and Outputs settings for every file. A file that fails does not stop the others."), wordWrap=True))
        self.files = QListWidget()
        self.files.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        add, remove = QPushButton(tr("Add…")), QPushButton(tr("Remove"))
        add.clicked.connect(self._add_files)
        remove.clicked.connect(lambda: self._remove(self.files))
        box.addWidget(self.files, 1)
        box.addWidget(_row(add, remove))
        return w

    def _output_page(self):
        w, f = _page()
        self.out = FileEdit(tr("Output folder"), folder=True)
        self.gpkg, self.csv, self.shp = _check("GeoPackage", True), _check("CSV", True), _check("Shapefile")
        self.html, self.pdf, self.xlsx = _check("HTML", True), _check("PDF"), _check("Excel", True)
        self.title, self.author, self.notes = QLineEdit(), QLineEdit(), _notes()
        self.lang = QComboBox()
        for text, key in ((tr("Same as the program"), ""), ("中文", "zh"), ("English", "en")):
            self.lang.addItem(text, key)
        self.node_table = _check(tr("Print the node table in HTML and PDF reports"))
        f.addRow(tr("Output folder"), self.out)
        f.addRow(tr("Data files"), _row(self.gpkg, self.csv, self.shp))
        f.addRow(tr("Report"), _row(self.html, self.pdf, self.xlsx))
        f.addRow(tr("Report title"), self.title)
        f.addRow(tr("Prepared by"), self.author)
        f.addRow(tr("Notes"), self.notes)
        f.addRow(tr("Report language"), self.lang)
        f.addRow("", self.node_table)
        return w

    def _view(self):
        self.map = MapView()
        self.table = QTableWidget()
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setAlternatingRowColors(True)
        self.log = QPlainTextEdit(readOnly=True)
        self.summary = QLabel(wordWrap=True)
        self.summary.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        data = QWidget()
        box = QVBoxLayout(data)
        box.addWidget(self.summary)
        box.addWidget(self.table, 1)
        self.views = QTabWidget()
        self.views.addTab(self.map, tr("Map"))
        self.views.addTab(data, tr("Attributes"))
        self.views.addTab(self.log, tr("Log"))
        self.route = QComboBox()
        self.route.setMinimumContentsLength(14)
        self.follow = _check(tr("Follow nearest route"), True)
        self.btn_fit, self.btn_png, self.btn_csv = QPushButton(tr("Fit")), QPushButton("PNG"), QPushButton("CSV")
        self.btn_png.setToolTip(tr("Save the visible profile as an image"))
        self.btn_csv.setToolTip(tr("Save the visible profile values as CSV"))
        self.info = QLabel()
        self.info.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        bar = QHBoxLayout()
        for x in (self.route, self.follow, self.info):
            bar.addWidget(x)
        bar.addStretch(1)
        for x in (self.btn_fit, self.btn_png, self.btn_csv):
            bar.addWidget(x)
        self.profile = ProfileWidget()
        low = QWidget()
        box = QVBoxLayout(low)
        box.addLayout(bar)
        box.addWidget(self.profile, 1)
        split = QSplitter(Qt.Orientation.Vertical)
        split.addWidget(self.views)
        split.addWidget(low)
        split.setStretchFactor(0, 1)
        split.setSizes([520, 260])
        split.setChildrenCollapsible(False)
        return split

    def _menu(self):
        m = self.menuBar().addMenu(tr("Language"))
        group = QActionGroup(self)
        now = self.settings.value("language", "", type=str)
        for text, key in ((tr("System language"), ""), ("中文", "zh"), ("English", "en")):
            a = QAction(text, self, checkable=True, checked=key == now)
            a.triggered.connect(lambda _=False, k=key: self._set_language(k))
            group.addAction(a)
            m.addAction(a)
        h = self.menuBar().addMenu(tr("Help"))
        h.addAction(tr("How values are calculated"), self._methods)
        h.addAction(tr("About"), lambda: QMessageBox.about(self, tr("About"), f"Line Node Processor {__version__}<br>© 2025–2026 {__author__}<br>"
                                                           '<a href="https://github.com/skyflying/Create_Node_KP">github.com/skyflying/Create_Node_KP</a>'))

    def _methods(self):
        from ..engine import ALONG, BEYOND, DCC_NOTE
        keys = [ALONG, "3D length adds the elevation difference between consecutive nodes, so it depends on the interval. Where an elevation is missing, the 2D length is used.",
                "Elevation is the value of the raster cell under the node, in the vertical datum of the raster.",
                "Azimuth is the grid azimuth from the previous node to the current one (0° = grid north).", DCC_NOTE, BEYOND]
        QMessageBox.information(self, tr("How values are calculated"), "\n\n".join(tr(k) for k in keys))

    def _set_language(self, key):
        if self.worker:
            return
        self.settings.setValue("language", key)
        set_language(key)
        self._save()
        new = MainWindow(self.settings)
        new.setGeometry(self.geometry())
        QApplication.instance().window = new
        new.lines.set_path(self.lines.path())
        new.dem.set_path(self.dem.path())
        new.show()
        self.close()

    # ---- state -------------------------------------------------------
    def _remembered(self):
        """Start KP, direction, title and notes belong to one job, so they are not remembered."""
        return {"continuous": self.continuous, "restart": self.restart, "step": self.step, "vertices": self.vertices, "align": self.align, "decimals": self.decimals,
                "attributes": self.attributes, "analysis": self.analysis, "window": self.window_length, "out": self.out, "gpkg": self.gpkg, "csv": self.csv,
                "shp": self.shp, "html": self.html, "pdf": self.pdf, "xlsx": self.xlsx, "author": self.author, "report_language": self.lang, "node_table": self.node_table}

    def _restore(self):
        s = self.settings
        for key, w in self._remembered().items():
            if not s.contains(key):
                continue
            if isinstance(w, QCheckBox):
                w.setChecked(s.value(key, type=bool))
            elif isinstance(w, QDoubleSpinBox):
                w.setValue(s.value(key, type=float))
            elif isinstance(w, (QSpinBox,)):
                w.setValue(s.value(key, type=int))
            elif isinstance(w, QComboBox):
                w.setCurrentIndex(s.value(key, type=int))
            elif isinstance(w, FileEdit):
                w.set_path(s.value(key, type=str))
            else:
                w.setText(s.value(key, type=str))
        FileEdit.last_dir = s.value("last_dir", "", type=str)

    def _save(self):
        s = self.settings
        for key, w in self._remembered().items():
            s.setValue(key, w.isChecked() if isinstance(w, QCheckBox) else w.value() if hasattr(w, "value") else w.currentIndex() if isinstance(w, QComboBox)
                       else w.path() if isinstance(w, FileEdit) else w.text())
        s.setValue("last_dir", FileEdit.last_dir)

    def _connect(self):
        self.lines.changed.connect(self._open)
        self.layer.currentIndexChanged.connect(lambda *_: self._load())
        self.crs.editingFinished.connect(self._load)
        for w in (self.group, self.order):
            w.currentIndexChanged.connect(self._later)
        for w in (self.continuous, self.restart, self.reverse):
            w.toggled.connect(self._later)
        self.kp_start.valueChanged.connect(self._later)
        self.step.valueChanged.connect(lambda *_: self._sync())
        for w in (self.vertices, self.analysis, self.html, self.pdf, self.xlsx):
            w.toggled.connect(lambda *_: self._sync())
        self.tool.currentIndexChanged.connect(lambda *_: self._sync())
        self.dem.changed.connect(self._raster_changed)
        self.band.valueChanged.connect(self._raster_changed)
        self.route.currentIndexChanged.connect(self._route_changed)
        self.btn_fit.clicked.connect(self._fit)
        self.btn_png.clicked.connect(self._ask_png)
        self.btn_csv.clicked.connect(self._ask_csv)
        self.map.hovered.connect(self._map_hover)
        self.map.clicked.connect(self._map_click)
        self.profile.kpHovered.connect(self._profile_hover)

    def _sync(self):
        tool, grouped = self.tool.currentData(), bool(self.group.field())
        joined = grouped and self.continuous.isChecked()
        self.continuous.setEnabled(grouped)
        self.order.setEnabled(joined)
        self.restart.setEnabled(not joined)
        self.vertices.setEnabled(self.step.value() > 0)
        self.align.setEnabled(self.step.value() > 0)
        self.window_length.setEnabled(self.analysis.isChecked())
        self.band.setEnabled(bool(self.dem.path()))
        self.earlier.setEnabled(bool(self.dem.path()))
        self.node_table.setEnabled((self.html.isChecked() or self.pdf.isChecked()) and tool in ("nodes", "batch"))
        self.route_form.setRowVisible(self.layer, self.layer.count() > 1)
        self.route_form.setRowVisible(self.crs, bool(self.crs.text()) or (self.data is not None and self.data.crs is None))
        if self.worker or not self.routes:
            return
        routes = [r for _, _, r in self.routes]
        km, step = sum(r.length for r in routes) / 1000, self.step.value()
        if tool == "nodes":
            n = sum(r.estimate_nodes(step, self.vertices.isChecked()) for r in routes)
            self.status.setText(tr("{lines:,} routes, {km:,.3f} km, about {nodes:,} nodes", lines=len(routes), km=km, nodes=n))
        else:
            self.status.setText(tr("{lines:,} routes, {km:,.3f} km", lines=len(routes), km=km))

    # ---- data --------------------------------------------------------
    def _table_fields(self, path):
        if not path:
            return []
        try:
            return read_table(path).field_names
        except DataError as e:
            self.status.setText(str(e))
            return []

    def _open(self, path):
        self.layer.blockSignals(True)
        self.layer.clear()
        self.crs.clear()
        if path:
            try:
                self.layer.addItems(layer_names(path))
            except DataError:
                pass  # _load reports the reason
        self.layer.blockSignals(False)
        self._load()

    def _load(self):
        path, self.data = self.lines.path(), None
        problem = ""
        if path:
            QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
            try:
                self.data = read_layer(path, self.layer.currentText() or None, parse_crs(self.crs.text()))
            except DataError as e:
                problem = str(e)
            finally:
                QApplication.restoreOverrideCursor()
        names = self.data.field_names if self.data else []
        self.group.set_fields(names)
        self.order.set_fields(names)
        self._show_table()
        self._rebuild(problem)

    def _show_table(self):
        t, d = self.table, self.data
        t.clear()
        if not d:
            t.setRowCount(0)
            t.setColumnCount(0)
            self.summary.setText("")
            return
        rows = d.features[:200]
        t.setColumnCount(len(d.fields))
        t.setRowCount(len(rows))
        t.setHorizontalHeaderLabels(d.field_names)
        t.setVerticalHeaderLabels([str(f.fid) for f in rows])
        for r, f in enumerate(rows):
            for c, v in enumerate(f.values):
                t.setItem(r, c, QTableWidgetItem("" if v is None else str(plain(v))))
        t.resizeColumnsToContents()
        kinds = ", ".join(f"{k}: {n:,}" for k, n in d.geometry_kinds().items())
        more = "  " + tr("(first {n} shown)", n=len(rows)) if len(d.features) > len(rows) else ""
        self.summary.setText(f"{tr('Coordinate system')}: {crs_label(d.crs) if d.crs else tr('None')}\n{tr('Features')}: {len(d.features):,}{more}\n{tr('Geometry')}: {kinds}")

    def _later(self, *_):
        self._rebuild_later.start()

    def route_settings(self):
        g = self.group.field()
        joined = bool(g) and self.continuous.isChecked()
        return RouteSettings(self.lines.path(), self.layer.currentText() if self.layer.count() > 1 else "", self.crs.text().strip(), g, joined,
                             self.order.field() if joined else "", self.restart.isChecked() and not joined, self.kp_start.value(), self.reverse.isChecked())

    def _rebuild(self, problem=""):
        self._rebuild_later.stop()
        self.routes, self.cache = [], {}
        if self.data and not problem:
            try:
                self.routes, _ = load_routes(self.data, self.route_settings())
            except (JobError, DataError) as e:
                problem = str(e)
        keep, old = self.route.currentText(), self.map.bounds
        self.route.blockSignals(True)
        self.route.clear()
        self.route.addItems([r[1] for r in self.routes])
        self.route.setCurrentIndex(max(0, self.route.findText(keep)) if self.routes else -1)
        self.route.blockSignals(False)
        shapes = [r[2] for r in self.routes]
        self.map.set_routes(shapes, problem or empty_message())
        if old is not None and self.map.bounds is not None:
            self._fit()
        self.map.set_current(self.route.currentIndex())
        self.status.setText(problem)
        self.info.setText("")
        self._sync()
        self._sample()

    def _raster_changed(self, *_):
        self.cache = {}
        self._sync()
        self._sample()

    def _add_earlier(self):
        self._add(self.earlier, tr("Earlier rasters"), RASTER_FILTER)
        self._raster_changed()

    def _add_files(self):
        self._add(self.files, tr("Line files"), VECTOR_FILTER)

    def _add(self, box, title, pattern):
        paths, _ = QFileDialog.getOpenFileNames(self, title, FileEdit.last_dir, f"{title} ({pattern});;{tr('All files')} (*)")
        if paths:
            FileEdit.last_dir = os.path.dirname(paths[0])
        self.add_paths(box, paths)

    @staticmethod
    def add_paths(box, paths):
        have = {box.item(i).text() for i in range(box.count())}
        box.addItems([p for p in paths if p not in have])

    def _remove(self, box):
        for item in box.selectedItems():
            box.takeItem(box.row(item))
        if box is self.earlier:
            self._raster_changed()

    @staticmethod
    def _paths(box):
        return [box.item(i).text() for i in range(box.count())]

    # ---- map and profile ---------------------------------------------
    def _fit(self):
        self.map.fit()
        self.profile.reset_view()

    def _route_changed(self, i):
        self.map.set_current(i)
        self._sample()

    def current(self):
        i = self.route.currentIndex()
        return self.routes[i] if 0 <= i < len(self.routes) else None

    def _sample(self):
        """Sample the rasters along the current route, at most MAX_SAMPLES nodes."""
        self._sampler.stop()
        self.samples, self.names, series, message = [], [], [], ""
        cur, dem = self.current(), self.dem.path()
        if cur and not dem:
            message = tr("Choose an elevation raster to see the profile.")
        elif cur:
            key = self.route.currentIndex()
            if key not in self.cache:
                try:
                    self.cache[key] = self._read_profile(cur[2], [(dem, self.band.value())] + [(p, 1) for p in self._paths(self.earlier)[:3]])
                except DataError as e:
                    self.cache[key] = ([], [], [], str(e))
            self.samples, self.names, series, message = self.cache[key]
        self.profile.set_data(series, message or tr("The raster has no values along this route."))
        for b in (self.btn_png, self.btn_csv):
            b.setEnabled(self.profile.view is not None)

    def _read_profile(self, route, sources):
        step = max(1.0, route.length / MAX_SAMPLES) if route.length > 100 else route.length / 100
        nodes = route.nodes(step, False)
        names, columns = [], []
        for path, band in sources:
            r = Raster(path, band, self.data.crs)
            try:
                columns.append(r.values([(n.x, n.y) for n in nodes]))
                names.append(r.name)
            finally:
                r.close()
        for i, n in enumerate(nodes):
            n.compare = [c[i] for c in columns]
        series = [(name, profile_runs(route, nodes, lambda n, k=k: n.compare[k])) for k, name in enumerate(names)]
        return nodes, names, series, ""

    def find(self, x, y):
        among = range(len(self.routes)) if self.follow.isChecked() else [self.route.currentIndex()]
        hits = [(abs(loc.offset), k, loc) for k, loc in ((k, self.routes[k][2].locate(x, y)) for k in among)]
        return min(hits, key=lambda t: t[:2])[1:] if hits else None

    def describe(self, k, loc):
        side = f" ({tr('right') if loc.offset > 0 else tr('left')})" if abs(loc.offset) >= 0.005 else ""
        return f"{self.routes[k][1]}  {format_kp(loc.kp)}  DCC {round(loc.offset, 2) + 0.0:+.2f} m{side}" + ("  " + tr("past route end") if loc.beyond_end else "")

    def _map_hover(self, at):
        hit = self.find(*at) if at and self.routes else None
        if not hit:
            self.map.set_marker(None)
            self.profile.set_cursor(None)
            QToolTip.hideText()
            return
        k, loc = hit
        if k != self.route.currentIndex():
            self.route.blockSignals(True)
            self.route.setCurrentIndex(k)
            self.route.blockSignals(False)
            self.map.set_current(k)
            if k in self.cache or not self.dem.path():
                self._sample()
            else:
                self.profile.set_data([], "")
                self._sampler.start()  # keeps the map fluid while the pointer crosses routes
        self.map.set_marker((loc.x, loc.y), at)
        self.profile.set_cursor(loc.kp)
        text = self.describe(k, loc)
        self.info.setText(text)
        sx, sy = self.map.to_screen(*at)
        QToolTip.showText(self.map.mapToGlobal(self.map.rect().topLeft()) + self.map.rect().topLeft().__class__(int(sx) + 14, int(sy) + 14), text, self.map)

    def _map_click(self, at):
        hit = self.find(*at) if self.routes else None
        if hit:
            text = f"{self.describe(*hit)}  E {at[0]:.3f}  N {at[1]:.3f}"
            QGuiApplication.clipboard().setText(text)
            self.info.setText(tr("Copied: {text}", text=text))

    def _profile_hover(self, kp):
        cur = self.current()
        pos = cur[2].point_at(kp - cur[2].kp_start) if cur and kp is not None else None
        self.map.set_marker(pos[:2] if pos else None)
        if pos:
            self.info.setText(f"{cur[1]}  {format_kp(kp)}  E {pos[0]:.3f}  N {pos[1]:.3f}")

    def save_png(self, path):
        self.profile.set_cursor(None)
        img = QImage(self.profile.size() * 2, QImage.Format.Format_RGB32)
        img.setDevicePixelRatio(2)
        self.profile.render(img)
        if not img.save(path):
            raise OSError(tr("cannot write the image"))

    def save_csv(self, path):
        a, b = self.profile.view
        with open(path, "w", newline="", encoding="utf-8-sig") as f:
            w = csv.writer(f)
            w.writerow(["Route", "KP_Text", "KP", "Easting", "Northing"] + self.names)
            for n in self.samples:
                if a <= n.kp <= b:
                    w.writerow([self.current()[1], format_kp(n.kp), round(n.kp, 3), round(n.x, 3), round(n.y, 3)] + ["" if v is None else round(v, 3) for v in n.compare])

    def _ask(self, kind, save):
        from ..core.naming import safe_filename
        start = os.path.join(FileEdit.last_dir, f"{safe_filename(self.current()[1])}_profile.{kind}")
        path, _ = QFileDialog.getSaveFileName(self, tr("Save as"), start, f"{kind.upper()} (*.{kind})")
        if not path:
            return
        path = path if path.lower().endswith("." + kind) else f"{path}.{kind}"
        try:
            save(path)
            self.status.setText(tr("Written: {path}", path=path))
        except OSError as e:
            QMessageBox.critical(self, self.windowTitle(), tr("Could not write {path}: {error}", path=path, error=e))

    def _ask_png(self):
        self._ask("png", self.save_png)

    def _ask_csv(self):
        self._ask("csv", self.save_csv)

    # ---- run ---------------------------------------------------------
    def job(self):
        """(function for the worker) from the current settings."""
        tool = self.tool.currentData()
        report = ReportSettings(self.html.isChecked(), self.pdf.isChecked(), self.xlsx.isChecked(), self.title.text().strip(), self.author.text().strip(),
                                self.notes.toPlainText().strip(), self.lang.currentData())
        files = {"csv": self.csv.isChecked(), "shp": self.shp.isChecked(), "gpkg": self.gpkg.isChecked(), "out": self.out.path()}
        routes = self.route_settings()
        if tool in ("nodes", "batch"):
            dem = self.dem.path()
            s = NodeSettings(routes, report, self.step.value(), self.vertices.isChecked(), self.align.isChecked(), self.decimals.value(), dem, self.band.value(),
                             self._paths(self.earlier) if dem else [], self.analysis.isChecked(), self.window_length.value(), self.attributes.isChecked(),
                             node_table=self.node_table.isChecked(), **files)
            if tool == "nodes":
                return lambda fb: run_nodes(s, fb)
            paths = self._paths(self.files)
            if not paths:
                raise JobError(tr("Add at least one file."))
            return lambda fb: run_batch(paths, s, fb)
        s = LookupSettings(tool, routes, report, **files)
        if tool == "points2kp":
            s.points, s.points_crs, s.route_field, s.max_distance = self.points.path(), self.points_crs.text().strip(), self.points_route.field(), self.max_distance.value()
        else:
            text, table, kp, last, route, unit = self.cut_page if tool == "cut" else self.kp_page
            s.text, s.table, s.kp_field, s.route_field, s.km = text.toPlainText(), table.path(), kp.field(), route.field(), unit.currentIndex() == 1
            setattr(s, "to_field" if tool == "cut" else "dcc_field", last.field())
        return lambda fb: run_lookup(s, fb)

    def _run_or_cancel(self):
        if self.worker:
            self.worker.cancel()
            self.btn_run.setEnabled(False)
            return
        try:
            if self.tool.currentData() != "batch" and not self.lines.path():
                raise JobError(tr("Select a line layer."))
            if not self.out.path():
                self.tabs.setCurrentIndex(2)
                raise JobError(tr("Select an output folder."))
            fn = self.job()
        except JobError as e:
            QMessageBox.warning(self, self.windowTitle(), str(e))
            return
        self._save()
        self.log.clear()
        self.btn_open.setVisible(False)
        self.btn_run.setText(tr("Cancel"))
        self.tabs.setEnabled(False)
        self.menuBar().setEnabled(False)
        self.progress.setValue(0)
        self.progress.setVisible(True)
        self.status.setText(tr("Running…"))
        w = self.worker = Worker(fn, self)
        w.message.connect(lambda text, warn: self.log.appendPlainText(("⚠ " if warn else "") + text))
        w.percent.connect(self.progress.setValue)
        w.succeeded.connect(self._succeeded)
        w.failed.connect(self._failed)
        w.stopped.connect(lambda: self._ended(tr("Cancelled")))
        w.start()

    def _ended(self, text):
        self.worker.wait()
        self.worker.deleteLater()
        self.worker = None
        self.btn_run.setText(tr("Run"))
        self.btn_run.setEnabled(True)
        self.tabs.setEnabled(True)
        self.menuBar().setEnabled(True)
        self.progress.setVisible(False)
        self.status.setText(text)

    def _failed(self, text, details):
        self.log.appendPlainText("✖ " + text + ("\n" + details if details else ""))
        self._ended(text)
        self.views.setCurrentWidget(self.log)

    def _succeeded(self, result):
        if isinstance(result, list):
            bad = sum(1 for _, r, _ in result if r is None)
            self.folder = self.out.path()
            text = tr("Finished. {ok} of {total} files.", ok=len(result) - bad, total=len(result))
            for path, r, error in result:
                self.log.appendPlainText(("✖ " if error else "✔ ") + f"{os.path.basename(path)}: {error or r.folder}")
            warned = bad or any(r and r.warnings for _, r, _ in result)
            if warned:
                text += "\n" + tr("Some files failed or have warnings. See the Log tab.")
        else:
            self.folder = result.folder
            text = tr("Finished. {n:,} results in {folder}", n=result.count, folder=os.path.basename(result.folder))
            if result.warnings:
                text += "\n" + tr("Finished with {n} warning(s). See the Log tab.", n=len(result.warnings))
            self.map.set_results(result.geometry, result.labels)
        self._ended(text)
        self.btn_open.setVisible(True)

    # ---- window ------------------------------------------------------
    def dragEnterEvent(self, e):
        if e.mimeData().hasUrls() and not self.worker:
            e.acceptProposedAction()

    def dropEvent(self, e):
        """Rasters become the elevation raster; line files open, or join the list on the batch page."""
        files = [u.toLocalFile() for u in e.mimeData().urls() if u.isLocalFile()]
        ends = tuple(x.lstrip("*") for x in RASTER_FILTER.split())
        rasters = [f for f in files if f.lower().endswith(ends)]
        vectors = [f for f in files if f.lower().endswith(tuple(x.lstrip("*") for x in VECTOR_FILTER.split()))]
        if rasters:
            self.dem.set_path(rasters[0])
        if vectors and self.tool.currentData() == "batch":
            self.add_paths(self.files, vectors)
        elif vectors:
            self.lines.set_path(vectors[0])

    def closeEvent(self, e):
        if self.worker:
            self.worker.cancel()
            self.worker.wait(10000)
        self._save()
        super().closeEvent(e)


def run():
    if sys.platform == "win32":  # own taskbar icon instead of Python's
        import ctypes
        ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID("skyflying.LineNodeProcessor")
    app = QApplication.instance() or QApplication(sys.argv)
    app.setStyle("Fusion")
    settings = QSettings("LineNodeProcessor", "Line Node Processor")
    lang = set_language(settings.value("language", "", type=str)).lang
    translator = QTranslator(app)
    if lang == "zh_TW" and translator.load("qtbase_zh_TW", QLibraryInfo.path(QLibraryInfo.LibraryPath.TranslationsPath)):
        app.installTranslator(translator)
    app.window = MainWindow(settings)
    app.window.show()
    return app.exec()
