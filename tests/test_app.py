"""Tests for files, calculations, command line and window: python -m unittest discover -s tests"""
import ast
import csv
import datetime
import glob
import os
import shutil
import string
import subprocess
import sys
import tempfile
import time
import unittest
import zipfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np  # noqa: E402
import rasterio  # noqa: E402
import shapely  # noqa: E402
from pyproj import CRS  # noqa: E402
from rasterio.transform import from_origin  # noqa: E402

from line_node_processor import engine, i18n  # noqa: E402
from line_node_processor.data import DataError, Field, read_layer, read_table, write_vector  # noqa: E402
from line_node_processor.engine import JobError, LookupSettings, NodeSettings, ReportSettings, RouteSettings, run_batch, run_lookup, run_nodes  # noqa: E402
from line_node_processor.raster import Raster  # noqa: E402

try:  # one application object for all tests; the PDF writer would otherwise make a smaller one
    from PySide6.QtWidgets import QApplication
    APP = QApplication.instance() or QApplication([])
except ImportError:
    APP = None

i18n.set_language("en")
X0, Y0 = 160000, 2620000
TWD97 = CRS.from_epsg(3826)
FIELDS = [Field("name", "str"), Field("seq", "int"), Field("KP", "str"), Field("d", "date"), Field("t", "datetime"), Field("ok", "bool")]


def line(*pts):
    return shapely.LineString([(X0 + x, Y0 + y) for x, y in pts])


class Base(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.mkdtemp(prefix="測試 ")
        self.addCleanup(shutil.rmtree, self.dir, ignore_errors=True)
        self.out = os.path.join(self.dir, "out")

    def lines(self, rows, name="路由.gpkg", crs=TWD97, kind="Unknown"):
        path = os.path.join(self.dir, name)
        full = [[n, s, "old", datetime.date(2024, 1, 2), None, True] for n, s, _ in rows]
        write_vector(path, "lines", FIELDS, full, [g for _, _, g in rows], kind, crs)
        return path

    def dem(self, name="dem.tif", nodata=-9999.0, hole=False, crs="EPSG:3826", scale=None, dtype="float32"):
        """Falls 0.1 m per metre of X from -20 at X0."""
        path = os.path.join(self.dir, name)
        a = np.tile(-20 - 0.1 * (np.arange(300) * 5 + 2.5 - 100), (100, 1))
        if scale:
            a = np.round(a / scale)
        if hole:
            a[:, 60:80] = nodata
        with rasterio.open(path, "w", driver="GTiff", width=300, height=100, count=1, dtype=dtype, crs=crs, transform=from_origin(X0 - 100, Y0 + 250, 5, 5), nodata=nodata) as ds:
            ds.write(a.astype(dtype), 1)
            if scale:
                ds.scales = (scale,)
        return path

    def nodes(self, path, report=None, **kw):
        rs = {k: kw.pop(k) for k in list(kw) if k in RouteSettings.__dataclass_fields__}
        return run_nodes(NodeSettings(RouteSettings(path, **rs), report or ReportSettings(), out=self.out, **kw))

    def rows(self, result, part=""):
        path = [f for f in result.files if f.endswith(".csv") and part in os.path.basename(f)][0]
        with open(path, encoding="utf-8-sig", newline="") as f:
            return list(csv.DictReader(f))


class TestNodes(Base):
    def test_values(self):
        r = self.nodes(self.lines([("東線", 1, line((0, 0), (1000, 0)))]), group="name", dem=self.dem())
        rows = self.rows(r)
        self.assertEqual(len(rows), 101)
        self.assertEqual((rows[0]["KP"], rows[-1]["KP"], rows[-1]["KP_Text"]), ("0.0", "1000.0", "KP 1+000.0"))
        self.assertAlmostEqual(float(rows[-1]["Total_3D_Length"]), 1000 * 1.01 ** 0.5, 1)
        self.assertTrue(120 < float(rows[0]["Longitude"]) < 121 and 23 < float(rows[0]["Latitude"]) < 24)
        self.assertEqual((rows[0]["attr_KP"], rows[0]["d"], rows[0]["t"], rows[0]["Distance"]), ("old", "2024-01-02", "", ""))

    def test_nodata_is_not_an_elevation(self):
        for nodata in (-9999.0, 3.4028234663852886e38, float("nan")):
            r = self.nodes(self.lines([("A", 1, line((0, 0), (1000, 0)))]), dem=self.dem(nodata=nodata, hole=True))
            z = [float(x["Elevation"]) for x in self.rows(r) if x["Elevation"]]
            self.assertTrue(all(-121 < v < -19 for v in z), nodata)
            self.assertEqual(len(r.warnings), 1)
            self.assertLess(float(self.rows(r)[-1]["Total_3D_Length"]), 1006)

    def test_scale_and_other_crs(self):
        r = self.nodes(self.lines([("A", 1, line((0, 0), (900, 0)))]), dem=self.dem("s.tif", -32768, scale=0.01, dtype="int16"))
        self.assertAlmostEqual(float(self.rows(r)[0]["Elevation"]), -20.2, 0)
        path = self.lines([("A", 1, shapely.LineString([(120.12, 23.68), (120.13, 23.68)]))], "wgs.gpkg", CRS.from_epsg(4326))
        with self.assertRaises(JobError):
            self.nodes(path)

    def test_groups_never_disappear_or_merge(self):
        rows = [("A/B", 1, line((0, 0), (50, 0))), ("A_B", 1, line((0, 9), (50, 9))), (None, 1, line((0, 20), (50, 20))), ("東線", 1, line((0, 30), (50, 30))), ("西線", 1, line((0, 40), (50, 40)))]
        r = self.nodes(self.lines(rows), group="name", shp=True)
        names = sorted(os.path.basename(f) for f in r.files if f.endswith(".csv"))
        self.assertEqual(names, sorted(["A_B_10_node.csv", "A_B_10_node_2.csv", "NULL_10_node.csv", "東線_10_node.csv", "西線_10_node.csv"]))
        self.assertEqual(r.count, 30)
        shp = read_layer([f for f in r.files if f.endswith("西線_10_node.shp")][0])
        self.assertEqual((len(shp.features), shp.features[0].values[shp.column("name")]), (6, "西線"))
        self.assertEqual({f.name: f.kind for f in shp.fields}["Distance"], "float")
        gpkg = read_layer([f for f in r.files if f.endswith(".gpkg")][0])
        self.assertEqual(len(gpkg.features), 30)
        self.assertEqual({f.name: f.kind for f in gpkg.fields}["d"], "date")

    def test_continuous_order_restart(self):
        p = self.lines([("A", 10, line((100, 0), (150, 0))), ("A", 2, line((0, 0), (100, 0)))])
        r = self.nodes(p, group="name", continuous=True, order="seq", step=25, vertices=False, kp_start=1000)
        self.assertEqual([float(x["KP"]) for x in self.rows(r)], [1000, 1025, 1050, 1075, 1100, 1125, 1150])
        self.assertEqual(r.warnings, [])
        self.assertEqual(len(self.nodes(p, group="name", continuous=True).warnings), 1)
        with self.assertRaises(JobError):
            self.nodes(p, group="name", continuous=True, restart_parts=True)
        m = self.lines([("M", 1, shapely.MultiLineString([line((0, 0), (100, 0)), line((200, 0), (280, 0))]))], "m.gpkg")
        self.assertEqual(float(self.rows(self.nodes(m, step=50))[-1]["KP"]), 180)
        rows = self.rows(self.nodes(m, step=50, restart_parts=True))
        self.assertEqual([(x["Part_No"], float(x["KP"])) for x in rows], [("1", 0), ("1", 50), ("1", 100), ("2", 0), ("2", 50), ("2", 80)])

    def test_missing_crs_is_asked_for(self):
        path = os.path.join(self.dir, "x.shp")
        shutil.copy(self.lines([("A", 1, line((0, 0), (50, 0)))], "y.shp", kind="LineString"), path)
        for e in (".shx", ".dbf"):
            shutil.copy(os.path.join(self.dir, "y" + e), os.path.join(self.dir, "x" + e))
        with self.assertRaisesRegex(JobError, "no coordinate system"):
            self.nodes(path)
        self.assertEqual(self.nodes(path, crs="3826").count, 6)
        with self.assertRaises(JobError):
            self.nodes(path, crs="nonsense")

    def test_failed_run_leaves_no_folder(self):
        with self.assertRaises(JobError):
            self.nodes(self.lines([("A", 1, line((0, 0), (50, 0)))]), dem=os.path.join(self.dir, "none.tif"))
        self.assertFalse(os.path.exists(self.out) and os.listdir(self.out))

    def test_analysis_comparison_and_reports(self):
        p = self.lines([("東線", 1, line((0, 0), (300, 40), (1000, 0))), ("<b>&\"", 1, line((0, 60), (900, 100)))])
        rep = ReportSettings(True, True, True, "測試 <x>", "Hsu", "一\n二", "zh")
        r = self.nodes(p, rep, group="name", dem=self.dem(), earlier=[self.dem("2024.tif", hole=True)], analysis=True, window=50, node_table=True)
        rows = self.rows(r, "東線")
        self.assertAlmostEqual(float(rows[20]["Slope_Deg"]), -5.7, 0)
        self.assertAlmostEqual(float(next(x for x in rows if x["Node_Type"] == "vertex")["Turn_Deg"]), 10.86, 1)
        self.assertEqual(float(rows[3]["dZ_2024"]), 0)
        self.assertEqual(len(r.warnings), 2)
        by = {os.path.splitext(f)[1]: f for f in r.files}
        with open(by[".html"], encoding="utf-8") as f:
            text = f.read()
        self.assertIn("測試 &lt;x&gt;", text)
        self.assertNotIn("<b>&\"", text)
        with open(by[".pdf"], "rb") as f:
            self.assertEqual(f.read(4), b"%PDF")
        with zipfile.ZipFile(by[".xlsx"]) as z:
            self.assertEqual(len([n for n in z.namelist() if "/charts/" in n]), 2)
        if os.environ.get("KEEP"):
            for e in (".html", ".pdf", ".xlsx"):
                shutil.copy(by[e], os.path.join(os.environ["KEEP"], "report" + e))

    def test_batch_continues_after_an_error(self):
        good = self.lines([("A", 1, line((0, 0), (50, 0)))])
        done = run_batch([good, "missing.shp", good], NodeSettings(out=self.out))
        self.assertEqual([bool(e) for _, _, e in done], [False, True, False])
        self.assertNotEqual(done[0][1].folder, done[2][1].folder)

    def test_large_raster_is_read_in_parts(self):
        path = os.path.join(self.dir, "big.tif")
        with rasterio.open(path, "w", driver="GTiff", width=20000, height=20000, count=1, dtype="float32", crs="EPSG:3826", transform=from_origin(X0 - 100, Y0 + 5000, 0.5, 0.5),
                           tiled=True, sparse_ok=True, nodata=0) as ds:
            ds.write(np.full((1, 512, 4096), -7, "float32"), window=((9728, 10240), (0, 4096)))
        t = time.time()
        r = Raster(path, 1, TWD97)
        z = r.values([(X0 + i * 0.1, Y0 + 100) for i in range(10000)])
        r.close()
        self.assertEqual(set(z), {-7.0})
        self.assertLess(time.time() - t, 5)


class TestLookup(Base):
    def setUp(self):
        super().setUp()
        self.path = self.lines([("東線", 1, line((0, 0), (1000, 0))), ("西線", 1, line((0, 500), (600, 500)))])

    def run_tool(self, tool, **kw):
        r = run_lookup(LookupSettings(tool, RouteSettings(self.path, group="name"), ReportSettings(True, True, True), out=self.out, **kw))
        self.assertEqual(len(r.files), 5)
        return r, self.rows(r)

    def table(self, text, name="t.csv", encoding="cp950"):
        path = os.path.join(self.dir, name)
        with open(path, "w", encoding=encoding) as f:
            f.write(text)
        return path

    def test_kp_to_points_and_back(self):
        t = self.table("kp;名稱;d\nKP 0+100;東線;5\n0+700;西線;0\nx;東線;0\n50;北線;0\n0+600.0;西線;\n")
        r, rows = self.run_tool("kp2points", text="0+250", table=t, kp_field="kp", route_field="名稱", dcc_field="d")
        self.assertEqual([(x["Route"], float(x["KP"])) for x in rows], [("東線", 250), ("西線", 250), ("東線", 100), ("西線", 600)])
        self.assertEqual(float(rows[2]["Northing"]), Y0 - 5)
        self.assertEqual(len(r.warnings), 3)
        points = [f for f in r.files if f.endswith(".gpkg")][0]
        _, back = self.run_tool("points2kp", points=points)
        self.assertEqual([(x["Route"], float(x["KP"]), float(x["DCC"])) for x in back], [("東線", 250, 0), ("西線", 250, 0), ("東線", 100, 5), ("西線", 600, 0)])

    def test_cut(self):
        t = self.table("a,b,note\n0.1,0.6,淺埋\n0.9,1.5,拋石\n2,3,x\n", encoding="utf-8")
        r, rows = self.run_tool("cut", table=t, kp_field="a", to_field="b", km=True)
        self.assertEqual([(x["Route"], float(x["Length"]), x["Clipped"]) for x in rows], [("東線", 500, "False"), ("西線", 500, "False"), ("東線", 100, "True")])
        g = read_layer([f for f in r.files if f.endswith(".gpkg")][0])
        self.assertAlmostEqual(g.features[0].geometry.length, 500)

    def test_excel_table_and_errors(self):
        try:
            import openpyxl
        except ImportError:
            self.skipTest("openpyxl is not installed")
        wb = openpyxl.Workbook()
        for row in (["kp", "名稱"], ["0+100", "東線"], ["200", "西線"]):
            wb.active.append(row)
        path = os.path.join(self.dir, "t.xlsx")
        wb.save(path)
        self.assertEqual(read_table(path).field_names, ["kp", "名稱"])
        self.assertEqual(len(self.run_tool("kp2points", table=path, kp_field="kp", route_field="名稱")[1]), 2)
        for bad in ({"table": path}, {"text": "abc"}, {"table": path, "kp_field": "zz"}):
            with self.assertRaises(JobError):
                self.run_tool("kp2points", **bad)
        with self.assertRaises(DataError):
            read_table(os.path.join(self.dir, "none.csv"))


class TestCommandLine(Base):
    def test_commands(self):
        p = self.lines([("東線", 1, line((0, 0), (100, 0)))])
        env = dict(os.environ, PYTHONIOENCODING="utf-8")
        cmd = [sys.executable, "-m", "line_node_processor", "--language", "en"]
        r = subprocess.run(cmd + ["nodes", p, "-o", self.out, "--report", "pdf"], cwd=ROOT, env=env, capture_output=True, encoding="utf-8")
        self.assertEqual(r.returncode, 0, r.stderr)
        self.assertIn("11 nodes", r.stdout)
        r = subprocess.run(cmd + ["cut", p, "-o", self.out, "--kp", "5+000 - 6+000"], cwd=ROOT, env=env, capture_output=True, encoding="utf-8")
        self.assertEqual(r.returncode, 1)
        self.assertIn("ERROR", r.stderr)


class TestWindow(Base):
    def setUp(self):
        super().setUp()
        from PySide6.QtCore import QSettings
        from PySide6.QtWidgets import QApplication
        from line_node_processor.gui.app import MainWindow
        self.app = QApplication.instance() or QApplication([])
        self.win = MainWindow(QSettings(os.path.join(self.dir, "s.ini"), QSettings.Format.IniFormat))
        self.win.show()
        self.addCleanup(self.win.close)

    def wait(self):
        end = time.time() + 60
        while self.win.worker and time.time() < end:
            self.app.processEvents()
            time.sleep(0.01)
        self.assertIsNone(self.win.worker)
        self.app.processEvents()

    def shot(self, name):
        if os.environ.get("KEEP"):
            self.app.processEvents()
            self.win.grab().save(os.path.join(os.environ["KEEP"], name + ".png"))

    def test_every_tool(self):
        w = self.win
        pts = os.path.join(self.dir, "p.gpkg")
        write_vector(pts, "p", [Field("id", "int")], [[1], [2]], [shapely.Point(X0 + 200, Y0 + 60), shapely.Point(X0 + 500, Y0 + 180)], "Point", TWD97)
        self.shot("empty")
        w.lines.set_path(self.lines([("東線", 1, line((0, 0), (300, 60), (700, -40), (1200, 30))), ("西線", 1, line((0, 200), (400, 160), (1000, 220)))]))
        self.assertEqual(len(w.routes), 2)
        self.assertIn("2 routes", w.status.text())
        w.group.set_field("name")
        w._rebuild()
        w.dem.set_path(self.dem())
        w.add_paths(w.earlier, [self.dem("2024.tif", hole=True)])
        w._raster_changed()
        self.assertEqual(len(w.profile.series), 2)
        w.out.set_path(self.out)
        w._map_hover((X0 + 300, Y0 + 185))
        self.assertIn("西線  KP 0+3", w.info.text())
        w._sample()
        w._map_click((X0 + 300, Y0 + 50))
        self.assertIn("東線  KP 0+30", self.app.clipboard().text())
        w._map_hover((X0 + 420, Y0 + 60))
        w._sample()
        self.shot("route")
        w._profile_hover(200.0)
        w.save_png(os.path.join(self.dir, "p.png"))
        w.save_csv(os.path.join(self.dir, "p.csv"))
        w.analysis.setChecked(True)
        w.pdf.setChecked(True)
        w.tabs.setCurrentIndex(1)
        w._run_or_cancel()
        self.wait()
        self.assertIn("Finished", w.status.text(), w.log.toPlainText())
        self.assertGreater(len(w.map.points), 200)
        self.shot("nodes")
        w.kp_page[0].setPlainText("0+100, 0+900")
        w.cut_page[0].setPlainText("0+100 - 0+900")
        w.points.set_path(pts)
        w.add_paths(w.files, [w.lines.path(), "missing.shp"])
        for i, text in ((1, "Finished. 4"), (2, "Finished. 2"), (3, "Finished. 2"), (4, "1 of 2 files")):
            w.tool.setCurrentIndex(i)
            w._run_or_cancel()
            self.wait()
            self.assertIn(text, w.status.text(), w.log.toPlainText())
            self.shot(f"tool{i}")
        w.tool.setCurrentIndex(3)
        w._run_or_cancel()
        self.wait()
        self.assertEqual(len(w.map.sections), 2)
        self.shot("cut")
        w.tabs.setCurrentIndex(2)
        self.shot("output")

    def test_cancel_and_bad_input(self):
        w = self.win
        w.lines.set_path(self.lines([("A", 1, line((0, 0), (1000, 0)))]))
        w.out.set_path(self.out)
        w.step.setValue(0.002)
        w._run_or_cancel()
        w._run_or_cancel()
        self.wait()
        self.assertEqual(w.status.text(), "Cancelled")
        self.assertTrue(w.btn_run.isEnabled())
        w.lines.set_path(os.path.join(self.dir, "none.shp"))
        self.assertIn("not found", w.status.text())
        self.assertEqual(w.routes, [])
        w.lines.set_path("")
        self.assertIsNone(w.map.bounds)

    def test_language_and_settings(self):
        w = self.win
        w.step.setValue(33)
        w._set_language("zh")
        new = self.app.window
        self.addCleanup(new.close)
        self.addCleanup(i18n.set_language, "en")
        self.assertEqual(new.btn_run.text(), "執行")
        self.assertEqual(new.step.value(), 33)


class TestTranslations(unittest.TestCase):
    def test_placeholders(self):
        for en, zh in i18n.ZH.items():
            keys = [sorted(k for _, k, _, _ in string.Formatter().parse(t) if k) for t in (en, zh)]
            self.assertEqual(*keys, msg=en)

    def test_every_text_is_translated(self):
        used = set(engine._LookupJob.COLUMN_LABELS.values()) | set(engine._LookupJob.TITLES.values()) | {engine.ALONG, engine.DCC_NOTE, engine.BEYOND, engine.CLIPPED}
        for path in glob.glob(os.path.join(ROOT, "line_node_processor", "**", "*.py"), recursive=True):
            with open(path, encoding="utf-8") as f:
                tree = ast.parse(f.read())
            for n in ast.walk(tree):
                if isinstance(n, ast.Call) and getattr(n.func, "id", getattr(n.func, "attr", "")) in ("tr", "t", "rtr", "warn") and n.args:
                    used |= {c.value for c in ast.walk(n.args[0]) if isinstance(c, ast.Constant) and isinstance(c.value, str) and c.value}
        self.assertEqual({u for u in used if u not in i18n.ZH and u not in ("nodes",)}, set())


if __name__ == "__main__":
    unittest.main()
