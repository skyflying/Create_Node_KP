"""Check a built program: python scripts/smoke_test.py dist/LineNodeProcessor"""
import csv
import os
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
import rasterio
import shapely
from pyproj import CRS, Transformer
from rasterio.transform import from_origin

from line_node_processor.data import Field, write_vector

folder, ext = os.path.abspath(sys.argv[1]), ".exe" if os.name == "nt" else ""
work = tempfile.mkdtemp(prefix="測試 ")
lines, dem, out = (os.path.join(work, n) for n in ("路由.shp", "dem.tif", "out"))
write_vector(lines, None, [Field("name", "str")], [["東線"]], [shapely.LineString([(160000, 2620000), (161000, 2620100)])], "LineString", CRS.from_epsg(3826))
# another coordinate system, so the packaged projection data is used too
x, y = Transformer.from_crs(3826, 32651, always_xy=True).transform(160000, 2620000)
with rasterio.open(dem, "w", driver="GTiff", width=300, height=100, count=1, dtype="float32", crs="EPSG:32651", nodata=-9999,
                   transform=from_origin(x - 30000, y + 10000, 200, 200)) as ds:
    ds.write(np.full((1, 100, 300), -20, "float32"))
env = {k: v for k, v in os.environ.items() if not k.startswith(("PYTHON", "PROJ_", "GDAL_"))}
r = subprocess.run([os.path.join(folder, "lnp" + ext), "--language", "en", "nodes", lines, "-o", out, "--group", "name", "--dem", dem, "--shp", "--report", "html,pdf,xlsx"],
                   env=env, capture_output=True, timeout=300)
print(r.stdout.decode("utf-8", "replace").encode("ascii", "replace").decode(), r.stderr.decode("utf-8", "replace").encode("ascii", "replace").decode())
assert r.returncode == 0, r.returncode
made = [f for _, _, files in os.walk(out) for f in files]
for e in (".csv", ".shp", ".gpkg", ".html", ".pdf", ".xlsx"):
    assert any(f.endswith(e) for f in made), e
table = next(os.path.join(p, f) for p, _, files in os.walk(out) for f in files if f.endswith(".csv"))
with open(table, encoding="utf-8-sig") as f:
    rows = list(csv.DictReader(f))
assert rows and all(float(r["Elevation"]) == -20 for r in rows), "elevation"
window = subprocess.Popen([os.path.join(folder, "LineNodeProcessor" + ext)], env=env)
time.sleep(15)
assert window.poll() is None, f"the window closed by itself with code {window.returncode}"
window.kill()
print("smoke test passed")
