# Line Node Processor

Desktop program for KP (chainage) work along lines such as cables, pipelines and roads. It creates KP nodes with length and elevation, looks up KP and DCC, cuts lines by KP range and writes data files and reports. Created by Mingyi Hsu.

For use inside QGIS, see the [QGIS plugin](https://github.com/skyflying/Create-Node-KP-QGIS-Plugin). Both use the same calculation core.

![Main window](docs/screenshot.png)

## Install

**Windows**: download `LineNodeProcessor-<version>-windows.zip` from [Releases](https://github.com/skyflying/Create_Node_KP/releases), unzip the whole folder and start `LineNodeProcessor.exe`. No installation or Python is needed. Windows may warn about an unknown publisher because the program is not signed.

**With Python 3.10 or later** (Windows, Linux, macOS):

```
pip install -r requirements.txt
python main.py
```

## Tools

| Tool | Result |
|---|---|
| Create KP nodes | Nodes at a fixed interval and/or the original vertices, with azimuth, 2D/3D length and elevation |
| KP to points | A point for every KP in a list or table, with an optional offset |
| Points to KP and DCC | Nearest KP and signed offset of every point |
| Cut lines by KP range | The part of a route between two KPs |
| Create KP nodes for many files | The same settings for a batch of files |

- **Input**: Shapefile, GeoPackage, GeoJSON, KML and other line files. Tables can be CSV (UTF-8 or Big5), Excel or DBF. Files can be dropped on the window.
- **Output**: GeoPackage, CSV and Shapefile, plus HTML, PDF and Excel reports in English or Traditional Chinese. Every run writes to a new folder.
- **Map and profile**: move over the map to read KP and DCC, click to copy them. The elevation profile follows, and can be zoomed, panned and saved as PNG or CSV.
- **Elevation**: any GeoTIFF, also in another coordinate system. Earlier surveys can be added to compare elevations.

## KP settings

| Setting | Meaning |
|---|---|
| Group by | Field with the route name. One CSV/Shapefile per value; lines without a value go to `NULL` |
| KP runs continuously | Joins the lines of a group in layer order or by an order field. Gaps are reported, not counted |
| Restart KP at every part | Each part of a multipart line gets its own KP and a `Part_No` |
| Start KP / Reverse | KP of the first node, and which end KP starts from |
| Round KP values | With start KP 123.4 and interval 100, nodes fall at 200, 300, … |

KP can be typed or read as a number (m or km) or as text such as `12+345.6` or `KP 12+345.6`. Ranges look like `0+500 - 1+200`.

The line file must use a projected coordinate system in metres. If a file has no coordinate system, the program asks for one.

## How values are calculated

- **KP, Distance**: along-line length in the plane of the coordinate system. No map scale factor correction is applied.
- **Length_3D**: uses the elevation difference between consecutive nodes, so it depends on the interval. Where an elevation is missing, the 2D length is used and a warning says how much.
- **Azimuth**: grid azimuth from the previous node to this one.
- **Elevation**: value of the raster cell under the node.
- **DCC**: distance across the route, positive to the right when looking towards higher KP. Past a route end it is the straight distance to that end, marked in `Beyond_End`.
- **Slope_Deg, Turn_Deg, Bend_R** (optional): slope over the chosen length on each side of the node, change of direction at an original vertex (right positive), and radius of the circle through the node and the points the chosen length before and after it. The radius depends on that length and on how densely the line was digitised.
- **Elev_…, dZ_…** (optional): value of each earlier raster, and elevation raster − earlier raster. Negative means the surface is now lower.

## Command line

`lnp.exe` in the Windows package, or `python main.py`:

```
lnp nodes route.gpkg -o results --group name --step 10 --dem survey_2026.tif --earlier survey_2024.tif --report html,pdf,xlsx
lnp nodes "routes/*.shp" -o results --crs EPSG:3826
lnp kp2points route.gpkg -o results --kp "0+500, 1+200"
lnp points2kp route.gpkg -o results --points anomalies.shp --max-distance 50
lnp cut route.gpkg -o results --table ranges.csv --kp-field from --to-field to
```

Add `--help` after a command for all options. The exit code is 0 on success and 1 if anything failed.

## Develop

```
pip install -r requirements.txt openpyxl
python -m unittest discover -s tests
pip install pyinstaller && pyinstaller scripts/line_node_processor.spec
python scripts/smoke_test.py dist/LineNodeProcessor
```

`core/` and `report/` are shared with the QGIS plugin; keep both in step. Publishing a GitHub release builds the Windows package and attaches it to that release.
