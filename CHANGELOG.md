# Changelog

## 2.0

The program is rebuilt on the calculation core of the QGIS plugin 2.0.1, so both give the same results.

### Results that differ from 1.0
- **NoData** cells are no longer used as elevations. In 1.0 a value such as -9999 went into the elevation and the 3D length.
- **Lines with an empty group field** are written to a `NULL` group. In 1.0 they were left out without a message.
- **Groups whose names give the same file name**, such as `A/B` and `A_B`, get separate files instead of overwriting each other.
- **KP of vertices** is measured along the line, which corrects self-crossing routes.
- **Distance** is the along-line length since the previous node, so it adds up to KP.
- **Parts of a multipart line** share one continuous KP. Turn on *Restart KP at every part of a multipart line* for the 1.0 behaviour.
- **Decimals**: lengths, KP, coordinates and elevations use one setting (default 3).
- **Geographic coordinate systems** are refused, because lengths in degrees are meaningless.
- **A missing coordinate system** must be entered. 1.0 assumed EPSG:3826.
- Output goes to a new folder per run inside the folder you choose. CSV files start with a UTF-8 BOM so Excel shows Chinese text.

### Added
- HTML, PDF and Excel reports, GeoPackage output.
- KP to points, points to KP and DCC, cutting by KP range, and batches of files.
- Interactive map linked with an elevation profile.
- Comparison with earlier rasters, slope, turn angle and bend radius.
- Start KP, reversed and continuous KP, round KP values.
- Command line, Windows package, English and Traditional Chinese interface, dark mode.

### Changed
- PySide6 replaces PyQt5; GeoPandas, pandas and Matplotlib are no longer needed.
- Only the needed part of a raster is read. 1.0 read the whole raster again for every node.
- Work runs in the background and can be cancelled. Every failure is shown.
