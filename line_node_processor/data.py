"""Reading and writing vector data and tables. Every failure raises DataError."""
import csv
import datetime
import os

import numpy as np
import pyogrio
import shapely
from pyogrio.raw import read as _read
from pyogrio.raw import write as _write
from pyproj import CRS

from .core.naming import UniqueNames, truncate_utf8
from .i18n import tr

VECTOR_FILTER = "*.shp *.gpkg *.geojson *.json *.kml *.gml *.tab *.dxf"
TABLE_FILTER = "*.csv *.txt *.xlsx *.dbf *.gpkg *.shp *.geojson"

pyogrio.set_gdal_config_options({"OGR_XLSX_HEADERS": "FORCE"})


class DataError(Exception):
    pass


class Field:
    """kind: 'int', 'float', 'bool', 'str', 'date' or 'datetime'."""
    __slots__ = ("name", "kind")

    def __init__(self, name, kind):
        self.name, self.kind = name, kind


class Feature:
    __slots__ = ("fid", "geometry", "values")

    def __init__(self, fid, geometry, values):
        self.fid, self.geometry, self.values = fid, geometry, values


class Layer:
    def __init__(self, path, name, crs, fields, features):
        self.path, self.name, self.crs = path, name, crs
        self.fields, self.features = fields, features

    @property
    def field_names(self):
        return [f.name for f in self.fields]

    def column(self, name):
        try:
            return self.field_names.index(name)
        except ValueError:
            raise DataError(tr("{file} has no field named {name}.", file=self.name, name=name)) from None

    def geometry_kinds(self):
        out = {}
        for f in self.features:
            kind = f.geometry.geom_type if f.geometry is not None else tr("no geometry")
            out[kind] = out.get(kind, 0) + 1
        return out


def _kind(dtype, ogr_type):
    if ogr_type in ("OFTInteger", "OFTInteger64") and dtype != "bool":
        return "int"
    if dtype == "bool":
        return "bool"
    if ogr_type == "OFTReal":
        return "float"
    if ogr_type == "OFTDate":
        return "date"
    if ogr_type == "OFTDateTime":
        return "datetime"
    return "str"


def _values(array, kind):
    """numpy column -> plain Python values with None for missing."""
    if kind in ("date", "datetime"):
        if array.dtype.kind != "M":
            return [None if v is None else str(v) for v in array]
        out = []
        for v in array.astype("datetime64[D]" if kind == "date" else "datetime64[ms]"):
            out.append(None if np.isnat(v) else v.item())
        return out
    out = []
    for v in array.tolist():
        if v is None or v != v:
            out.append(None)
        elif kind == "int":
            out.append(int(v))
        elif kind == "str" and not isinstance(v, str):
            out.append("; ".join(map(str, v)) if isinstance(v, (list, tuple)) else str(v))
        else:
            out.append(v)
    return out


def layer_names(path):
    """Names of the layers in a file."""
    try:
        return [str(row[0]) for row in pyogrio.list_layers(path)]
    except Exception as e:
        raise DataError(tr("Could not read {path}: {error}", path=path, error=e)) from e


def read_layer(path, layer=None, crs=None):
    """crs is used only when the file itself has none."""
    if not os.path.exists(path):
        raise DataError(tr("File not found: {path}", path=path))
    names = layer_names(path)
    if layer and layer not in names:
        raise DataError(tr("{file} has no layer named {name}.", file=os.path.basename(path), name=layer))
    try:
        meta, fids, geoms, data = _read(path, layer=layer or names[0], return_fids=True, force_2d=True)
    except Exception as e:
        raise DataError(tr("Could not read {path}: {error}", path=path, error=e)) from e
    fields = [Field(str(n), _kind(str(d), t)) for n, d, t in zip(meta["fields"], meta["dtypes"], meta["ogr_types"])]
    columns = [_values(a, f.kind) for a, f in zip(data, fields)]
    shapes = shapely.from_wkb(geoms, on_invalid="ignore") if geoms is not None else [None] * len(fids)
    features = [Feature(int(fid), g, [c[i] for c in columns]) for i, (fid, g) in enumerate(zip(fids, shapes))]
    own = CRS.from_user_input(meta["crs"]) if meta.get("crs") else None
    stem = os.path.splitext(os.path.basename(path))[0]
    title = stem if len(names) == 1 else f"{stem} {layer or names[0]}"
    return Layer(path, title, own or (CRS.from_user_input(crs) if crs else None), fields, features)


def read_table(path, layer=None):
    """A table with or without geometry. CSV files may be UTF-8 or the Windows Chinese code page."""
    if os.path.splitext(path)[1].lower() not in (".csv", ".txt"):
        return read_layer(path, layer)
    try:
        with open(path, "rb") as f:
            raw = f.read()
    except OSError as e:
        raise DataError(tr("Could not read {path}: {error}", path=path, error=e)) from e
    for enc in ("utf-8-sig", "cp950"):
        try:
            text = raw.decode(enc)
            break
        except UnicodeDecodeError:
            continue
    else:
        raise DataError(tr("Could not read {path}: {error}", path=path, error=tr("unknown text encoding")))
    try:
        dialect = csv.Sniffer().sniff(text[:4096], ",;\t|")
    except csv.Error:
        dialect = csv.excel
    rows = [r for r in csv.reader(text.splitlines(), dialect) if any(c.strip() for c in r)]
    if not rows:
        raise DataError(tr("{path} is empty.", path=path))
    names = UniqueNames()
    fields = [Field(names.take(c.strip() or f"column_{i + 1}"), "str") for i, c in enumerate(rows[0])]
    features = [Feature(i + 1, None, [(c.strip() or None) for c in (r + [""] * len(fields))[:len(fields)]]) for i, r in enumerate(rows[1:])]
    return Layer(path, os.path.splitext(os.path.basename(path))[0], None, fields, features)


def parse_crs(text):
    """'3826', 'EPSG:3826' or WKT -> CRS; None if it cannot be read."""
    text = str(text or "").strip()
    try:
        return CRS.from_user_input(int(text) if text.isdigit() else text) if text else None
    except Exception:
        return None


def is_metric(crs):
    """True for a projected system in metres."""
    if crs is None:
        return False
    crs = crs.sub_crs_list[0] if crs.is_compound else crs
    return crs.is_projected and all(abs(a.unit_conversion_factor - 1) < 1e-12 for a in crs.axis_info[:2])


def crs_label(crs):
    auth = crs.to_authority()
    return f"{':'.join(auth)} {crs.name}" if auth else crs.name


def plain(v):
    """Value for text files: None, bool, int, float or str."""
    return v.isoformat() if isinstance(v, (datetime.date, datetime.datetime)) else v


# ---- writing ----------------------------------------------------------
def write_csv(path, columns, rows):
    # utf-8-sig: Excel only recognises Chinese text in a CSV when the BOM is present
    with open(path, "w", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(columns)
        w.writerows(["" if v is None else plain(v) for v in r] for r in rows)


def _column(values, kind):
    mask = np.array([v is None for v in values], dtype=bool)
    if kind == "int":
        return np.array([0 if v is None else v for v in values], dtype="int64"), mask
    if kind == "float":
        return np.array([np.nan if v is None else v for v in values], dtype="float64"), mask
    if kind == "bool":
        return np.array([bool(v) for v in values], dtype=bool), mask
    if kind in ("date", "datetime"):
        unit = "datetime64[D]" if kind == "date" else "datetime64[ms]"
        return np.array(["NaT" if v is None else v for v in values], dtype=unit), mask
    return np.array([None if v is None else str(plain(v)) for v in values], dtype=object), None


def write_vector(path, layer, fields, rows, geometry, geometry_type, crs):
    """Write GeoPackage or Shapefile, chosen by extension.

    Returns (renamed {old: new}, number of shortened text values); both only concern Shapefile.
    """
    shp = path.lower().endswith(".shp")
    names, renamed, cut, columns, masks = [], {}, 0, [], []
    short = UniqueNames()
    for i, f in enumerate(fields):
        name = short.take(f.name, max_bytes=10) if shp else f.name
        if name != f.name:
            renamed[f.name] = name
        names.append(name)
        values, kind = [r[i] for r in rows], f.kind
        if shp and kind in ("datetime", "str"):
            kind = "str"
            for j, v in enumerate(values):
                if v is not None:
                    values[j] = truncate_utf8(plain(v), 254)
                    cut += values[j] != plain(v)
        data, mask = _column(values, kind)
        columns.append(data)
        masks.append(mask)
    options = {"encoding": "UTF-8"} if shp else {}
    try:
        _write(path, shapely.to_wkb(np.array(geometry, dtype=object)), field_data=columns, fields=np.array(names, dtype=object),
               field_mask=masks, layer=None if shp else layer, driver="ESRI Shapefile" if shp else "GPKG",
               geometry_type=geometry_type, crs=crs.to_wkt() if crs.to_epsg() is None else f"EPSG:{crs.to_epsg()}", **options)
    except Exception as e:
        raise OSError(str(e)) from e
    return renamed, cut
