"""The calculations behind the window and the command line."""
import datetime
import math
import os
from dataclasses import asdict, dataclass, field

import shapely
from pyproj import Transformer

from . import __version__
from .core.chainage import Route, measure
from .core.kp import format_kp, parse_kp, parse_kp_list, parse_ranges
from .core.naming import UniqueNames, safe_filename
from .data import DataError, Field, crs_label, is_metric, parse_crs, plain, read_layer, read_table, write_csv, write_vector
from .i18n import make_tr, tr, ui_language
from .raster import Raster
from .report.html import write_html
from .report.model import Compare, ReportData, RouteReport, Table, analysis_tables
from .report.pdf import write_pdf
from .report.xlsx import write_xlsx

NODE_LIMIT = 5_000_000
RESERVED = ("fid", "geom", "geometry", "ogc_fid")
SHOWN_BAD = 5
PRINT_COLUMNS = 8
ALONG = "KP and 2D length are measured along the line in the plane of the coordinate system; no map scale factor correction is applied."
DCC_NOTE = "DCC is the distance across the route; positive is to the right when looking towards higher KP."
BEYOND = "Points past a route end get the KP of that end, and DCC is then the straight distance to it. They are marked in Beyond_End."
CLIPPED = "A range that runs past a route end is shortened to the route and marked in Clipped."


class JobError(Exception):
    """A problem to show to the user as it is."""


class Cancelled(Exception):
    pass


class Feedback:
    """Override to show progress. Called from the thread that runs the job."""

    def info(self, text):
        pass

    def warning(self, text):
        pass

    def progress(self, percent):
        pass

    def cancelled(self):
        return False

    def check(self):
        if self.cancelled():
            raise Cancelled()


# ---- settings ---------------------------------------------------------
@dataclass
class RouteSettings:
    lines: str = ""
    layer: str = ""
    crs: str = ""               # only for files without a coordinate system
    group: str = ""
    continuous: bool = False
    order: str = ""
    restart_parts: bool = False
    kp_start: float = 0.0
    reverse: bool = False


@dataclass
class ReportSettings:
    html: bool = False
    pdf: bool = False
    xlsx: bool = False
    title: str = ""
    author: str = ""
    notes: str = ""
    language: str = ""          # 'zh', 'en' or '' for the interface language

    @property
    def any(self):
        return self.html or self.pdf or self.xlsx


@dataclass
class NodeSettings:
    routes: RouteSettings = field(default_factory=RouteSettings)
    report: ReportSettings = field(default_factory=ReportSettings)
    step: float = 10.0
    vertices: bool = True
    align: bool = True
    decimals: int = 3
    dem: str = ""
    band: int = 1
    earlier: list = field(default_factory=list)
    analysis: bool = False
    window: float = 10.0
    attributes: bool = True
    csv: bool = True
    shp: bool = False
    gpkg: bool = True
    node_table: bool = False
    out: str = ""


@dataclass
class LookupSettings:
    """tool: 'kp2points', 'points2kp' or 'cut'."""
    tool: str = "kp2points"
    routes: RouteSettings = field(default_factory=RouteSettings)
    report: ReportSettings = field(default_factory=ReportSettings)
    text: str = ""
    table: str = ""
    kp_field: str = ""
    to_field: str = ""
    route_field: str = ""
    dcc_field: str = ""
    km: bool = False
    points: str = ""
    points_crs: str = ""
    max_distance: float = 0.0
    csv: bool = True
    shp: bool = False
    gpkg: bool = True
    out: str = ""


class Result:
    def __init__(self, folder, files, count, warnings, routes, geometry, labels):
        self.folder, self.files, self.count, self.warnings = folder, files, count, warnings
        self.routes = routes        # [(group, name, Route), ...]
        self.geometry, self.labels = geometry, labels


# ---- routes -----------------------------------------------------------
class Line:
    __slots__ = ("fid", "group", "order", "parts", "attrs")

    def __init__(self, fid, group, order, parts, attrs):
        self.fid, self.group, self.order, self.parts, self.attrs = fid, group, order, parts, attrs


def load_routes(layer, s):
    """(routes, number of skipped features)"""
    if layer.crs is None:
        raise JobError(tr("The line layer has no coordinate system."))
    if not is_metric(layer.crs):
        raise JobError(tr("The line layer must use a projected coordinate system in metres (for example EPSG:3826). Reproject it first."))
    if s.group and s.continuous and s.restart_parts:
        raise JobError(tr("KP cannot both run continuously through a group and restart at every part. Choose one."))
    gi = layer.column(s.group) if s.group else None
    oi = layer.column(s.order) if s.group and s.continuous and s.order else None
    lines, skipped = [], 0
    for f in layer.features:
        parts = []
        if f.geometry is not None and f.geometry.geom_type in ("LineString", "LinearRing", "MultiLineString"):
            for g in getattr(f.geometry, "geoms", [f.geometry]):
                pts = [(x, y) for x, y, *_ in g.coords]
                if any(a != b for a, b in zip(pts, pts[1:])):
                    parts.append(pts)
        if not parts:
            skipped += 1
            continue
        lines.append(Line(f.fid, plain(f.values[gi]) if gi is not None else None, plain(f.values[oi]) if oi is not None else None, parts, f.values))
    if not lines:
        raise JobError(tr("No usable line was found in the input."))
    return build_routes(lines, s), skipped


def build_routes(lines, s):
    """[(group name, route name, Route)] in order of first appearance."""
    def group_name(ln):
        if not s.group:
            return f"feat_{ln.fid}"
        return "NULL" if ln.group is None or ln.group == "" else str(ln.group)

    def route(members):
        return Route([(ln, p) for ln in members for p in ln.parts], s.kp_start, s.reverse)
    groups = {}
    for ln in lines:
        groups.setdefault(group_name(ln), []).append(ln)
    out = []
    for name, members in groups.items():
        if s.group and s.continuous:
            if s.order:
                # numbers first in numeric order, then text, then empty values
                members.sort(key=lambda m: (2, 0, "") if m.order is None else (0, m.order, "") if isinstance(m.order, (int, float)) else (1, 0, str(m.order)))
            out.append((name, name, route(members)))
            continue
        for ln in members:
            label = name if len(members) == 1 else f"{name} (ID {ln.fid})"
            if not s.restart_parts:
                out.append((name, label, route([ln])))
                continue
            for i, part in enumerate(ln.parts, 1):
                r = Route([(ln, part)], s.kp_start, s.reverse)
                r.part_no = i
                out.append((name, label if len(ln.parts) == 1 else f"{label} #{i}", r))
    return out


# ---- shared by all jobs -----------------------------------------------
class _Job:
    def __init__(self, settings, feedback):
        self.s, self.fb = settings, feedback or Feedback()
        self.warnings, self.report_warnings, self.files = [], [], []
        self.rtr = make_tr(settings.report.language or ui_language())

    def warn(self, key, /, **kw):
        self.warnings.append(tr(key, **kw))
        self.report_warnings.append(self.rtr(key, **kw))
        self.fb.warning(self.warnings[-1])

    def write(self, path, fn):
        try:
            result = fn(path)
        except OSError as e:
            raise JobError(tr("Could not write {path}: {error}", path=path, error=e)) from e
        self.files.append(path)
        self.fb.info(tr("Written: {path}", path=path))
        return result

    def write_shp(self, path, fields, rows, geometry, kind, crs):
        renamed, cut = self.write(path, lambda p: write_vector(p, None, fields, rows, geometry, kind, crs))
        name = os.path.basename(path)
        if renamed:
            self.fb.info(tr("Shapefile column names were shortened in {file}: {pairs}", file=name, pairs=", ".join(f"{a} → {b}" for a, b in renamed.items())))
        if cut:
            self.warn("{n} text value(s) were cut to fit the 254-byte Shapefile limit in {file}.", n=cut, file=name)

    def open_lines(self):
        rs = self.s.routes
        if not rs.lines:
            raise JobError(tr("Select a line layer."))
        if rs.crs and parse_crs(rs.crs) is None:
            raise JobError(tr("{text} is not a coordinate system.", text=rs.crs))
        layer = read_layer(rs.lines, rs.layer or None, parse_crs(rs.crs))
        self.routes, skipped = load_routes(layer, rs)
        if skipped:
            self.warn("{n} feature(s) without usable geometry were skipped.", n=skipped)
        self.crs = layer.crs
        return layer

    def gap_warnings(self, name, route):
        for g in route.gaps:
            key = ("{route}: gap of {size:.2f} m at {kp}, before part {part}; that part may be drawn in the opposite direction. The gap is not counted in KP."
                   if g.maybe_reversed else "{route}: gap of {size:.2f} m at {kp}, before part {part}; the gap is not counted in KP.")
            self.warn(key, route=name, size=g.size, kp=format_kp(route.kp_start + g.chain), part=g.part + 1)

    def route_settings(self, layer):
        rs, t = self.s.routes, self.rtr

        def yn(v):
            return t("Yes" if v else "No")
        start = f"{rs.kp_start:g}" if abs(rs.kp_start) < 1e5 else f"{rs.kp_start:.3f}"
        out = [(t("Input layer"), layer.name), (t("Coordinate system"), crs_label(self.crs)), (t("Group field"), rs.group or t("None")),
               (t("KP runs continuously through each group"), yn(rs.group and rs.continuous))]
        if rs.group and rs.continuous:
            out.append((t("Order field for joining lines in a group"), rs.order or t("None")))
        return out + [(t("Restart KP at every part of a multipart line"), yn(rs.restart_parts)), (t("Start KP (m)"), start), (t("Reverse KP direction"), yn(rs.reverse))]

    def report_data(self, title, settings, routes, has_elevation, decimals, node_table):
        r = self.s.report
        return ReportData(r.title or title, r.author, r.notes, datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
                          f"Line Node Processor {__version__}", settings, routes, self.report_warnings, has_elevation, decimals, node_table)

    def write_reports(self, stem, data):
        r = self.s.report
        jobs = [(r.html, ".html", lambda p: write_html(p, data, self.rtr)), (r.pdf, ".pdf", lambda p: write_pdf(p, data, self.rtr, self.fb.cancelled)),
                (r.xlsx, ".xlsx", lambda p: write_xlsx(p, data, self.rtr, self.fb.cancelled))]
        for i, (_, ext, fn) in enumerate(j for j in jobs if j[0]):
            if ext == ".pdf":
                _need_fonts()
            self.write(stem + ext, fn)
            self.fb.check()
            self.fb.progress(90 + 10 * (i + 1) / sum(bool(j[0]) for j in jobs))


def _need_fonts():
    """Qt needs an application object before it can lay out text; the command line has none."""
    from PySide6.QtGui import QGuiApplication
    if QGuiApplication.instance() is None:
        os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
        _need_fonts.app = QGuiApplication([])


def new_folder(out, name):
    """One new folder per run, so earlier results are never overwritten."""
    if not out:
        raise JobError(tr("Select an output folder."))
    base = os.path.join(out, f"{safe_filename(name)}_{datetime.datetime.now():%Y%m%d-%H%M%S}")
    folder, n = base, 2
    while True:
        try:
            os.makedirs(folder)
            return folder
        except FileExistsError:
            folder, n = f"{base}_{n}", n + 1
        except OSError as e:
            raise JobError(tr("Could not write {path}: {error}", path=folder, error=e)) from e


def _guard(job):
    """Turn data problems into JobError and drop the run folder if nothing was written."""
    try:
        return job.run()
    except DataError as e:
        raise JobError(str(e)) from e
    finally:
        for r in getattr(job, "rasters", []):
            r.close()
        folder = getattr(job, "folder", None)
        if folder and os.path.isdir(folder) and not os.listdir(folder):
            os.rmdir(folder)


def _output_fields(own, source, skip=None):
    """Calculated columns first, then source attributes; clashes become attr_<name>."""
    names, fields, index = UniqueNames(RESERVED), [], []
    for n, kind in own:
        fields.append(Field(names.take(n), kind))
    used = {f.name.casefold() for f in fields} | set(RESERVED)
    for i, f in enumerate(source):
        if f.name == skip:
            continue
        fields.append(Field(names.take(f.name if f.name.casefold() not in used else f"attr_{f.name}"), f.kind))
        index.append(i)
    return fields, index


# ---- nodes ------------------------------------------------------------
class _NodeJob(_Job):
    def run(self):
        s, fb = self.s, self.fb
        if not (s.csv or s.shp or s.gpkg or s.report.any):
            raise JobError(tr("Select at least one output."))
        if s.step < 0 or not math.isfinite(s.step):
            raise JobError(tr("The interval cannot be negative."))
        if s.earlier and not s.dem:
            raise JobError(tr("Choose an elevation raster to compare the earlier rasters with."))
        layer = self.open_lines()
        keep = s.vertices or s.step <= 0
        window = s.window if s.analysis else 0.0
        expected = sum(r.estimate_nodes(s.step, keep) for _, _, r in self.routes)
        if expected > NODE_LIMIT:
            raise JobError(tr("This would create about {n:,} nodes (limit {limit:,}). Use a larger interval.", n=expected, limit=NODE_LIMIT))
        self.rasters = []
        if s.dem:
            names = UniqueNames()
            for path, band in [(s.dem, s.band)] + [(p, 1) for p in s.earlier]:
                r = Raster(path, band, self.crs)
                self.rasters.append(r)
                r.name = names.take(r.name)
                if r.crs is None:
                    self.warn("{raster} has no coordinate system; it is assumed to match the line layer.", raster=r.name)
        has_dem, earlier = bool(self.rasters), self.rasters[1:]
        fields, index = self.fields(layer, has_dem, earlier)
        columns = [f.name for f in fields]
        label = "verts" if s.step <= 0 else f"{s.step:g}"
        self.folder = new_folder(s.out, f"{layer.name}_{label}{'' if s.step <= 0 else 'm'}")
        to_wgs = Transformer.from_crs(self.crs, "EPSG:4326", always_xy=True)
        dec = s.decimals

        def r(v):
            return None if v is None else round(v, dec) + 0.0  # + 0.0 turns -0.0 into 0.0

        def deg(v):
            return None if v is None else round(v, 3) + 0.0
        file_names, by_group = UniqueNames(), {}
        for item in self.routes:
            by_group.setdefault(item[0], []).append(item)
        all_rows, all_geom, reports, done, points, labels = [], [], [], 0, [], []
        for gname, members in by_group.items():
            g_rows, g_geom = [], []
            for _, rname, route in members:
                fb.check()
                nodes = route.nodes(s.step, keep, s.align)
                if has_dem:
                    self.sample(route, nodes, window)
                stats = measure(route, nodes, has_dem)
                if s.analysis:
                    route.analyse_bends(nodes, window)
                    stats.add_extremes(nodes)
                lon, lat = to_wgs.transform([n.x for n in nodes], [n.y for n in nodes])
                rows = []
                for i, n in enumerate(nodes):
                    if i % 2000 == 0:
                        fb.check()
                        fb.progress(85.0 * (done + i) / max(expected, 1))
                    line, ok = n.source, math.isfinite(lon[i])
                    row = [round(float(lon[i]), 8) if ok else None, round(float(lat[i]), 8) if ok else None, r(n.x), r(n.y), r(n.elev), r(n.distance), r(n.length3d),
                           None if n.azimuth is None else round(n.azimuth, 3) % 360.0, r(n.kp), r(n.total3d),
                           line.group if s.routes.group else gname, format_kp(n.kp), n.kind, line.fid]
                    if s.routes.restart_parts:
                        row.append(route.part_no)
                    if s.analysis:
                        if has_dem:
                            row.append(deg(n.slope))
                        row += [deg(n.turn), r(n.radius)]
                    for z in n.compare:
                        row += [r(z), None if z is None or n.elev is None else r(n.elev - z)]
                    rows.append(row + [line.attrs[k] for k in index])
                g_rows += rows
                g_geom += [(n.x, n.y) for n in nodes]
                done += len(nodes)
                self.gap_warnings(rname, route)
                if stats.missing:
                    self.warn("{route}: {n} of {total} nodes have no elevation; {length:.1f} m of 3D length uses the 2D length instead.",
                              route=rname, n=stats.missing, total=stats.nodes, length=stats.fallback2d)
                for i, x in enumerate(earlier):
                    lost = sum(n.compare[i] is None for n in nodes)
                    if lost:
                        self.warn("{route}: {n} of {total} nodes have no value in {raster}, so they have no difference.", route=rname, n=lost, total=len(nodes), raster=x.name)
                if s.report.any:
                    def runs(value, route=route, nodes=nodes):
                        return profile_runs(route, nodes, value)
                    rep = RouteReport(rname, gname, len({p[0].fid for p in route.parts}), stats, route.gaps, columns,
                                      [[plain(v) for v in row] for row in rows] if s.report.xlsx or s.node_table else [], runs(lambda n: n.elev), [c for _, c, _ in route.parts])
                    rep.compare = [Compare(x.name, nodes, i, runs) for i, x in enumerate(earlier)]
                    reports.append(rep)
                labels += [format_kp(n.kp, prefix="") for n in nodes]
            points += g_geom
            stem = os.path.join(self.folder, file_names.take(f"{safe_filename(gname)}_{label}_node"))
            if s.csv:
                self.write(stem + ".csv", lambda p: write_csv(p, columns, g_rows))
            if s.shp:
                self.write_shp(stem + ".shp", fields, g_rows, shapely.points(g_geom), "Point", self.crs)
            if s.gpkg:
                all_rows += g_rows
                all_geom += g_geom
        prefix = safe_filename(layer.name)
        if s.gpkg:
            self.write(os.path.join(self.folder, f"{prefix}_{label}_nodes.gpkg"),
                       lambda p: write_vector(p, "nodes", fields, all_rows, shapely.points(all_geom), "Point", self.crs))
        if s.report.any:
            t = self.rtr

            def yn(v):
                return t("Yes" if v else "No")
            sets = self.route_settings(layer) + [
                (t("Interval (m)"), t("original vertices only") if s.step <= 0 else f"{s.step:g}"), (t("Keep original vertices"), yn(keep)),
                (t("Place interval nodes on round KP values"), yn(s.align)),
                (t("Elevation raster"), f"{self.rasters[0].name} ({crs_label(self.rasters[0].crs) if self.rasters[0].crs else '–'}, {t('Band')} {s.band})" if has_dem else t("None"))]
            if earlier:
                sets.append((t("Earlier rasters"), ", ".join(x.name for x in earlier)))
            if s.analysis:
                sets.append((t("Length on each side of a node for slope and bend radius (m)"), f"{window:g}"))
            data = self.report_data(f"{layer.name} {t('KP node report')}", sets, reports, has_dem, dec, s.node_table)
            data.analysis, data.window = s.analysis, window
            data.tables = analysis_tables(data, t)
            self.write_reports(os.path.join(self.folder, f"{prefix}_{label}_report"), data)
        fb.progress(100)
        return Result(self.folder, self.files, done, self.warnings, self.routes, shapely.points(points), labels)

    def fields(self, layer, has_dem, earlier):
        s = self.s
        own = [(n, "float") for n in ("Longitude", "Latitude", "Easting", "Northing", "Elevation", "Distance", "Length_3D", "Azimuth", "KP", "Total_3D_Length")]
        later = [("KP_Text", "str"), ("Node_Type", "str"), ("Line_ID", "int")]
        if s.routes.restart_parts:
            later.append(("Part_No", "int"))
        if s.analysis:
            later += ([("Slope_Deg", "float")] if has_dem else []) + [("Turn_Deg", "float"), ("Bend_R", "float")]
        for x in earlier:
            later += [(f"Elev_{x.name}", "float"), (f"dZ_{x.name}", "float")]
        g = s.routes.group
        if g:
            kind = layer.fields[layer.column(g)].kind
            clash = g.casefold() in {n.casefold() for n, _ in later}
            own.append((f"attr_{g}" if clash else g, "str" if kind in ("date", "datetime") else kind))
        else:
            own.append(("Group", "str"))
        return _output_fields(own + later, layer.fields if s.attributes else [], g)

    def sample(self, route, nodes, window):
        main, earlier = self.rasters[0], self.rasters[1:]
        for a in range(0, len(nodes), 5000):
            self.fb.check()
            part = nodes[a:a + 5000]
            xy = [(n.x, n.y) for n in part]
            for n, z in zip(part, main.values(xy)):
                n.elev = z
            if earlier:
                for n, z in zip(part, zip(*(x.values(xy) for x in earlier))):
                    n.compare = list(z)
            if window > 0:
                ends = [route.slope_points(n, window) for n in part]
                z = main.values([e[1:] for pair in ends for e in pair])
                for i, (n, (p, q)) in enumerate(zip(part, ends)):
                    z0, z1 = z[2 * i], z[2 * i + 1]
                    if z0 is not None and z1 is not None and q[0] > p[0]:
                        n.slope = math.degrees(math.atan2(z1 - z0, q[0] - p[0]))


def profile_runs(route, nodes, value):
    """[[(kp, value), ...], ...] split wherever a value is missing or the route has a gap."""
    runs, run, prev = [], [], None
    for n in nodes:
        v = value(n)
        if run and (v is None or route.is_break(prev, n)):
            runs.append(run)
            run = []
        if v is not None:
            run.append((n.kp, v))
        prev = n
    return runs + ([run] if run else [])


# ---- KP lookup and cutting --------------------------------------------
class _LookupJob(_Job):
    TITLES = {"kp2points": "KP position report", "points2kp": "Point KP report", "cut": "KP range report"}
    LAYERS = {"kp2points": "kp_positions", "points2kp": "points_with_kp", "cut": "kp_sections"}
    COLUMN_LABELS = {"KP": "KP (m)", "KP_Text": "KP", "DCC": "DCC (m)", "Line_Azimuth": "Line azimuth (°)", "KP_From": "From KP (m)", "KP_To": "To KP (m)",
                     "From_Text": "From KP", "To_Text": "To KP", "Length": "2D length (m)", "Beyond_End": "Beyond route end", "Line_X": "Route easting",
                     "Line_Y": "Route northing", "Clipped": "Shortened to route"}
    METHODS = {"kp2points": (ALONG, DCC_NOTE), "points2kp": (ALONG, DCC_NOTE, BEYOND), "cut": (ALONG, CLIPPED)}

    def run(self):
        s = self.s
        if not (s.csv or s.shp or s.gpkg or s.report.any):
            raise JobError(tr("Select at least one output."))
        layer = self.open_lines()
        for _, name, route in self.routes:
            self.gap_warnings(name, route)
        self.unit = 1000.0 if s.km else 1.0
        self.rows, self.geometry = [], []
        own, source, extra = getattr(self, s.tool)()
        self.folder = new_folder(s.out, f"{layer.name}_{s.tool}")
        fields = _output_fields(own, source)[0]
        kind = "MultiLineString" if s.tool == "cut" else "Point"
        stem = os.path.join(self.folder, f"{safe_filename(layer.name)}_{self.LAYERS[s.tool]}")
        columns = [f.name for f in fields]
        if s.csv:
            self.write(stem + ".csv", lambda p: write_csv(p, columns, self.rows))
        if s.shp:
            self.write_shp(stem + ".shp", fields, self.rows, self.geometry, kind, self.crs)
        if s.gpkg:
            self.write(stem + ".gpkg", lambda p: write_vector(p, self.LAYERS[s.tool], fields, self.rows, self.geometry, kind, self.crs))
        if s.report.any:
            t = self.rtr
            data = self.report_data(f"{layer.name} {t(self.TITLES[s.tool])}", self.route_settings(layer) + extra, [], False, 3, False)
            head = [t(self.COLUMN_LABELS.get(c, c)) if i < len(own) else c for i, c in enumerate(columns)]
            rows = [[t("Yes" if v else "No") if isinstance(v, bool) else plain(v) for v in r] for r in self.rows]
            data.tables, data.methods = [Table(t("Results"), head, rows, PRINT_COLUMNS)], list(self.METHODS[s.tool])
            self.write_reports(stem + "_report", data)
        self.fb.progress(100)
        text = 1 if s.tool != "cut" else None
        return Result(self.folder, self.files, len(self.rows), self.warnings, self.routes, self.geometry, [r[text] or "" for r in self.rows] if text else [])

    def match(self, name):
        """Routes meant by a table row: by group or route name; all routes when no name is given."""
        if name is None:
            return self.routes
        n = str(name).strip()
        return [r for r in self.routes if n in (r[0].strip(), r[1].strip())]

    def open_table(self, *needed):
        s = self.s
        if not s.table:
            return None
        table = read_table(s.table)
        for name, message in needed:
            if not name:
                raise JobError(message)
            table.column(name)
        return table

    def unreadable(self, bad):
        if bad:
            self.warn("{n} KP value(s) could not be read: {items}", n=len(bad), items=_short(bad))

    def missing(self, unknown, outside):
        if unknown:
            self.warn("{n} row(s) name a route that does not exist: {items}", n=len(unknown), items=_short(list(dict.fromkeys(unknown))))
        if outside:
            self.warn("{n} KP value(s) lie outside the route: {items}", n=len(outside), items=_short(outside))

    def unit_setting(self):
        return self.rtr("Unit of plain KP numbers"), "km" if self.s.km else "m"

    def step(self, i, total):
        if i % 200 == 0:
            self.fb.check()
            self.fb.progress(85.0 * i / max(total, 1))

    def kp2points(self):
        s = self.s
        values, bad = parse_kp_list(s.text, self.unit)
        items = [(v, None, 0.0, None) for v in values]
        table = self.open_table((s.kp_field, tr("Choose the KP field of the table.")))
        if table:
            ki = table.column(s.kp_field)
            ri = table.column(s.route_field) if s.route_field else None
            di = table.column(s.dcc_field) if s.dcc_field else None
            for f in table.features:
                kp = parse_kp(f.values[ki], self.unit)
                try:
                    dcc = float(f.values[di] or 0) if di is not None else 0.0
                except (TypeError, ValueError):
                    kp = None
                if kp is None:
                    bad.append(f.values[ki])
                    continue
                items.append((kp, (plain(f.values[ri]) or "") if ri is not None else None, dcc, f.values))
        self.unreadable(bad)
        if not items:
            raise JobError(tr("No KP values to place."))
        source = table.fields if table else []
        outside, unknown = [], []
        for i, (kp, name, dcc, attrs) in enumerate(items):
            self.step(i, len(items))
            matches = self.match(name)
            if not matches:
                unknown.append(name)
                continue
            placed = False
            for _, rname, route in matches:
                pos = route.point_at(kp - route.kp_start)
                if pos is None:
                    continue
                placed = True
                x, y, az, _ = pos
                if dcc:
                    a = math.radians(az + 90)
                    x, y = x + dcc * math.sin(a), y + dcc * math.cos(a)
                self.geometry.append(shapely.Point(x, y))
                self.rows.append([rname, format_kp(kp), round(kp, 3), round(dcc, 3), round(x, 3), round(y, 3), round(az, 3) % 360.0] + (attrs or [None] * len(source)))
            if not placed:
                outside.append((f"{name} " if name else "") + format_kp(kp))
        self.missing(unknown, outside)
        return ([("Route", "str"), ("KP_Text", "str"), ("KP", "float"), ("DCC", "float"), ("Easting", "float"), ("Northing", "float"), ("Line_Azimuth", "float")],
                source, [self.unit_setting()])

    def points2kp(self):
        s = self.s
        if not s.points:
            raise JobError(tr("Select a point layer."))
        if s.points_crs and parse_crs(s.points_crs) is None:
            raise JobError(tr("{text} is not a coordinate system.", text=s.points_crs))
        src = read_layer(s.points, None, parse_crs(s.points_crs))
        if src.crs is None:
            raise JobError(tr("The point layer has no coordinate system."))
        ri = src.column(s.route_field) if s.route_field else None
        xform = Transformer.from_crs(src.crs, self.crs, always_xy=True) if src.crs != self.crs else None
        far = beyond = unusable = unknown = 0
        for i, f in enumerate(src.features):
            self.step(i, len(src.features))
            if f.geometry is None or f.geometry.is_empty or f.geometry.geom_type not in ("Point", "MultiPoint"):
                unusable += 1
                continue
            matches = self.match((plain(f.values[ri]) or "") if ri is not None else None)
            unknown += not matches
            for p in getattr(f.geometry, "geoms", [f.geometry]):
                x, y = xform.transform(p.x, p.y) if xform else (p.x, p.y)
                if not (math.isfinite(x) and math.isfinite(y)):
                    unusable += 1
                    continue
                best = None
                for _, rname, route in matches:
                    loc = route.locate(x, y)
                    if best is None or abs(loc.offset) < abs(best[1].offset):
                        best = (rname, loc)
                if best and 0 < s.max_distance < abs(best[1].offset):
                    best, far = None, far + 1
                row = [None] * 5 + [round(x, 3), round(y, 3), None, None]
                if best:
                    n, loc = best
                    beyond += loc.beyond_end
                    row[:5] = [n, format_kp(loc.kp), round(loc.kp, 3), round(loc.offset, 3) + 0.0, bool(loc.beyond_end)]
                    row[7:] = [round(loc.x, 3), round(loc.y, 3)]
                self.geometry.append(shapely.Point(x, y))
                self.rows.append(row + f.values)
        for n, key in ((unusable, "{n} feature(s) without usable geometry were skipped."), (unknown, "{n} point(s) name a route that does not exist; their KP is empty."),
                       (far, "{n} point(s) are farther from the route than the limit; their KP is empty."), (beyond, "{n} point(s) lie past a route end.")):
            if n:
                self.warn(key, n=n)
        if not self.rows:
            raise JobError(tr("No usable point was found in the input."))
        return ([("Route", "str"), ("KP_Text", "str"), ("KP", "float"), ("DCC", "float"), ("Beyond_End", "bool"), ("Easting", "float"), ("Northing", "float"),
                 ("Line_X", "float"), ("Line_Y", "float")], src.fields,
                [(self.rtr("Point layer"), src.name), (self.rtr("Largest distance from the route (m, 0 = no limit)"), f"{s.max_distance:g}")])

    def cut(self):
        s = self.s
        ranges, bad = parse_ranges(s.text, self.unit)
        items = [(a, b, None, None) for a, b in ranges]
        both = tr("Choose the from and to KP fields of the table.")
        table = self.open_table((s.kp_field, both), (s.to_field, both))
        if table:
            i0, i1 = table.column(s.kp_field), table.column(s.to_field)
            ri = table.column(s.route_field) if s.route_field else None
            for f in table.features:
                a, b = parse_kp(f.values[i0], self.unit), parse_kp(f.values[i1], self.unit)
                if a is None or b is None:
                    bad.append(f"{f.values[i0]} – {f.values[i1]}")
                    continue
                items.append((a, b, (plain(f.values[ri]) or "") if ri is not None else None, f.values))
        self.unreadable(bad)
        if not items:
            raise JobError(tr("No KP ranges to cut."))
        source = table.fields if table else []
        outside, unknown, clipped, total = [], [], 0, 0.0
        for i, (a, b, name, attrs) in enumerate(items):
            self.step(i, len(items))
            a, b = min(a, b), max(a, b)
            matches = self.match(name)
            if not matches:
                unknown.append(name)
                continue
            placed = False
            for _, rname, route in matches:
                lo, hi = max(a, route.kp_start), min(b, route.kp_start + route.length)
                parts = route.cut(lo - route.kp_start, hi - route.kp_start) if hi > lo else []
                if not parts:
                    continue
                placed = True
                short = lo > a + 1e-3 or hi < b - 1e-3
                clipped += short
                total += hi - lo
                self.geometry.append(shapely.MultiLineString(parts))
                self.rows.append([rname, format_kp(lo), format_kp(hi), round(hi - lo, 3), round(lo, 3), round(hi, 3), short] + (attrs or [None] * len(source)))
            if not placed:
                outside.append((f"{name} " if name else "") + f"{format_kp(a)} – {format_kp(b)}")
        self.missing(unknown, outside)
        if clipped:
            self.warn("{n} range(s) ran past a route end and were shortened.", n=clipped)
        if not self.rows:
            raise JobError(tr("No KP ranges to cut."))
        return ([("Route", "str"), ("From_Text", "str"), ("To_Text", "str"), ("Length", "float"), ("KP_From", "float"), ("KP_To", "float"), ("Clipped", "bool")],
                source, [(self.rtr("Total length (m)"), f"{total:,.3f}"), self.unit_setting()])


def _short(v):
    return ", ".join(str(x) or "–" for x in v[:SHOWN_BAD]) + (" …" if len(v) > SHOWN_BAD else "")


# ---- entry points -----------------------------------------------------
def run_nodes(settings, feedback=None):
    return _guard(_NodeJob(settings, feedback))


def run_lookup(settings, feedback=None):
    if settings.tool not in _LookupJob.TITLES:
        raise JobError(f"unknown tool {settings.tool}")
    return _guard(_LookupJob(settings, feedback))


class _Share(Feedback):
    """Progress of one file as a share of a batch."""

    def __init__(self, base, i, n):
        self.base, self.i, self.n = base, i, n
        self.info, self.warning, self.cancelled = base.info, base.warning, base.cancelled

    def progress(self, percent):
        self.base.progress((self.i * 100 + percent) / self.n)


def run_batch(paths, settings, feedback=None):
    """Same node settings for many files. A file that fails does not stop the others.

    Returns [(path, Result or None, error text or None), ...].
    """
    fb, out = feedback or Feedback(), []
    for i, path in enumerate(paths):
        fb.check()
        fb.info(f"[{i + 1}/{len(paths)}] {path}")
        data = asdict(settings)
        one = NodeSettings(**{**data, "routes": RouteSettings(**{**data["routes"], "lines": path, "layer": ""}), "report": ReportSettings(**data["report"])})
        try:
            out.append((path, run_nodes(one, _Share(fb, i, len(paths))), None))
        except JobError as e:
            fb.warning(f"{os.path.basename(path)}: {e}")
            out.append((path, None, str(e)))
    return out
