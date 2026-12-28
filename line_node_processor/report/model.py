"""Plain data handed from the calculation to every report writer."""


class RouteReport:
    def __init__(self, name, group, lines, stats, gaps, columns, rows, profile, plan):
        self.name, self.group, self.lines, self.stats, self.gaps = name, group, lines, stats, gaps
        self.columns, self.rows = columns, rows      # full node table, rounded as written
        self.profile = profile                       # [[(kp, elev), ...], ...] one list per unbroken run
        self.plan = plan                             # [[(x, y), ...], ...] one list per part
        self.compare = []                            # Compare per earlier raster, in input order


class Compare:
    """Main raster minus an earlier one along a route."""

    def __init__(self, name, nodes, index, runs):
        self.name = name
        self.profile = runs(lambda n: n.compare[index])
        self.diff = runs(lambda n: None if n.elev is None or n.compare[index] is None else n.elev - n.compare[index])
        pts = [p for r in self.diff for p in r]
        self.count = len(pts)
        self.lowest = min(pts, key=lambda p: p[1]) if pts else None      # (kp, value)
        self.highest = max(pts, key=lambda p: p[1]) if pts else None
        self.mean = _mean(self.diff)


def _mean(runs):
    """Length-weighted mean, so closely spaced vertices do not count more."""
    area = length = 0.0
    for r in runs:
        for (k0, v0), (k1, v1) in zip(r, r[1:]):
            area += (v0 + v1) / 2 * (k1 - k0)
            length += k1 - k0
    return area / length if length > 0 else None


class Table:
    """A titled table. print_columns: how many leading columns fit the PDF (None = all)."""

    def __init__(self, title, columns, rows, print_columns=None):
        self.title, self.columns, self.rows, self.print_columns = title, columns, rows, print_columns


class ReportData:
    def __init__(self, title, author, notes, created, software, settings, routes, warnings,
                 has_elevation, decimals, node_table):
        self.title, self.author, self.notes, self.created = title, author, notes, created
        self.software, self.settings, self.routes = software, settings, routes
        self.warnings, self.has_elevation = warnings, has_elevation
        self.decimals, self.node_table = decimals, node_table
        self.tables = []             # extra Table objects, shown after the summary
        self.methods = None          # own method notes (English keys) for reports without routes
        self.window = 0.0
        self.analysis = False

    @property
    def total2d(self):
        return sum(r.stats.length2d for r in self.routes)

    @property
    def total3d(self):
        return sum(r.stats.length3d for r in self.routes) if self.has_elevation else None

    @property
    def total_nodes(self):
        return sum(r.stats.nodes for r in self.routes)


#: Node columns shown in the printed table (HTML/PDF); Excel and CSV carry every column.
PRINT_COLUMNS = [("KP_Text", "KP"), ("Node_Type", "Type"), ("Easting", "Easting"),
                 ("Northing", "Northing"), ("Elevation", "Elevation"),
                 ("Distance", "Distance"), ("Azimuth", "Azimuth")]


def summary_table(data, tr):
    """(headers, rows, total_row); numbers stay numbers, None means not applicable."""
    head = ["Route", "Lines", "Nodes", "From KP", "To KP", "2D length (m)"]
    if data.has_elevation:
        head += ["3D length (m)", "3D − 2D (m)", "Lowest elevation (m)", "at KP",
                 "Highest elevation (m)", "at KP", "Nodes without elevation"]
    head.append("Gaps")
    rows = []
    for r in data.routes:
        s = r.stats
        row = [r.name, r.lines, s.nodes, ("kp", s.kp_from), ("kp", s.kp_to), s.length2d]
        if data.has_elevation:
            row += [s.length3d, s.length3d - s.length2d, s.elev_min, ("kp", s.kp_min),
                    s.elev_max, ("kp", s.kp_max), s.missing]
        rows.append(row + [len(r.gaps)])
    total = [tr("Total"), sum(r.lines for r in data.routes), data.total_nodes, None, None, data.total2d]
    if data.has_elevation:
        total += [data.total3d, data.total3d - data.total2d, None, None, None, None,
                  sum(r.stats.missing for r in data.routes)]
    total.append(sum(len(r.gaps) for r in data.routes))
    return [tr(h) for h in head], rows, total


def method_notes(data, tr):
    if data.methods is not None:
        return [tr(n) for n in data.methods]
    notes = ["KP and 2D length are measured along the line in the plane of the coordinate system; no map scale factor correction is applied."]
    if data.has_elevation:
        notes += ["3D length adds the elevation difference between consecutive nodes, so it depends on the interval. Where an elevation is missing, the 2D length is used.",
                  "Elevation is the value of the raster cell under the node, in the vertical datum of the raster."]
    notes.append("Azimuth is the grid azimuth from the previous node to the current one (0° = grid north).")
    out = [tr(n) for n in notes]
    if data.analysis:
        out.append(tr("Slope is the elevation change over {w:g} m on each side of the node (less at route ends); positive means rising towards higher KP.", w=data.window)
                   if data.has_elevation else "")
        out.append(tr("Bend radius is the circle through the node and the points {w:g} m before and after it; it depends on this distance and on how densely the line was digitised. Turn angle is the change of direction at an original vertex, positive to the right.", w=data.window))
    if any(r.compare for r in data.routes):
        out.append(tr("Elevation difference = main raster − earlier raster; negative means the surface is now lower. Differences in datum or survey accuracy are included."))
    return [n for n in out if n]


def analysis_tables(data, tr):
    out = []
    if data.analysis:
        cols = [tr("Route")] + ([tr("Steepest slope (°)"), tr("at KP")] if data.has_elevation else []) + \
            [tr("Smallest bend radius (m)"), tr("at KP"), tr("Sharpest turn (°)"), tr("at KP")]
        rows = []
        for r in data.routes:
            s, row = r.stats, [r.name]
            for item in ([s.slope_max] if data.has_elevation else []) + [s.radius_min, s.turn_max]:
                row += [item[0], ("kp", item[1])] if item else [None, ("kp", None)]
            rows.append(row)
        out.append(Table(tr("Slope and bends"), cols, rows))
    if any(r.compare for r in data.routes):
        cols = [tr(c) for c in ("Route", "Earlier raster", "Nodes compared", "Mean difference (m)", "Largest lowering (m)", "at KP", "Largest rise (m)", "at KP")]
        rows = []
        for r in data.routes:
            for c in r.compare:
                low = c.lowest if c.lowest and c.lowest[1] < 0 else None
                high = c.highest if c.highest and c.highest[1] > 0 else None
                rows.append([r.name, c.name, c.count, c.mean, low[1] if low else None, ("kp", low[0] if low else None),
                             high[1] if high else None, ("kp", high[0] if high else None)])
        out.append(Table(tr("Elevation difference"), cols, rows))
    return out


#: Up to this many earlier rasters are drawn; every one is in the tables and data files.
MAX_DRAWN = 3


def route_charts(route, data, tr):
    """[(title, ops, geometry, note, describe)]; describe(kp) gives the hover text."""
    from ..core.kp import format_kp
    from . import charts
    out = []
    drawn = route.compare[:MAX_DRAWN]
    if data.has_elevation:
        series = [(tr("Main raster") if drawn else "", route.profile)] + [(c.name, c.profile) for c in drawn]
        look = [{round(k, 6): v for run in runs for k, v in run} for _, runs in series]

        def describe(kp):
            vals = [(n, d.get(round(kp, 6))) for (n, _), d in zip(series, look)]
            return format_kp(kp) + " · " + " · ".join((f"{n} " if n else "") + ("–" if v is None else f"{v:,.2f} m") for n, v in vals)
        made = charts.profile(series, tr, tr("Elevation (m)"))
        if made:
            out.append((tr("Elevation profile"), *made, tr("Vertical scale is exaggerated. Breaks in the line mark missing elevation or gaps."), describe))
        if drawn:
            dl = [{round(k, 6): v for run in c.diff for k, v in run} for c in drawn]

            def describe_diff(kp):
                return format_kp(kp) + " · " + " · ".join(f"{c.name} " + ("–" if d.get(round(kp, 6)) is None else f"{d[round(kp, 6)]:+,.2f} m") for c, d in zip(drawn, dl))
            made = charts.profile([(c.name, c.diff) for c in drawn], tr, tr("Elevation difference (m)"), first_slot=1, zero=True)
            if made:
                out.append((tr("Elevation difference"), *made, tr("Main raster − earlier raster; below zero the surface is now lower."), describe_diff))
        if len(route.compare) > MAX_DRAWN:
            t = out[-1] if out else None
            if t:
                out[-1] = t[:3] + (t[3] + " " + tr("Only the first {n} earlier rasters are drawn.", n=MAX_DRAWN),) + t[4:]
    pl = charts.plan(route.plan, tr)
    if pl:
        out.append((tr("Plan view"), *pl, "", None))
    return out


def check_lines(data, tr):
    if data.warnings:
        return list(data.warnings)
    if data.methods is not None:
        return [tr("No problems found.")]
    return [tr("No problems found: no gaps and no missing elevations." if data.has_elevation else "No gaps found.")]
