"""Command line: python -m line_node_processor <command> --help"""
import argparse
import glob
import os
import sys

from . import __version__
from .engine import (Cancelled, Feedback, JobError, LookupSettings, NodeSettings, ReportSettings, RouteSettings, run_batch,
                     run_lookup)
from .i18n import set_language


class _Print(Feedback):
    def __init__(self, quiet):
        self.quiet = quiet

    def info(self, text):
        if not self.quiet:
            print(text)

    def warning(self, text):
        print("WARNING: " + text, file=sys.stderr)


def _common(p, many=False):
    p.add_argument("lines", nargs="+" if many else None, help="line file(s); wildcards are allowed" if many else "route line file")
    p.add_argument("-o", "--out", required=True, help="output folder; every run gets a new subfolder")
    if not many:
        p.add_argument("--layer", default="", help="layer name, for files with several layers")
    p.add_argument("--crs", default="", help="coordinate system for files without one, such as EPSG:3826")
    p.add_argument("--group", default="", help="field with the route name")
    p.add_argument("--continuous", action="store_true", help="one continuous KP through each group")
    p.add_argument("--order", default="", help="field with the order of the lines in a group")
    p.add_argument("--restart-parts", action="store_true", help="restart KP at every part of a multipart line")
    p.add_argument("--kp-start", type=float, default=0.0, metavar="M")
    p.add_argument("--reverse", action="store_true", help="measure KP from the other end")
    p.add_argument("--shp", action="store_true", help="also write Shapefile")
    p.add_argument("--no-csv", action="store_true")
    p.add_argument("--no-gpkg", action="store_true")
    p.add_argument("--report", default="", metavar="html,pdf,xlsx", help="reports to write")
    p.add_argument("--title", default="")
    p.add_argument("--author", default="")
    p.add_argument("--notes", default="")
    p.add_argument("--report-language", choices=("zh", "en"), default="")
    p.add_argument("-q", "--quiet", action="store_true", help="print warnings and errors only")


def parser():
    p = argparse.ArgumentParser(prog="line_node_processor", description="KP (chainage) tools for lines. Run without a command to open the window.")
    p.add_argument("--version", action="version", version=__version__)
    p.add_argument("--language", choices=("zh", "en"), help="language of the messages")
    sub = p.add_subparsers(dest="command")
    n = sub.add_parser("nodes", help="create KP nodes along the lines of one or more files")
    _common(n, True)
    n.add_argument("--step", type=float, default=10.0, metavar="M", help="interval; 0 = original vertices only (default 10)")
    n.add_argument("--no-vertices", action="store_true", help="leave out the original vertices")
    n.add_argument("--no-align", action="store_true", help="measure intervals from the start KP instead of round KP values")
    n.add_argument("--dem", default="", help="elevation raster")
    n.add_argument("--band", type=int, default=1)
    n.add_argument("--earlier", action="append", default=[], metavar="RASTER", help="earlier raster to compare; repeat for more")
    n.add_argument("--analysis", action="store_true", help="add slope, turn angle and bend radius")
    n.add_argument("--window", type=float, default=10.0, metavar="M", help="length on each side for slope and radius (default 10)")
    n.add_argument("--no-attributes", action="store_true")
    n.add_argument("--decimals", type=int, default=3, choices=range(7), metavar="0-6")
    n.add_argument("--node-table", action="store_true", help="print the node table in HTML and PDF")
    for name, text in (("kp2points", "place points at KP values"), ("cut", "cut lines by KP range")):
        c = sub.add_parser(name, help=text)
        _common(c)
        c.add_argument("--kp", default="", help="KP list" if name == "kp2points" else "KP ranges, such as '0+500 - 1+200'")
        c.add_argument("--table", default="", help="CSV, Excel or vector file with KP values")
        c.add_argument("--kp-field", default="")
        if name == "cut":
            c.add_argument("--to-field", default="")
        else:
            c.add_argument("--dcc-field", default="")
        c.add_argument("--route-field", default="", help="field of the table with the route name")
        c.add_argument("--km", action="store_true", help="plain numbers are kilometres")
    k = sub.add_parser("points2kp", help="find KP and DCC of points")
    _common(k)
    k.add_argument("--points", required=True)
    k.add_argument("--points-crs", default="")
    k.add_argument("--route-field", default="")
    k.add_argument("--max-distance", type=float, default=0.0, metavar="M")
    return p


def main(argv=None):
    p = parser()
    a = p.parse_args(argv)
    if not a.command:
        from .gui.app import run
        return run()
    for stream in (sys.stdout, sys.stderr):  # Chinese names on a Windows console
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(errors="replace")
    set_language(a.language)
    kinds = {x.strip().lower() for x in a.report.split(",") if x.strip()}
    if kinds - {"html", "pdf", "xlsx"}:
        p.error("--report accepts html, pdf and xlsx")
    report = ReportSettings("html" in kinds, "pdf" in kinds, "xlsx" in kinds, a.title, a.author, a.notes, a.report_language)
    routes = RouteSettings("", "" if a.command == "nodes" else a.layer, a.crs, a.group, a.continuous, a.order, a.restart_parts, a.kp_start, a.reverse)
    files = {"csv": not a.no_csv, "gpkg": not a.no_gpkg, "shp": a.shp, "out": a.out}
    fb = _Print(a.quiet)
    try:
        if a.command == "nodes":
            paths = [x for pattern in a.lines for x in ([pattern] if os.path.exists(pattern) else sorted(glob.glob(pattern)) or [pattern])]
            done = run_batch(paths, NodeSettings(routes, report, a.step, not a.no_vertices, not a.no_align, a.decimals, a.dem, a.band, a.earlier, a.analysis,
                                                 a.window, not a.no_attributes, node_table=a.node_table, **files), fb)
            for path, result, error in done:
                print(f"FAILED {path}: {error}" if error else f"{result.count} nodes: {result.folder}")
            return 1 if any(e for _, _, e in done) else 0
        routes.lines = a.lines
        s = LookupSettings(a.command, routes, report, **files)
        if a.command == "points2kp":
            s.points, s.points_crs, s.max_distance = a.points, a.points_crs, a.max_distance
        else:
            s.text, s.table, s.kp_field, s.km = a.kp, a.table, a.kp_field, a.km
            s.to_field, s.dcc_field = getattr(a, "to_field", ""), getattr(a, "dcc_field", "")
        s.route_field = a.route_field
        result = run_lookup(s, fb)
        print(f"{result.count} results: {result.folder}")
        return 0
    except JobError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 1
    except (Cancelled, KeyboardInterrupt):
        return 130
