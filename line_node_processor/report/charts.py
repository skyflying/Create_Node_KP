"""Profile and plan charts as a list of drawing operations.

One layout feeds both the SVG in the HTML report and QPainter for the PDF, so the two
always look the same.
"""
import math
from html import escape

LIGHT = {"surface": "#ffffff", "ink": "#191919", "muted": "#666666", "grid": "#e4e4e4",
         "axis": "#b5b5b5", "series": "#257de0",
         "series2": "#f47230", "series3": "#00b894", "series4": "#f2a600"}
SLOTS = ("series", "series2", "series3", "series4")
MAX_POINTS = 1500


def nice_ticks(lo, hi, count):
    if hi <= lo:
        return [lo]
    raw = (hi - lo) / max(count, 1)
    mag = 10 ** math.floor(math.log10(raw))
    step = next(m * mag for m in (1, 2, 5, 10) if m * mag >= raw * 0.999)
    first = math.ceil(lo / step - 1e-9)
    out = []
    while first * step <= hi + step * 1e-9:
        out.append(first * step)
        first += 1
    return out


def _fmt(v, ticks):
    step = abs(ticks[1] - ticks[0]) if len(ticks) > 1 else 1
    dec = max(0, -math.floor(math.log10(step) + 1e-9)) if step else 0
    return f"{v + 0.0:,.{min(dec, 6)}f}"


def decimate(points, limit=MAX_POINTS):
    """Keep first, last, lowest and highest of each bucket, so peaks survive."""
    if len(points) <= limit:
        return points
    size = max(2, math.ceil(len(points) / (limit / 4)))
    out = []
    for i in range(0, len(points), size):
        b = points[i:i + size]
        keep = {0, len(b) - 1, min(range(len(b)), key=lambda j: b[j][1]), max(range(len(b)), key=lambda j: b[j][1])}
        out += [b[j] for j in sorted(keep)]
    return out


def profile(series, tr, ylabel, first_slot=0, zero=False, width=900, height=300):
    """series: [(name, [[(kp_m, value), ...], ...]), ...]. Returns (ops, geometry) or None if empty.

    A slot is one colour per raster, so a raster keeps its colour in every chart.
    """
    pts = [p for _, segments in series for s in segments for p in s]
    if not pts:
        return None
    x0, x1 = min(p[0] for p in pts) / 1000, max(p[0] for p in pts) / 1000
    y0, y1 = min(p[1] for p in pts), max(p[1] for p in pts)
    if x1 <= x0:
        return None
    if zero:
        y0, y1 = min(y0, 0.0), max(y1, 0.0)
    pad = (y1 - y0) * 0.08 or max(abs(y0) * 0.02, 0.5)
    y0, y1 = y0 - pad, y1 + pad
    yt, xt = nice_ticks(y0, y1, 5), nice_ticks(x0, x1, 8)
    ylab = [_fmt(v, yt) for v in yt]
    left, right, top, bottom = 24 + 7 * max(map(len, ylab)), width - 24, 34, height - 44

    def px(v):
        return left + (v - x0) / (x1 - x0) * (right - left)

    def py(v):
        return bottom - (v - y0) / (y1 - y0) * (bottom - top)
    ops = [("text", 4, 16, ylabel, "start", "muted", 12)]
    legend = [n for n, _ in series if n]
    if legend:
        x = right
        for i in range(len(series) - 1, -1, -1):
            name = series[i][0] if len(series[i][0]) <= 24 else series[i][0][:23] + "…"
            w = sum(12 if ord(c) > 0x2E80 else 7 for c in name)
            ops.append(("text", x, 16, name, "end", "ink", 12))
            ops.append(("line", x - w - 24, 12, x - w - 6, 12, SLOTS[first_slot + i], 3))
            x -= w + 40
    for v, lab in zip(yt, ylab):
        ops.append(("line", left, py(v), right, py(v), "grid", 1))
        ops.append(("text", left - 8, py(v) + 4, lab, "end", "muted", 12))
    ops.append(("line", left, bottom, right, bottom, "axis", 1))
    for v in xt:
        ops.append(("line", px(v), bottom, px(v), bottom + 4, "axis", 1))
        ops.append(("text", px(v), bottom + 19, _fmt(v, xt), "middle", "muted", 12))
    ops.append(("text", (left + right) / 2, height - 6, tr("KP (km)"), "middle", "muted", 12))
    if zero:
        ops.append(("line", left, py(0), right, py(0), "axis", 1))
    data = []
    for i in range(len(series) - 1, -1, -1):  # the first series ends up on top
        segments, slot = series[i][1], SLOTS[first_slot + i]
        share = max(8, int(MAX_POINTS / max(len(segments), 1)))
        mine = []
        for s in segments:
            d = decimate(s, share)
            mine += d
            line = [(px(k / 1000), py(z)) for k, z in d]
            if len(line) == 1:
                ops.append(("dot", line[0][0], line[0][1], 2.5, slot))
            else:
                ops.append(("poly", line, slot, 2))
        data = mine or data
    return ops, {"left": left, "right": right, "top": top, "bottom": bottom,
                 "points": [(round(px(k / 1000), 1), round(py(z), 1), k, z) for k, z in data]}


def plan(parts, tr, width=900, height=300):
    """Route in plan with equal scale on both axes, a scale bar and start/end marks."""
    pts = [p for s in parts for p in s]
    if len(pts) < 2:
        return None
    x0, x1 = min(p[0] for p in pts), max(p[0] for p in pts)
    y0, y1 = min(p[1] for p in pts), max(p[1] for p in pts)
    m = 34
    scale = min((width - 2 * m - 60) / max(x1 - x0, 1e-9), (height - 2 * m - 20) / max(y1 - y0, 1e-9))
    ox = (width - (x1 - x0) * scale) / 2
    oy = (height - 20 - (y1 - y0) * scale) / 2

    def p2(p):
        return ox + (p[0] - x0) * scale, height - 20 - oy - (p[1] - y0) * scale
    ops = []
    limit = max(8, int(4000 / len(parts)))
    for s in parts:
        stride = max(1, math.ceil(len(s) / limit))
        thin = s[::stride] + ([s[-1]] if (len(s) - 1) % stride else [])
        ops.append(("poly", [p2(p) for p in thin], "series", 2))
    (sx, sy), (ex, ey) = p2(parts[0][0]), p2(parts[-1][-1])
    ops += [("dot", sx, sy, 4.5, "series"), ("ring", ex, ey, 4.5, "series")]
    if math.dist((sx, sy), (ex, ey)) < 30:
        ops.append(("text", sx, sy - 10, tr("start") + " / " + tr("end"), "middle", "ink", 12))
    else:
        for x, y, other, word in ((sx, sy, ey, "start"), (ex, ey, sy, "end")):
            ops.append(("text", x, y - 10 if y <= other else y + 20, tr(word), "middle", "ink", 12))
    target = 150 / scale
    mag = 10 ** math.floor(math.log10(target))
    bar = max(k * mag for k in (1, 2, 5) if k * mag <= target * 1.0001)
    label = f"{bar / 1000:g} km" if bar >= 1000 else f"{bar:g} m"
    yb = height - 8
    ops += [("line", 8, yb, 8 + bar * scale, yb, "ink", 2), ("text", 14 + bar * scale, yb + 4, label, "start", "muted", 12)]
    nx = width - 16  # north arrow
    ops += [("line", nx, 40, nx, 16, "muted", 1.5), ("line", nx, 16, nx - 4, 24, "muted", 1.5),
            ("line", nx, 16, nx + 4, 24, "muted", 1.5), ("text", nx, 54, "N", "middle", "muted", 12)]
    return ops, {}


def to_svg(ops, width, height, label, extra=""):
    out = [f'<svg viewBox="0 0 {width} {height}" role="img" aria-label="{escape(label, True)}"{extra}>']
    for op in ops:
        k = op[0]
        if k == "line":
            _, a, b, c, d, col, w = op
            out.append(f'<line x1="{a:.1f}" y1="{b:.1f}" x2="{c:.1f}" y2="{d:.1f}" style="stroke:var(--{col})" stroke-width="{w}"/>')
        elif k == "poly":
            d = "M" + "L".join(f"{x:.1f},{y:.1f}" for x, y in op[1])
            out.append(f'<path d="{d}" fill="none" style="stroke:var(--{op[2]})" stroke-width="{op[3]}" stroke-linejoin="round" stroke-linecap="round"/>')
        elif k in ("dot", "ring"):
            fill = f"var(--{op[4]})" if k == "dot" else "var(--surface)"
            out.append(f'<circle cx="{op[1]:.1f}" cy="{op[2]:.1f}" r="{op[3]}" style="fill:{fill};stroke:var(--{op[4]})" stroke-width="2"/>')
        elif k == "text":
            _, x, y, s, anchor, col, size = op
            out.append(f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" font-size="{size}" style="fill:var(--{col})">{escape(s)}</text>')
    return "".join(out) + "</svg>"


def paint(ops, width, height, scale=3):
    """Same drawing as a QImage, for the PDF."""
    from PySide6.QtCore import QPointF, Qt
    from PySide6.QtGui import QColor, QFont, QFontMetricsF, QImage, QPainter, QPen, QPolygonF
    img = QImage(int(width * scale), int(height * scale), QImage.Format.Format_RGB32)
    img.fill(QColor(LIGHT["surface"]))
    p = QPainter(img)
    try:
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        p.scale(scale, scale)
        for op in ops:
            k = op[0]
            if k == "line":
                p.setPen(QPen(QColor(LIGHT[op[5]]), op[6]))
                p.drawLine(QPointF(op[1], op[2]), QPointF(op[3], op[4]))
            elif k == "poly":
                p.setBrush(Qt.BrushStyle.NoBrush)
                p.setPen(QPen(QColor(LIGHT[op[2]]), op[3], Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap, Qt.PenJoinStyle.RoundJoin))
                p.drawPolyline(QPolygonF([QPointF(x, y) for x, y in op[1]]))
            elif k in ("dot", "ring"):
                p.setPen(QPen(QColor(LIGHT[op[4]]), 2))
                p.setBrush(QColor(LIGHT[op[4]] if k == "dot" else LIGHT["surface"]))
                p.drawEllipse(QPointF(op[1], op[2]), op[3], op[3])
            elif k == "text":
                font = QFont("Microsoft JhengHei")
                font.setStyleHint(QFont.StyleHint.SansSerif)
                font.setPixelSize(op[6])
                p.setFont(font)
                p.setPen(QColor(LIGHT[op[5]]))
                w = QFontMetricsF(font, img).horizontalAdvance(op[3])
                x = op[1] - {"start": 0, "middle": w / 2, "end": w}[op[4]]
                p.drawText(QPointF(x, op[2]), op[3])
    finally:
        p.end()
    return img
