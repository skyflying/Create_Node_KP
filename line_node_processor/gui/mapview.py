"""Light map view for routes: wheel to zoom, drag to pan, double-click to fit."""
import math

import shapely
from PySide6.QtCore import QPointF, QRectF, QSize, Qt, Signal
from PySide6.QtGui import QColor, QFontMetricsF, QPainter, QPalette, QPen, QPolygonF
from PySide6.QtWidgets import QSizePolicy, QWidget

from ..core.kp import format_kp
from ..i18n import tr
from .profile import DARK, LIGHT


class MapView(QWidget):
    hovered = Signal(object)    # (x, y) in map units, or None
    clicked = Signal(object)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setMouseTracking(True)
        self.setMinimumSize(260, 160)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        self.routes, self.current, self.message = [], -1, ""
        self._shapes, self._cache, self._cache_level = [], [], None
        self.points, self.labels, self.sections = [], [], []
        self.marker = self.pointer = None
        self.scale, self.cx, self.cy = 1.0, 0.0, 0.0
        self.bounds = None
        self._press = self._moved = None
        self._fitted = True

    def sizeHint(self):
        return QSize(720, 420)

    def set_routes(self, routes, message="", keep_view=False):
        self.routes, self.message = routes, message
        self._shapes = [shapely.MultiLineString([c for _, c, _ in r.parts]) for r in routes]
        self._cache_level, self.marker, self.pointer = None, None, None
        self.points, self.labels, self.sections = [], [], []
        self.bounds = shapely.total_bounds(self._shapes) if self._shapes else None
        if not keep_view:
            self.fit()
        self.update()

    def set_current(self, i):
        self.current = i
        self.update()

    def set_results(self, geometry, labels):
        """Result of a run: points with KP labels, or the sections cut from the routes."""
        self.sections = [list(p.coords) for g in geometry if g.geom_type == "MultiLineString" for p in g.geoms]
        pts = [g for g in geometry if g.geom_type == "Point"] if len(labels) else []
        self.points = [(g.x, g.y) for g in pts]
        self.labels = list(labels) if len(pts) == len(labels) else []
        self.update()

    def set_marker(self, at, pointer=None):
        self.marker, self.pointer = at, pointer
        self.update()

    def fit(self):
        if self.bounds is None:
            return
        x0, y0, x1, y1 = self.bounds
        self.cx, self.cy = (x0 + x1) / 2, (y0 + y1) / 2
        self.scale = min(max(self.width() - 60, 50) / max(x1 - x0, 1e-6), max(self.height() - 60, 50) / max(y1 - y0, 1e-6))
        self._fitted = True
        self.update()

    def to_screen(self, x, y):
        return self.width() / 2 + (x - self.cx) * self.scale, self.height() / 2 - (y - self.cy) * self.scale

    def to_map(self, px, py):
        return self.cx + (px - self.width() / 2) / self.scale, self.cy - (py - self.height() / 2) / self.scale

    # ---- events ------------------------------------------------------
    def resizeEvent(self, e):
        if self._fitted:
            self.fit()

    def wheelEvent(self, e):
        if self.bounds is not None and e.angleDelta().y():
            p = e.position()
            x, y = self.to_map(p.x(), p.y())
            self.scale = min(max(self.scale * (1.25 if e.angleDelta().y() > 0 else 0.8), 1e-6), 1e4)
            nx, ny = self.to_map(p.x(), p.y())
            self.cx, self.cy = self.cx + x - nx, self.cy + y - ny
            self._fitted = False
            self.update()
        e.accept()

    def mousePressEvent(self, e):
        if e.button() == Qt.MouseButton.LeftButton:
            self._press, self._moved = e.position(), False

    def mouseMoveEvent(self, e):
        if self.bounds is None:
            return
        p = e.position()
        if self._press is not None and (self._moved or (p - self._press).manhattanLength() > 4):
            self.cx -= (p.x() - self._press.x()) / self.scale
            self.cy += (p.y() - self._press.y()) / self.scale
            self._press, self._moved, self._fitted = p, True, False
            self.update()
        elif self._press is None:
            self.hovered.emit(self.to_map(p.x(), p.y()))

    def mouseReleaseEvent(self, e):
        if e.button() == Qt.MouseButton.LeftButton:
            if self._press is not None and not self._moved and self.bounds is not None:
                self.clicked.emit(self.to_map(e.position().x(), e.position().y()))
            self._press = None

    def mouseDoubleClickEvent(self, e):
        self.fit()

    def leaveEvent(self, e):
        self.hovered.emit(None)

    # ---- drawing -----------------------------------------------------
    def _lines(self):
        """Lines thinned to what one screen pixel can show, kept until the zoom changes."""
        level = round(math.log2(self.scale) * 2)
        if level != self._cache_level:
            tol = 0.4 / 2 ** (level / 2)
            self._cache = []
            for shape in self._shapes:
                thin = [(g, shapely.simplify(g, tol, preserve_topology=False)) for g in shape.geoms]
                self._cache.append([list((g if t.is_empty else t).coords) for g, t in thin])
            self._cache_level = level
        return self._cache

    def paintEvent(self, _):
        pal = self.palette()
        base, ink = pal.color(QPalette.ColorRole.Base), pal.color(QPalette.ColorRole.Text)
        blue = QColor((DARK if base.lightness() < 128 else LIGHT)[0])

        def mix(t):
            return QColor(*(int(a + (b - a) * t) for a, b in zip(base.getRgb()[:3], ink.getRgb()[:3])))
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        p.fillRect(self.rect(), base)
        if self.bounds is None:
            p.setPen(mix(0.65))
            p.drawText(QRectF(self.rect()).adjusted(16, 16, -16, -16), int(Qt.AlignmentFlag.AlignCenter | Qt.TextFlag.TextWordWrap), self.message)
            return
        lines = self._lines()
        for i in [k for k in range(len(lines)) if k != self.current] + ([self.current] if 0 <= self.current < len(lines) else []):
            on = i == self.current
            p.setPen(QPen(blue if on else mix(0.4), 2.5 if on else 1.5, Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap, Qt.PenJoinStyle.RoundJoin))
            for part in lines[i]:
                p.drawPolyline(QPolygonF([QPointF(*self.to_screen(*c[:2])) for c in part]))
        p.setPen(QPen(QColor((DARK if base.lightness() < 128 else LIGHT)[1]), 5, Qt.PenStyle.SolidLine, Qt.PenCapStyle.FlatCap))
        for part in self.sections:
            p.drawPolyline(QPolygonF([QPointF(*self.to_screen(*c[:2])) for c in part]))
        fm, taken = QFontMetricsF(self.font()), []

        def label(x, y, text):
            box = QRectF(x + 4, y - fm.height() - 5, fm.horizontalAdvance(text), fm.height())
            if any(box.intersects(b) for b in taken) or not QRectF(self.rect()).contains(box):
                return
            taken.append(box.adjusted(-6, -3, 6, 3))
            p.fillRect(box.adjusted(-2, 0, 2, 0), QColor(base.red(), base.green(), base.blue(), 200))
            p.setPen(ink)
            p.drawText(QPointF(box.left(), box.top() + fm.ascent()), text)
        if self.points:
            self._draw_points(p, blue, base, label)
        elif 0 <= self.current < len(self.routes):
            self._draw_ticks(p, blue, base, label)
        self._draw_scale(p, ink, mix(0.65), fm)
        if self.marker:
            x, y = self.to_screen(*self.marker)
            red = QColor("#dc3c3d")
            if self.pointer:
                p.setPen(QPen(red, 1, Qt.PenStyle.DashLine))
                p.drawLine(QPointF(x, y), QPointF(*self.to_screen(*self.pointer)))
            p.setPen(QPen(base, 2))
            p.setBrush(red)
            p.drawEllipse(QPointF(x, y), 6, 6)

    def _draw_points(self, p, blue, base, label):
        rect, shown, last = QRectF(self.rect()), [], None
        for i, (x, y) in enumerate(self.points):
            sx, sy = self.to_screen(x, y)
            if not rect.contains(sx, sy) or (last and abs(sx - last[0]) + abs(sy - last[1]) < 5):
                continue
            last = (sx, sy)
            shown.append((sx, sy, i))
        p.setPen(QPen(base, 1))
        p.setBrush(blue)
        for sx, sy, _ in shown:
            p.drawEllipse(QPointF(sx, sy), 3, 3)
        if self.labels:
            for sx, sy, i in shown[::max(1, len(shown) // 60)]:
                label(sx, sy, self.labels[i])

    def _draw_ticks(self, p, blue, base, label):
        """Round KP values along the current route, about every 90 pixels."""
        route = self.routes[self.current]
        if route.length <= 0:
            return
        raw = max(90 / self.scale, route.length / 400)
        mag = 10 ** math.floor(math.log10(raw))
        step = next(m * mag for m in (1, 2, 5, 10) if m * mag >= raw * 0.999)
        k = math.ceil(route.kp_start / step - 1e-9)
        while k * step <= route.kp_start + route.length + 1e-6:
            pos = route.point_at(k * step - route.kp_start)
            if pos:
                x, y = self.to_screen(pos[0], pos[1])
                if -20 < x < self.width() + 20 and -20 < y < self.height() + 20:
                    p.setPen(QPen(blue, 2))
                    p.setBrush(base)
                    p.drawEllipse(QPointF(x, y), 3.5, 3.5)
                    label(x, y, format_kp(k * step, 0 if step >= 1 else 1, ""))
            k += 1

    def _draw_scale(self, p, ink, muted, fm):
        target = 130 / self.scale
        mag = 10 ** math.floor(math.log10(target))
        bar = max(m * mag for m in (1, 2, 5) if m * mag <= target * 1.0001)
        y = self.height() - 12
        p.setPen(QPen(ink, 2))
        p.drawLine(QPointF(12, y), QPointF(12 + bar * self.scale, y))
        p.setPen(muted)
        p.drawText(QPointF(20 + bar * self.scale, y + fm.ascent() / 2 - 2), f"{bar / 1000:g} km" if bar >= 1000 else f"{bar:g} m")


def empty_message():
    return tr("Open or drop a line file to start.")
