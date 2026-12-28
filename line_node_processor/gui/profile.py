"""Interactive elevation profile: zoom with the wheel, pan by dragging, hover for KP."""
from bisect import bisect_left

from PySide6.QtCore import QPointF, QRectF, QSize, Qt, Signal
from PySide6.QtGui import QColor, QFontMetricsF, QPainter, QPalette, QPen, QPolygonF
from PySide6.QtWidgets import QSizePolicy, QWidget

from ..core.kp import format_kp
from ..i18n import tr
from ..report.charts import _fmt, decimate, nice_ticks

LIGHT = ("#257de0", "#f47230", "#00b894", "#f2a600")
DARK = ("#338ced", "#e76624", "#00a888", "#d28e05")


class ProfileWidget(QWidget):
    kpHovered = Signal(object)   # float KP, or None when the pointer leaves

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setMouseTracking(True)
        self.setMinimumHeight(150)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        self.series, self.message, self.cursor_kp = [], "", None
        self.full = self.view = None
        self._drag = None

    def sizeHint(self):
        return QSize(700, 230)

    def set_data(self, series, message=""):
        """series: [(name, [[(kp, value), ...], ...]), ...]"""
        self.series = [(n, runs) for n, runs in series if any(runs)]
        self.message, self.cursor_kp = message, None
        kps = [p[0] for _, runs in self.series for r in runs for p in (r[0], r[-1])]
        self.full = (min(kps), max(kps)) if kps and max(kps) > min(kps) else None
        self.view = self.full
        self.update()

    def set_cursor(self, kp):
        self.cursor_kp = kp
        self.update()

    def reset_view(self):
        self.view = self.full
        self.update()

    def zoom(self, factor, centre):
        if not self.view:
            return
        a, b = self.view
        width = max(min((b - a) * factor, self.full[1] - self.full[0]), 1.0)
        a = centre - (centre - a) / (b - a) * width
        self._show(a, width)

    def _show(self, a, width):
        a = min(max(a, self.full[0]), self.full[1] - width)
        self.view = (a, a + width)
        self.update()

    def values_at(self, kp):
        """[(name, value or None)] interpolated between nodes; None across a break."""
        out = []
        for name, runs in self.series:
            v = None
            for r in runs:
                if r[0][0] <= kp <= r[-1][0]:
                    i = max(1, bisect_left(r, (kp,)))
                    if len(r) == 1:
                        v = r[0][1]
                    else:
                        i = min(i, len(r) - 1)
                        (k0, v0), (k1, v1) = r[i - 1], r[i]
                        v = v0 if k1 == k0 else v0 + (v1 - v0) * (kp - k0) / (k1 - k0)
                    break
            out.append((name, v))
        return out

    # ---- geometry ----------------------------------------------------
    def _plot(self):
        left = 18 + max(QFontMetricsF(self.font()).horizontalAdvance("-0,000.0"), 40)
        return QRectF(left, 30, max(self.width() - left - 16, 10), max(self.height() - 30 - 26, 10))

    def _kp_at(self, x):
        r = self._plot()
        return self.view[0] + (x - r.left()) / r.width() * (self.view[1] - self.view[0])

    # ---- events ------------------------------------------------------
    def mouseMoveEvent(self, e):
        if not self.view:
            return
        x = e.position().x()
        if self._drag is not None:
            x0, a = self._drag
            width = self.view[1] - self.view[0]
            self._show(a - (x - x0) / self._plot().width() * width, width)
            return
        kp = self._kp_at(x)
        kp = kp if self.view[0] <= kp <= self.view[1] else None
        self.set_cursor(kp)
        self.kpHovered.emit(kp)

    def mousePressEvent(self, e):
        if self.view and e.button() == Qt.MouseButton.LeftButton:
            self._drag = (e.position().x(), self.view[0])

    def mouseReleaseEvent(self, e):
        self._drag = None

    def mouseDoubleClickEvent(self, e):
        self.reset_view()

    def leaveEvent(self, e):
        self.set_cursor(None)
        self.kpHovered.emit(None)

    def wheelEvent(self, e):
        if self.view and e.angleDelta().y():
            self.zoom(0.8 if e.angleDelta().y() > 0 else 1.25, self._kp_at(e.position().x()))
        e.accept()

    # ---- drawing -----------------------------------------------------
    def paintEvent(self, _):
        pal = self.palette()
        base, ink = pal.color(QPalette.ColorRole.Base), pal.color(QPalette.ColorRole.Text)
        dark = base.lightness() < 128
        colours = DARK if dark else LIGHT

        def mix(t):
            return QColor(*(int(base_c + (ink_c - base_c) * t) for base_c, ink_c in zip(base.getRgb()[:3], ink.getRgb()[:3])))
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        p.fillRect(self.rect(), base)
        if not self.view:
            p.setPen(mix(0.65))
            p.drawText(QRectF(self.rect()).adjusted(12, 12, -12, -12), int(Qt.AlignmentFlag.AlignCenter | Qt.TextFlag.TextWordWrap), self.message)
            return
        r, (a, b) = self._plot(), self.view
        shown = []
        for name, runs in self.series:
            clipped = []
            for run in runs:
                i, j = bisect_left(run, (a,)), bisect_left(run, (b, float("inf")))
                seg = run[max(i - 1, 0):j + 1]
                if seg and seg[-1][0] >= a and seg[0][0] <= b:
                    clipped.append(seg)
            shown.append(clipped)
        vals = [v for runs in shown for s in runs for _, v in s]
        fm = QFontMetricsF(self.font())
        if vals:
            lo, hi = min(vals), max(vals)
            pad = (hi - lo) * 0.08 or 0.5
            lo, hi = lo - pad, hi + pad
        else:
            lo, hi = 0.0, 1.0

        def px(k):
            return r.left() + (k - a) / (b - a) * r.width()

        def py(v):
            return r.bottom() - (v - lo) / (hi - lo) * r.height()
        yt, xt = nice_ticks(lo, hi, max(2, int(r.height() / 40))), nice_ticks(a / 1000, b / 1000, max(2, int(r.width() / 90)))
        for v in yt:
            p.setPen(QPen(mix(0.12), 1))
            p.drawLine(QPointF(r.left(), py(v)), QPointF(r.right(), py(v)))
            t = _fmt(v, yt)
            p.setPen(mix(0.65))
            p.drawText(QPointF(r.left() - 8 - fm.horizontalAdvance(t), py(v) + fm.ascent() / 2 - 1), t)
        p.setPen(QPen(mix(0.35), 1))
        p.drawLine(r.bottomLeft(), r.bottomRight())
        p.setPen(mix(0.65))
        for v in xt:
            t = _fmt(v, xt)
            p.drawText(QPointF(px(v * 1000) - fm.horizontalAdvance(t) / 2, r.bottom() + 4 + fm.ascent()), t)
        p.save()
        p.setClipRect(r.adjusted(0, -4, 0, 4))
        for i in range(len(shown) - 1, -1, -1):
            p.setPen(QPen(QColor(colours[i % 4]), 2, Qt.PenStyle.SolidLine, Qt.PenCapStyle.RoundCap, Qt.PenJoinStyle.RoundJoin))
            for s in shown[i]:
                pts = [QPointF(px(k), py(v)) for k, v in decimate(s)]
                p.drawPolyline(QPolygonF(pts)) if len(pts) > 1 else p.drawPoint(pts[0])
        p.restore()
        # header: values under the cursor, or the legend and axis names
        kp = self.cursor_kp
        items = self.values_at(kp) if kp is not None else [(n, None) for n, _ in self.series]
        head = format_kp(kp) if kp is not None else tr("Elevation (m)") + " / " + tr("KP (km)")
        p.setPen(ink if kp is not None else mix(0.65))
        p.drawText(QPointF(8, 6 + fm.ascent()), head)
        x = 8 + max(fm.horizontalAdvance(head), fm.horizontalAdvance("KP 000+000.0")) + 24
        for i, (name, v) in enumerate(items):
            label = fm.elidedText(name, Qt.TextElideMode.ElideRight, 180)
            text = label if kp is None else f"{label}  " + ("–" if v is None else f"{v:,.2f} m")
            p.setPen(QPen(QColor(colours[i % 4]), 3))
            p.drawLine(QPointF(x, 6 + fm.ascent() / 2 + 1), QPointF(x + 16, 6 + fm.ascent() / 2 + 1))
            p.setPen(ink)
            p.drawText(QPointF(x + 22, 6 + fm.ascent()), text)
            x += 22 + fm.horizontalAdvance(text) + 22
        if kp is not None and a <= kp <= b:
            p.setPen(QPen(mix(0.5), 1))
            p.drawLine(QPointF(px(kp), r.top()), QPointF(px(kp), r.bottom()))
            for i, (_, v) in enumerate(items):
                if v is not None and lo <= v <= hi:
                    p.setPen(QPen(base, 2))
                    p.setBrush(QColor(colours[i % 4]))
                    p.drawEllipse(QPointF(px(kp), py(v)), 5, 5)
