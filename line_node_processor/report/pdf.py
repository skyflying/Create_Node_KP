"""A4 PDF report, laid out by Qt's text engine. No extra Python package needed."""
from html import escape

from PySide6.QtCore import QRectF, QSizeF, QUrl, Qt
from PySide6.QtGui import QColor, QFont, QImage, QPageSize, QPainter, QPdfWriter, QTextDocument

from ..core.kp import format_kp
from . import charts
from .html import cell, print_rows
from .model import PRINT_COLUMNS, check_lines, method_notes, route_charts, summary_table

DPI = 96.0
PAGE_W, PAGE_H = 210 / 25.4 * DPI, 297 / 25.4 * DPI
MARGIN = 16 / 25.4 * DPI
BODY_W, BODY_H = PAGE_W - 2 * MARGIN, PAGE_H - 2 * MARGIN - 18

CSS = """h1{font-size:18pt} h2{font-size:13pt} h3{font-size:11pt} td,th{font-size:8.5pt} .m{color:#666666} ul{margin-top:4px;margin-bottom:4px} h2{margin-top:12px;margin-bottom:4px}"""


def _table(head, rows, num_from=1, bold_last=False, pad=3):
    o = [f'<table width="100%" cellspacing="0" cellpadding="{pad}" border="0"><thead><tr>']
    for i, h in enumerate(head):
        o.append(f'<th align="{"right" if i >= num_from else "left"}" bgcolor="#eef1f4">{escape(h)}</th>')
    o.append("</tr></thead>")
    for ri, row in enumerate(rows):
        bg = ' bgcolor="#f8f9fa"' if ri % 2 else ""
        o.append("<tr>")
        for i, t in enumerate(row):
            t = escape(t)
            if bold_last and ri == len(rows) - 1:
                t = f"<b>{t}</b>"
            o.append(f'<td align="{"right" if i >= num_from else "left"}"{bg}>{t}</td>')
        o.append("</tr>")
    return "".join(o) + "</table>"


def write_pdf(path, data, tr, is_cancelled=lambda: False):
    d = data.decimals
    doc = QTextDocument()
    ref = QImage(8, 8, QImage.Format.Format_RGB32)      # fixes layout at 96 dpi on every platform
    ref.setDotsPerMeterX(round(DPI / 0.0254))
    ref.setDotsPerMeterY(round(DPI / 0.0254))
    doc.documentLayout().setPaintDevice(ref)
    font = QFont("Microsoft JhengHei")
    font.setStyleHint(QFont.StyleHint.SansSerif)
    font.setPointSizeF(9.5)
    doc.setDefaultFont(font)
    doc.setDocumentMargin(0)
    doc.setDefaultStyleSheet(CSS)
    doc.setPageSize(QSizeF(BODY_W, BODY_H))

    o = [f"<h1>{escape(data.title)}</h1>"]
    meta = [f'{tr("Generated")} {data.created}'] + ([f'{tr("Prepared by")} {data.author}'] if data.author else [])
    o.append(f'<p class="m">{escape(" · ".join(meta))}</p>')
    if data.notes:
        o.append("<p>" + escape(data.notes).replace("\n", "<br>") + "</p>")

    if data.routes:
        head, rows, total = summary_table(data, tr)
        rows = rows + ([total] if len(rows) > 1 else [])
        text = [[("" if v is None and ri == len(data.routes) else cell(v, d)[0]) for v in row] for ri, row in enumerate(rows)]
        o.append(f'<h2>{escape(tr("Summary"))}</h2>')
        if data.has_elevation:  # 14 columns do not fit A4 upright: lengths first, elevations below
            first, second = [0, 1, 2, 3, 4, 5, 6, 7], [0, 8, 9, 10, 11, 12, 13]
            o.append(_table([head[i] for i in first], [[r[i] for i in first] for r in text], bold_last=len(data.routes) > 1))
            o.append("<p></p>" + _table([head[i] for i in second], [[r[i] for i in second] for r in text], bold_last=len(data.routes) > 1))
        else:
            o.append(_table(head, text, bold_last=len(data.routes) > 1))

    o.append(f'<h2>{escape(tr("Checks"))}</h2><ul>' + "".join(f"<li>{escape(x)}</li>" for x in check_lines(data, tr)) + "</ul>")
    for t in data.tables:
        n = t.print_columns or len(t.columns)
        o.append(f"<h2>{escape(t.title)}</h2>")
        if n < len(t.columns):
            o.append(f'<p class="m">{escape(tr("Showing the first {n} of {total} columns. The HTML and Excel reports have all of them.", n=n, total=len(t.columns)))}</p>')
        o.append(_table(t.columns[:n], [[cell(v, d)[0] for v in r[:n]] for r in t.rows]))
    o.append(f'<h2>{escape(tr("Settings"))}</h2>')
    o.append(_table(["", ""], [], 9, pad=1).replace('<thead><tr><th align="left" bgcolor="#eef1f4"></th><th align="left" bgcolor="#eef1f4"></th></tr></thead>',
             "".join(f'<tr><td width="32%" class="m">{escape(k)}</td><td>{escape(v)}</td></tr>' for k, v in data.settings + [(tr("Software"), data.software)])))
    o.append(f'<h2>{escape(tr("How values are calculated"))}</h2><ul>' + "".join(f"<li>{escape(n)}</li>" for n in method_notes(data, tr)) + "</ul>")

    for i, r in enumerate(data.routes):
        if is_cancelled():
            return False
        s = r.stats
        o.append(f'<h2 style="page-break-before:always">{escape(r.name)}</h2><p class="m">{escape(format_kp(s.kp_from))} – {escape(format_kp(s.kp_to, prefix=""))} · {s.length2d:,.{d}f} m</p>')
        made = route_charts(r, data, tr)
        height = 300 if len(made) < 3 else 250
        for ci, (title, ops, _, note, _) in enumerate(made):
            url = f"chart://r{i}c{ci}"
            kind = QTextDocument.ResourceType.ImageResource
            doc.addResource(getattr(kind, "value", kind), QUrl(url), charts.paint(ops, 900, 300))
            h = int(BODY_W * height / 900)
            o.append(f'<p><b>{escape(title)}</b><br><img src="{url}" width="{int(h * 3)}" height="{h}"></p>')
            if note:
                o.append(f'<p class="m">{escape(note)}</p>')
        if data.node_table:
            o.append(f'<h3>{escape(tr("Node table"))}</h3>')
            o.append(_table([tr(h) for _, h in PRINT_COLUMNS], [[t for t, _ in row] for row in print_rows(r, d, tr)], 2))
    doc.setHtml("".join(o))

    writer = QPdfWriter(path)
    writer.setPageSize(QPageSize(QPageSize.PageSizeId.A4))
    writer.setResolution(300)
    writer.setTitle(data.title)
    writer.setCreator(data.software)
    try:
        from PySide6.QtCore import QMarginsF
        writer.setPageMargins(QMarginsF(0, 0, 0, 0))
    except TypeError:
        pass
    p = QPainter()
    if not p.begin(writer):
        raise OSError("cannot open file for writing")
    try:
        pages = doc.pageCount()
        small = QFont(font)
        small.setPointSizeF(8)
        for n in range(pages):
            if is_cancelled():
                return False
            if n:
                writer.newPage()
            p.save()
            p.scale(300 / DPI, 300 / DPI)
            p.save()
            p.translate(MARGIN, MARGIN - n * BODY_H)
            doc.drawContents(p, QRectF(0, n * BODY_H, BODY_W, BODY_H))
            p.restore()
            small.setPixelSize(11)
            p.setFont(small)
            p.setPen(QColor("#666666"))
            foot = QRectF(MARGIN, PAGE_H - MARGIN - 8, BODY_W, 16)
            p.drawText(foot, int(Qt.AlignmentFlag.AlignLeft), data.title[:70])
            p.drawText(foot, int(Qt.AlignmentFlag.AlignRight), tr("Page {page} of {pages}", page=n + 1, pages=pages))
            p.restore()
    finally:
        p.end()
    return True
