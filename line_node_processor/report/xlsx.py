"""Excel workbook written with the standard library only (QGIS does not always ship openpyxl).

Sheets: summary, settings, then one per route with every node and a native profile chart.
"""
import re
import zipfile
from html import escape

from ..core.naming import UniqueNames
from .model import check_lines, method_notes, summary_table

MAX_ROWS = 1048576
_BAD = re.compile("[\x00-\x08\x0b\x0c\x0e-\x1f\ud800-\udfff\ufffe\uffff]")
TEXT, HEAD, INT, NUM, TITLE, BOLD_NUM, BOLD, KP, COORD, BOLD_INT = range(10)
MAIN = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
REL = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
PKG = "http://schemas.openxmlformats.org/package/2006"
HDR = '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'


def quoteattr(text):
    return '"' + escape(text) + '"'


def col(i):
    s = ""
    i += 1
    while i:
        i, r = divmod(i - 1, 26)
        s = chr(65 + r) + s
    return s


def _cell(ref, v, style):
    if v is None or v == "":
        return f'<c r="{ref}" s="{style}"/>' if style else ""
    if isinstance(v, bool):
        return f'<c r="{ref}" t="b"><v>{int(v)}</v></c>'
    if isinstance(v, (int, float)) and v == v and abs(v) != float("inf"):
        return f'<c r="{ref}" s="{style}"><v>{v!r}</v></c>'
    text = escape(_BAD.sub("", str(v))[:32767])
    return f'<c r="{ref}" s="{style}" t="inlineStr"><is><t xml:space="preserve">{text}</t></is></c>'


def _width(texts):
    w = 0
    for t in texts:
        w = max(w, sum(2 if ord(c) > 0x2E80 else 1 for c in str(t)))
    return min(max(w + 3, 9), 60)


def _styles(decimals):
    n = "#,##0" + ("." + "0" * decimals if decimals else "")
    c = "0" + ("." + "0" * decimals if decimals else "")
    kp = r'0\+000.0'
    fmts = f'<numFmt numFmtId="164" formatCode={quoteattr(n)}/><numFmt numFmtId="165" formatCode={quoteattr(kp)}/><numFmt numFmtId="166" formatCode={quoteattr(c)}/>'
    f = '<name val="Microsoft JhengHei"/><family val="2"/>'
    xf = [(0, 0, 0), (0, 1, 2), (3, 0, 0), (164, 0, 0), (0, 2, 0), (164, 1, 0), (0, 1, 0), (165, 0, 0), (166, 0, 0), (3, 1, 0)]
    xfs = "".join(
        f'<xf numFmtId="{a}" fontId="{b}" fillId="{c2}" borderId="0" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1"'
        + ('><alignment horizontal="center" vertical="center" wrapText="1"/></xf>' if i == HEAD else "/>") for i, (a, b, c2) in enumerate(xf))
    return (f'{HDR}<styleSheet xmlns="{MAIN}"><numFmts count="3">{fmts}</numFmts>'
            f'<fonts count="3"><font><sz val="10"/>{f}</font><font><b/><sz val="10"/>{f}</font><font><b/><sz val="15"/>{f}</font></fonts>'
            '<fills count="3"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/></fill>'
            '<fill><patternFill patternType="solid"><fgColor rgb="FFE8EEF5"/><bgColor indexed="64"/></patternFill></fill></fills>'
            '<borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders>'
            '<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>'
            f'<cellXfs count="{len(xf)}">{xfs}</cellXfs><cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles></styleSheet>')


def _sheet(rows, widths, freeze=None, filt=None, landscape=True, drawing=False, merge=None):
    """rows: iterable of [(value, style), ...]."""
    yield f'{HDR}<worksheet xmlns="{MAIN}" xmlns:r="{REL}"><sheetPr><pageSetUpPr fitToPage="1"/></sheetPr><sheetViews><sheetView workbookViewId="0" showGridLines="0">'
    if freeze:
        yield f'<pane ySplit="{freeze}" topLeftCell="A{freeze + 1}" activePane="bottomLeft" state="frozen"/>'
    yield '</sheetView></sheetViews><cols>'
    for i, w in enumerate(widths):
        yield f'<col min="{i + 1}" max="{i + 1}" width="{w}" customWidth="1"/>'
    yield "</cols><sheetData>"
    for ri, row in enumerate(rows, 1):
        yield f'<row r="{ri}">' + "".join(_cell(f"{col(ci)}{ri}", v, s) for ci, (v, s) in enumerate(row)) + "</row>"
    yield "</sheetData>"
    if filt:
        yield f'<autoFilter ref="{filt}"/>'
    yield f'<pageMargins left="0.5" right="0.5" top="0.6" bottom="0.6" header="0.3" footer="0.3"/><pageSetup paperSize="9" orientation="{"landscape" if landscape else "portrait"}" fitToWidth="1" fitToHeight="0"/>'
    yield '<headerFooter><oddFooter>&amp;L&amp;A&amp;R&amp;P / &amp;N</oddFooter></headerFooter>'
    if drawing:
        yield '<drawing r:id="rId1"/>'
    yield "</worksheet>"


def _chart(sheet, kp_col, z_col, last, title, xt, yt, xr):
    q = "'" + sheet.replace("'", "''") + "'"

    def txt(s, sz):
        return (f'<c:title><c:tx><c:rich><a:bodyPr/><a:p><a:pPr><a:defRPr sz="{sz}" b="0"/></a:pPr><a:r><a:rPr lang="zh-TW" sz="{sz}" b="0"/><a:t>{escape(_BAD.sub("", s))}</a:t></a:r></a:p></c:rich></c:tx><c:overlay val="0"/></c:title>')

    def ref(c):
        return f"<c:numRef><c:f>{escape(q)}!${c}$2:${c}${last}</c:f></c:numRef>"
    grid = '<c:majorGridlines><c:spPr><a:ln w="6350"><a:solidFill><a:srgbClr val="E4E4E4"/></a:solidFill></a:ln></c:spPr></c:majorGridlines>'
    return (f'{HDR}<c:chartSpace xmlns:c="http://schemas.openxmlformats.org/drawingml/2006/chart" xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main">'
            f'<c:chart>{txt(title, 1200)}<c:autoTitleDeleted val="0"/><c:plotArea><c:layout/><c:scatterChart><c:scatterStyle val="lineMarker"/><c:varyColors val="0"/>'
            '<c:ser><c:idx val="0"/><c:order val="0"/><c:spPr><a:ln w="19050"><a:solidFill><a:srgbClr val="257DE0"/></a:solidFill></a:ln></c:spPr><c:marker><c:symbol val="none"/></c:marker>'
            f'<c:xVal>{ref(kp_col)}</c:xVal><c:yVal>{ref(z_col)}</c:yVal><c:smooth val="0"/></c:ser><c:axId val="1"/><c:axId val="2"/></c:scatterChart>'
            f'<c:valAx><c:axId val="1"/><c:scaling><c:orientation val="minMax"/><c:max val="{xr[1]!r}"/><c:min val="{xr[0]!r}"/></c:scaling><c:delete val="0"/><c:axPos val="b"/>{txt(xt, 1000)}<c:numFmt formatCode="#,##0" sourceLinked="0"/><c:majorTickMark val="out"/><c:minorTickMark val="none"/><c:tickLblPos val="low"/><c:crossAx val="2"/><c:crosses val="min"/></c:valAx>'
            f'<c:valAx><c:axId val="2"/><c:scaling><c:orientation val="minMax"/></c:scaling><c:delete val="0"/><c:axPos val="l"/>{grid}{txt(yt, 1000)}<c:numFmt formatCode="General" sourceLinked="0"/><c:majorTickMark val="none"/><c:minorTickMark val="none"/><c:tickLblPos val="low"/><c:crossAx val="1"/><c:crosses val="min"/></c:valAx>'
            '</c:plotArea><c:plotVisOnly val="0"/><c:dispBlanksAs val="gap"/></c:chart></c:chartSpace>')


def _drawing(first_col):
    return (f'{HDR}<xdr:wsDr xmlns:xdr="http://schemas.openxmlformats.org/drawingml/2006/spreadsheetDrawing" xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main"><xdr:twoCellAnchor>'
            f'<xdr:from><xdr:col>{first_col}</xdr:col><xdr:colOff>0</xdr:colOff><xdr:row>1</xdr:row><xdr:rowOff>0</xdr:rowOff></xdr:from><xdr:to><xdr:col>{first_col + 13}</xdr:col><xdr:colOff>0</xdr:colOff><xdr:row>24</xdr:row><xdr:rowOff>0</xdr:rowOff></xdr:to>'
            '<xdr:graphicFrame macro=""><xdr:nvGraphicFramePr><xdr:cNvPr id="2" name="Profile"/><xdr:cNvGraphicFramePr/></xdr:nvGraphicFramePr><xdr:xfrm><a:off x="0" y="0"/><a:ext cx="0" cy="0"/></xdr:xfrm>'
            f'<a:graphic><a:graphicData uri="http://schemas.openxmlformats.org/drawingml/2006/chart"><c:chart xmlns:c="http://schemas.openxmlformats.org/drawingml/2006/chart" xmlns:r="{REL}" r:id="rId1"/></a:graphicData></a:graphic></xdr:graphicFrame><xdr:clientData/></xdr:twoCellAnchor></xdr:wsDr>')


def _rels(items):
    return f'{HDR}<Relationships xmlns="{PKG}/relationships">' + "".join(
        f'<Relationship Id="{i}" Type="{REL}/{t}" Target="{x}"/>' for i, t, x in items) + "</Relationships>"


def write_xlsx(path, data, tr, is_cancelled=lambda: False):
    names = UniqueNames(["History"])

    def sheet_name(text):
        clean = re.sub(r"[\[\]:*?/\\]", "_", _BAD.sub("", str(text))).strip().strip("'")
        return names.take(clean or "Sheet", max_chars=31)
    sheets, charts = [], []
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        def put(name, chunks):
            with z.open(name, "w", force_zip64=True) as f:
                for c in chunks:
                    f.write(c.encode("utf-8"))

        def add(name, *a, **k):
            sheets.append(name)
            put(f"xl/worksheets/sheet{len(sheets)}.xml", _sheet(*a, **k))

        def styled(row, bold=False):
            out = []
            for v in row:
                if isinstance(v, tuple):
                    out.append((v[1], KP))
                elif isinstance(v, float):
                    out.append((v, BOLD_NUM if bold else NUM))
                elif isinstance(v, int):
                    out.append((v, BOLD_INT if bold else INT))
                else:
                    out.append((v, BOLD if bold else TEXT))
            return out
        meta = f'{tr("Generated")} {data.created}' + (f' · {tr("Prepared by")} {data.author}' if data.author else "")
        s, widths, freeze = [[(data.title, TITLE)], [(meta, TEXT)]], [40], None
        if data.routes:
            head, rows, total = summary_table(data, tr)
            s += [[], [(h, HEAD) for h in head]] + [styled(r) for r in rows]
            if len(rows) > 1:
                s.append(styled(total, True))
            widths = [_width([head[0]] + [r[0] for r in rows])] + [max(12, min(_width([h]), 20)) for h in head[1:]]
            freeze = 4
        s += [[], [(tr("Checks"), BOLD)]] + [[(c, TEXT)] for c in check_lines(data, tr)]
        add(sheet_name(tr("Summary")), s, widths, freeze)
        for t in data.tables:
            if is_cancelled():
                return False
            for i in range(0, max(len(t.rows), 1), MAX_ROWS - 1):
                chunk = t.rows[i:i + MAX_ROWS - 1]
                add(sheet_name(t.title), ([(c, HEAD) for c in t.columns] if r is None else styled(r) for r in [None] + chunk),
                    [_width([c] + ["0+000.000" if isinstance(r[j], tuple) else r[j] for r in chunk[:60] if r[j] is not None]) for j, c in enumerate(t.columns)],
                    1, f"A1:{col(len(t.columns) - 1)}{len(chunk) + 1}")

        sets = [[(tr("Settings"), TITLE)], []] + [[(k, BOLD), (v, TEXT)] for k, v in data.settings + [(tr("Software"), data.software)]]
        if data.notes:
            sets.append([(tr("Notes"), BOLD), (data.notes, TEXT)])
        sets += [[], [(tr("How values are calculated"), BOLD)]] + [[(n, TEXT)] for n in method_notes(data, tr)]
        plain_sheets = {sheets[0], tr("Settings")}
        add(sheet_name(tr("Settings")), sets, [32, 60], landscape=False)

        for r in data.routes:
            if is_cancelled():
                return False
            name = sheet_name(r.name)
            cols = r.columns
            style = [{"KP": NUM, "Distance": NUM, "Length_3D": NUM, "Total_3D_Length": NUM, "Elevation": NUM,
                      "Easting": COORD, "Northing": COORD}.get(c, NUM if c.startswith(("Elev_", "dZ_")) else TEXT) for c in cols]
            chunks = [r.rows[i:i + MAX_ROWS - 1] for i in range(0, len(r.rows), MAX_ROWS - 1)] or [[]]
            for ci, chunk in enumerate(chunks):
                sn = name if ci == 0 else sheet_name(r.name)
                has_chart = data.has_elevation and ci == 0 and r.stats.elev_min is not None and r.stats.length2d > 0

                def lines(chunk=chunk):
                    yield [(c, HEAD) for c in cols]
                    for row in chunk:
                        yield list(zip(row, style))
                last = len(chunk) + 1
                add(sn, lines(), [_width([c] + [row[i] for row in chunk[:60] if row[i] is not None]) for i, c in enumerate(cols)],
                    1, f"A1:{col(len(cols) - 1)}{last}", drawing=has_chart)
                if has_chart:
                    n = len(charts) + 1
                    charts.append(n)
                    z.writestr(f"xl/worksheets/_rels/sheet{len(sheets)}.xml.rels", _rels([("rId1", "drawing", f"../drawings/drawing{n}.xml")]))
                    z.writestr(f"xl/drawings/drawing{n}.xml", _drawing(len(cols) + 1))
                    z.writestr(f"xl/drawings/_rels/drawing{n}.xml.rels", _rels([("rId1", "chart", f"../charts/chart{n}.xml")]))
                    z.writestr(f"xl/charts/chart{n}.xml", _chart(sn, col(cols.index("KP")), col(cols.index("Elevation")), last,
                               f'{r.name} {tr("Elevation profile")}', "KP (m)", tr("Elevation (m)"), (float(chunk[0][cols.index("KP")]), float(chunk[-1][cols.index("KP")]))))
        z.writestr("xl/styles.xml", _styles(data.decimals))
        ct = "application/vnd.openxmlformats-officedocument"
        z.writestr("[Content_Types].xml", f'{HDR}<Types xmlns="{PKG}/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="xml" ContentType="application/xml"/>'
                   f'<Override PartName="/xl/workbook.xml" ContentType="{ct}.spreadsheetml.sheet.main+xml"/><Override PartName="/xl/styles.xml" ContentType="{ct}.spreadsheetml.styles+xml"/>'
                   + "".join(f'<Override PartName="/xl/worksheets/sheet{i + 1}.xml" ContentType="{ct}.spreadsheetml.worksheet+xml"/>' for i in range(len(sheets)))
                   + "".join(f'<Override PartName="/xl/drawings/drawing{n}.xml" ContentType="{ct}.drawing+xml"/><Override PartName="/xl/charts/chart{n}.xml" ContentType="{ct}.drawingml.chart+xml"/>' for n in charts) + "</Types>")
        z.writestr("_rels/.rels", _rels([("rId1", "officeDocument", "xl/workbook.xml")]))
        defined = "".join(f'<definedName name="_xlnm.Print_Titles" localSheetId="{i}">{escape(chr(39) + n.replace(chr(39), chr(39) * 2) + chr(39))}!$1:$1</definedName>' for i, n in enumerate(sheets) if n not in plain_sheets)
        z.writestr("xl/workbook.xml", f'{HDR}<workbook xmlns="{MAIN}" xmlns:r="{REL}"><sheets>'
                   + "".join(f'<sheet name={quoteattr(n)} sheetId="{i + 1}" r:id="rId{i + 1}"/>' for i, n in enumerate(sheets)) + f"</sheets><definedNames>{defined}</definedNames></workbook>")
        z.writestr("xl/_rels/workbook.xml.rels", _rels([(f"rId{i + 1}", "worksheet", f"worksheets/sheet{i + 1}.xml") for i in range(len(sheets))] + [("rIdS", "styles", "styles.xml")]))
    return True
