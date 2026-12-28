"""Self-contained HTML report: no external files, light and dark, printable."""
import json
from html import escape

from ..core.kp import format_kp
from . import charts
from .model import PRINT_COLUMNS, check_lines, method_notes, route_charts, summary_table

CSS = """
:root{color-scheme:light;--surface:#fff;--page:#f5f6f7;--ink:#191919;--muted:#666;--grid:#e4e4e4;--axis:#b5b5b5;--series:#257de0;--series2:#f47230;--series3:#00b894;--series4:#f2a600;--warn:#fff6e0}
@media screen and (prefers-color-scheme:dark){:root{color-scheme:dark;--surface:#191919;--page:#101010;--ink:#efefef;--muted:#a3a3a3;--grid:#333;--axis:#5a5a5a;--series:#338ced;--series2:#e76624;--series3:#00a888;--series4:#d28e05;--warn:#33290f}}
*{box-sizing:border-box}body{margin:0;background:var(--page);color:var(--ink);font:15px/1.6 "Segoe UI","Microsoft JhengHei","PingFang TC","Noto Sans TC",sans-serif}
main{max-width:1240px;margin:0 auto;padding:32px 24px 64px}h1{font-size:28px;line-height:1.3;margin:0}h2{font-size:19px;margin:40px 0 12px}h3{font-size:16px;margin:0 0 4px}
.meta,.sub,figcaption{color:var(--muted)}.facts{display:flex;flex-wrap:wrap;gap:16px 40px;margin:28px 0 0}.facts b{display:block;font-size:24px;font-weight:600;line-height:1.3}
.scroll{overflow-x:auto;background:var(--surface);border:1px solid var(--grid);border-radius:6px}table{border-collapse:collapse;width:100%;font-size:14px}
th,td{padding:7px 10px;text-align:left;border-bottom:1px solid var(--grid);white-space:nowrap}tr:last-child td{border-bottom:0}thead th{white-space:normal;min-width:64px;color:var(--muted);font-weight:600;vertical-align:bottom}
.n{text-align:right;font-variant-numeric:tabular-nums}tr.total td{font-weight:600;border-top:2px solid var(--axis)}.set td{white-space:normal;overflow-wrap:anywhere}.set td:first-child{color:var(--muted);width:34%}
ul{margin:0;padding-left:20px}.warn{background:var(--warn);border-radius:6px;padding:12px 16px 12px 36px}
section.route{background:var(--surface);border:1px solid var(--grid);border-radius:6px;padding:20px;margin-bottom:20px}figure{margin:16px 0 0;position:relative}figcaption{font-size:13px}svg{width:100%;height:auto;display:block}
.tip{position:absolute;top:0;pointer-events:none;background:var(--ink);color:var(--surface);border-radius:4px;padding:3px 8px;font-size:13px;white-space:nowrap;display:none}
details{margin-top:16px}summary{cursor:pointer}.nodes{max-height:480px;overflow:auto;margin-top:8px}.nodes th{position:sticky;top:0;background:var(--surface)}
@media print{body{background:#fff}main{max-width:none;padding:0}section.route{border:0;padding:0;break-inside:avoid-page}.nodes{max-height:none;overflow:visible}}
"""

JS = """
document.querySelectorAll('figure[data-pts]').forEach(function(f){
 var g=JSON.parse(f.dataset.pts),s=f.querySelector('svg'),t=document.createElement('div'),ns='http://www.w3.org/2000/svg';
 t.className='tip';f.appendChild(t);var l=document.createElementNS(ns,'line'),c=document.createElementNS(ns,'circle');
 l.setAttribute('y1',g.top);l.setAttribute('y2',g.bottom);l.style.stroke='var(--axis)';c.setAttribute('r',4);c.style.fill='var(--ink)';
 [l,c].forEach(function(e){e.style.display='none';s.appendChild(e)});
 function hide(){[l,c,t].forEach(function(e){e.style.display='none'})}
 s.addEventListener('pointermove',function(e){var r=s.getBoundingClientRect(),k=s.viewBox.baseVal.width/r.width,x=(e.clientX-r.left)*k,b=g.p[0];
  g.p.forEach(function(p){if(Math.abs(p[0]-x)<Math.abs(b[0]-x))b=p});
  l.setAttribute('x1',b[0]);l.setAttribute('x2',b[0]);c.setAttribute('cx',b[0]);c.setAttribute('cy',b[1]);t.textContent=b[2];
  l.style.display=c.style.display='';t.style.display='block';var w=t.offsetWidth;t.style.left=Math.max(0,Math.min(r.width-w,b[0]/k-w/2))+'px'});
 s.addEventListener('pointerleave',hide)});
"""


def cell(v, decimals, tr=None):
    """(text, is_number) for a summary or node value."""
    if isinstance(v, tuple):
        return ("" if v[1] is None else format_kp(v[1], prefix="")), True
    if v is None:
        return "–", True
    if isinstance(v, bool):
        return str(v), False
    if isinstance(v, int):
        return f"{v:,}", True
    if isinstance(v, float):
        return f"{v:,.{decimals}f}", True
    return str(v), False


def print_rows(route, decimals, tr):
    """Header and formatted rows of the printed node table."""
    cols = [(route.columns.index(c), c, tr(h)) for c, h in PRINT_COLUMNS]
    for r in route.rows:
        out = []
        for i, name, _ in cols:
            v = r[i]
            if name == "Node_Type":
                out.append((tr(v), False))
            elif name == "KP_Text":
                out.append((v, False))
            else:
                out.append(cell(v, decimals))
        yield out


def write_html(path, data, tr):
    e, d = escape, data.decimals
    o = [f'<!DOCTYPE html><html lang="{"zh-Hant" if tr.lang == "zh_TW" else "en"}"><head><meta charset="utf-8">'
         f'<meta name="viewport" content="width=device-width,initial-scale=1"><title>{e(data.title)}</title><style>{CSS}</style></head><body><main>']
    o.append(f'<h1>{e(data.title)}</h1><div class="meta">')
    meta = [f'{tr("Generated")} {data.created}'] + ([f'{tr("Prepared by")} {data.author}'] if data.author else [])
    o.append(e(" · ".join(meta)) + "</div>")
    if data.notes:
        o.append("<p>" + e(data.notes).replace("\n", "<br>") + "</p>")
    facts = [] if not data.routes else [("Routes", f"{len(data.routes):,}"), ("Nodes", f"{data.total_nodes:,}"), ("Total 2D length", f"{data.total2d:,.{d}f} m")]
    if data.routes and data.has_elevation:
        facts.append(("Total 3D length", f"{data.total3d:,.{d}f} m"))
    o.append('<div class="facts">' + "".join(f'<div><b>{e(v)}</b><span class="sub">{e(tr(k))}</span></div>' for k, v in facts) + "</div>")

    if data.routes:
        _summary(o, data, tr, d)

    o.append(f'<h2>{e(tr("Checks"))}</h2><ul{" class=warn" if data.warnings else ""}>')
    o += [f"<li>{e(x)}</li>" for x in check_lines(data, tr)] + ["</ul>"]

    for t in data.tables:
        o.append(f'<h2>{e(t.title)}</h2><div class="scroll nodes"><table><thead><tr>')
        first = t.rows[0] if t.rows else [None] * len(t.columns)
        nums = [any(cell(r[i], d)[1] and r[i] is not None for r in t.rows[:50]) for i in range(len(first))]
        o += [f'<th{" class=n" if n else ""}>{e(c)}</th>' for c, n in zip(t.columns, nums)] + ["</tr></thead><tbody>"]
        for r in t.rows:
            o.append("<tr>" + "".join(f'<td{" class=n" if n else ""}>{e(cell(v, d)[0])}</td>' for v, n in zip(r, nums)) + "</tr>")
        o.append("</tbody></table></div>")

    if data.routes:
        _routes(o, data, tr, d)
    o.append(f'<h2>{e(tr("Settings"))}</h2><div class="scroll"><table class="set"><tbody>')
    o += [f"<tr><td>{e(k)}</td><td>{e(v)}</td></tr>" for k, v in data.settings + [(tr("Software"), data.software)]]
    o.append(f'</tbody></table></div><h2>{e(tr("How values are calculated"))}</h2><ul>')
    o += [f"<li>{e(n)}</li>" for n in method_notes(data, tr)]
    o.append(f"</ul></main><script>{JS}</script></body></html>")
    with open(path, "w", encoding="utf-8") as f:
        f.write("".join(o))


def _summary(o, data, tr, d):
    e = escape
    head, rows, total = summary_table(data, tr)
    o.append(f'<h2>{e(tr("Summary"))}</h2><div class="scroll"><table><thead><tr>')
    o += [f'<th{"" if i == 0 else " class=n"}>{e(h)}</th>' for i, h in enumerate(head)]
    o.append("</tr></thead><tbody>")
    body = rows + ([total] if len(rows) > 1 else [])
    for ri, row in enumerate(body):
        o.append('<tr class="total">' if ri == len(rows) else "<tr>")
        for i, v in enumerate(row):
            text, num = cell(v, d)
            if ri == len(rows) and v is None:
                text = ""
            o.append(f'<td{" class=n" if num and i else ""}>{e(text)}</td>')
        o.append("</tr>")
    o.append("</tbody></table></div>")


def _routes(o, data, tr, d):
    e = escape
    o.append(f'<h2>{e(tr("Routes"))}</h2>')
    if not data.has_elevation:
        o.append(f'<p class="sub">{e(tr("No elevation raster was used, so there is no profile or 3D length."))}</p>')
    for r in data.routes:
        s = r.stats
        o.append(f'<section class="route"><h3>{e(r.name)}</h3><div class="sub">{e(format_kp(s.kp_from))} – {e(format_kp(s.kp_to, prefix=""))} · {s.length2d:,.{d}f} m</div>')
        for title, ops, g, note, describe in route_charts(r, data, tr):
            attr = ""
            if describe:
                pts = json.dumps({"top": g["top"], "bottom": g["bottom"], "p": [[x, y, describe(k)] for x, y, k, _ in g["points"]]},
                                 ensure_ascii=False, separators=(",", ":"))
                attr = f' data-pts="{e(pts, True)}"'
            o.append(f"<figure{attr}>" + charts.to_svg(ops, 900, 300, f"{r.name} {title}")
                     + f'<figcaption>{e(title + (" · " + note if note else ""))}</figcaption></figure>')
        if data.node_table:
            o.append(f'<details><summary>{e(tr("Node table"))} ({s.nodes:,})</summary><div class="scroll nodes"><table><thead><tr>')
            o += [f'<th{" class=n" if i > 1 else ""}>{e(tr(h))}</th>' for i, (_, h) in enumerate(PRINT_COLUMNS)] + ["</tr></thead><tbody>"]
            for row in print_rows(r, d, tr):
                o.append("<tr>" + "".join(f'<td{" class=n" if num else ""}>{e(t)}</td>' for t, num in row) + "</tr>")
            o.append("</tbody></table></div></details>")
        o.append("</section>")
