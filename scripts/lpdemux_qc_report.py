#!/usr/bin/env python3
"""Make a self-contained HTML QC report from an lpdemux --qc-file JSON.

    lpdemux ... -Q run.qc.json
    python3 lpdemux_qc_report.py run.qc.json -o run_qc_report.html

The report has four heatmaps, one row per group, with colour showing the share of that
row's reads in each bin (a shared colour scale per heatmap):

  1. passed read lengths  (per sample; log scale, 20 bins per decade)
  2. failed read lengths  (per failure reason; log scale)
  3. passed mean read quality (per sample; linear, whole Phred units)
  4. failed mean read quality (per failure reason; linear)

Only the Python standard library is used, and the HTML needs no network access.
"""

import argparse
import html
import json
import math
import sys
from datetime import datetime
from pathlib import Path

# Sequential ramp (one hue, light -> dark): reference palette blue, steps 100-700
RAMP = ["#cce3fd", "#b6d5f8", "#9dc8f7", "#84b9f3", "#6aabf1", "#519ced", "#338ced",
        "#257de0", "#2370cd", "#1b64be", "#1757ac", "#0f4a96", "#0e3d7e"]

LEN_CELL, Q_CELL, ROW_H, ROW_GAP, ALL_GAP = 8, 11, 16, 1, 6
TOP, AXIS_H = 20, 34


def fmt_bp(v):
    if v is None:
        return "∞"
    if v >= 1000:
        kb = v / 1000
        return f"{kb:.1f} kb" if kb < 100 else f"{kb:.0f} kb"
    return f"{v:.0f} bp"


def bin_labels(d):
    lb = d["length_bins"]
    lens = []
    for i, (lo, hi) in enumerate(zip(lb["lower"], lb["upper"])):
        if i == 0:
            lens.append(f"< {fmt_bp(hi)}")
        elif hi is None:
            lens.append(f"≥ {fmt_bp(lo)}")
        else:
            lens.append(f"{fmt_bp(lo)}–{fmt_bp(hi)}")
    qb = d["quality_bins"]
    n = len(qb["lower"])
    quals = [("Q < 1" if i == 0 else f"Q ≥ {qb['lower'][i]}" if i == n - 1 else f"Q{qb['lower'][i]}") for i in range(n)]
    return lens, quals


def level(frac, peak):
    """Colour level 0 (no reads) or 1..len(RAMP)"""
    if frac <= 0 or peak <= 0:
        return 0
    return max(1, min(len(RAMP), math.ceil(frac / peak * len(RAMP))))


def heatmap_svg(hid, title, rows, metric, cell, label_w, ticks):
    """rows: list of groups; metric: 'length' or 'quality'. Returns (svg, peak share, width)."""
    nbins = len(rows[0][metric])
    fracs = []
    for g in rows:
        total = sum(g[metric])
        fracs.append([c / total if total else 0.0 for c in g[metric]])
    peak = max((f for row in fracs for f in row), default=0.0)

    plot_w = nbins * cell
    count_w = 64
    width = label_w + plot_w + count_w
    y = TOP
    ys = []
    for i in range(len(rows)):
        ys.append(y)
        y += ROW_H + ROW_GAP + (ALL_GAP if i == 0 else 0)
    plot_bottom = y - ROW_GAP
    height = plot_bottom + AXIS_H

    out = [f'<svg id="{hid}" class="heat" width="{width}" height="{height}" viewBox="0 0 {width} {height}" '
           f'role="img" aria-label="{html.escape(title)}" data-cell="{cell}" data-x0="{label_w}">']
    for i, (g, row) in enumerate(zip(rows, fracs)):
        cy = ys[i]
        weight = ' font-weight="600"' if i == 0 else ""
        out.append(f'<text class="lab" x="{label_w - 8}" y="{cy + ROW_H - 4}" text-anchor="end"{weight}>{html.escape(g["label"])}</text>')
        for b, f in enumerate(row):
            out.append(f'<rect class="c{level(f, peak)}" x="{label_w + b * cell}" y="{cy}" width="{cell - 1}" height="{ROW_H}" data-r="{i}" data-b="{b}"/>')
        out.append(f'<text class="cnt" x="{label_w + plot_w + 8}" y="{cy + ROW_H - 4}">{g["reads"]:,}</text>')
    # axis
    out.append(f'<line class="axis" x1="{label_w}" x2="{label_w + plot_w}" y1="{plot_bottom + 2}" y2="{plot_bottom + 2}"/>')
    for pos, text in ticks:
        x = label_w + pos * cell
        out.append(f'<line class="axis" x1="{x}" x2="{x}" y1="{plot_bottom + 2}" y2="{plot_bottom + 6}"/>')
        out.append(f'<text class="tick" x="{x}" y="{plot_bottom + 18}" text-anchor="middle">{html.escape(text)}</text>')
    out.append(f'<text class="tick" x="{label_w + plot_w + 8}" y="{TOP - 6}">Reads</text>')
    out.append("</svg>")
    return "\n".join(out), peak, width


def legend(peak):
    sw = "".join(f'<span style="background:var(--c{i})"></span>' for i in range(1, len(RAMP) + 1))
    return (f'<div class="legend"><span class="lz"></span><span class="ltxt">0</span>'
            f'<span class="ramp">{sw}</span><span class="ltxt">{peak * 100:.1f}% of the row\'s reads</span></div>')


def cap(text):
    return text[:1].upper() + text[1:]


def fmt_q(v):
    return "–" if v is None else f"{v:.1f}"


def fmt_n(v):
    return "–" if v is None else f"{v:,}"


def summary_table(rows, total_reads, share_label):
    head = ("<tr><th>Group</th><th class=num>Reads</th><th class=num>" + share_label +
            "</th><th class=num>Bases</th><th class=num>N50</th><th class=num>Median Q</th></tr>")
    body = []
    for i, g in enumerate(rows):
        pct = f"{100 * g['reads'] / total_reads:.1f}%" if total_reads else "–"
        cls = ' class="all"' if i == 0 else ""
        body.append(f"<tr{cls}><td>{html.escape(g['label'])}</td><td class=num>{g['reads']:,}</td><td class=num>{pct}</td>"
                    f"<td class=num>{g['bases']:,}</td><td class=num>{fmt_n(g['n50'])}</td><td class=num>{fmt_q(g['median_quality'])}</td></tr>")
    return f'<table class="summary"><thead>{head}</thead><tbody>{"".join(body)}</tbody></table>'


def bins_table(rows, metric, labels):
    head = "<tr><th>Bin</th>" + "".join(f"<th class=num>{html.escape(g['label'])}</th>" for g in rows) + "</tr>"
    body = []
    for b, lab in enumerate(labels):
        body.append(f"<tr><td>{html.escape(lab)}</td>" + "".join(f"<td class=num>{g[metric][b]:,}</td>" for g in rows) + "</tr>")
    return f'<div class="tscroll"><table class="bins"><thead>{head}</thead><tbody>{"".join(body)}</tbody></table></div>'


CSS = """
:root { color-scheme: light; --bg:#fcfcfb; --panel:#ffffff; --ink:#191919; --ink2:#666666; --line:#e1e0d9;
  --zero:#f1f1ef; RAMP_LIGHT }
@media (prefers-color-scheme: dark) {
  :root { color-scheme: dark; --bg:#121212; --panel:#191919; --ink:#efefef; --ink2:#9c9c9c; --line:#333333;
    --zero:#242424; RAMP_DARK }
}
* { box-sizing: border-box; }
body { margin:0; background:var(--bg); color:var(--ink);
  font:14px/1.45 system-ui,-apple-system,"Segoe UI",Roboto,Helvetica,Arial,sans-serif; }
main { max-width:1500px; margin:0 auto; padding:16px; }
h1 { font-size:20px; margin:0 0 4px; } h2 { font-size:16px; margin:0 0 4px; } h3 { font-size:13px; margin:0 0 2px; }
.panel { background:var(--panel); border:1px solid var(--line); border-radius:6px; padding:12px 14px; margin:12px 0; }
.meta, .sub { color:var(--ink2); font-size:13px; } .meta b { color:var(--ink); }
.pair { display:flex; flex-wrap:wrap; gap:16px 24px; margin-top:8px; }
.maps { overflow-x:auto; } .map { max-width:100%; }
svg.heat text { font-size:11px; fill:var(--ink2); } svg.heat text.lab { fill:var(--ink); font-size:12px; }
svg.heat .axis { stroke:var(--ink2); stroke-width:1; }
svg.heat rect:hover { stroke:var(--ink); stroke-width:1.5; }
.c0 { fill:var(--zero); } CELL_CLASSES
.legend { display:flex; align-items:center; gap:6px; font-size:12px; color:var(--ink2); margin:4px 0 0; }
.legend .ramp { display:inline-flex; } .legend .ramp span, .legend .lz { width:14px; height:12px; display:inline-block; }
.legend .lz { background:var(--zero); border:1px solid var(--line); }
table { border-collapse:collapse; font-size:13px; margin-top:8px; }
th, td { padding:3px 10px; border-bottom:1px solid var(--line); text-align:left; white-space:nowrap; }
th { color:var(--ink2); font-weight:600; } td.num, th.num { text-align:right; font-variant-numeric:tabular-nums; }
tr.all td { font-weight:600; }
details { margin-top:8px; font-size:13px; } summary { cursor:pointer; color:var(--ink2); }
.tscroll { overflow-x:auto; max-height:420px; overflow-y:auto; }
#tip { position:fixed; pointer-events:none; background:var(--panel); color:var(--ink); border:1px solid var(--line);
  border-radius:4px; padding:5px 8px; font-size:12px; box-shadow:0 2px 6px rgba(0,0,0,.15); display:none; z-index:10; }
#tip b { font-size:13px; } #tip .s { color:var(--ink2); }
"""

JS = """
const D = JSON.parse(document.getElementById("qc-data").textContent);
const tip = document.getElementById("tip");
function show(e) {
  const t = e.target;
  if (t.tagName !== "rect" || !t.dataset.r) { tip.style.display = "none"; return; }
  const m = D.maps[t.closest("svg").id];
  const row = m.rows[+t.dataset.r], b = +t.dataset.b;
  const n = row.counts[b], total = row.counts.reduce((a, c) => a + c, 0);
  tip.replaceChildren();
  const v = document.createElement("b");
  v.textContent = n.toLocaleString() + " reads" + (total ? " (" + (100 * n / total).toFixed(1) + "% of row)" : "");
  const s = document.createElement("div");
  s.className = "s";
  s.textContent = row.label + " · " + m.labels[b];
  tip.append(v, s);
  tip.style.display = "block";
  const x = Math.min(e.clientX + 14, window.innerWidth - tip.offsetWidth - 8);
  tip.style.left = x + "px";
  tip.style.top = (e.clientY + 14) + "px";
}
for (const svg of document.querySelectorAll("svg.heat")) {
  svg.addEventListener("pointermove", show);
  svg.addEventListener("pointerleave", () => { tip.style.display = "none"; });
}
"""


def build(d, title):
    len_labels, q_labels = bin_labels(d)
    passed = [d["passed"]["all"]] + d["passed"]["samples"]
    failed = [d["failed"]["all"]] + d["failed"]["reasons"]
    total = d["passed"]["all"]["reads"] + d["failed"]["all"]["reads"]
    label_w = {id(passed): 14 + round(6.4 * max(len(g["label"]) for g in passed)),
               id(failed): 14 + round(6.4 * max(len(g["label"]) for g in failed))}
    per_dec = d["length_bins"]["per_decade"]
    nlen = len(len_labels)
    len_ticks = [(k * per_dec, fmt_bp(10 ** (2 + k)).replace(".0", "")) for k in range(nlen // per_dec + 1)]
    q_ticks = [(q, f"Q{q}") for q in range(0, len(q_labels), 10)]

    maps, data = {}, {"maps": {}}
    specs = [
        ("hm-pass-len", "Passed read length", passed, "length", LEN_CELL, len_ticks, len_labels),
        ("hm-pass-q", "Passed mean read quality", passed, "quality", Q_CELL, q_ticks, q_labels),
        ("hm-fail-len", "Failed read length", failed, "length", LEN_CELL, len_ticks, len_labels),
        ("hm-fail-q", "Failed mean read quality", failed, "quality", Q_CELL, q_ticks, q_labels),
    ]
    for hid, t, rows, metric, cell, ticks, labels in specs:
        maps[hid] = heatmap_svg(hid, t, rows, metric, cell, label_w[id(rows)], ticks)
        data["maps"][hid] = {"labels": labels, "rows": [{"label": g["label"], "counts": g[metric]} for g in rows]}

    def block(hid, heading, note):
        svg, peak, width = maps[hid]
        return f'<div class="map" style="width:{width}px"><h3>{heading}</h3><p class="sub">{note}</p><div class="maps">{svg}</div>{legend(peak)}</div>'

    s = d["settings"]
    len_note = f"Log scale, {per_dec} bins per decade; end bins hold &lt; {html.escape(len_labels[0][2:])} and {html.escape(len_labels[-1])}."
    q_note = "Each read's mean quality: the Phred score of its bases' mean error probability. Whole-unit bins."

    ramp_light = " ".join(f"--c{i + 1}:{c};" for i, c in enumerate(RAMP))
    ramp_dark = " ".join(f"--c{i + 1}:{c};" for i, c in enumerate(reversed(RAMP)))
    cells = " ".join(f".c{i} {{ fill:var(--c{i}); }}" for i in range(1, len(RAMP) + 1))
    css = CSS.replace("RAMP_LIGHT", ramp_light).replace("RAMP_DARK", ramp_dark).replace("CELL_CLASSES", cells)
    pa, fa = d["passed"]["all"], d["failed"]["all"]
    pct = lambda n: f"{100 * n / total:.1f}%" if total else "–"
    settings = (f"min length {s['min_length']} bp · single-end {'on' if s['single_end'] else 'off'} · "
                f"fusion detection {'on' if s['fusion'] else 'off'} · {s['input_files']} input file(s)")
    data_json = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")

    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>{html.escape(title)}</title><style>{css}</style></head>
<body><main>
<h1>{html.escape(title)}</h1>
<div class="meta">Generated {datetime.now():%Y-%m-%d %H:%M} · <b>{total:,}</b> reads ·
passed <b>{pa['reads']:,}</b> ({pct(pa['reads'])}) · failed <b>{fa['reads']:,}</b> ({pct(fa['reads'])}) · {html.escape(settings)}</div>

<section class="panel">
<h2>Passed reads</h2>
<p class="sub">{html.escape(cap(d['definitions']['passed']))}. Colour: share of the row's reads in each bin (one scale per heatmap). Hover a cell for the read count.</p>
<div class="pair">{block("hm-pass-len", "1. Read length", len_note)}{block("hm-pass-q", "3. Mean read quality", q_note)}</div>
{summary_table(passed, pa['reads'], "% of passed")}
<details><summary>Bin counts: passed read length</summary>{bins_table(passed, "length", len_labels)}</details>
<details><summary>Bin counts: passed mean read quality</summary>{bins_table(passed, "quality", q_labels)}</details>
</section>

<section class="panel">
<h2>Failed reads</h2>
<p class="sub">{html.escape(cap(d['definitions']['failed']))}. Colour: share of the row's reads in each bin (one scale per heatmap). Hover a cell for the read count.</p>
<div class="pair">{block("hm-fail-len", "2. Read length", len_note)}{block("hm-fail-q", "4. Mean read quality", q_note)}</div>
{summary_table(failed, fa['reads'], "% of failed")}
<details><summary>Bin counts: failed read length</summary>{bins_table(failed, "length", len_labels)}</details>
<details><summary>Bin counts: failed mean read quality</summary>{bins_table(failed, "quality", q_labels)}</details>
</section>
</main>
<div id="tip" role="tooltip"></div>
<script id="qc-data" type="application/json">{data_json}</script>
<script>{JS}</script>
</body></html>
"""


def default_output(qc_json):
    """The input's name with its last extension (whatever it is) replaced by _report.html:
    demux_qc.txt -> demux_qc_report.html, run.qc.json -> run.qc_report.html"""
    return qc_json.with_name(qc_json.stem + "_report.html")


def main():
    ap = argparse.ArgumentParser(description="Make an HTML QC report from an lpdemux --qc-file JSON.")
    ap.add_argument("qc_json", type=Path, help="JSON written by lpdemux -Q/--qc-file")
    ap.add_argument("-o", "--output", type=Path,
                    help="HTML file to write (default: the input name without its extension, plus _report.html)")
    ap.add_argument("-t", "--title", default=None, help="report title (default: from the file name)")
    a = ap.parse_args()

    try:
        d = json.loads(a.qc_json.read_text())
    except (OSError, json.JSONDecodeError) as e:
        sys.exit(f"error: cannot read {a.qc_json}: {e}")
    if d.get("format") != "lpdemux-qc":
        sys.exit(f"error: {a.qc_json} is not an lpdemux --qc-file JSON")
    if d.get("version") != 1:
        sys.exit(f"error: unsupported lpdemux QC file version {d.get('version')}")

    out = a.output or default_output(a.qc_json)
    title = a.title or f"{a.qc_json.stem} — lpdemux QC"
    out.write_text(build(d, title), encoding="utf-8")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
