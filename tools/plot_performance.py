#!/usr/bin/env python3
"""Draws benchmark/performance.html from benchmark/times.json and stages.json.

A program appears in the figure as soon as it is in the two files.
"""
import html
import json
import sys
from pathlib import Path

folder = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent.parent / 'benchmark'
times = json.loads((folder / 'times.json').read_text())['programs']
stages = json.loads((folder / 'stages.json').read_text())
NAMES = {'python': 'Python', 'rust': 'Port, Rust compiler', 'rattle': 'Port, Rattle compiler, proved'}
programs = [name for name in NAMES if name in times]


def seconds(value):
    if value < 0.001:
        return 'under 0.001 s'
    return f'{value:.2f} s' if value >= 1 else f'{value:.3f} s'


def ratio(old, new):
    return f'{old / new:.0f}×' if new >= 0.001 else ''


def chart(rows, top, step):
    """rows: (label, note, {program: seconds})"""
    out = ['<div class="chart">']
    for label, note, values in rows:
        out.append(f'<div class="row"><div class="name">{label}<small>{note}</small></div><div class="bars">')
        for program in programs:
            if program not in values:
                continue
            value = max(values[program], 0)
            tip = f'{NAMES[program]}: {seconds(value)}'
            if program != 'python' and ratio(values['python'], value):
                tip += f', {ratio(values["python"], value)} faster than Python'
            tip = html.escape(tip)
            out.append(f'<div class="hit" tabindex="0" data-tip="{tip}" aria-label="{label}. {tip}">'
                       f'<i class="{program}" style="width:calc((100% - 92px)*{value / top:.5f})"></i>'
                       f'<span>{seconds(value)}</span></div>')
        out.append('</div></div>')
    ticks = ''.join(f'<b style="left:calc((100% - 92px)*{k * step / top:.4f})">{k * step:g}{" s" if k == 0 else ""}</b>'
                    for k in range(int(top / step) + 1))
    out.append(f'<div class="row axis"><div class="name"></div><div class="bars">{ticks}</div></div></div>')
    return '\n'.join(out)


wall = lambda case: {p: times[p][case]['wall'] for p in programs}
task_rows = [('9 trajectories, one at a time', '', wall('folder_j1')),
             ('9 trajectories, 4 at a time', '', wall('folder_j4')),
             ('Statistics of 100 runs', 'without drawing plots', wall('statistics'))]
stage_rows = []
for label, note, keys in [('Reading the .mol files', '', ['read']),
                          ('Finding the bonds', 'all pair distances', ['bonds']),
                          ('Naming molecules, writing logs', '', ['smiles', 'log']),
                          ('Starting the program', '', ['start'])]:
    values = {p: sum(stages[p][k] for k in keys) for p in programs if p in stages and all(k in stages[p] for k in keys)}
    stage_rows.append((label, note, values))
for rows in (task_rows, stage_rows):
    for k, (label, note, values) in enumerate(rows):
        newest = [p for p in programs if p in values][-1]
        gain = ratio(values['python'], values[newest])
        if gain:
            rows[k] = (label, f'{gain} faster with {"Rattle" if newest == "rattle" else "Rust"}' + (f', {note}' if note else ''), values)

files = times['python']['files']
table = ''.join(
    f'<tr><td>{html.escape(name.split("_traj")[0])}</td>'
    + ''.join(f'<td>{times[p]["files"][name]["wall"] * 1000:.1f}</td>' for p in programs)
    + f'<td>{files[name]["wall"] / times[programs[-1]]["files"][name]["wall"]:.0f}×</td></tr>' for name in files)
heads = ''.join(f'<th>{NAMES[p]}</th>' for p in programs)
legend = ''.join(f'<span><i class="{p}"></i>{NAMES[p]}</span>' for p in programs)
page = f'''<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width">
<title>BREAKDOWN: Python against the port</title><style>
:root {{ --python:#f47230; --rust:#257de0; --rattle:#00b894; color-scheme:light dark }}
@media (prefers-color-scheme:dark) {{ :root:not([data-theme=light]) {{ --python:#e76624; --rust:#338ced; --rattle:#00a888 }} }}
:root[data-theme=dark], :root.dark {{ --python:#e76624; --rust:#338ced; --rattle:#00a888 }}
body {{ font:14px/1.4 var(--font-sans,system-ui,sans-serif); color:var(--foreground,CanvasText); margin:0 }}
h2 {{ font-size:15px; font-weight:600; margin:22px 0 10px }}
small, .legend, .axis, p {{ color:var(--muted-foreground,GrayText) }}
.legend {{ display:flex; flex-wrap:wrap; gap:4px 18px; font-size:13px }}
.legend i {{ display:inline-block; width:10px; height:10px; border-radius:3px; margin-right:6px }}
.row {{ display:grid; grid-template-columns:210px 1fr; gap:14px; align-items:center; margin-bottom:12px }}
.name small {{ display:block; font-size:12px }}
.bars {{ position:relative }}
.hit {{ display:flex; align-items:center; gap:7px; height:19px; outline-offset:1px }}
.hit i {{ height:15px; min-width:1px; border-radius:0 4px 4px 0; flex:none }}
.hit span {{ font-size:12px; white-space:nowrap; font-variant-numeric:tabular-nums }}
.hit:hover i, .hit:focus i {{ opacity:.8 }}
.python {{ background:var(--python) }} .rust {{ background:var(--rust) }} .rattle {{ background:var(--rattle) }}
.axis .bars {{ height:20px; border-top:1px solid var(--border,#8884); font-size:12px }}
.axis b {{ position:absolute; top:3px; font-weight:400; transform:translateX(-50%) }}
.axis b:first-child {{ transform:none }}
p {{ font-size:12px; margin:10px 0 }}
details {{ font-size:13px }} summary {{ cursor:pointer }}
.scroll {{ overflow-x:auto }} table {{ border-collapse:collapse; margin-top:8px }}
td, th {{ padding:3px 14px 3px 0; text-align:right; font-variant-numeric:tabular-nums; font-weight:400; border-bottom:1px solid var(--border,#8884) }}
td:first-child, th:first-child {{ text-align:left }}
#tip {{ position:fixed; pointer-events:none; display:none; font-size:12px; padding:5px 8px; border-radius:6px; max-width:260px;
 background:var(--popover,Canvas); color:var(--popover-foreground,CanvasText); border:1px solid var(--border,#8886) }}
@media (max-width:520px) {{ .row {{ grid-template-columns:1fr; gap:3px }} .axis .name {{ display:none }} }}
</style></head><body>
<div class="legend">{legend}</div>
<h2>Total time</h2>{chart(task_rows, 7, 2)}
<h2>Where the time goes, 9 trajectories one at a time</h2>{chart(stage_rows, 4, 1)}
<p>Shorter is better. Fastest of 9 repeats, 22-thread laptop, input files already in memory. A first read from a slow disk takes longer for every program.
The stages were timed separately, for Rattle with a build without proof, so their sum differs a little from the total.</p>
<details><summary>Every trajectory as its own process, in milliseconds</summary><div class="scroll">
<table><tr><th>Trajectory</th>{heads}<th>Faster</th></tr>{table}</table></div></details>
<div id="tip" role="status"></div><script>
const tip = document.getElementById('tip');
document.querySelectorAll('.hit').forEach(e => {{
  const show = (x, y) => {{ tip.textContent = e.dataset.tip; tip.style.display = 'block';
    tip.style.left = Math.min(x + 12, innerWidth - tip.offsetWidth - 6) + 'px';
    tip.style.top = Math.min(y + 14, innerHeight - tip.offsetHeight - 6) + 'px' }};
  e.onmousemove = v => show(v.clientX, v.clientY);
  e.onfocus = () => {{ const r = e.getBoundingClientRect(); show(r.left, r.bottom - 10) }};
  e.onmouseleave = e.onblur = () => tip.style.display = 'none' }});
</script></body></html>'''
(folder / 'performance.html').write_text(page)
