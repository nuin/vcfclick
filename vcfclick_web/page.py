"""The single-page web UI, embedded as a string so it ships in the wheel
with no static-file packaging or JS build step. Vanilla JS talks to the
/api endpoints in app.py."""

import json

from cli.filter_registry import DEFAULTS, PHASE_MODES
from cli.preset_schema import SCHEMA, SCHEMA_VERSION
from cli.trio_analysis import CATEGORIES, OPT_IN_CATEGORIES

# The gate inputs of the Trio tab, by filter key: their defaults are the
# registry's, the values `db trio` uses for a flag not typed.
_GATE_KEYS = ("min_gq", "min_dp", "max_af", "min_ab", "max_ab")
# The Trio tab's category list is the CLI's: one definition
# (cli.trio_analysis.CATEGORIES), rendered into the page here so the two
# cannot drift. tests/test_trio_categories.py ties them together.
_TRIO_CATEGORY_OPTIONS = "".join(
    f"<option>{c}</option>" for c in CATEGORIES + OPT_IN_CATEGORIES
)

# The phase menus (Trio, Rank): blank sends nothing (the preset's value, else
# the default `auto`), the modes are the registry's (cli/filter_registry.py).
_PHASE_OPTIONS = '<option value="">(default)</option>' + "".join(
    f"<option>{m}</option>" for m in PHASE_MODES
)

_PAGE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>vcfclick — Variant Interpretation Workbench</title>
<style>
  :root {
    --fg:#0f172a; --muted:#64748b; --pri:#1d4ed8; --pri-dark:#1e40af;
    --bg:#f8fafc; --line:#e2e8f0; --card:#ffffff; --hdr:#0f172a;
    --accent:#0ea5e9; --warn:#b45309;
  }
  * { box-sizing: border-box; }
  body { margin:0; font:13.5px/1.5 -apple-system,BlinkMacSystemFont,"Segoe UI",Inter,sans-serif; color:var(--fg); background:var(--bg); }
  header { display:flex; align-items:center; gap:10px; padding:9px 16px; background:var(--hdr); color:#f8fafc; position:sticky; top:0; z-index:20; }
  header h1 { font-size:15px; margin:0; font-weight:700; letter-spacing:-.01em; display:flex; align-items:center; gap:8px; }
  header .logo-dot { width:9px; height:9px; border-radius:50%; background:#38bdf8; display:inline-block; }
  header .db { font:12px ui-monospace,Menlo,monospace; color:#93c5fd; background:#1e293b; border:1px solid #334155; padding:2px 8px; border-radius:5px; }
  .mode-pill { font:11px ui-monospace,Menlo,monospace; padding:2px 8px; border-radius:999px; border:1px solid #334155; color:#cbd5e1; background:#1e293b; }
  .mode-pill.curate { color:#86efac; background:#052e16; border-color:#166534; font-weight:600; }
  header .hdr-btn { background:#1e293b; color:#cbd5e1; border:1px solid #334155; border-radius:5px; padding:3px 9px; font-size:11px; cursor:pointer; }
  header .hdr-btn:hover { background:#334155; color:#fff; }
  .layout { display:flex; min-height:calc(100vh - 44px); }
  aside { width:210px; border-right:1px solid var(--line); padding:12px; background:#fff; overflow:auto; flex-shrink:0; }
  aside.collapsed { display:none; }
  aside h2 { font-size:10.5px; text-transform:uppercase; letter-spacing:.06em; color:var(--muted); margin:0 0 8px; }
  .tbl { margin-bottom:8px; }
  .tbl > .name { font:12px ui-monospace,monospace; font-weight:600; cursor:pointer; color:#334155; }
  .tbl > .name:hover { color:var(--pri); }
  .tbl .cols { font:11px ui-monospace,monospace; color:var(--muted); padding-left:10px; display:none; }
  .tbl.open .cols { display:block; }
  main { flex:1; padding:14px 18px; overflow:auto; min-width:0; }
  nav.top-tabs { display:flex; gap:2px; margin-bottom:14px; border-bottom:1px solid var(--line); flex-wrap:wrap; align-items:center; background:#fff; padding:0 10px; border-radius:8px 8px 0 0; border:1px solid var(--line); }
  nav.top-tabs button { border:0; background:none; padding:9px 14px; font-size:13px; cursor:pointer; color:var(--muted); border-bottom:2px solid transparent; font-weight:500; }
  nav.top-tabs button:hover { color:var(--fg); }
  nav.top-tabs button.active { color:var(--pri); border-bottom-color:var(--pri); font-weight:600; }
  nav.top-tabs a.nav-link { margin-left:auto; font-size:12px; color:var(--muted); text-decoration:none; padding:6px 8px; }
  nav.top-tabs a.nav-link:hover { color:var(--pri); }
  .panel { display:none; }
  .panel.active { display:block; }
  textarea, input, select { font-family:ui-monospace,Menlo,monospace; font-size:12.5px; border:1px solid var(--line); border-radius:6px; padding:6px 8px; width:100%; background:#fff; color:var(--fg); }
  input:focus, select:focus, textarea:focus { outline:none; border-color:var(--pri); box-shadow:0 0 0 2px rgba(29,78,216,.12); }
  input[type=checkbox] { width:auto; margin:0; vertical-align:middle; }
  textarea { resize:vertical; }
  .row { display:flex; gap:10px; flex-wrap:wrap; align-items:flex-end; margin-bottom:10px; }
  .row > div { flex:1; min-width:110px; }
  label { display:block; font-size:11px; color:var(--muted); margin-bottom:3px; font-weight:500; }
  label.chk { display:inline-flex; align-items:center; gap:6px; font-size:12px; color:var(--fg); margin:0 12px 0 0; cursor:pointer; }
  button.run { background:var(--pri); color:#fff; border:0; border-radius:6px; padding:7px 15px; font-size:12.5px; font-weight:600; cursor:pointer; }
  button.run:hover { background:var(--pri-dark); }
  button.sec { background:#fff; color:var(--fg); border:1px solid var(--line); border-radius:6px; padding:6px 11px; font-size:12px; cursor:pointer; font-weight:500; }
  button.sec:hover { background:#f1f5f9; border-color:#cbd5e1; }
  button.sm { padding:3px 8px; font-size:11px; border-radius:5px; }
  button.danger { background:#fff; color:#b91c1c; border:1px solid #fecaca; border-radius:6px; padding:6px 11px; font-size:12px; cursor:pointer; font-weight:500; }
  button.danger:hover { background:#fef2f2; }
  button:disabled { opacity:.48; cursor:not-allowed; }
  pre.sql, pre.cmd { background:#0f172a; color:#e2e8f0; padding:10px 12px; border-radius:6px; overflow:auto; font-size:12px; margin:8px 0; white-space:pre-wrap; word-break:break-all; }
  .err { color:#991b1b; background:#fef2f2; border:1px solid #fecaca; padding:8px 12px; border-radius:6px; margin:8px 0; font-size:12.5px; }
  .ok { color:#166534; background:#f0fdf4; border:1px solid #bbf7d0; padding:8px 12px; border-radius:6px; margin:8px 0; font-size:12.5px; }
  .note { color:#92400e; background:#fffbeb; border:1px solid #fde68a; padding:7px 11px; border-radius:6px; margin:8px 0; font-size:12px; }
  .results { overflow:auto; border:1px solid var(--line); border-radius:7px; background:#fff; margin-bottom:10px; }
  table { border-collapse:collapse; width:100%; font:12px ui-monospace,monospace; }
  th, td { text-align:left; padding:5px 9px; border-bottom:1px solid var(--line); white-space:nowrap; }
  td.wrap { white-space:normal; max-width:360px; }
  th { background:#f8fafc; color:var(--muted); position:sticky; top:0; font-weight:600; font-size:11px; text-transform:uppercase; letter-spacing:.03em; }
  tr.selected td { background:#eff6ff; }
  .meta { font-size:12px; color:var(--muted); margin:6px 2px; }
  .hint { font-size:12px; color:var(--muted); }
  .grid2 { display:grid; grid-template-columns:1fr 1fr; gap:10px; }
  .card { background:var(--card); border:1px solid var(--line); border-radius:8px; padding:12px 14px; margin:10px 0; }
  .card h3 { margin:0 0 8px; font-size:14px; display:flex; align-items:center; gap:8px; flex-wrap:wrap; }
  .toolbar { display:flex; gap:8px; flex-wrap:wrap; align-items:center; margin:8px 0; }

  /* Semantic clinical-genomics badges */
  .badge { display:inline-block; padding:1px 7px; border-radius:999px; font:11px ui-monospace,monospace; font-weight:600; border:1px solid transparent; vertical-align:middle; }
  .cls-P { background:#fee2e2; color:#991b1b; border-color:#fca5a5; }
  .cls-LP { background:#ffedd5; color:#9a3412; border-color:#fdba74; }
  .cls-VUS { background:#fef9c3; color:#854d0e; border-color:#fde047; }
  .cls-LB { background:#e0f2fe; color:#075985; border-color:#7dd3fc; }
  .cls-B { background:#dcfce7; color:#166534; border-color:#86efac; }
  .tag-reported { background:#dcfce7; color:#166534; border-color:#86efac; }
  .tag-candidate { background:#ffedd5; color:#9a3412; border-color:#fdba74; }
  .tag-secondary_finding { background:#ede9fe; color:#5b21b6; border-color:#c4b5fd; }
  .tag-excluded { background:#f1f5f9; color:#475569; border-color:#cbd5e1; }
  .tier-1 { background:#fee2e2; color:#991b1b; border-color:#fca5a5; }
  .tier-2 { background:#ffedd5; color:#9a3412; border-color:#fdba74; }
  .tier-3 { background:#e0f2fe; color:#0369a1; border-color:#7dd3fc; }
  .tier-4 { background:#f1f5f9; color:#475569; border-color:#cbd5e1; }
  .moi-pill { background:#eef2ff; color:#3730a3; border-color:#c7d2fe; }
  .st-met { background:#dbeafe; color:#1e40af; }
  .st-not_met { background:#f1f5f9; color:#64748b; }
  .st-not_evaluable { background:#f8fafc; color:#94a3b8; border-color:#e2e8f0; }
  .st-open { background:#dcfce7; color:#166534; border-color:#86efac; }
  .st-fin { background:#e2e8f0; color:#334155; }
  .hpo-chip { display:inline-block; font:11px ui-monospace,monospace; background:#f1f5f9; border:1px solid var(--line); border-radius:4px; padding:1px 6px; margin:2px 4px 2px 0; color:#334155; }

  /* Emedgene-style KPI strip & Filter pills */
  .kpi-strip { display:grid; grid-template-columns:repeat(auto-fit, minmax(120px, 1fr)); gap:8px; margin:10px 0; }
  .kpi { background:#f8fafc; border:1px solid var(--line); border-radius:7px; padding:8px 11px; }
  .kpi .k-num { font-size:19px; font-weight:700; line-height:1.2; color:var(--fg); }
  .kpi .k-lbl { font-size:11px; color:var(--muted); text-transform:uppercase; letter-spacing:.04em; }
  .filter-bar { display:flex; gap:6px; flex-wrap:wrap; align-items:center; padding:8px 10px; background:#f8fafc; border:1px solid var(--line); border-radius:7px; margin:10px 0; }
  .fpill { border:1px solid var(--line); background:#fff; color:#334155; border-radius:999px; padding:3px 10px; font-size:11.5px; cursor:pointer; font-weight:500; }
  .fpill:hover { border-color:#94a3b8; }
  .fpill.on { background:var(--pri); color:#fff; border-color:var(--pri); }

  /* Split master-detail case interpretation layout */
  .split-workbench { display:grid; grid-template-columns:minmax(310px, 410px) minmax(0, 1fr); gap:12px; align-items:start; margin-top:10px; }
  @media (max-width: 1080px) { .split-workbench { grid-template-columns:1fr; } }
  .queue-pane { border:1px solid var(--line); border-radius:8px; background:#fff; max-height:78vh; overflow:auto; }
  .queue-head { padding:8px 11px; border-bottom:1px solid var(--line); background:#f8fafc; font-size:12px; font-weight:600; color:#334155; display:flex; justify-content:space-between; align-items:center; position:sticky; top:0; z-index:2; }
  .q-item { padding:9px 11px; border-bottom:1px solid var(--line); cursor:pointer; transition:background .1s; }
  .q-item:hover { background:#f8fafc; }
  .q-item.selected { background:#eff6ff; border-left:3px solid var(--pri); padding-left:8px; }
  .q-item .q-top { display:flex; justify-content:space-between; align-items:center; gap:6px; margin-bottom:3px; }
  .q-item .q-gene { font-weight:700; font-size:13.5px; color:var(--fg); }
  .q-item .q-var { font:11.5px ui-monospace,monospace; color:#475569; overflow:hidden; text-overflow:ellipsis; white-space:nowrap; }
  .q-item .q-meta { display:flex; gap:5px; flex-wrap:wrap; margin-top:4px; align-items:center; }

  /* Variant inspector sub-tabs */
  .inspector-pane { border:1px solid var(--line); border-radius:8px; background:#fff; overflow:hidden; }
  .insp-hdr { padding:12px 14px; border-bottom:1px solid var(--line); background:linear-gradient(180deg,#ffffff,#f8fafc); }
  .insp-hdr h3 { margin:0 0 6px; font-size:15px; display:flex; align-items:center; gap:8px; flex-wrap:wrap; }
  .ext-links { display:flex; gap:6px; flex-wrap:wrap; align-items:center; margin-top:6px; }
  .ext-links a { font-size:11px; color:var(--pri); text-decoration:none; background:#eff6ff; border:1px solid #bfdbfe; padding:1px 7px; border-radius:4px; }
  .ext-links a:hover { background:#dbeafe; }
  .subtabs { display:flex; gap:2px; border-bottom:1px solid var(--line); padding:0 12px; background:#f8fafc; overflow-x:auto; }
  .subtabs button { border:0; background:none; padding:8px 12px; font-size:12px; font-weight:600; color:var(--muted); cursor:pointer; border-bottom:2px solid transparent; white-space:nowrap; }
  .subtabs button.active { color:var(--pri); border-bottom-color:var(--pri); background:#fff; }
  .insp-body { padding:12px 14px; }

  /* ACMG Pill Matrix (Emedgene style) */
  .acmg-matrix { margin:8px 0 10px; }
  .acmg-row { display:flex; flex-wrap:wrap; gap:5px; align-items:center; margin-bottom:6px; }
  .acmg-row-lbl { font-size:10.5px; text-transform:uppercase; letter-spacing:.05em; color:var(--muted); width:76px; font-weight:600; }
  .acmg-pill { font:11px ui-monospace,monospace; font-weight:600; padding:3px 8px; border-radius:5px; border:1px solid var(--line); background:#f8fafc; color:#94a3b8; cursor:pointer; transition:all .1s; }
  .acmg-pill:hover { border-color:#64748b; color:var(--fg); }
  .acmg-pill.p-vs { background:#991b1b; color:#fff; border-color:#7f1d1d; }
  .acmg-pill.p-s { background:#dc2626; color:#fff; border-color:#b91c1c; }
  .acmg-pill.p-m { background:#ea580c; color:#fff; border-color:#c2410c; }
  .acmg-pill.p-sup { background:#f59e0b; color:#fff; border-color:#d97706; }
  .acmg-pill.b-sa { background:#14532d; color:#fff; border-color:#052e16; }
  .acmg-pill.b-s { background:#16a34a; color:#fff; border-color:#15803d; }
  .acmg-pill.b-m { background:#0284c7; color:#fff; border-color:#0369a1; }
  .acmg-pill.b-sup { background:#38bdf8; color:#0c4a6e; border-color:#0284c7; }
  .acmg-pill.ov { box-shadow:0 0 0 2px #6366f1; }

  /* Evidence Graph & Score Breakdown */
  .graph-wrap { border:1px solid var(--line); border-radius:7px; background:#fcfdff; padding:8px; overflow:auto; margin-bottom:10px; }
  .score-bars { display:grid; grid-template-columns:repeat(auto-fill, minmax(200px, 1fr)); gap:8px; margin:8px 0; }
  .sbar-item { border:1px solid var(--line); border-radius:6px; padding:6px 9px; background:#f8fafc; }
  .sbar-top { display:flex; justify-content:space-between; font-size:11.5px; margin-bottom:4px; }
  .sbar-track { height:6px; border-radius:999px; background:#e2e8f0; overflow:hidden; }
  .sbar-fill { height:100%; border-radius:999px; background:var(--pri); }
  .sbar-fill.neg { background:#64748b; }

  /* Evidence cards & points bar */
  .ev-grid { display:grid; grid-template-columns:repeat(auto-fill, minmax(225px, 1fr)); gap:8px; margin:8px 0; }
  .ev-card { border:1px solid var(--line); border-radius:6px; padding:8px 10px; background:#f8fafc; font-size:12px; }
  .ev-card .ev-head { display:flex; justify-content:space-between; align-items:center; gap:6px; margin-bottom:4px; font-weight:600; font-family:ui-monospace,monospace; }
  .pts-bar { height:10px; border-radius:999px; background:linear-gradient(90deg,#16a34a 0%,#38bdf8 28%,#eab308 48%,#f97316 70%,#dc2626 100%); position:relative; margin:8px 0 4px; max-width:420px; }
  .pts-marker { position:absolute; top:-4px; width:4px; height:18px; background:#0f172a; border-radius:2px; transform:translateX(-2px); }
  .crit-sel { min-width:128px; padding:3px 6px; font-size:11px; }
  .override-pill { font:10px ui-monospace,monospace; padding:1px 5px; border-radius:4px; background:#fef3c7; color:#92400e; margin-left:4px; }
  .override-pill.log { background:#e0e7ff; color:#3730a3; }
  .lit-item { border:1px solid var(--line); border-radius:6px; padding:8px 10px; margin-bottom:6px; background:#fff; }
  .lit-item a { color:var(--pri); font-weight:600; text-decoration:none; }
  .lit-item a:hover { text-decoration:underline; }
  .hpo-wrap { position:relative; }
  .hpo-menu { position:absolute; left:0; right:0; top:100%; z-index:30; background:#fff; border:1px solid #cbd5e1; border-radius:6px; box-shadow:0 8px 20px rgba(15,23,42,.12); max-height:210px; overflow:auto; display:none; margin-top:2px; }
  .hpo-menu.open { display:block; }
  .hpo-opt { padding:6px 9px; font-size:12px; cursor:pointer; border-bottom:1px solid #f1f5f9; display:flex; gap:8px; align-items:baseline; }
  .hpo-opt:hover { background:#eff6ff; }
  .hpo-opt code { color:var(--pri); font-weight:600; flex-shrink:0; }
  .kbd { font:10px ui-monospace,monospace; background:#e2e8f0; color:#334155; padding:1px 4px; border-radius:3px; }
</style>
</head>
<body>
<header>
  <h1><span class="logo-dot"></span>vcfclick</h1>
  <span class="db" id="dbname">—</span>
  <span class="mode-pill" id="mode-pill">read-only</span>
  <button class="hdr-btn" onclick="$('schema-aside').classList.toggle('collapsed')">Schema</button>
  <button class="hdr-btn" onclick="toggleAnnotationsDrawer()">Annotations</button>
  <span style="margin-left:auto; font-size:11.5px; color:#94a3b8">local workbench · localhost only · research preview, not clinical</span>
</header>
<div id="ann-drawer" style="display:none; padding:10px 18px; background:#fff; border-bottom:1px solid var(--line)"></div>
<div class="layout">
  <aside id="schema-aside">
    <h2>Cohort Schema</h2>
    <div id="schema"></div>
  </aside>
  <main>
    <nav class="top-tabs">
      <button data-tab="cases" class="active">Cases</button>
      <button data-tab="rank">Rank</button>
      <button data-tab="evidence">Evidence &amp; ACMG</button>
      <button data-tab="sv">CNV / SV</button>
      <button data-tab="str">STR</button>
      <button data-tab="roh">ROH &amp; UPD</button>
      <button data-tab="mito">mtDNA</button>
      <button data-tab="pgx">PGx</button>
      <button data-tab="trio">Trio</button>
      <button data-tab="compare">Compare</button>
      <button data-tab="query">SQL</button>
      <button data-tab="ask">Ask</button>
      <button data-tab="combine">Combine</button>
      <a class="nav-link" href="/cases" target="_blank" rel="noopener">Print reports ↗</a>
    </nav>

    <section class="panel active" id="panel-cases">
      <div class="toolbar">
        <button class="sec" onclick="loadCases()">Refresh cases</button>
        <button class="run" onclick="toggleNewCase()">+ New case</button>
        <button class="sec" onclick="switchTab('rank')">Quick rank proband</button>
        <span class="hint" id="cases-mode-hint"></span>
      </div>
      <div id="new-case-box" class="card" style="display:none">
        <h3>Create case (<code>vcfclick db case create</code>)</h3>
        <div class="row">
          <div style="max-width:180px"><label>case name (lowercase)</label><input id="nc-name" placeholder="fam1_proband" oninput="updateNewCaseCmd()" /></div>
          <div style="max-width:180px"><label>proband</label><select id="nc-proband" onchange="updateNewCaseCmd()"></select></div>
          <div style="max-width:130px"><label>mode</label>
            <select id="nc-mode" onchange="updateNewCaseCmd()"><option>focused</option><option>discovery</option><option>carrier</option></select></div>
          <div style="max-width:90px"><label>limit</label><input id="nc-limit" type="number" value="50" min="1" max="1000" oninput="updateNewCaseCmd()" /></div>
        </div>
        <div class="row">
          <div class="hpo-wrap"><label>HPO terms (type name or HP ID)</label><input id="nc-hpo" autocomplete="off" placeholder="Seizure, HP:0001250" oninput="updateNewCaseCmd(); hpoSuggest('nc-hpo','nc-hpo-menu')" /><div class="hpo-menu" id="nc-hpo-menu"></div></div>
          <div style="max-width:200px"><label>preset (optional)</label><input id="nc-preset" placeholder="broad-first-pass" oninput="updateNewCaseCmd()" /></div>
        </div>
        <details style="margin:4px 0 8px"><summary style="cursor:pointer; font-size:12px; color:var(--pri); font-weight:600">Extract HPO from clinical note (offline, negation-aware)</summary>
          <textarea id="nc-note-txt" rows="3" style="margin-top:6px" placeholder="3yo child with intractable seizures, hypotonia, global developmental delay; no ataxia."></textarea>
          <div class="toolbar"><button type="button" class="sec sm" onclick="extractHpoInto('nc-note-txt','nc-hpo','nc-hpo-ext')">Extract HPO</button></div>
          <div id="nc-hpo-ext"></div>
        </details>
        <div class="toolbar">
          <label class="chk"><input id="nc-sf" type="checkbox" onchange="updateNewCaseCmd()" /> Secondary findings (ACMG SF v3.2)</label>
          <label class="chk"><input id="nc-pp4" type="checkbox" onchange="updateNewCaseCmd()" /> PP4 phenotype</label>
          <label class="chk"><input id="nc-ps4" type="checkbox" onchange="updateNewCaseCmd()" /> PS4 case store</label>
          <label class="chk"><input id="nc-if" type="checkbox" onchange="updateNewCaseCmd()" /> Internal frequency</label>
        </div>
        <div class="toolbar">
          <button class="run" id="nc-submit" onclick="submitNewCase()">Create case</button>
          <button class="sec" onclick="copyText($('nc-cmd').textContent)">Copy CLI command</button>
        </div>
        <pre class="cmd" id="nc-cmd"></pre>
        <div id="nc-out"></div>
      </div>
      <div id="cases-list"></div>
      <div id="case-detail"></div>
    </section>

    <section class="panel" id="panel-rank">
      <p class="hint">Research preview, not clinical: one ranked list per proband (<code>vcfclick db rank</code>). Click <strong>Inspect ACMG</strong> on any candidate to explore its evidence graph, ACMG matrix, and cached literature.</p>
      <div class="row">
        <div style="max-width:220px"><label>proband</label><select id="r-proband"></select></div>
        <div class="hpo-wrap"><label>HPO terms (type name or HP ID)</label><input id="r-hpo" autocomplete="off" placeholder="Seizure, HP:0001250" oninput="hpoSuggest('r-hpo','r-hpo-menu')" /><div class="hpo-menu" id="r-hpo-menu"></div></div>
        <div style="max-width:130px"><label>mode</label>
          <select id="r-mode"><option>focused</option><option>discovery</option><option>carrier</option></select></div>
        <div style="max-width:140px"><label>phase</label>
          <select id="r-phase">__PHASE_OPTIONS__</select></div>
        <div style="max-width:90px"><label>limit</label><input id="r-limit" type="number" value="50" min="1" max="1000" /></div>
      </div>
      <div class="toolbar">
        <label class="chk"><input id="r-sf" type="checkbox" /> Secondary findings (ACMG SF v3.2)</label>
        <button class="run" onclick="runRank()">Rank</button>
        <button class="sec" onclick="seedCaseFromRank()">Save as Case…</button>
      </div>
      <details style="margin:4px 0 8px"><summary style="cursor:pointer; font-size:12px; color:var(--pri); font-weight:600">Extract HPO from clinical note (offline)</summary>
        <textarea id="r-note-txt" rows="2" style="margin-top:6px" placeholder="Paste clinical summary to extract observed &amp; negated HPO terms…"></textarea>
        <div class="toolbar"><button type="button" class="sec sm" onclick="extractHpoInto('r-note-txt','r-hpo','r-hpo-ext')">Extract HPO</button></div>
        <div id="r-hpo-ext"></div>
      </details>
      <div id="r-out"></div>
    </section>

    <section class="panel" id="panel-evidence">
      <p class="hint">Research preview, not clinical: inspect variant evidence, interactive ACMG pill matrix, live override simulation (<code>POST /api/acmg/preview</code>), and cached literature (<code>GET /api/literature</code>).</p>
      <div class="row">
        <div style="max-width:200px"><label>proband</label><select id="e-proband"></select></div>
        <div style="max-width:260px"><label>variant (CHROM:POS:REF:ALT)</label><input id="e-var" placeholder="chr1:1000:A:G" /></div>
        <div class="hpo-wrap"><label>HPO terms (type name or HP ID)</label><input id="e-hpo" autocomplete="off" placeholder="Seizure, HP:0001250" oninput="hpoSuggest('e-hpo','e-hpo-menu')" /><div class="hpo-menu" id="e-hpo-menu"></div></div>
      </div>
      <div class="toolbar">
        <label class="chk"><input id="e-acmg" type="checkbox" checked /> ACMG criteria</label>
        <label class="chk"><input id="e-pp4" type="checkbox" /> PP4 phenotype</label>
        <label class="chk"><input id="e-ps4" type="checkbox" /> PS4 case store</label>
        <label class="chk"><input id="e-pp5" type="checkbox" /> Allow PP5/BP6</label>
        <label class="chk"><input id="e-lb2" type="checkbox" /> LB with 2 supporting</label>
        <button class="run" onclick="runEvidence()">Inspect</button>
      </div>
      <details class="card" style="margin:8px 0">
        <summary style="cursor:pointer; font-weight:600; font-size:12.5px">Inline user-asserted evidence (PS3 / BS3 / PS4 / PP4 / PM3 / PP1…) <span class="hint" id="ue-count">(0 rows)</span></summary>
        <div class="row" style="margin-top:8px">
          <div style="max-width:110px"><label>criterion</label><select id="ue-code"><option>PS3</option><option>BS3</option><option>PS4</option><option>PP4</option><option>PM3</option><option>PS2</option><option>PM6</option><option>PP1</option><option>BS4</option><option>BP2</option><option>BP5</option></select></div>
          <div style="max-width:125px"><label>strength</label><select id="ue-str"><option value="">(auto/metric)</option><option>Supporting</option><option>Moderate</option><option>Strong</option><option>Very Strong</option></select></div>
          <div style="max-width:100px"><label>OddsPath</label><input id="ue-op" placeholder="e.g. 25" /></div>
          <div style="max-width:120px"><label>PMIDs</label><input id="ue-pmids" placeholder="31234567" /></div>
          <div style="max-width:120px"><label>assessor</label><input id="ue-assessor" placeholder="curator" /></div>
          <div><label>note</label><input id="ue-note" placeholder="functional assay / case report" /></div>
          <div style="flex:0"><button class="sec" onclick="addUserEvidenceRow()">+ Add</button></div>
        </div>
        <div id="ue-list"></div>
      </details>
      <div id="e-out"></div>
    </section>

    <section class="panel" id="panel-sv">
      <p class="hint">Research preview, not clinical: CNV &amp; structural variant triage with ClinGen HI/TS dosage and ACMG SF v3.2 overlap (<code>vcfclick db sv</code>).</p>
      <div class="row">
        <div style="max-width:220px"><label>proband (blank = cohort-wide)</label><select id="sv-proband"></select></div>
        <div style="max-width:130px"><label>SV type</label><select id="sv-type"><option value="">All</option><option>DEL</option><option>DUP</option><option>INV</option><option>INS</option><option>CNV</option><option>BND</option></select></div>
        <div style="max-width:110px"><label>min size (bp)</label><input id="sv-min" type="number" value="50" min="1" /></div>
        <div style="max-width:90px"><label>limit</label><input id="sv-limit" type="number" value="200" min="1" max="1000" /></div>
        <div style="flex:0"><button class="run" onclick="runSv()">Screen CNVs / SVs</button></div>
      </div>
      <div id="sv-out"></div>
    </section>

    <section class="panel" id="panel-str">
      <p class="hint">Research preview, not clinical: repeat-expansion screening from ExpansionHunter / GangSTR / TRGT VCFs (<code>vcfclick db str</code>).</p>
      <div class="row">
        <div style="max-width:220px"><label>sample</label><select id="str-sample"></select></div>
        <div style="max-width:170px"><label class="chk" style="margin-top:18px"><input id="str-all" type="checkbox" /> Include normal loci</label></div>
        <div style="flex:0"><button class="run" onclick="runStr()">Screen STRs</button></div>
      </div>
      <div id="str-out"></div>
    </section>

    <section class="panel" id="panel-roh">
      <p class="hint">Research preview, not clinical: autosomal Runs of Homozygosity (<code>vcfclick db roh</code>) and trio Uniparental Disomy screening (<code>vcfclick db upd</code>).</p>
      <div class="row">
        <div style="max-width:220px"><label>sample / proband</label><select id="roh-sample"></select></div>
        <div style="max-width:110px"><label>min variants</label><input id="roh-minv" type="number" value="20" min="2" /></div>
        <div style="max-width:110px"><label>min Mb</label><input id="roh-minmb" type="number" step="0.5" value="1.0" min="0.01" /></div>
        <div style="max-width:120px"><label>max het rate</label><input id="roh-het" type="number" step="0.01" value="0.02" min="0" max="0.5" /></div>
        <div style="flex:0"><button class="run" onclick="runRohUpd()">Run ROH + UPD</button></div>
      </div>
      <div id="roh-out"></div>
    </section>

    <section class="panel" id="panel-mito">
      <p class="hint">Research preview, not clinical: mitochondrial (<code>chrM</code>/<code>MT</code>) heteroplasmy, maternal transmission shift, and canonical rCRS loci (<code>vcfclick db mito</code>).</p>
      <div class="row">
        <div style="max-width:220px"><label>proband</label><select id="m-proband"></select></div>
        <div style="max-width:140px"><label>min heteroplasmy</label><input id="m-hf" type="number" step="0.01" value="0.05" min="0" max="1" /></div>
        <div style="max-width:100px"><label>min DP</label><input id="m-dp" type="number" value="10" min="0" /></div>
        <div style="flex:0"><button class="run" onclick="runMito()">Screen mtDNA</button></div>
      </div>
      <div id="m-out"></div>
    </section>

    <section class="panel" id="panel-pgx">
      <p class="hint">Research preview, not clinical: curated GRCh38 CPIC Level A pharmacogenomics SNV screen (<code>vcfclick db pgx</code>).</p>
      <div class="row">
        <div style="max-width:220px"><label>sample</label><select id="p-sample"></select></div>
        <div style="max-width:100px"><label>min GQ</label><input id="p-gq" type="number" value="20" min="0" /></div>
        <div style="flex:0"><button class="run" onclick="runPgx()">Screen PGx</button></div>
      </div>
      <div id="p-out"></div>
    </section>

    <section class="panel" id="panel-trio">
      <div class="row">
        <div style="max-width:220px"><label>proband</label><select id="t-proband"></select></div>
        <div style="max-width:150px"><label>category</label>
          <select id="t-cat">__TRIO_CATEGORY_OPTIONS__</select></div>
        <div style="max-width:200px"><label>preset</label>
          <select id="t-preset" onchange="pickPreset()"><option value="">(none)</option></select></div>
        <div style="max-width:90px"><label>min GQ</label><input id="t-gq" type="number" value="__MIN_GQ__" /></div>
        <div style="max-width:90px"><label>min DP</label><input id="t-dp" type="number" value="__MIN_DP__" /></div>
        <div style="max-width:110px"><label>max AF</label><input id="t-af" type="number" step="0.01" placeholder="__MAX_AF__ (auto)" /></div>
        <div style="max-width:90px"><label>min AB</label><input id="t-minab" type="number" step="0.05" value="__MIN_AB__" /></div>
        <div style="max-width:90px"><label>max AB</label><input id="t-maxab" type="number" step="0.05" value="__MAX_AB__" /></div>
        <div style="max-width:170px"><label>every gate must bind</label>
          <input id="t-rb" type="checkbox" title="off runs a preset such as strict-denovo where a gate cannot bind (--no-require-bound-gates)" /></div>
        <div style="max-width:140px"><label>phase (comphet)</label>
          <select id="t-phase" title="--phase: the proband's read-backed phase for compound het">__PHASE_OPTIONS__</select></div>
      </div>
      <div style="margin:8px 0"><button class="run" onclick="runTrio()">Run</button>
        <button class="sec" onclick="downloadPreset()">Download current gates as preset</button>
        <span class="hint">read-only: save it with <code>vcfclick preset import FILE --as NAME</code></span></div>
      <div id="t-preset-info" class="hint"></div>
      <div id="t-ped"></div>
      <div id="t-out"></div>
    </section>

    <section class="panel" id="panel-compare">
      <p class="hint">Compare 2–32 labelled samples at variant, gene, or phenotype level (<code>POST /api/compare</code>, read-only).</p>
      <div class="row">
        <div><label>affected samples (comma separated)</label><input id="cmp-aff" placeholder="S1, S2" /></div>
        <div><label>unaffected samples (comma separated)</label><input id="cmp-unaff" placeholder="S3, S4" /></div>
        <div><label>compare samples (optional)</label><input id="cmp-cmp" placeholder="S5" /></div>
      </div>
      <div class="row">
        <div style="max-width:140px"><label>view</label>
          <select id="cmp-view"><option>summary</option><option>shared</option><option>different</option><option>genes</option><option>flagged</option><option>phenotype</option></select></div>
        <div style="max-width:150px"><label>HPO method</label>
          <select id="cmp-hpom"><option value="ic">ic</option><option value="resnik">resnik</option><option value="disease">disease</option></select></div>
        <div class="hpo-wrap"><label>HPO terms (type name or HP ID)</label><input id="cmp-hpo" autocomplete="off" placeholder="Seizure, HP:0001250" oninput="hpoSuggest('cmp-hpo','cmp-hpo-menu')" /><div class="hpo-menu" id="cmp-hpo-menu"></div></div>
        <div style="max-width:170px"><label>preset (optional)</label><input id="cmp-preset" placeholder="" /></div>
        <div style="max-width:90px"><label>limit</label><input id="cmp-limit" type="number" value="200" min="1" max="5000" /></div>
      </div>
      <div class="toolbar">
        <label class="chk"><input id="cmp-clv" type="checkbox" /> Exclude ClinVar Benign / Likely benign (<code>--clinvar-exclude</code>)</label>
        <button class="run" onclick="runCompare()">Compare</button>
        <span class="hint" id="cmp-samples-hint"></span>
      </div>
      <div id="cmp-out"></div>
    </section>

    <section class="panel" id="panel-query">
      <textarea id="q-sql" rows="5">SELECT chrom, pos, ref, alt FROM variants LIMIT 20</textarea>
      <div style="margin:8px 0"><button class="run" onclick="runQuery()">Run</button></div>
      <div id="q-out"></div>
    </section>

    <section class="panel" id="panel-ask">
      <div class="row">
        <div style="max-width:140px">
          <label>provider</label>
          <select id="a-provider"><option value="gemini">Gemini</option><option value="anthropic">Anthropic</option></select>
        </div>
        <div><label>API key (kept in your browser)</label><input id="a-key" type="password" placeholder="paste key" /></div>
        <div style="max-width:200px"><label>model (optional)</label><input id="a-model" placeholder="default" /></div>
      </div>
      <textarea id="a-q" rows="2" placeholder="Which variants have the highest allele frequency?"></textarea>
      <div style="margin:8px 0"><button class="run" onclick="askNl()">Ask</button></div>
      <div id="a-out"></div>
    </section>

    <section class="panel" id="panel-combine">
      <p class="hint">Combine two call sets that may share samples (GATK3 CombineVariants). Input order is priority.</p>
      <div class="grid2">
        <div><label>first.vcf</label><textarea id="c-a" rows="7">##fileformat=VCFv4.2
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2
chr1	101	.	A	T	.	.	.	GT	0/1	0/1
chr1	202	.	C	A	.	.	.	GT	1/1	0/1</textarea></div>
        <div><label>second.vcf</label><textarea id="c-b" rows="7">##fileformat=VCFv4.2
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S2	S3
chr1	202	.	C	A	.	.	.	GT	1/1	0/1
chr1	404	.	T	G	.	.	.	GT	0/0	1/1</textarea></div>
      </div>
      <div class="row" style="margin-top:10px">
        <div style="max-width:130px"><label>--min-callsets</label><input id="c-min" type="number" value="1" min="1" max="2" /></div>
        <div style="flex:0"><button class="run" onclick="runCombine()">Combine</button></div>
      </div>
      <div id="c-out"></div>
    </section>
  </main>
</div>
<script>
const $ = (id) => document.getElementById(id);
const CSRF_TOKEN = __CSRF_TOKEN__;
let CURATE_ENABLED = __CURATE_ENABLED__;
let DB_NAME = '';
let ACMG_CATALOG = null;
let META_FAMILIES = [];
let META_SAMPLES = [];
let BAM_VIEWER = false;
let USER_EV_ROWS = [];
const PATH_CODES = ['PVS1','PS1','PS2','PS3','PS4','PM1','PM2','PM3','PM4','PM5','PM6','PP1','PP2','PP3','PP4','PP5'];
const BEN_CODES = ['BA1','BS1','BS2','BS3','BS4','BP1','BP2','BP3','BP4','BP5','BP6','BP7'];

function esc(s){ return String(s).replace(/[&<>"]/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[c])); }
function clsBadge(cls){
  if(!cls) return '<span class="hint">—</span>';
  return '<span class="badge cls-'+esc(cls)+'">'+esc(cls)+'</span>';
}
function tagBadge(tag){
  if(!tag) return '';
  return '<span class="badge tag-'+esc(tag)+'">'+esc(tag)+'</span>';
}
function tierBadge(tier){
  if(!tier) return '';
  const m = String(tier).match(/(\d)/);
  const n = m ? m[1] : '4';
  return '<span class="badge tier-'+n+'">'+esc(tier)+'</span>';
}
function stateBadge(st){
  return '<span class="badge st-'+esc(st||'not_evaluable')+'">'+esc((st||'not_evaluable').replace('_',' '))+'</span>';
}
function ptsPercent(pts){
  const clamped = Math.max(-10, Math.min(15, Number(pts)||0));
  return ((clamped + 10) / 25 * 100).toFixed(1);
}
function copyText(t){
  if(navigator.clipboard) navigator.clipboard.writeText(t).catch(()=>{});
}
function shellQuote(s){
  return /^[A-Za-z0-9_.:/@=+-]+$/.test(s) ? s : "'" + String(s).replace(/'/g, "'\\''") + "'";
}

function externalLinksHtml(vkey, gene, diseaseId){
  const parts = String(vkey||'').split(':');
  const chrom = (parts[0]||'').replace(/^chr/i,'');
  const pos = Number(parts[1]||0);
  const ref = parts[2]||'';
  const alt = parts[3]||'';
  const links = [];
  if(chrom && pos && ref && alt){
    links.push('<a target="_blank" rel="noopener" href="https://gnomad.broadinstitute.org/variant/'+encodeURIComponent(chrom+'-'+pos+'-'+ref+'-'+alt)+'?dataset=gnomad_r4">gnomAD v4 ↗</a>');
    links.push('<a target="_blank" rel="noopener" href="https://www.ncbi.nlm.nih.gov/clinvar/?term='+encodeURIComponent(chrom+'[chr] AND '+pos+'[chrpos38]')+'">ClinVar ↗</a>');
    const winStart = Math.max(1, pos - 50), winEnd = pos + 50;
    links.push('<a target="_blank" rel="noopener" href="https://genome.ucsc.edu/cgi-bin/hgTracks?db=hg38&position='+encodeURIComponent('chr'+chrom+':'+winStart+'-'+winEnd)+'">UCSC hg38 ↗</a>');
  }
  if(gene){
    links.push('<a target="_blank" rel="noopener" href="https://pubmed.ncbi.nlm.nih.gov/?term='+encodeURIComponent(gene)+'">PubMed '+esc(gene)+' ↗</a>');
  }
  if(diseaseId){
    const q = encodeURIComponent(diseaseId);
    links.push('<a target="_blank" rel="noopener" href="https://monarchinitiative.org/'+q+'">'+esc(diseaseId)+' ↗</a>');
  }
  if(vkey){
    links.push('<button class="sec sm" onclick="copyText('+esc(JSON.stringify(vkey))+')">Copy variant</button>');
  }
  return '<div class="ext-links">'+links.join('')+'</div>';
}

function renderTable(cols, rows){
  if(!rows || !rows.length) return '<div class="meta">0 rows</div>';
  let h = '<div class="results"><table><thead><tr>' + cols.map(c=>'<th>'+esc(c)+'</th>').join('') + '</tr></thead><tbody>';
  for(const r of rows){ h += '<tr>' + r.map(v=>'<td>'+esc(v===null||v===undefined?'∅':v)+'</td>').join('') + '</tr>'; }
  return h + '</tbody></table></div><div class="meta">'+rows.length+' rows</div>';
}
// relation / confidence / basis of a compound-het pair, and its flags
function phaseCell(ph){
  if(!ph) return '';
  return ph.relation+' / '+ph.confidence+' / '+ph.basis;
}
function phaseFlags(ph){
  if(!ph) return '';
  const f = ph.flags, out = [];
  if(f.conflict) out.push('CONFLICT'+(f.conflict_with?' with '+f.conflict_with:''));
  if(f.phase_discordant) out.push('phase_discordant');
  if(f.parent_carries_pair && f.parent_carries_pair.length) out.push('parent_carries_pair: '+f.parent_carries_pair.join(','));
  if(f.segregation_conflict) out.push('segregation_conflict');
  if(f.close_pair) out.push('close_pair');
  if(f.note) out.push(f.note);
  return out.join('; ');
}
function showResult(el, d){
  let h = '';
  if(d.sql) h += '<pre class="sql">'+esc(d.sql)+'</pre>';
  if(d.error){ h += '<div class="err">'+esc(d.error)+'</div>'; }
  if(d.note){ h += '<div class="note">'+esc(d.note)+'</div>'; }
  if(d.columns) h += renderTable(d.columns, d.rows);
  if(d.pairs){
    h += '<div class="meta">compound-het pairs with the proband\'s phase ('+esc(d.phase.mode)+', hint '+esc(d.phase.hint)+')</div>';
    h += renderTable(['gene','a','b','relation / confidence / basis','flags'],
      d.pairs.map(p => [p.gene, p.a, p.b, phaseCell(p), phaseFlags(p)]));
  }
  el.innerHTML = h || '<div class="meta">no result</div>';
}
async function postJson(url, body, withCsrf){
  const headers = {'content-type':'application/json'};
  if(withCsrf && CSRF_TOKEN) headers['X-VCFClick-CSRF'] = CSRF_TOKEN;
  const r = await fetch(url, {method:'POST', headers, body:JSON.stringify(body)});
  return r.json();
}
function switchTab(tab){
  document.querySelectorAll('nav.top-tabs button').forEach(x=>x.classList.toggle('active', x.dataset.tab===tab));
  document.querySelectorAll('.panel').forEach(x=>x.classList.toggle('active', x.id==='panel-'+tab));
  if(tab === 'cases') loadCases();
}

function updateModeUi(){
  const pill = $('mode-pill');
  if(CURATE_ENABLED){
    pill.textContent = 'curate mode';
    pill.classList.add('curate');
    $('cases-mode-hint').textContent = 'Curation writes enabled (local CSRF protected). Every edit appends to the hash-chained audit log.';
    $('nc-submit').disabled = false;
  } else {
    pill.textContent = 'read-only';
    pill.classList.remove('curate');
    $('cases-mode-hint').innerHTML = 'Read-only preview. Simulate ACMG overrides live here, or restart with <code>vcfclick web ' + esc(DB_NAME||'DB') + ' --curate</code> to save from the browser.';
    $('nc-submit').disabled = true;
  }
}

async function loadMeta(){
  const m = await (await fetch('/api/meta')).json();
  DB_NAME = m.db || '';
  META_FAMILIES = m.families || [];
  META_SAMPLES = m.samples || [];
  BAM_VIEWER = !!m.bam_viewer;
  if(typeof m.curate === 'boolean') CURATE_ENABLED = m.curate;
  updateModeUi();
  $('dbname').textContent = m.db || '(default)';
  $('schema').innerHTML = m.tables.map(t =>
    '<div class="tbl"><div class="name" onclick="this.parentNode.classList.toggle(\'open\')">'+esc(t.name)+
    '</div><div class="cols">'+t.columns.map(esc).join('<br>')+'</div></div>').join('') || '<div class="hint">empty database</div>';
  const opts = (m.probands.length?m.probands:m.samples).map(s=>'<option>'+esc(s)+'</option>').join('');
  ['t-proband','r-proband','e-proband','nc-proband','roh-sample','m-proband','p-sample','str-sample'].forEach(id => { if($(id)) $(id).innerHTML = opts; });
  if($('sv-proband')) $('sv-proband').innerHTML = '<option value="">(all cohort)</option>' + opts;
  if($('cmp-samples-hint') && META_SAMPLES.length){
    $('cmp-samples-hint').textContent = 'Cohort samples: ' + META_SAMPLES.slice(0, 12).join(', ') + (META_SAMPLES.length > 12 ? '…' : '');
  }
  renderTrioPedigree();
  updateNewCaseCmd();
}

// ───────────────────── SVG Pedigree Diagram ─────────────────────

function findTrioMeta(proband, caseSamples){
  for(const fam of META_FAMILIES){
    for(const t of (fam.trios || [])){
      if(t.child === proband) return {family_id: fam.family_id, ...t};
    }
  }
  if(caseSamples && caseSamples.length){
    const fa = caseSamples.find(s => s.role === 'father');
    const mo = caseSamples.find(s => s.role === 'mother');
    const pr = caseSamples.find(s => s.role === 'proband') || {sample: proband, label: 'affected'};
    return {
      family_id: '',
      child: pr.sample || proband,
      father: fa ? fa.sample : null,
      mother: mo ? mo.sample : null,
      affected: pr.label === 'affected' ? 'affected' : 'unknown',
      siblings: [],
    };
  }
  return null;
}

function pedNodeSvg(x, y, shape, affected, label, isProband){
  const fill = affected === 'affected' ? '#1e293b' : (affected === 'unaffected' ? '#ffffff' : '#e2e8f0');
  const stroke = isProband ? '#1d4ed8' : '#334155';
  const sw = isProband ? 2.5 : 1.6;
  let g = '<g><title>'+esc(label + ' (' + (affected || 'unknown') + ')')+'</title>';
  if(shape === 'male'){
    g += '<rect x="'+(x-12)+'" y="'+(y-12)+'" width="24" height="24" fill="'+fill+'" stroke="'+stroke+'" stroke-width="'+sw+'" />';
  } else if(shape === 'female'){
    g += '<circle cx="'+x+'" cy="'+y+'" r="12" fill="'+fill+'" stroke="'+stroke+'" stroke-width="'+sw+'" />';
  } else {
    g += '<polygon points="'+x+','+(y-13)+' '+(x+13)+','+y+' '+x+','+(y+13)+' '+(x-13)+','+y+'" fill="'+fill+'" stroke="'+stroke+'" stroke-width="'+sw+'" />';
  }
  if(isProband){
    g += '<path d="M '+(x-24)+' '+(y+18)+' L '+(x-13)+' '+(y+9)+'" stroke="#1d4ed8" stroke-width="2" />';
    g += '<polygon points="'+(x-13)+','+(y+9)+' '+(x-19)+','+(y+9)+' '+(x-15)+','+(y+15)+'" fill="#1d4ed8" />';
  }
  const short = String(label||'').length > 12 ? String(label).slice(0,10)+'…' : String(label||'');
  g += '<text x="'+x+'" y="'+(y+25)+'" text-anchor="middle" font-size="10" font-weight="'+(isProband?'700':'500')+'" font-family="ui-monospace,monospace" fill="#334155">'+esc(short)+'</text>';
  return g + '</g>';
}

function renderPedigreeSvg(proband, caseSamples){
  const t = findTrioMeta(proband, caseSamples);
  if(!t) return '';
  const hasParents = !!(t.father || t.mother);
  const sibs = (t.siblings || []).slice(0, 5);
  const kids = [{sample: t.child, affected: t.affected || 'affected', isProband: true}].concat(
    sibs.map(s => ({sample: s.sample, affected: s.affected || 'unknown', isProband: false}))
  );
  const spacing = 74;
  const W = Math.max(220, kids.length * spacing + 40);
  const midX = W / 2;
  const H = hasParents ? 124 : 66;
  let svg = '';
  if(hasParents){
    const fx = midX - 44, mx = midX + 44, py = 22, ky = 84;
    if(t.father && t.mother) svg += '<line x1="'+(fx+12)+'" y1="'+py+'" x2="'+(mx-12)+'" y2="'+py+'" stroke="#64748b" stroke-width="1.5" />';
    const startX = midX - ((kids.length - 1) * spacing) / 2;
    const endX = midX + ((kids.length - 1) * spacing) / 2;
    svg += '<line x1="'+midX+'" y1="'+py+'" x2="'+midX+'" y2="56" stroke="#64748b" stroke-width="1.5" />';
    if(kids.length > 1) svg += '<line x1="'+startX+'" y1="56" x2="'+endX+'" y2="56" stroke="#64748b" stroke-width="1.5" />';
    if(t.father) svg += pedNodeSvg(fx, py, 'male', 'unknown', t.father, false);
    if(t.mother) svg += pedNodeSvg(mx, py, 'female', 'unknown', t.mother, false);
    kids.forEach((k, i) => {
      const kx = startX + i * spacing;
      svg += '<line x1="'+kx+'" y1="56" x2="'+kx+'" y2="'+(ky-13)+'" stroke="#64748b" stroke-width="1.5" />';
      svg += pedNodeSvg(kx, ky, 'unknown', k.affected, k.sample, k.isProband);
    });
  } else {
    svg += pedNodeSvg(midX, 24, 'unknown', kids[0].affected, kids[0].sample, true);
  }
  return '<div class="graph-wrap" style="display:inline-block; padding:6px 10px; margin:4px 0"><svg width="'+W+'" height="'+H+'" viewBox="0 0 '+W+' '+H+'" style="display:block">'+svg+'</svg></div>';
}

function renderTrioPedigree(){
  const el = $('t-ped');
  if(!el) return;
  const p = $('t-proband') ? $('t-proband').value : '';
  el.innerHTML = p ? renderPedigreeSvg(p, null) : '';
}

async function loadAcmgCatalog(){
  if(ACMG_CATALOG) return ACMG_CATALOG;
  const d = await (await fetch('/api/acmg/rules')).json();
  if(!d.error) ACMG_CATALOG = d;
  return ACMG_CATALOG;
}

// ───────────────────── Annotations Status & HPO Autocomplete ─────────────────────

async function toggleAnnotationsDrawer(){
  const el = $('ann-drawer');
  if(el.style.display !== 'none'){ el.style.display = 'none'; return; }
  el.style.display = 'block';
  el.innerHTML = '<div class="meta">loading annotation store status…</div>';
  const d = await (await fetch('/api/annotations/status')).json();
  if(d.error){ el.innerHTML = '<div class="err">'+esc(d.error)+'</div>'; return; }
  const counts = d.counts || {};
  let h = '<div class="toolbar" style="margin-top:0"><strong>Annotation Store Status</strong> <button class="sec sm" style="margin-left:auto" onclick="$(\'ann-drawer\').style.display=\'none\'">Close</button></div>';
  h += '<div class="kpi-strip">' + Object.entries(counts).map(([k,v]) => '<div class="kpi"><div class="k-num">'+esc(v.toLocaleString ? v.toLocaleString() : v)+'</div><div class="k-lbl">'+esc(k)+'</div></div>').join('') + '</div>';
  if(d.sources && d.sources.length){
    h += renderTable(['source','release','license','redistribution','loaded at'], d.sources.map(s => [s.source, s.release, s.license_spdx, s.redistribution, s.loaded_at]));
  } else {
    h += '<div class="note">No annotation sources recorded yet. Run <code>vcfclick annotations setup --profile tertiary</code> to bootstrap open reference databases.</div>';
  }
  el.innerHTML = h;
}

let HPO_TIMER = null;
function hpoSuggest(inputId, menuId){
  clearTimeout(HPO_TIMER);
  const input = $(inputId), menu = $(menuId);
  if(!input || !menu) return;
  const parts = input.value.split(',');
  const token = (parts[parts.length - 1] || '').trim();
  if(token.length < 2){ menu.classList.remove('open'); menu.innerHTML = ''; return; }
  HPO_TIMER = setTimeout(async () => {
    const d = await (await fetch('/api/hpo/search?q='+encodeURIComponent(token)+'&limit=10')).json();
    if(d.error || !d.loaded){
      menu.innerHTML = '<div class="hpo-opt"><span class="hint">Local HPO terms not loaded (run <code>vcfclick annotations load-hpo-ontology</code>)</span></div>';
      menu.classList.add('open');
      return;
    }
    if(!d.terms || !d.terms.length){ menu.classList.remove('open'); return; }
    menu.innerHTML = d.terms.map(t =>
      '<div class="hpo-opt" onmousedown="pickHpo('+esc(JSON.stringify(inputId))+','+esc(JSON.stringify(menuId))+','+esc(JSON.stringify(t.id))+')"><code>'+esc(t.id)+'</code><span>'+esc(t.name)+'</span></div>'
    ).join('');
    menu.classList.add('open');
  }, 160);
}

function pickHpo(inputId, menuId, hpoId){
  const input = $(inputId), menu = $(menuId);
  if(!input) return;
  const parts = input.value.split(',').map(s => s.trim()).filter(Boolean);
  if(parts.length) parts[parts.length - 1] = hpoId;
  else parts.push(hpoId);
  input.value = [...new Set(parts)].join(', ') + ', ';
  if(menu) menu.classList.remove('open');
  if(inputId === 'nc-hpo') updateNewCaseCmd();
}

async function extractHpoInto(textId, targetId, outId){
  const text = ($(textId) ? $(textId).value : '').trim();
  const out = $(outId);
  if(!text){ if(out) out.innerHTML = '<div class="hint">Paste clinical text first.</div>'; return; }
  if(out) out.innerHTML = '<div class="meta">extracting HPO terms locally…</div>';
  const d = await postJson('/api/hpo/extract', {text});
  if(d.error){ if(out) out.innerHTML = '<div class="err">'+esc(d.error)+'</div>'; return; }
  if(d.hpo_ids && d.hpo_ids.length && $(targetId)){
    const cur = $(targetId).value.split(/[\s,]+/).filter(Boolean);
    $(targetId).value = [...new Set([...cur, ...d.hpo_ids])].join(', ');
    if(targetId === 'nc-hpo') updateNewCaseCmd();
  }
  let h = '';
  if(d.observed && d.observed.length){
    h += '<div style="margin:4px 0"><span class="hint">Observed: </span>' + d.observed.map(m => '<span class="hpo-chip">'+esc(m.id)+' '+esc(m.name)+'</span>').join('') + '</div>';
  } else {
    h += '<div class="hint">No observed HPO terms matched.</div>';
  }
  if(d.excluded && d.excluded.length){
    h += '<div style="margin:4px 0"><span class="hint">Negated (--hpo-exclude): </span>' + d.excluded.map(m => '<span class="badge tag-excluded">'+esc(m.id)+' '+esc(m.name)+'</span> ').join('') + '</div>';
  }
  if(d.notes && d.notes.length) h += '<div class="hint">'+d.notes.map(esc).join(' ')+'</div>';
  if(out) out.innerHTML = h;
}

document.addEventListener('click', (ev) => {
  if(!ev.target.closest || !ev.target.closest('.hpo-wrap')){
    document.querySelectorAll('.hpo-menu.open').forEach(m => m.classList.remove('open'));
  }
});

// ───────────────────── SVG Evidence Graph & Score Bars ─────────────────────

function renderEvidenceGraphSvg(graph){
  if(!graph || !graph.nodes || !graph.nodes.length){
    return '<div class="meta">No evidence graph available for this candidate.</div>';
  }
  const colOrder = {variant:0, moi:1, gene:1, criterion:1, disease:2, hpo:3};
  const cols = [[],[],[],[]];
  for(const n of graph.nodes){
    const ci = (n.type in colOrder) ? colOrder[n.type] : 1;
    cols[ci].push(n);
  }
  const colX = [105, 315, 535, 745];
  const nodeW = 165, nodeH = 34, gapY = 14, padY = 22;
  const maxRows = Math.max(1, ...cols.map(c => c.length));
  const H = Math.max(165, padY * 2 + maxRows * (nodeH + gapY));
  const W = cols[3].length ? 855 : (cols[2].length ? 655 : 445);
  const pos = {};
  cols.forEach((arr, ci) => {
    const totalH = arr.length * nodeH + Math.max(0, arr.length - 1) * gapY;
    const startY = (H - totalH) / 2;
    arr.forEach((n, ri) => {
      pos[n.id] = {x: colX[ci], y: startY + ri * (nodeH + gapY) + nodeH / 2, node: n};
    });
  });
  const palette = {
    variant:   {fill:'#eff6ff', stroke:'#2563eb', text:'#1e3a8a'},
    gene:      {fill:'#f0fdf4', stroke:'#16a34a', text:'#14532d'},
    moi:       {fill:'#eef2ff', stroke:'#6366f1', text:'#312e81'},
    criterion: {fill:'#fff7ed', stroke:'#ea580c', text:'#9a3412'},
    disease:   {fill:'#fdf2f8', stroke:'#db2777', text:'#831843'},
    hpo:       {fill:'#f5f3ff', stroke:'#7c3aed', text:'#4c1d95'},
  };
  let edgesSvg = '';
  for(const e of (graph.edges || [])){
    const a = pos[e.from], b = pos[e.to];
    if(!a || !b) continue;
    const x1 = a.x + nodeW/2, y1 = a.y;
    const x2 = b.x - nodeW/2, y2 = b.y;
    const mx = (x1 + x2) / 2;
    const tip = [e.relation, e.detail, e.source ? ('source: '+e.source) : '', e.release ? ('release: '+e.release) : ''].filter(Boolean).join(' · ');
    edgesSvg += '<path d="M '+x1+' '+y1+' C '+mx+' '+y1+', '+mx+' '+y2+', '+x2+' '+y2+'" fill="none" stroke="#94a3b8" stroke-width="1.5"><title>'+esc(tip)+'</title></path>';
  }
  let nodesSvg = '';
  for(const [id, p] of Object.entries(pos)){
    const n = p.node;
    const st = palette[n.type] || {fill:'#f8fafc', stroke:'#64748b', text:'#0f172a'};
    const raw = String(n.label || id);
    const lbl = raw.length > 22 ? raw.slice(0, 20) + '…' : raw;
    const tip = n.type.toUpperCase() + ': ' + raw + (n.gt ? ' (GT '+n.gt+')' : '') + (n.transcript ? ' ['+n.transcript+']' : '');
    nodesSvg += '<g><title>'+esc(tip)+'</title>';
    nodesSvg += '<rect x="'+(p.x - nodeW/2)+'" y="'+(p.y - nodeH/2)+'" width="'+nodeW+'" height="'+nodeH+'" rx="7" fill="'+st.fill+'" stroke="'+st.stroke+'" stroke-width="1.5" />';
    nodesSvg += '<text x="'+p.x+'" y="'+(p.y - 4)+'" text-anchor="middle" font-size="8.5" font-family="ui-monospace,monospace" fill="#64748b">'+esc(n.type.toUpperCase())+'</text>';
    nodesSvg += '<text x="'+p.x+'" y="'+(p.y + 10)+'" text-anchor="middle" font-size="11" font-weight="600" font-family="ui-monospace,monospace" fill="'+st.text+'">'+esc(lbl)+'</text>';
    nodesSvg += '</g>';
  }
  return '<div class="graph-wrap"><svg viewBox="0 0 '+W+' '+H+'" style="width:100%; max-width:'+W+'px; height:auto; display:block">'+edgesSvg+nodesSvg+'</svg><div class="hint">Hover any node or edge for source &amp; annotation release provenance.</div></div>';
}

function renderScoreBars(components){
  if(!components || !Object.keys(components).length) return '';
  const entries = Object.entries(components);
  const maxAbs = Math.max(1, ...entries.map(([,v]) => Math.abs(Number(v)||0)));
  let h = '<div class="score-bars">';
  for(const [k, v] of entries){
    const num = Number(v) || 0;
    const pct = Math.min(100, Math.abs(num) / maxAbs * 100).toFixed(1);
    h += '<div class="sbar-item"><div class="sbar-top"><span>'+esc(k)+'</span><strong>'+esc(num.toFixed ? num.toFixed(2) : num)+'</strong></div><div class="sbar-track"><div class="sbar-fill'+(num<0?' neg':'')+'" style="width:'+pct+'%"></div></div></div>';
  }
  h += '</div>';
  return h;
}

// ───────────────────── ACMG Pill Matrix ─────────────────────

function pillClassFor(rec){
  if(!rec || rec.met !== 'met') return '';
  const s = rec.strength || '';
  if(rec.direction === 'pathogenic'){
    if(s === 'Very Strong') return 'p-vs';
    if(s === 'Strong') return 'p-s';
    if(s === 'Moderate') return 'p-m';
    return 'p-sup';
  }
  if(s === 'Stand-alone') return 'b-sa';
  if(s === 'Strong') return 'b-s';
  if(s === 'Moderate') return 'b-m';
  return 'b-sup';
}

function renderAcmgMatrix(criteria, draftMap, priorMap, toggleFn, disabled){
  const byCode = {};
  for(const c of (criteria || [])) byCode[c.code] = c;
  function row(label, codes){
    let h = '<div class="acmg-row"><span class="acmg-row-lbl">'+label+'</span>';
    for(const code of codes){
      const rec = byCode[code];
      const cls = pillClassFor(rec);
      const isOv = !!(draftMap[code] || (priorMap||{})[code]);
      const nextVal = (rec && rec.met === 'met') ? 'not_met' : 'met';
      const tip = rec ? (code+': '+rec.met+(rec.strength?' ('+rec.strength+', '+rec.points+' pts)':'')+' — '+(rec.reason||rec.missing_input||'')) : (code+': not evaluated');
      h += '<button type="button" class="acmg-pill '+cls+(isOv?' ov':'')+'" title="'+esc(tip)+'"'+(disabled?' disabled':'')+' onclick="'+toggleFn+'('+esc(JSON.stringify(code))+','+esc(JSON.stringify(nextVal))+')">'+esc(code)+(rec&&rec.met==='met'&&rec.strength&&rec.strength!=='Stand-alone'?'·'+rec.strength[0]:'')+'</button>';
    }
    return h + '</div>';
  }
  return '<div class="acmg-matrix">'+row('Pathogenic', PATH_CODES)+row('Benign', BEN_CODES)+'<div class="hint">Click any ACMG pill to toggle met / not_met, or pick a specific strength in the table below.</div></div>';
}

// ───────────────────── Literature Widget ─────────────────────

async function loadLiteratureInto(elId, gene, variant){
  const el = $(elId);
  if(!el) return;
  el.innerHTML = '<div class="meta">checking local PubTator3 / LitVar2 cache…</div>';
  const params = new URLSearchParams();
  if(gene) params.set('gene', gene);
  if(variant) params.set('variant', variant);
  params.set('limit', '10');
  const d = await (await fetch('/api/literature?'+params)).json();
  if(d.error){ el.innerHTML = '<div class="err">'+esc(d.error)+'</div>'; return; }
  const blocks = [...(d.variants||[]), ...(d.genes||[])];
  if(!blocks.length){ el.innerHTML = '<div class="meta">No gene or variant identifier to look up.</div>'; return; }
  let h = '';
  for(const b of blocks){
    h += '<div class="card" style="margin-top:6px"><h3>'+esc(b.kind.toUpperCase())+': '+esc(b.query)+' <span class="badge st-'+(b.status==='cached'?'met':'not_evaluable')+'">'+esc(b.status)+'</span>'+(b.source?' <span class="hint">'+esc(b.source)+(b.total_hits!==null?' · '+esc(b.total_hits)+' total hits':'')+'</span>':'')+'</h3>';
    if(b.citations && b.citations.length){
      for(const c of b.citations){
        h += '<div class="lit-item"><a target="_blank" rel="noopener" href="https://pubmed.ncbi.nlm.nih.gov/'+encodeURIComponent(c.pmid)+'/">PMID '+esc(c.pmid)+' ↗</a> '+(c.year?'<span class="badge st-not_met">'+esc(c.year)+'</span> ':'')+(c.journal?'<span class="hint">'+esc(c.journal)+'</span>':'')+'<div style="margin-top:3px">'+esc(c.title||'(title not cached)')+'</div></div>';
      }
    } else if(b.status === 'not_fetched'){
      const flag = b.kind === 'gene' ? '--gene '+shellQuote(b.query) : '--variant '+shellQuote(b.query);
      h += '<div class="hint">Not cached locally. Fetch offline metadata with: <code>vcfclick annotations fetch-literature '+esc(flag)+'</code></div>';
    } else {
      h += '<div class="hint">Queried ('+esc(b.source||'cache')+'), no citations found.</div>';
    }
    h += '</div>';
  }
  el.innerHTML = h;
}

// ───────────────────── SQL / Ask / Trio / Combine ─────────────────────

async function runQuery(){
  showResult($('q-out'), await postJson('/api/query', {sql:$('q-sql').value}));
}
async function askNl(){
  const key = $('a-key').value; localStorage.setItem('vcfclick_key', key);
  localStorage.setItem('vcfclick_provider', $('a-provider').value);
  $('a-out').innerHTML = '<div class="meta">thinking…</div>';
  showResult($('a-out'), await postJson('/api/nl', {
    question:$('a-q').value, provider:$('a-provider').value, key, model:$('a-model').value }));
}
// The gate inputs and the filter key each one sets. Only an input the user
// touched is sent: an untouched one takes the preset's value, else the
// default, as a flag not typed on the command line.
const GATE_INPUTS = {'t-gq':'min_gq', 't-dp':'min_dp', 't-af':'max_af', 't-minab':'min_ab', 't-maxab':'max_ab'};
const GATE_DEFAULTS = __GATE_DEFAULTS__;
const touched = new Set();
let presetFilters = null;
let presetCats = [];
Object.keys(GATE_INPUTS).forEach(id => $(id).addEventListener('input', () => touched.add(id)));
$('t-cat').addEventListener('change', () => touched.add('t-cat'));
$('t-rb').addEventListener('change', () => touched.add('t-rb'));

async function loadPresets(){
  const d = await (await fetch('/api/presets?command=trio')).json();
  if(d.error) return;
  const usable = d.presets.filter(p => p.available && !p.problems.some(x => x.level === 'error'));
  $('t-preset').innerHTML = '<option value="">(none)</option>' + usable.map(p =>
    '<option value="'+esc(p.name)+'">'+esc(p.name)+(p.status?' (starting point)':'')+'</option>').join('');
}
function fillGates(filters){
  for(const [id, key] of Object.entries(GATE_INPUTS)){
    const v = filters && key in filters ? filters[key] : GATE_DEFAULTS[key];
    $(id).value = (v === null || v === undefined) ? '' : v;
  }
  $('t-rb').checked = !!(filters && filters.require_bound);
  touched.clear();
}
async function pickPreset(){
  const name = $('t-preset').value;
  presetFilters = null;
  presetCats = [];
  $('t-preset-info').textContent = '';
  if(name){
    const d = await (await fetch('/api/presets/'+encodeURIComponent(name))).json();
    if(d.error){ $('t-preset-info').textContent = d.error; fillGates(null); return; }
    presetFilters = d.filters;
    presetCats = d.categories || [];
    if(singleModel()) $('t-cat').value = presetCats[0];
    $('t-preset-info').textContent = d.name+' ('+d.source+(d.revision?', revision '+d.revision:'')+', fingerprint '+d.fingerprint+')'+(d.status?': starting point, not validated':'');
  }
  fillGates(presetFilters);
}
// The preset names one model the page offers: the menu shows it, and an
// untouched menu leaves the model to the preset.
function singleModel(){
  return presetCats.length === 1 && [...$('t-cat').options].some(o => o.value === presetCats[0]);
}
function currentGates(){
  const filters = Object.assign({}, presetFilters || {});
  if(!presetFilters || touched.has('t-cat') || singleModel()) filters.category = [$('t-cat').value];
  for(const [id, key] of Object.entries(GATE_INPUTS)){
    if($(id).value !== '') filters[key] = Number($(id).value);
  }
  if($('t-rb').checked || touched.has('t-rb')) filters.require_bound = $('t-rb').checked;
  return filters;
}
function downloadPreset(){
  // Built here, in the browser: the server has no route that writes a preset.
  const doc = {schema:'__PRESET_SCHEMA__', schema_version:__PRESET_SCHEMA_VERSION__, name:'web-gates',
    title:'Gates from the vcfclick web page', filters:currentGates()};
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([JSON.stringify(doc, null, 2)+'\n'], {type:'application/json'}));
  a.download = 'web-gates.vcfclick-preset.json';
  a.click();
  URL.revokeObjectURL(a.href);
}
async function runTrio(){
  const q = {proband:$('t-proband').value};
  if($('t-preset').value) q.preset = $('t-preset').value;
  // the model is sent unless an untouched menu shows the preset's one model
  if(!q.preset || touched.has('t-cat') || !singleModel()) q.category = $('t-cat').value;
  // Left blank, max AF is the default 0.01 and is skipped when INFO/AF is
  // this cohort's own frequency; a value is always applied.
  for(const [id, key] of Object.entries(GATE_INPUTS)){
    if(touched.has(id) && $(id).value !== '') q[key] = $(id).value;
  }
  if(touched.has('t-rb')) q.require_bound = $('t-rb').checked;
  if($('t-phase').value) q.phase = $('t-phase').value;
  renderTrioPedigree();
  const p = new URLSearchParams(q);
  showResult($('t-out'), await (await fetch('/api/trio?'+p)).json());
}

// ───────────────────── Compare tab ─────────────────────

async function runCompare(){
  const split = (id) => $(id).value.split(/[\s,]+/).filter(Boolean);
  const body = {
    affected: split('cmp-aff'),
    unaffected: split('cmp-unaff'),
    compare: split('cmp-cmp'),
    view: $('cmp-view').value,
    hpo_terms: split('cmp-hpo'),
    hpo_method: $('cmp-hpom').value,
    preset: $('cmp-preset').value.trim() || null,
    limit: Number($('cmp-limit').value) || 200,
    filters: $('cmp-clv').checked ? {clinvar_exclude: true} : {},
  };
  $('cmp-out').innerHTML = '<div class="meta">comparing samples…</div>';
  const d = await postJson('/api/compare', body);
  if(d.error){ $('cmp-out').innerHTML = '<div class="err">'+esc(d.error)+'</div>'; return; }
  let h = '';
  if(d.warnings && d.warnings.length){
    h += '<div class="note">'+d.warnings.map(w => esc(typeof w === 'string' ? w : (w.message || w.code || JSON.stringify(w)))).join('<br>')+'</div>';
  }
  if(d.counts){
    h += '<div class="kpi-strip">' + Object.entries(d.counts).map(([k,v]) => '<div class="kpi"><div class="k-num">'+esc(v)+'</div><div class="k-lbl">'+esc(k)+'</div></div>').join('') + '</div>';
  }
  const list = d.variants || d.genes || d.flagged || d.rows || [];
  if(Array.isArray(list) && list.length){
    const keys = Object.keys(list[0]).slice(0, 12);
    h += renderTable(keys, list.map(r => keys.map(k => typeof r[k] === 'object' && r[k] !== null ? JSON.stringify(r[k]) : r[k])));
  } else {
    h += '<pre class="cmd">'+esc(JSON.stringify(d, null, 2))+'</pre>';
  }
  $('cmp-out').innerHTML = h;
}

// ───────────────────── Rank tab ─────────────────────

let LAST_RANK_DOC = null;

function inspectVariant(proband, variant, hpoText, rankCandIdx){
  $('e-proband').value = proband;
  $('e-var').value = variant;
  if(hpoText !== undefined) $('e-hpo').value = hpoText;
  $('e-acmg').checked = true;
  EV_STATE.rankCandidate = (typeof rankCandIdx === 'number' && LAST_RANK_DOC) ? LAST_RANK_DOC.candidates[rankCandIdx] : null;
  switchTab('evidence');
  runEvidence();
}

function seedCaseFromRank(){
  $('nc-proband').value = $('r-proband').value;
  $('nc-mode').value = $('r-mode').value;
  $('nc-hpo').value = $('r-hpo').value;
  $('nc-limit').value = $('r-limit').value || 50;
  $('nc-sf').checked = $('r-sf').checked;
  if(!$('nc-name').value) $('nc-name').value = ($('r-proband').value || 'case').toLowerCase().replace(/[^a-z0-9_-]/g, '_') + '_case';
  switchTab('cases');
  $('new-case-box').style.display = 'block';
  updateNewCaseCmd();
}

async function runRank(){
  const body = {
    proband:$('r-proband').value,
    mode:$('r-mode').value,
    limit:Number($('r-limit').value) || 50,
    hpo:$('r-hpo').value.split(/[\s,]+/).filter(Boolean),
    secondary_findings:$('r-sf').checked,
  };
  if($('r-phase').value) body.phase = $('r-phase').value;
  $('r-out').innerHTML = '<div class="meta">ranking…</div>';
  const d = await postJson('/api/rank', body);
  if(d.error){ $('r-out').innerHTML = '<div class="err">'+esc(d.error)+'</div>'; return; }
  LAST_RANK_DOC = d;
  let h = '<div class="note">'+esc(d.banner)+'</div>';
  if(d.notes && d.notes.length) h += '<div class="meta">'+d.notes.map(esc).join('<br>')+'</div>';
  if(d.phase) h += '<div class="meta">phase: '+esc(d.phase.mode)+' (hint '+esc(d.phase.hint)+'; proband phased hets: '+d.phase.proband_phased_hets.read_backed+' read-backed, '+d.phase.proband_phased_hets.statistical+' statistical)</div>';
  const hpoVal = $('r-hpo').value;
  if(!d.candidates || !d.candidates.length){
    h += '<div class="meta">0 candidates</div>';
  } else {
    h += '<div class="results"><table><thead><tr><th>rank</th><th>tier</th><th>score</th><th>gene</th><th>model</th><th>ACMG</th><th>variants</th><th>best disease</th><th>phase</th><th>flags</th><th>inspect</th></tr></thead><tbody>';
    d.candidates.forEach((c, idx) => {
      const vKeys = c.variants.map(v => v.chrom+':'+v.pos+':'+v.ref+':'+v.alt);
      const vDisp = c.variants.map(v => v.chrom+':'+v.pos+':'+v.ref+':'+v.alt+(v.side?' ('+v.side+')':'')).join(', ');
      const btns = vKeys.map(vk => '<button class="sec sm" onclick="inspectVariant('+esc(JSON.stringify(body.proband))+','+esc(JSON.stringify(vk))+','+esc(JSON.stringify(hpoVal))+','+idx+')">Inspect</button>').join(' ');
      h += '<tr><td>'+esc(c.rank)+'</td><td>'+tierBadge(c.tier)+'</td><td>'+esc(c.score)+'</td><td><strong>'+esc(c.gene||'')+'</strong></td><td><span class="badge moi-pill">'+esc(c.model)+'</span></td><td>'+clsBadge(c.acmg_class)+'</td><td>'+esc(vDisp)+'</td><td>'+esc((c.best_disease||{}).id||'')+'</td><td>'+esc(phaseCell(c.phase))+'</td><td>'+esc(phaseFlags(c.phase))+'</td><td>'+btns+'</td></tr>';
    });
    h += '</tbody></table></div><div class="meta">'+d.candidates.length+' candidates</div>';
  }
  if(d.secondary_findings){
    const sf = d.secondary_findings;
    h += '<div class="card"><h3>Secondary findings ('+esc(sf.list_version||'ACMG SF v3.2')+') <span class="badge tag-secondary_finding">'+(sf.findings||[]).length+' finding(s)</span></h3>';
    if(sf.findings && sf.findings.length){
      h += '<div class="results"><table><thead><tr><th>gene</th><th>variant</th><th>GT</th><th>MOI</th><th>evidence</th><th>disease</th><th>inspect</th></tr></thead><tbody>';
      for(const f of sf.findings){
        const vk = f.chrom+':'+f.pos+':'+f.ref+':'+f.alt;
        h += '<tr><td><strong>'+esc(f.gene)+'</strong></td><td>'+esc(vk)+'</td><td>'+esc(f.proband_gt||'')+'</td><td>'+esc(f.moi||'')+'</td><td>'+esc(f.evidence||'')+'</td><td class="wrap">'+esc(f.disease||'')+'</td><td><button class="sec sm" onclick="inspectVariant('+esc(JSON.stringify(body.proband))+','+esc(JSON.stringify(vk))+','+esc(JSON.stringify(hpoVal))+',null)">Inspect</button></td></tr>';
      }
      h += '</tbody></table></div>';
    } else {
      h += '<div class="meta">No reportable ACMG SF v3.2 findings.</div>';
    }
    if(sf.recessive_carriers_excluded && sf.recessive_carriers_excluded.length){
      h += '<div class="hint">Single AR carriers excluded per ACMG SF v3.2: '+sf.recessive_carriers_excluded.length+'</div>';
    }
    h += '</div>';
  }
  h += '<div class="meta">'+d.attribution.map(esc).join('<br>')+'</div>';
  $('r-out').innerHTML = h;
}

// ───────────────────── Evidence & ACMG Sandbox ─────────────────────

let EV_STATE = {proband:'', variant:'', record:null, doc:null, draftOverrides:{}, rankCandidate:null};

function renderEvidenceCards(items){
  if(!items || !items.length) return '<div class="meta">No evidence items.</div>';
  return '<div class="ev-grid">' + items.map(it => {
    const src = it.source ? '<div class="hint">'+esc(it.source)+'</div>' : '';
    return '<div class="ev-card"><div class="ev-head"><span>'+esc(it.code)+'</span>'+stateBadge(it.state)+'</div><div>'+esc(it.summary||it.detail||'')+'</div>'+src+'</div>';
  }).join('') + '</div>';
}

function strengthOptionsFor(code, selected){
  const std = ['Supporting','Moderate','Strong','Very Strong'];
  const opts = code === 'BA1' ? ['Stand-alone'] : std;
  let h = '<option value=""'+(selected===''?' selected':'')+'>(engine)</option>';
  h += '<option value="not_met"'+(selected==='not_met'?' selected':'')+'>not_met</option>';
  h += '<option value="met"'+(selected==='met'?' selected':'')+'>met (default)</option>';
  for(const s of opts){
    h += '<option value="'+esc(s)+'"'+(selected===s?' selected':'')+'>'+esc(s)+'</option>';
  }
  return h;
}

function renderAcmgSummaryCard(before, after, banner){
  const changed = before && after && (before.points !== after.points || before.class !== after.class);
  const cur = after || before;
  let h = '<div class="card">';
  if(banner) h += '<div class="note" style="margin-top:0">'+esc(banner)+'</div>';
  h += '<h3>ACMG Classification ';
  if(changed){
    h += clsBadge(before.class)+' ('+esc(before.points)+' pts) &rarr; '+clsBadge(after.class)+' ('+esc(after.points)+' pts)';
  } else if(cur){
    h += clsBadge(cur.class)+' <span class="hint">'+esc(cur.points)+' pts · Richards 2015: '+esc(cur.acmg2015||'—')+'</span>';
  }
  if(cur && cur.override) h += ' <span class="override-pill">'+esc(cur.override)+'</span>';
  h += '</h3>';
  if(cur){
    h += '<div class="pts-bar"><div class="pts-marker" style="left:'+ptsPercent(cur.points)+'%"></div></div>';
    h += '<div class="hint">Benign (&le;-7) · LB (-6..-1) · VUS (0..5) · LP (6..9) · Pathogenic (&ge;10) · Met: '+esc((cur.met||[]).join(', ')||'none')+'</div>';
  }
  h += '</div>';
  return h;
}

function renderCriteriaTable(criteria, draftMap, priorMap, onChangeFn, disabled){
  if(!criteria || !criteria.length) return '<div class="meta">No ACMG criteria available.</div>';
  let h = '<div class="results"><table><thead><tr><th>code</th><th>dir</th><th>state</th><th>strength</th><th>pts</th><th>override</th><th>reason</th></tr></thead><tbody>';
  for(const c of criteria){
    const draftVal = draftMap[c.code] || '';
    const priorVal = (priorMap || {})[c.code] || '';
    const pill = draftVal ? '<span class="override-pill">draft</span>' : (priorVal ? '<span class="override-pill log">log: '+esc(priorVal)+'</span>' : '');
    const sel = '<select class="crit-sel"'+(disabled?' disabled':'')+' onchange="'+onChangeFn+'('+esc(JSON.stringify(c.code))+', this.value)">'+strengthOptionsFor(c.code, draftVal)+'</select>';
    h += '<tr><td><strong>'+esc(c.code)+'</strong>'+pill+'</td><td>'+esc(c.direction)+'</td><td>'+stateBadge(c.met)+'</td><td>'+esc(c.strength||'—')+'</td><td>'+esc(c.points)+'</td><td>'+sel+'</td><td class="wrap">'+esc(c.reason||c.missing_input||'')+'</td></tr>';
  }
  h += '</tbody></table></div>';
  return h;
}

function addUserEvidenceRow(){
  const variant = $('e-var').value.trim();
  const criterion = $('ue-code').value;
  const pmids = $('ue-pmids').value.trim();
  const assessor = $('ue-assessor').value.trim() || localStorage.getItem('vcfclick_curator') || 'curator';
  const today = new Date().toISOString().slice(0, 10);
  if(!variant || !pmids){ alert('Enter a variant (CHROM:POS:REF:ALT) and at least one PMID.'); return; }
  const row = {variant, criterion, pmids, assessor, date: today};
  if($('ue-str').value) row.strength = $('ue-str').value;
  if($('ue-op').value.trim()) row.oddspath = $('ue-op').value.trim();
  if($('ue-note').value.trim()) row.note = $('ue-note').value.trim();
  USER_EV_ROWS.push(row);
  renderUserEvidenceRows();
}

function removeUserEvidenceRow(idx){
  USER_EV_ROWS.splice(idx, 1);
  renderUserEvidenceRows();
}

function renderUserEvidenceRows(){
  $('ue-count').textContent = '('+USER_EV_ROWS.length+' row'+(USER_EV_ROWS.length===1?'':'s')+')';
  if(!USER_EV_ROWS.length){ $('ue-list').innerHTML = ''; return; }
  let h = '<div class="results" style="margin-top:6px"><table><thead><tr><th>variant</th><th>criterion</th><th>strength</th><th>OddsPath</th><th>PMIDs</th><th>assessor</th><th>note</th><th></th></tr></thead><tbody>';
  USER_EV_ROWS.forEach((r, i) => {
    h += '<tr><td>'+esc(r.variant)+'</td><td><strong>'+esc(r.criterion)+'</strong></td><td>'+esc(r.strength||'—')+'</td><td>'+esc(r.oddspath||'—')+'</td><td>'+esc(r.pmids)+'</td><td>'+esc(r.assessor)+'</td><td class="wrap">'+esc(r.note||'')+'</td><td><button class="sec sm" onclick="removeUserEvidenceRow('+i+')">✕</button></td></tr>';
  });
  $('ue-list').innerHTML = h + '</tbody></table></div>';
}

async function runEvidence(){
  const proband = $('e-proband').value;
  const variant = $('e-var').value.trim();
  const hpo = $('e-hpo').value.split(/[\s,]+/).filter(Boolean);
  $('e-out').innerHTML = '<div class="meta">collecting evidence…</div>';
  await loadAcmgCatalog();
  const body = {
    proband,
    variant: variant || null,
    hpo,
    acmg: $('e-acmg').checked,
    acmg_pp4_phenotype: $('e-pp4').checked,
    acmg_ps4_case_store: $('e-ps4').checked,
    acmg_allow_pp5_bp6: $('e-pp5').checked,
    acmg_lb_two_supporting: $('e-lb2').checked,
    evidence: USER_EV_ROWS.length ? USER_EV_ROWS : null,
  };
  const d = await postJson('/api/evidence', body);
  if(d.error){ $('e-out').innerHTML = '<div class="err">'+esc(d.error)+'</div>'; return; }
  const variants = d.variants || [];
  if(!variants.length){
    $('e-out').innerHTML = '<div class="note">No matching variant evidence records found for '+esc(proband)+(variant?' at '+esc(variant):'')+'.</div>';
    return;
  }
  const rec = variants[0];
  const vk = rec.chrom+':'+rec.pos+':'+rec.ref+':'+rec.alt;
  const rc = EV_STATE.rankCandidate && (EV_STATE.rankCandidate.variants||[]).some(v => (v.chrom+':'+v.pos+':'+v.ref+':'+v.alt)===vk) ? EV_STATE.rankCandidate : null;
  EV_STATE = {proband, variant:vk, record:rec, doc:d, draftOverrides:{}, rankCandidate:rc};
  renderEvidenceView(null);
}

async function onEvOverride(code, val){
  if(val) EV_STATE.draftOverrides[code] = val;
  else delete EV_STATE.draftOverrides[code];
  const base = ((EV_STATE.record||{}).acmg||{}).criteria || [];
  const prev = await postJson('/api/acmg/preview', {
    variant: EV_STATE.variant,
    criteria: base,
    overrides: EV_STATE.draftOverrides,
  });
  if(prev.error){ $('e-prev-err').innerHTML = '<div class="err">'+esc(prev.error)+'</div>'; return; }
  renderEvidenceView(prev);
}

function resetEvOverrides(){
  EV_STATE.draftOverrides = {};
  renderEvidenceView(null);
}

function renderEvidenceView(preview){
  const rec = EV_STATE.record;
  const acmg = rec.acmg || null;
  const gene = (rec.genes||[])[0] || '';
  const rc = EV_STATE.rankCandidate;
  let h = '<div class="card"><h3>'+esc(gene ? gene + ' · ' : '')+'<code>'+esc(EV_STATE.variant)+'</code> <span class="hint">proband '+esc(EV_STATE.proband)+' · models: '+esc((rec.models||[]).join(', ')||'—')+'</span></h3>';
  h += externalLinksHtml(EV_STATE.variant, gene, rc && rc.best_disease ? rc.best_disease.id : null);
  if(rc && rc.evidence_graph){
    h += '<h4 style="margin:10px 0 4px; font-size:12.5px">Evidence Graph</h4>' + renderEvidenceGraphSvg(rc.evidence_graph);
    if(rc.components) h += '<h4 style="margin:10px 0 4px; font-size:12.5px">Score Breakdown</h4>' + renderScoreBars(rc.components);
  }
  h += '<h4 style="margin:10px 0 4px; font-size:12.5px">Evidence Items</h4>' + renderEvidenceCards(rec.items || []);
  h += '</div>';
  h += '<div id="e-prev-err"></div>';
  if(acmg){
    const before = preview ? preview.before : {points:acmg.points, class:acmg.class, override:acmg.override, met:acmg.met, acmg2015:(acmg.acmg2015||{}).class};
    const after = preview ? preview.after : before;
    const crit = preview ? preview.criteria : (acmg.criteria || []);
    h += renderAcmgSummaryCard(before, after, (EV_STATE.doc.acmg||{}).banner || (preview||{}).banner);
    h += '<div class="card"><div class="toolbar" style="margin-top:0"><strong style="font-size:13px">Interactive ACMG Matrix &amp; Simulator</strong> <button class="sec sm" onclick="resetEvOverrides()">Reset overrides</button></div>';
    h += renderAcmgMatrix(crit, EV_STATE.draftOverrides, {}, 'onEvOverride', false);
    h += renderCriteriaTable(crit, EV_STATE.draftOverrides, {}, 'onEvOverride', false);
    const critFlags = Object.entries(EV_STATE.draftOverrides).map(([k,v]) => '--criterion '+shellQuote(k+'='+v)).join(' ');
    const cmd = 'vcfclick db case tag '+shellQuote(DB_NAME||'DB')+' CASE '+shellQuote(EV_STATE.variant)+' --tag candidate --curator YOU'+(critFlags?' '+critFlags:'');
    h += '<div class="meta">CLI equivalent: <button class="sec sm" onclick="copyText('+esc(JSON.stringify(cmd))+')">Copy</button></div><pre class="cmd">'+esc(cmd)+'</pre></div>';
  }
  h += '<div id="e-lit"></div>';
  $('e-out').innerHTML = h;
  loadLiteratureInto('e-lit', gene, EV_STATE.variant);
}

// ───────────────────── Emedgene-Style Cases Workbench ─────────────────────

let ACTIVE_CASE = null;
// {name, doc, selectedVariant, draftOverrides, preview, subtab, filters:{q, quick, tier, model, acmg, tag}}

function toggleNewCase(){
  const box = $('new-case-box');
  box.style.display = box.style.display === 'none' ? 'block' : 'none';
  updateNewCaseCmd();
}

function updateNewCaseCmd(){
  const name = ($('nc-name').value || 'CASE').trim();
  const proband = $('nc-proband').value || 'PROBAND';
  const mode = $('nc-mode').value || 'focused';
  const limit = $('nc-limit').value || '50';
  const hpo = $('nc-hpo').value.split(/[\s,]+/).filter(Boolean);
  const preset = $('nc-preset').value.trim();
  const parts = ['vcfclick', 'db', 'case', 'create', shellQuote(DB_NAME||'DB'), shellQuote(name), '--proband', shellQuote(proband), '--mode', mode, '--limit', limit];
  if(hpo.length) parts.push('--hpo', shellQuote(hpo.join(',')));
  if(preset) parts.push('--preset', shellQuote(preset));
  if($('nc-sf').checked) parts.push('--secondary-findings');
  if($('nc-pp4').checked) parts.push('--acmg-pp4-phenotype');
  if($('nc-ps4').checked) parts.push('--acmg-ps4-case-store');
  if($('nc-if').checked) parts.push('--internal-frequency');
  $('nc-cmd').textContent = parts.join(' ');
}

async function submitNewCase(){
  const body = {
    case: $('nc-name').value.trim(),
    proband: $('nc-proband').value,
    mode: $('nc-mode').value,
    limit: Number($('nc-limit').value) || 50,
    hpo: $('nc-hpo').value.split(/[\s,]+/).filter(Boolean),
    preset: $('nc-preset').value.trim() || null,
    secondary_findings: $('nc-sf').checked,
    pp4_phenotype: $('nc-pp4').checked,
    ps4_case_store: $('nc-ps4').checked,
    internal_frequency: $('nc-if').checked,
  };
  $('nc-out').innerHTML = '<div class="meta">creating case…</div>';
  const d = await postJson('/api/cases/create', body, true);
  if(d.error){ $('nc-out').innerHTML = '<div class="err">'+esc(d.error)+'</div>'; return; }
  $('nc-out').innerHTML = '<div class="ok">Saved case '+esc(d.summary.name)+' (run '+esc(d.run)+', '+esc(d.summary.candidates)+' candidates).</div>';
  $('new-case-box').style.display = 'none';
  await loadCases();
  openCase(d.summary.name, d.document);
}

async function loadCases(){
  const d = await (await fetch('/api/cases')).json();
  if(d.error){ $('cases-list').innerHTML = '<div class="err">'+esc(d.error)+'</div>'; return; }
  if(typeof d.curate === 'boolean'){ CURATE_ENABLED = d.curate; updateModeUi(); }
  const rows = d.cases || [];
  if(!rows.length){
    $('cases-list').innerHTML = '<div class="card"><h3>No saved cases yet</h3><p class="hint">Click <strong>+ New case</strong> above to rank a proband and launch the interactive case interpretation workbench, or run <code>vcfclick analyze VCF --proband ID</code> in your terminal.</p></div>';
    return;
  }
  let h = '<div class="results"><table><thead><tr><th>case</th><th>proband</th><th>mode</th><th>runs</th><th>candidates</th><th>tagged</th><th>log</th><th>status</th><th>actions</th></tr></thead><tbody>';
  for(const c of rows){
    if(c.error){
      h += '<tr><td>'+esc(c.name)+'</td><td colspan="8" class="err">'+esc(c.error)+'</td></tr>';
      continue;
    }
    const sel = ACTIVE_CASE && ACTIVE_CASE.name === c.name ? ' class="selected"' : '';
    const st = c.finalized ? '<span class="badge st-fin">FINALIZED</span>' : '<span class="badge st-open">OPEN</span>';
    h += '<tr'+sel+'><td><strong>'+esc(c.name)+'</strong></td><td>'+esc(c.proband||'')+'</td><td>'+esc(c.mode||'')+'</td><td>'+esc(c.runs)+'</td><td>'+esc(c.candidates)+'</td><td>'+esc(c.tagged_variants||0)+'</td><td>'+esc(c.log_entries||0)+'</td><td>'+st+'</td><td><button class="run sm" onclick="openCase('+esc(JSON.stringify(c.name))+')">Open</button> <a href="/cases/'+encodeURIComponent(c.name)+'" target="_blank" rel="noopener">HTML ↗</a></td></tr>';
  }
  h += '</tbody></table></div>';
  $('cases-list').innerHTML = h;
}

async function openCase(name, preloadedDoc){
  await loadAcmgCatalog();
  const doc = preloadedDoc || await (await fetch('/api/cases/'+encodeURIComponent(name)+'?all_runs=true')).json();
  if(doc.error){ $('case-detail').innerHTML = '<div class="err">'+esc(doc.error)+'</div>'; return; }
  const runs = (doc.case||{}).runs || [];
  const latestRunNo = runs.length ? runs[runs.length - 1].run : 1;
  ACTIVE_CASE = {
    name,
    doc,
    selectedRun: latestRunNo,
    selectedVariant: null,
    visibleVariants: [],
    draftOverrides: {},
    preview: null,
    subtab: 'graph',
    logScope: 'variant',
    filters: {q:'', quick:'all', tier:'', model:'', acmg:'', tag:''},
  };
  const run = activeRunOf(ACTIVE_CASE);
  const firstCand = ((run||{}).rank||{}).candidates?.[0]?.variants?.[0];
  if(firstCand){
    ACTIVE_CASE.selectedVariant = firstCand.chrom+':'+firstCand.pos+':'+firstCand.ref+':'+firstCand.alt;
  }
  renderCaseDetail();
  hydrateCaseVariant();
  loadCases();
}

function activeRunOf(ac){
  const runs = ((ac && ac.doc && ac.doc.case) || {}).runs || [];
  if(!runs.length) return {};
  return runs.find(r => r.run === ac.selectedRun) || runs[runs.length - 1];
}

function selectCaseRun(runNo){
  if(!ACTIVE_CASE) return;
  ACTIVE_CASE.selectedRun = Number(runNo);
  ACTIVE_CASE.draftOverrides = {};
  ACTIVE_CASE.preview = null;
  const run = activeRunOf(ACTIVE_CASE);
  const firstCand = ((run||{}).rank||{}).candidates?.[0]?.variants?.[0];
  ACTIVE_CASE.selectedVariant = firstCand ? (firstCand.chrom+':'+firstCand.pos+':'+firstCand.ref+':'+firstCand.alt) : null;
  renderCaseDetail();
  hydrateCaseVariant();
}

function selectCaseVariant(vkey){
  if(!ACTIVE_CASE) return;
  ACTIVE_CASE.selectedVariant = vkey;
  ACTIVE_CASE.draftOverrides = {};
  ACTIVE_CASE.preview = null;
  renderCaseQueue();
  renderCaseVariantPanel();
  hydrateCaseVariant();
}

function setCaseSubtab(st){
  if(!ACTIVE_CASE) return;
  ACTIVE_CASE.subtab = st;
  renderCaseVariantPanel();
}

function setCaseFilter(key, val){
  if(!ACTIVE_CASE) return;
  ACTIVE_CASE.filters[key] = val;
  renderCaseQueue();
}

function setQuickFilter(q){
  if(!ACTIVE_CASE) return;
  ACTIVE_CASE.filters.quick = q;
  document.querySelectorAll('#case-quick-pills .fpill').forEach(b => b.classList.toggle('on', b.dataset.qf === q));
  renderCaseQueue();
}

async function hydrateCaseVariant(){
  if(!ACTIVE_CASE || !ACTIVE_CASE.selectedVariant) return;
  const st = (ACTIVE_CASE.doc.classifications || []).find(c => c.variant === ACTIVE_CASE.selectedVariant);
  if(!st || !st.overrides || !Object.keys(st.overrides).length) return;
  const v = ACTIVE_CASE.selectedVariant;
  const prev = await postJson('/api/acmg/preview', {
    case: ACTIVE_CASE.name,
    variant: v,
    overrides: {},
  });
  if(!prev.error && ACTIVE_CASE && ACTIVE_CASE.selectedVariant === v){
    ACTIVE_CASE.preview = prev;
    renderCaseVariantPanel();
  }
}

async function onCaseOverride(code, val){
  if(!ACTIVE_CASE || !ACTIVE_CASE.selectedVariant) return;
  if(val) ACTIVE_CASE.draftOverrides[code] = val;
  else delete ACTIVE_CASE.draftOverrides[code];
  const prev = await postJson('/api/acmg/preview', {
    case: ACTIVE_CASE.name,
    variant: ACTIVE_CASE.selectedVariant,
    overrides: ACTIVE_CASE.draftOverrides,
  });
  if(prev.error){ $('cv-err').innerHTML = '<div class="err">'+esc(prev.error)+'</div>'; return; }
  ACTIVE_CASE.preview = prev;
  renderCaseVariantPanel();
}

function resetCaseOverrides(){
  if(!ACTIVE_CASE) return;
  ACTIVE_CASE.draftOverrides = {};
  ACTIVE_CASE.preview = null;
  renderCaseVariantPanel();
  hydrateCaseVariant();
}

function buildTagCmd(){
  if(!ACTIVE_CASE || !ACTIVE_CASE.selectedVariant) return '';
  const tag = $('cv-tag') ? $('cv-tag').value : 'candidate';
  const cls = $('cv-class') ? $('cv-class').value : '';
  const curator = ($('cv-curator') ? $('cv-curator').value.trim() : '') || localStorage.getItem('vcfclick_curator') || 'CURATOR';
  const note = $('cv-note') ? $('cv-note').value.trim() : '';
  const parts = ['vcfclick', 'db', 'case', 'tag', shellQuote(DB_NAME||'DB'), shellQuote(ACTIVE_CASE.name), shellQuote(ACTIVE_CASE.selectedVariant), '--tag', tag, '--curator', shellQuote(curator)];
  if(cls) parts.push('--class', cls);
  for(const [k,v] of Object.entries(ACTIVE_CASE.draftOverrides)){
    parts.push('--criterion', shellQuote(k+'='+v));
  }
  if(note) parts.push('--note', shellQuote(note));
  return parts.join(' ');
}

function refreshTagCmd(){
  const el = $('cv-cmd');
  if(el) el.textContent = buildTagCmd();
}

async function quickTagVariant(tag){
  if(!ACTIVE_CASE || !ACTIVE_CASE.selectedVariant || !CURATE_ENABLED) return;
  let curator = localStorage.getItem('vcfclick_curator') || ($('cv-curator') ? $('cv-curator').value.trim() : '');
  if(!curator){
    curator = (prompt('Curator name for audit log:') || '').trim();
    if(!curator) return;
  }
  localStorage.setItem('vcfclick_curator', curator);
  const d = await postJson('/api/cases/'+encodeURIComponent(ACTIVE_CASE.name)+'/tag', {
    variant: ACTIVE_CASE.selectedVariant,
    tag,
    criteria: {},
    curator,
  }, true);
  if(d.error){ alert(d.error); return; }
  ACTIVE_CASE.doc = d.document;
  renderCaseDetail();
  await hydrateCaseVariant();
  loadCases();
}

async function saveCaseTag(){
  if(!ACTIVE_CASE || !ACTIVE_CASE.selectedVariant) return;
  const curator = $('cv-curator').value.trim();
  if(curator) localStorage.setItem('vcfclick_curator', curator);
  const body = {
    variant: ACTIVE_CASE.selectedVariant,
    tag: $('cv-tag').value,
    class: $('cv-class').value || null,
    criteria: ACTIVE_CASE.draftOverrides,
    note: $('cv-note').value || null,
    curator,
  };
  $('cv-status').innerHTML = '<div class="meta">saving entry…</div>';
  const d = await postJson('/api/cases/'+encodeURIComponent(ACTIVE_CASE.name)+'/tag', body, true);
  if(d.error){ $('cv-status').innerHTML = '<div class="err">'+esc(d.error)+'</div>'; return; }
  ACTIVE_CASE.doc = d.document;
  ACTIVE_CASE.draftOverrides = {};
  ACTIVE_CASE.preview = null;
  renderCaseDetail();
  await hydrateCaseVariant();
  if($('cv-status')) $('cv-status').innerHTML = '<div class="ok">Recorded log entry #'+esc(d.entry.seq)+' for '+esc(d.entry.variant)+' ('+esc(d.entry.tag)+').</div>';
  loadCases();
}

async function finalizeActiveCase(){
  if(!ACTIVE_CASE) return;
  const curator = ($('fin-curator') ? $('fin-curator').value.trim() : '') || localStorage.getItem('vcfclick_curator') || '';
  if(!curator){ $('fin-status').innerHTML = '<div class="err">Enter a curator name to finalize.</div>'; return; }
  if(!confirm('Finalize case "'+ACTIVE_CASE.name+'"? Finalized cases are immutable and refuse all future writes.')) return;
  localStorage.setItem('vcfclick_curator', curator);
  const d = await postJson('/api/cases/'+encodeURIComponent(ACTIVE_CASE.name)+'/finalize', {curator}, true);
  if(d.error){ $('fin-status').innerHTML = '<div class="err">'+esc(d.error)+'</div>'; return; }
  ACTIVE_CASE.doc = d.document;
  renderCaseDetail();
  loadCases();
}

function caseVariantEntries(doc, runOverride){
  const run = runOverride || ((doc.case||{}).runs||[]).slice(-1)[0] || {};
  const rank = run.rank || {};
  const clsByVar = {};
  for(const c of (doc.classifications || [])) clsByVar[c.variant] = c;
  const evByVar = {};
  for(const r of ((run.evidence||{}).variants || [])) evByVar[r.chrom+':'+r.pos+':'+r.ref+':'+r.alt] = r;
  const out = [];
  for(const c of (rank.candidates || [])){
    for(const v of (c.variants || [])){
      const vk = v.chrom+':'+v.pos+':'+v.ref+':'+v.alt;
      const st = clsByVar[vk] || null;
      const ev = evByVar[vk] || null;
      const effAcmg = (st && st.acmg) ? st.acmg : (ev && ev.acmg ? ev.acmg : null);
      const effClass = (st && st.curator_class) || (effAcmg && effAcmg.class) || c.acmg_class || '';
      out.push({vkey:vk, v, cand:c, st, ev, effAcmg, effClass});
    }
  }
  return out;
}

function renderCaseDetail(){
  if(!ACTIVE_CASE){ $('case-detail').innerHTML = ''; return; }
  const {name, doc, filters} = ACTIVE_CASE;
  const sum = doc.summary || {};
  const fin = sum.finalized;
  const runs = (doc.case||{}).runs || [];
  const latestRunNo = runs.length ? runs[runs.length - 1].run : 1;
  const run = activeRunOf(ACTIVE_CASE);
  const isHistorical = runs.length > 1 && run.run !== latestRunNo;
  const rank = run.rank || {};
  const hpoTerms = ((run.hpo||{}).terms||[]).map(t => t.id + (t.weight && t.weight !== 1 ? '='+t.weight : ''));
  const entries = caseVariantEntries(doc, run);
  const t1Count = entries.filter(e => String(e.cand.tier||'').includes('1')).length;
  const plpCount = entries.filter(e => e.effClass === 'P' || e.effClass === 'LP').length;
  const repCount = (doc.classifications || []).filter(c => c.tag === 'reported').length;
  const sfCount = ((rank.secondary_findings||{}).findings || []).length;

  let h = '<div class="card">';
  h += '<h3>Case: '+esc(name)+' '+(fin?'<span class="badge st-fin">FINALIZED</span>':'<span class="badge st-open">OPEN</span>')+' <span class="hint">proband '+esc(sum.proband||'')+' · mode '+esc(sum.mode||'')+'</span>';
  if(runs.length > 1){
    h += ' <select style="width:auto; padding:2px 8px; font-size:12px" onchange="selectCaseRun(this.value)">'+runs.map(r => '<option value="'+r.run+'"'+(r.run===run.run?' selected':'')+'>Run '+r.run+' ('+esc((r.at||'').slice(0,10))+')'+(r.run===latestRunNo?' · latest':'')+'</option>').join('')+'</select>';
  } else {
    h += ' <span class="hint">· run '+esc(run.run||1)+'</span>';
  }
  h += '</h3>';
  if(isHistorical) h += '<div class="note">Viewing historical Run '+esc(run.run)+' (latest is Run '+esc(latestRunNo)+'). Curation writes always target the latest run.</div>';
  if(rank.banner) h += '<div class="note">'+esc(rank.banner)+'</div>';
  if(hpoTerms.length) h += '<div style="margin:6px 0"><span class="hint" style="margin-right:6px">HPO:</span>'+hpoTerms.map(t=>'<span class="hpo-chip">'+esc(t)+'</span>').join('')+'</div>';

  // Emedgene-style KPI strip
  h += '<div class="kpi-strip">';
  h += '<div class="kpi"><div class="k-num">'+t1Count+'</div><div class="k-lbl">Most Likely (T1)</div></div>';
  h += '<div class="kpi"><div class="k-num">'+entries.length+'</div><div class="k-lbl">Candidates</div></div>';
  h += '<div class="kpi"><div class="k-num">'+plpCount+'</div><div class="k-lbl">P / LP</div></div>';
  h += '<div class="kpi"><div class="k-num">'+repCount+'</div><div class="k-lbl">Reported</div></div>';
  h += '<div class="kpi"><div class="k-num">'+sfCount+'</div><div class="k-lbl">ACMG SF v3.2</div></div>';
  h += '<div class="kpi"><div class="k-num">'+(doc.log||[]).length+'</div><div class="k-lbl">Audit Entries</div></div>';
  h += '</div>';

  h += '<div class="toolbar">';
  h += '<button class="sec sm" onclick="toggleCaseReanalyze()">Reanalyze</button>';
  h += '<a class="sec sm" style="text-decoration:none" href="/api/cases/'+encodeURIComponent(name)+'/report?format=html" target="_blank" rel="noopener">HTML report ↗</a>';
  h += '<a class="sec sm" style="text-decoration:none" href="/api/cases/'+encodeURIComponent(name)+'/report?format=md" download="'+esc(name)+'.md">Markdown</a>';
  h += '<a class="sec sm" style="text-decoration:none" href="/api/cases/'+encodeURIComponent(name)+'/report?format=json" download="'+esc(name)+'.json">JSON</a>';
  if(!fin && CURATE_ENABLED){
    h += '<span style="margin-left:auto; display:inline-flex; gap:6px; align-items:center"><input id="fin-curator" style="width:150px; padding:4px 8px; font-size:12px" placeholder="curator" value="'+esc(localStorage.getItem('vcfclick_curator')||'')+'" /><button class="danger" onclick="finalizeActiveCase()">Finalize case</button></span>';
  } else if(fin){
    h += '<span class="hint" style="margin-left:auto">Finalized by '+esc(fin.curator)+' at '+esc(fin.at)+'</span>';
  }
  h += '</div><div id="fin-status"></div>';

  // Pedigree diagram (when available)
  const pedSvg = renderPedigreeSvg(sum.proband, (doc.case||{}).samples);
  if(pedSvg) h += '<details style="margin:6px 0"><summary style="cursor:pointer; font-size:12px; color:var(--muted); font-weight:600">Pedigree diagram</summary>'+pedSvg+'</details>';

  // Reanalysis Drawer
  const runIn = run.inputs || {};
  h += '<div id="case-reanalyze-box" class="card" style="display:none; background:#f8fafc">';
  h += '<h3>Reanalyze against current annotation store (<code>db case reanalyze</code>)</h3>';
  h += '<div class="toolbar">';
  h += '<label class="chk"><input id="re-sf" type="checkbox"'+(runIn.secondary_findings?' checked':'')+' /> Secondary findings</label>';
  h += '<label class="chk"><input id="re-pp4" type="checkbox"'+(runIn.pp4_phenotype?' checked':'')+' /> PP4 phenotype</label>';
  h += '<label class="chk"><input id="re-ps4" type="checkbox"'+(runIn.ps4_case_store?' checked':'')+' /> PS4 case store</label>';
  h += '<label class="chk"><input id="re-if" type="checkbox"'+(runIn.internal_frequency?' checked':'')+' /> Internal frequency</label>';
  h += '<button class="sec" onclick="runCaseReanalyze(false)">Preview diff (read-only)</button>';
  h += '<button class="run" onclick="runCaseReanalyze(true)"'+((fin||!CURATE_ENABLED)?' disabled title="Open case + --curate required"':'')+'>Save as Run '+((run.run||1)+1)+'</button>';
  h += '</div><div id="case-reanalyze-out"></div></div>';

  // Faceted Filter Bar
  const models = [...new Set(entries.map(e => e.cand.model).filter(Boolean))];
  const tiers = [...new Set(entries.map(e => e.cand.tier).filter(Boolean))];
  h += '<div class="filter-bar">';
  h += '<input style="max-width:210px; padding:4px 8px; font-size:12px" placeholder="Search gene, variant, disease…" value="'+esc(filters.q)+'" oninput="setCaseFilter(\'q\', this.value)" />';
  h += '<span id="case-quick-pills" style="display:inline-flex; gap:4px; flex-wrap:wrap">';
  for(const [qf, lbl] of [['all','All'],['t1','Tier 1'],['plp','P / LP'],['denovo','De novo'],['comphet','CompHet'],['reported','Reported'],['untagged','Untagged'],['no_excl','Hide Excluded']]){
    h += '<button type="button" class="fpill'+(filters.quick===qf?' on':'')+'" data-qf="'+qf+'" onclick="setQuickFilter(\''+qf+'\')">'+lbl+'</button>';
  }
  h += '</span>';
  h += '<select style="width:auto; padding:4px 7px; font-size:11.5px" onchange="setCaseFilter(\'tier\', this.value)"><option value="">Tier: All</option>'+tiers.map(t=>'<option'+(filters.tier===t?' selected':'')+'>'+esc(t)+'</option>').join('')+'</select>';
  h += '<select style="width:auto; padding:4px 7px; font-size:11.5px" onchange="setCaseFilter(\'model\', this.value)"><option value="">Model: All</option>'+models.map(m=>'<option'+(filters.model===m?' selected':'')+'>'+esc(m)+'</option>').join('')+'</select>';
  h += '<select style="width:auto; padding:4px 7px; font-size:11.5px" onchange="setCaseFilter(\'acmg\', this.value)"><option value="">ACMG: All</option>'+['P','LP','VUS','LB','B'].map(c=>'<option'+(filters.acmg===c?' selected':'')+'>'+c+'</option>').join('')+'</select>';
  h += '<select style="width:auto; padding:4px 7px; font-size:11.5px" onchange="setCaseFilter(\'tag\', this.value)"><option value="">Tag: All</option>'+['reported','candidate','secondary_finding','excluded'].map(t=>'<option'+(filters.tag===t?' selected':'')+'>'+t+'</option>').join('')+'</select>';
  h += '</div>';

  // Split Master-Detail Workbench
  h += '<div class="split-workbench">';
  h += '<div class="queue-pane" id="case-queue-pane"></div>';
  h += '<div class="inspector-pane" id="case-variant-panel"></div>';
  h += '</div>';
  h += '</div>';
  $('case-detail').innerHTML = h;
  renderCaseQueue();
  renderCaseVariantPanel();
}

function renderCaseQueue(){
  const pane = $('case-queue-pane');
  if(!pane || !ACTIVE_CASE) return;
  const {doc, filters, selectedVariant} = ACTIVE_CASE;
  const run = activeRunOf(ACTIVE_CASE);
  const all = caseVariantEntries(doc, run);
  const q = (filters.q || '').trim().toLowerCase();
  const filtered = all.filter(e => {
    if(q){
      const hay = [e.cand.gene, e.vkey, e.v.consequence, e.cand.model, (e.cand.best_disease||{}).id, (e.cand.best_disease||{}).name].filter(Boolean).join(' ').toLowerCase();
      if(!hay.includes(q)) return false;
    }
    if(filters.tier && e.cand.tier !== filters.tier) return false;
    if(filters.model && e.cand.model !== filters.model) return false;
    if(filters.acmg && e.effClass !== filters.acmg) return false;
    if(filters.tag && (!e.st || e.st.tag !== filters.tag)) return false;
    if(filters.quick === 't1' && !String(e.cand.tier||'').includes('1')) return false;
    if(filters.quick === 'plp' && !(e.effClass === 'P' || e.effClass === 'LP')) return false;
    if(filters.quick === 'denovo' && e.cand.model !== 'denovo') return false;
    if(filters.quick === 'comphet' && e.cand.model !== 'comphet') return false;
    if(filters.quick === 'reported' && (!e.st || e.st.tag !== 'reported')) return false;
    if(filters.quick === 'untagged' && e.st && e.st.tag) return false;
    if(filters.quick === 'no_excl' && e.st && e.st.tag === 'excluded') return false;
    return true;
  });
  ACTIVE_CASE.visibleVariants = filtered.map(e => e.vkey);

  let h = '<div class="queue-head"><span>Candidate Queue ('+filtered.length+' / '+all.length+')</span><span class="hint"><span class="kbd">j</span>/<span class="kbd">k</span> · <span class="kbd">1-5</span></span></div>';
  if(!filtered.length){
    h += '<div class="meta" style="padding:12px">No candidates match the active filters.</div>';
  } else {
    for(const e of filtered){
      const sel = selectedVariant === e.vkey ? ' selected' : '';
      h += '<div class="q-item'+sel+'" onclick="selectCaseVariant('+esc(JSON.stringify(e.vkey))+')">';
      h += '<div class="q-top"><span class="q-gene">#'+esc(e.cand.rank)+' '+esc(e.cand.gene||'(intergenic)')+'</span><span>'+tierBadge(e.cand.tier)+' '+clsBadge(e.effClass)+'</span></div>';
      h += '<div class="q-var">'+esc(e.vkey)+(e.v.consequence?' · '+esc(e.v.consequence):'')+'</div>';
      h += '<div class="q-meta"><span class="badge moi-pill">'+esc(e.cand.model)+'</span><span class="hint">score '+esc(e.cand.score)+'</span>'+tagBadge(e.st&&e.st.tag)+(e.st&&e.st.curator_class?' '+clsBadge(e.st.curator_class):'')+'</div>';
      h += '</div>';
    }
  }
  const sf = (run.rank||{}).secondary_findings;
  if(sf && sf.findings && sf.findings.length){
    h += '<div class="queue-head" style="border-top:1px solid var(--line)"><span>ACMG SF v3.2 ('+sf.findings.length+')</span></div>';
    for(const f of sf.findings){
      const vk = f.chrom+':'+f.pos+':'+f.ref+':'+f.alt;
      h += '<div class="q-item"><div class="q-top"><span class="q-gene">'+esc(f.gene)+'</span><span class="badge tag-secondary_finding">SF v3.2</span></div><div class="q-var">'+esc(vk)+' · '+esc(f.proband_gt||'')+' · '+esc(f.moi||'')+'</div><div class="hint">'+esc(f.evidence||'')+'</div></div>';
    }
  }
  pane.innerHTML = h;
}

function renderCaseVariantPanel(){
  const host = $('case-variant-panel');
  if(!host || !ACTIVE_CASE) return;
  const {doc, selectedVariant, draftOverrides, preview, subtab} = ACTIVE_CASE;
  if(!selectedVariant){
    host.innerHTML = '<div class="insp-body"><div class="meta">Select a candidate from the queue to inspect its evidence graph, ACMG classification, and literature.</div></div>';
    return;
  }
  const fin = (doc.summary||{}).finalized;
  const run = activeRunOf(ACTIVE_CASE);
  const entries = caseVariantEntries(doc, run);
  const entry = entries.find(e => e.vkey === selectedVariant);
  const cand = entry ? entry.cand : null;
  const ev = entry ? entry.ev : null;
  const st = entry ? entry.st : null;
  const gene = (cand && cand.gene) || ((ev && ev.genes && ev.genes[0]) || '');
  const priorOver = (st && st.overrides) ? st.overrides : {};
  const baseAcmg = (ev && ev.acmg) ? ev.acmg : null;
  const before = preview ? preview.before : (st && st.acmg ? st.acmg : (baseAcmg ? {points:baseAcmg.points, class:baseAcmg.class, override:baseAcmg.override, met:baseAcmg.met, acmg2015:(baseAcmg.acmg2015||{}).class} : null));
  const after = preview ? preview.after : before;
  const crit = preview ? preview.criteria : (baseAcmg ? baseAcmg.criteria : []);

  let h = '<div class="insp-hdr">';
  h += '<h3>'+(gene ? '<span>'+esc(gene)+'</span>' : '')+'<code>'+esc(selectedVariant)+'</code> '+(cand?tierBadge(cand.tier):'')+' '+(cand?'<span class="badge moi-pill">'+esc(cand.model)+'</span>':'')+' '+clsBadge(after?after.class:(cand&&cand.acmg_class))+' '+tagBadge(st&&st.tag)+'</h3>';
  if(cand){
    const bd = cand.best_disease;
    h += '<div class="hint">Rank #'+esc(cand.rank)+' · Score '+esc(cand.score)+(cand.transcript?' · '+esc(cand.transcript):'')+(bd?' · Best disease: '+esc(bd.id)+(bd.name?' ('+esc(bd.name)+')':''):'')+'</div>';
  }
  if(!fin && CURATE_ENABLED){
    h += '<div class="toolbar" style="margin:6px 0 4px">';
    h += '<button class="sec sm" onclick="quickTagVariant(\'candidate\')">★ Mark Candidate</button>';
    h += '<button class="run sm" onclick="quickTagVariant(\'reported\')">✓ Mark Reported</button>';
    h += '<button class="sec sm" onclick="quickTagVariant(\'excluded\')">✕ Exclude</button>';
    h += '</div>';
  }
  h += externalLinksHtml(selectedVariant, gene, cand && cand.best_disease ? cand.best_disease.id : null);
  h += '</div>';

  // Sub-tabs
  const tabs = [
    ['graph', 'Evidence Graph & Score'],
    ['acmg', 'ACMG & Curate'],
    ['evidence', 'Evidence Items ('+((ev&&ev.items)?ev.items.length:0)+')'],
    ['literature', 'Literature'],
    ['log', 'Audit Log ('+(doc.log||[]).length+')'],
    ['pileup', 'Reads / Pileup'],
  ];
  h += '<div class="subtabs">' + tabs.map(([id, lbl]) => '<button type="button" class="'+(subtab===id?'active':'')+'" onclick="setCaseSubtab(\''+id+'\')">'+lbl+'</button>').join('') + '</div>';

  h += '<div class="insp-body">';
  if(subtab === 'graph'){
    if(cand && cand.evidence_graph){
      h += renderEvidenceGraphSvg(cand.evidence_graph);
    } else {
      h += '<div class="meta">No evidence graph recorded on this candidate.</div>';
    }
    if(cand && cand.components){
      h += '<h4 style="margin:10px 0 4px; font-size:12.5px">Ranking Score Breakdown</h4>' + renderScoreBars(cand.components);
    }
    if(cand && cand.matched_terms && cand.matched_terms.length){
      h += '<h4 style="margin:10px 0 4px; font-size:12.5px">Matched HPO Phenotypes</h4><div>'+cand.matched_terms.map(t=>'<span class="hpo-chip">'+esc(typeof t==='string'?t:(t.id||JSON.stringify(t)))+'</span>').join('')+'</div>';
    }
    if(cand && cand.phase){
      h += '<div class="note"><strong>Compound-het phase:</strong> '+esc(phaseCell(cand.phase))+(phaseFlags(cand.phase)?' · '+esc(phaseFlags(cand.phase)):'')+'</div>';
    }
  } else if(subtab === 'acmg'){
    h += '<div id="cv-err"></div>';
    if(before) h += renderAcmgSummaryCard(before, after, null);
    h += '<div class="toolbar"><strong style="font-size:12.5px">ACMG Criterion Matrix</strong> <button class="sec sm" onclick="resetCaseOverrides()">Reset draft overrides</button></div>';
    h += renderAcmgMatrix(crit, draftOverrides, priorOver, 'onCaseOverride', !!fin);
    h += renderCriteriaTable(crit, draftOverrides, priorOver, 'onCaseOverride', !!fin);

    const curTag = (st && st.tag) || 'candidate';
    const curCls = (st && st.curator_class) || '';
    const savedCurator = localStorage.getItem('vcfclick_curator') || '';
    h += '<div class="card" style="background:#f8fafc"><h3>Record Curation Decision</h3>';
    h += '<div class="row">';
    h += '<div style="max-width:165px"><label>tag</label><select id="cv-tag" onchange="refreshTagCmd()"'+(fin?' disabled':'')+'>' + ['candidate','reported','secondary_finding','excluded'].map(t=>'<option'+(t===curTag?' selected':'')+'>'+t+'</option>').join('') + '</select></div>';
    h += '<div style="max-width:125px"><label>curator class</label><select id="cv-class" onchange="refreshTagCmd()"'+(fin?' disabled':'')+'><option value="">(none)</option>' + ['P','LP','VUS','LB','B'].map(c=>'<option'+(c===curCls?' selected':'')+'>'+c+'</option>').join('') + '</select></div>';
    h += '<div style="max-width:170px"><label>curator</label><input id="cv-curator" placeholder="your name" value="'+esc(savedCurator)+'" oninput="refreshTagCmd()"'+(fin?' disabled':'')+' /></div>';
    h += '<div><label>note</label><input id="cv-note" placeholder="rationale / PMID / discussion" oninput="refreshTagCmd()"'+(fin?' disabled':'')+' /></div>';
    h += '</div>';
    h += '<div class="toolbar">';
    if(!fin && CURATE_ENABLED){
      h += '<button class="run" onclick="saveCaseTag()">Save curation entry</button>';
    } else if(fin){
      h += '<span class="hint">Case is finalized (read-only).</span>';
    } else {
      h += '<button class="run" disabled title="Restart with --curate to save from the browser">Save curation entry (--curate required)</button>';
    }
    h += '<button class="sec sm" onclick="copyText($(\'cv-cmd\').textContent)">Copy CLI command</button>';
    h += '</div><pre class="cmd" id="cv-cmd"></pre><div id="cv-status"></div></div>';
  } else if(subtab === 'evidence'){
    const items = ev ? (ev.items || []) : [];
    const famCodes = new Set(['CALL_PROBAND','CALL_FATHER','CALL_MOTHER','INH_DENOVO','INH_RECESSIVE','INH_DOMINANT','INH_COMPHET','INH_XLINKED','PARENTAGE','DENOVO_POSTERIOR']);
    const famItems = items.filter(it => famCodes.has(it.code));
    const otherItems = items.filter(it => !famCodes.has(it.code));
    if(famItems.length){
      h += '<h4 style="margin:4px 0 6px; font-size:12.5px">Family Genotypes &amp; Inheritance</h4>';
      h += '<div class="results"><table><thead><tr><th>item</th><th>state</th><th>summary</th><th>source</th></tr></thead><tbody>';
      for(const it of famItems){
        h += '<tr><td><strong>'+esc(it.code)+'</strong></td><td>'+stateBadge(it.state)+'</td><td class="wrap">'+esc(it.summary||it.detail||'')+'</td><td>'+esc(it.source||'')+'</td></tr>';
      }
      h += '</tbody></table></div>';
    }
    h += '<h4 style="margin:8px 0 4px; font-size:12.5px">Annotation &amp; Variant Evidence</h4>';
    h += renderEvidenceCards(otherItems.length ? otherItems : items);
  } else if(subtab === 'literature'){
    h += '<div id="cv-lit"></div>';
  } else if(subtab === 'log'){
    const log = doc.log || [];
    const scope = ACTIVE_CASE.logScope || 'variant';
    const shown = scope === 'variant' ? log.filter(e => !e.variant || e.variant === selectedVariant) : log;
    h += '<div class="toolbar"><button class="fpill'+(scope==='variant'?' on':'')+'" onclick="ACTIVE_CASE.logScope=\'variant\';renderCaseVariantPanel()">This variant</button><button class="fpill'+(scope==='all'?' on':'')+'" onclick="ACTIVE_CASE.logScope=\'all\';renderCaseVariantPanel()">All case entries ('+log.length+')</button></div>';
    if(!shown.length){
      h += '<div class="meta">No audit log entries for this filter.</div>';
    } else {
      h += '<div class="results"><table><thead><tr><th>#</th><th>at</th><th>curator</th><th>action</th><th>variant</th><th>tag / class</th><th>overrides</th><th>ACMG delta</th><th>note</th><th>hash</th></tr></thead><tbody>';
      for(const e of shown){
        const ov = e.criteria ? Object.entries(e.criteria).map(([k,v])=>k+'='+v).join(', ') : '';
        const delta = e.acmg_after ? (e.acmg_before.points+'→'+e.acmg_after.points+' ('+e.acmg_before.class+'→'+e.acmg_after.class+')') : '';
        h += '<tr><td>'+esc(e.seq)+'</td><td>'+esc(e.at||'')+'</td><td>'+esc(e.curator||'')+'</td><td>'+esc(e.action)+'</td><td>'+esc(e.variant||'')+'</td><td>'+tagBadge(e.tag)+' '+clsBadge(e.class)+'</td><td class="wrap">'+esc(ov)+'</td><td>'+esc(delta)+'</td><td class="wrap">'+esc(e.note||'')+'</td><td><code>'+esc((e.hash||'').slice(0,10))+'</code></td></tr>';
      }
      h += '</tbody></table></div>';
    }
  } else if(subtab === 'pileup'){
    h += '<div id="cv-pileup"></div>';
  }
  h += '</div>';
  host.innerHTML = h;
  if(subtab === 'acmg') refreshTagCmd();
  if(subtab === 'literature') loadLiteratureInto('cv-lit', gene, selectedVariant);
  if(subtab === 'pileup') loadPileupInto('cv-pileup', (doc.summary||{}).proband, selectedVariant);
}

// ───────────────────── IGV-Style SVG Read Pileup Viewer ─────────────────────

function renderPileupSvg(d, refBase, altBase){
  const cov = d.coverage || [];
  const reads = d.reads || [];
  const nPos = Math.max(1, cov.length);
  const cellW = 11, padL = 12, padR = 12;
  const W = padL + nPos * cellW + padR;
  const covH = 54, readH = 11, readGap = 2, headerH = 20;
  const H = headerH + covH + 14 + Math.max(1, reads.length) * (readH + readGap) + 12;
  const maxCov = Math.max(1, ...cov.map(c => (c.fwd||0) + (c.rev||0)));
  const targetIdx = d.pos - d.window_start;
  const tx = padL + targetIdx * cellW;
  const baseColor = {A:'#16a34a', C:'#2563eb', G:'#d97706', T:'#dc2626', D:'#0f172a', N:'#94a3b8'};

  let svg = '<rect x="'+tx+'" y="0" width="'+cellW+'" height="'+H+'" fill="#fef9c3" opacity="0.7" />';
  svg += '<text x="'+padL+'" y="13" font-size="10" font-family="ui-monospace,monospace" fill="#475569">'+esc(d.chrom+':'+d.window_start+'-'+d.window_end)+' (target '+esc(d.pos)+' · depth '+esc(d.target.depth)+')</text>';

  // Coverage histogram
  cov.forEach((c, i) => {
    const tot = (c.fwd||0) + (c.rev||0);
    const bh = Math.round((tot / maxCov) * covH);
    const x = padL + i * cellW;
    const y = headerH + covH - bh;
    const isTarget = c.pos === d.pos;
    svg += '<rect x="'+x+'" y="'+y+'" width="'+(cellW-1)+'" height="'+bh+'" fill="'+(isTarget?'#1d4ed8':'#94a3b8')+'"><title>'+esc(c.pos+': depth '+tot+' (A:'+c.A+' C:'+c.C+' G:'+c.G+' T:'+c.T+' D:'+c.D+')')+'</title></rect>';
  });

  // Stacked reads
  const baseY = headerH + covH + 14;
  const refU = (refBase||'').toUpperCase();
  reads.forEach((rd, ri) => {
    const y = baseY + ri * (readH + readGap);
    const x1 = padL + (rd.start - d.window_start) * cellW;
    const x2 = padL + (rd.end - d.window_start + 1) * cellW;
    const fill = rd.strand === '+' ? '#dbeafe' : '#fce7f3';
    const stroke = rd.strand === '+' ? '#93c5fd' : '#f9a8d4';
    svg += '<rect x="'+x1+'" y="'+y+'" width="'+Math.max(cellW, x2-x1)+'" height="'+readH+'" rx="2" fill="'+fill+'" stroke="'+stroke+'" stroke-width="0.7"><title>'+esc(rd.qname+' ('+rd.strand+', MAPQ '+rd.mapq+', at target: '+(rd.base_at_pos||'—')+')')+'</title></rect>';
    for(const [rpStr, bRaw] of Object.entries(rd.bases || {})){
      const rp = Number(rpStr);
      const b = bRaw[0];
      const bx = padL + (rp - d.window_start) * cellW;
      const highlight = (rp === d.pos && b !== refU) || b === 'D' || bRaw.endsWith('+');
      if(highlight){
        svg += '<rect x="'+bx+'" y="'+y+'" width="'+(cellW-1)+'" height="'+readH+'" fill="'+(baseColor[b]||'#475569')+'" />';
        svg += '<text x="'+(bx+cellW/2-0.5)+'" y="'+(y+9)+'" text-anchor="middle" font-size="8.5" font-weight="700" font-family="ui-monospace,monospace" fill="#fff">'+esc(b)+'</text>';
      } else if(rp === d.pos){
        svg += '<text x="'+(bx+cellW/2-0.5)+'" y="'+(y+9)+'" text-anchor="middle" font-size="8.5" font-family="ui-monospace,monospace" fill="#334155">'+esc(b)+'</text>';
      }
    }
  });

  return '<div class="graph-wrap"><svg viewBox="0 0 '+W+' '+H+'" style="width:100%; max-width:'+W+'px; height:auto; display:block">'+svg+'</svg></div>';
}

async function loadPileupInto(elId, sample, vkey){
  const el = $(elId);
  if(!el) return;
  if(!BAM_VIEWER){
    el.innerHTML = '<div class="note">Local BAM/CRAM pileup viewer is off. Start with <code>vcfclick web '+esc(DB_NAME||'DB')+' --bam-dir /path/to/bams</code> (containing indexed <code>'+esc(sample||'SAMPLE')+'.bam</code>) to view IGV-style read alignments here.</div>';
    return;
  }
  const parts = String(vkey||'').split(':');
  if(parts.length < 4){ el.innerHTML = '<div class="meta">Invalid variant coordinate.</div>'; return; }
  el.innerHTML = '<div class="meta">reading local BAM/CRAM pileup…</div>';
  const params = new URLSearchParams({sample, chrom:parts[0], pos:parts[1], window:'35', max_reads:'50'});
  const d = await (await fetch('/api/pileup?'+params)).json();
  if(d.error){ el.innerHTML = '<div class="err">'+esc(d.error)+'</div>'; return; }
  const t = d.target || {};
  let h = '<div class="kpi-strip">';
  h += '<div class="kpi"><div class="k-num">'+esc(t.depth||0)+'</div><div class="k-lbl">Depth at pos</div></div>';
  h += '<div class="kpi"><div class="k-num">'+esc(t.mean_mapq ?? '—')+'</div><div class="k-lbl">Mean MAPQ</div></div>';
  h += '<div class="kpi"><div class="k-num">'+esc(t.mean_baseq ?? '—')+'</div><div class="k-lbl">Mean BaseQ</div></div>';
  h += '<div class="kpi"><div class="k-num">'+esc(d.total_reads_in_window||0)+'</div><div class="k-lbl">Reads in window</div></div>';
  h += '</div>';
  const bc = t.base_counts || {};
  const fc = t.forward_counts || {};
  const rc = t.reverse_counts || {};
  if(Object.keys(bc).length){
    h += renderTable(['base','total','fwd (+)','rev (-)'], Object.keys(bc).map(b => [b, bc[b], fc[b]||0, rc[b]||0]));
  }
  h += renderPileupSvg(d, parts[2], parts[3]);
  el.innerHTML = h;
}

// ───────────────────── CNV/SV, ROH/UPD, mtDNA, PGx Tabs ─────────────────────

async function runSv(){
  const q = new URLSearchParams({min_size:$('sv-min').value||'50', limit:$('sv-limit').value||'200'});
  if($('sv-proband').value) q.set('proband', $('sv-proband').value);
  if($('sv-type').value) q.set('sv_type', $('sv-type').value);
  $('sv-out').innerHTML = '<div class="meta">screening CNVs / SVs…</div>';
  const d = await (await fetch('/api/sv?'+q)).json();
  if(d.error){ $('sv-out').innerHTML = '<div class="err">'+esc(d.error)+'</div>'; return; }
  const sm = d.summary || {};
  let h = '<div class="note">'+esc(d.banner)+'</div>';
  h += '<div class="kpi-strip"><div class="kpi"><div class="k-num">'+esc(sm.total_calls||0)+'</div><div class="k-lbl">Total SVs</div></div><div class="kpi"><div class="k-num">'+esc(sm.high_priority||0)+'</div><div class="k-lbl">High Priority</div></div><div class="kpi"><div class="k-num">'+esc(sm.moderate_priority||0)+'</div><div class="k-lbl">Moderate</div></div></div>';
  if(!d.calls || !d.calls.length){
    h += '<div class="meta">No SV/CNV records found in this cohort.</div>';
  } else {
    h += renderTable(
      ['tier','type','region','size kb','CN','inheritance','ClinGen HI/TS','ACMG SF','genes','triage'],
      d.calls.map(c => [
        c.tier, c.sv_type, c.chrom+':'+c.start+'-'+c.end, c.size_kb,
        c.proband_cn ?? '—', c.inheritance || (c.carriers ? c.carriers+' carriers' : '—'),
        [...(c.clingen_hi||[]).map(x=>x.gene+'(HI='+x.hi_score+')'), ...(c.clingen_ts||[]).map(x=>x.gene+'(TS='+x.ts_score+')')].join(', ') || '—',
        (c.acmg_sf_genes||[]).join(', ') || '—',
        (c.genes||[]).slice(0,6).join(', '),
        (c.triage_reasons||[]).join('; '),
      ])
    );
  }
  $('sv-out').innerHTML = h;
}

async function runStr(){
  const q = new URLSearchParams({sample:$('str-sample').value, all_loci:$('str-all').checked?'true':'false'});
  $('str-out').innerHTML = '<div class="meta">screening STR loci…</div>';
  const d = await (await fetch('/api/str?'+q)).json();
  if(d.error){ $('str-out').innerHTML = '<div class="err">'+esc(d.error)+'</div>'; return; }
  const sm = d.summary || {};
  let h = '<div class="note">'+esc(d.banner)+'</div>';
  h += '<div class="kpi-strip"><div class="kpi"><div class="k-num">'+esc(sm.total_reported||0)+'</div><div class="k-lbl">Reported STRs</div></div><div class="kpi"><div class="k-num">'+esc(sm.pathogenic_expanded||0)+'</div><div class="k-lbl">Pathogenic</div></div><div class="kpi"><div class="k-num">'+esc(sm.recessive_carrier_expanded||0)+'</div><div class="k-lbl">AR Carrier</div></div><div class="kpi"><div class="k-num">'+esc(sm.intermediate_or_premutation||0)+'</div><div class="k-lbl">Intermediate/Premut</div></div></div>';
  if(!d.calls || !d.calls.length){
    h += '<div class="meta">No expanded/intermediate STR records found in this cohort.</div>';
  } else {
    h += renderTable(
      ['status','locus','gene','motif','REPCN','REPCI','path >=','MOI','disease'],
      d.calls.map(c => [c.status, c.locus_id, c.gene||'—', c.motif||'—', c.repcn||'—', c.repci||'—', c.pathogenic_min ?? '—', c.moi||'—', c.disease||'—'])
    );
  }
  $('str-out').innerHTML = h;
}

async function runRohUpd(){
  const sample = $('roh-sample').value;
  $('roh-out').innerHTML = '<div class="meta">running ROH &amp; UPD screen…</div>';
  const [roh, upd] = await Promise.all([
    fetch('/api/roh?'+new URLSearchParams({sample, min_variants:$('roh-minv').value||'20', min_mb:$('roh-minmb').value||'1.0', max_het_rate:$('roh-het').value||'0.02'})).then(r=>r.json()),
    fetch('/api/upd?'+new URLSearchParams({proband:sample})).then(r=>r.json()),
  ]);
  let h = '';
  if(roh.error){ h += '<div class="err">ROH: '+esc(roh.error)+'</div>'; }
  else {
    const sm = roh.summary || {};
    h += '<div class="note">'+esc(roh.banner)+'</div>';
    h += '<div class="kpi-strip"><div class="kpi"><div class="k-num">'+esc(sm.segment_count||0)+'</div><div class="k-lbl">ROH Segments</div></div><div class="kpi"><div class="k-num">'+esc(sm.total_roh_mb||0)+' Mb</div><div class="k-lbl">Total ROH</div></div><div class="kpi"><div class="k-num">'+esc(sm.f_roh||0)+'</div><div class="k-lbl">F_ROH</div></div><div class="kpi"><div class="k-num">'+esc(sm.imprinted_segments||0)+'</div><div class="k-lbl">Imprinted Chrs</div></div></div>';
    h += renderTable(['chrom','start','end','length Mb','hom','het','het rate','imprinted','genes'], (roh.segments||[]).map(s => [s.chrom, s.start, s.end, s.length_mb, s.n_hom, s.n_het, s.het_rate, s.imprinted_chrom||'—', (s.genes||[]).slice(0,6).join(', ')]));
  }
  if(upd.error){ h += '<div class="hint">Trio UPD: '+esc(upd.error)+'</div>'; }
  else {
    h += '<h3 style="margin:12px 0 6px; font-size:14px">Trio UPD Screen ('+esc(upd.proband)+' · father '+esc(upd.father)+' · mother '+esc(upd.mother)+')</h3>';
    if(upd.notes && upd.notes.length) h += '<div class="note">'+upd.notes.map(esc).join('<br>')+'</div>';
    h += renderTable(['chrom','sites','biparental','maternal','paternal','UPD call','imprinting'], (upd.chromosomes||[]).map(c => [c.chrom, c.total_sites, c.biparental, c.maternal_informative, c.paternal_informative, c.call||'—', c.imprinted_disorder||'—']));
  }
  $('roh-out').innerHTML = h;
}

async function runMito(){
  const q = new URLSearchParams({proband:$('m-proband').value, min_heteroplasmy:$('m-hf').value||'0.05', min_dp:$('m-dp').value||'10'});
  $('m-out').innerHTML = '<div class="meta">screening chrM / MT…</div>';
  const d = await (await fetch('/api/mito?'+q)).json();
  if(d.error){ $('m-out').innerHTML = '<div class="err">'+esc(d.error)+'</div>'; return; }
  const sm = d.summary || {};
  let h = '<div class="note">'+esc(d.banner)+'</div>';
  h += '<div class="kpi-strip"><div class="kpi"><div class="k-num">'+esc(sm.total_variants||0)+'</div><div class="k-lbl">mtDNA Calls</div></div><div class="kpi"><div class="k-num">'+esc(sm.heteroplasmic||0)+'</div><div class="k-lbl">Heteroplasmic</div></div><div class="kpi"><div class="k-num">'+esc(sm.homoplasmic||0)+'</div><div class="k-lbl">Homoplasmic</div></div><div class="kpi"><div class="k-num">'+esc(sm.canonical_pathogenic||0)+'</div><div class="k-lbl">Canonical Loci</div></div></div>';
  h += renderTable(
    ['variant','proband HF','state','DP','mother HF','maternal shift','canonical locus','ClinVar'],
    (d.variants||[]).map(v => [
      v.m_notation, (v.proband_hf*100).toFixed(1)+'%', v.state, v.dp ?? '—',
      v.mother_hf === null ? '—' : (v.mother_hf*100).toFixed(1)+'%', v.maternal_shift || '—',
      v.canonical_disease ? (v.canonical_gene+': '+v.canonical_disease) : '—',
      (v.clinvar||{}).clin_sig || '—',
    ])
  );
  $('m-out').innerHTML = h;
}

async function runPgx(){
  const q = new URLSearchParams({sample:$('p-sample').value, min_gq:$('p-gq').value||'20'});
  $('p-out').innerHTML = '<div class="meta">screening CPIC PGx loci…</div>';
  const d = await (await fetch('/api/pgx?'+q)).json();
  if(d.error){ $('p-out').innerHTML = '<div class="err">'+esc(d.error)+'</div>'; return; }
  const sm = d.summary || {};
  let h = '<div class="note">'+esc(d.banner)+'</div>';
  h += '<div class="kpi-strip"><div class="kpi"><div class="k-num">'+esc(sm.genes_screened||0)+'</div><div class="k-lbl">CPIC Genes</div></div><div class="kpi"><div class="k-num">'+esc(sm.actionable_genes||0)+'</div><div class="k-lbl">Actionable</div></div><div class="kpi"><div class="k-num">'+esc(sm.detected_variants||0)+'</div><div class="k-lbl">Variants Hit</div></div></div>';
  h += renderTable(
    ['gene','diplotype','activity','phenotype','actionable','CPIC drugs','variants'],
    (d.genes||[]).map(g => [
      g.gene, g.diplotype, g.activity_score, g.phenotype, g.actionable ? 'YES' : 'no',
      g.cpic_drugs, (g.variants||[]).map(v => v.allele+' ('+v.zygosity+')').join(', ') || '—',
    ])
  );
  $('p-out').innerHTML = h;
}

async function runCombine(){
  const d = await postJson('/api/combine', {first:$('c-a').value, second:$('c-b').value, min_callsets:Number($('c-min').value)});
  if(d.error){ $('c-out').innerHTML = '<div class="err">'+esc(d.error)+'</div>'; return; }
  const cols = ['pos','set=', ...d.samples];
  const rows = d.records.map(r => [r.chrom+':'+r.pos, r.set, ...d.samples.map(s=>r.cells[s]||'./.')]);
  $('c-out').innerHTML = renderTable(cols, rows);
}

function toggleCaseReanalyze(){
  const box = $('case-reanalyze-box');
  if(box) box.style.display = box.style.display === 'none' ? 'block' : 'none';
}

async function runCaseReanalyze(save){
  if(!ACTIVE_CASE) return;
  const out = $('case-reanalyze-out');
  out.innerHTML = '<div class="meta">'+(save ? 'reanalyzing and saving new run…' : 'computing reanalysis diff…')+'</div>';
  const body = {
    save: !!save,
    secondary_findings: $('re-sf').checked,
    pp4_phenotype: $('re-pp4').checked,
    ps4_case_store: $('re-ps4').checked,
    internal_frequency: $('re-if').checked,
  };
  const d = await postJson('/api/cases/'+encodeURIComponent(ACTIVE_CASE.name)+'/reanalyze', body, !!save);
  if(d.error){ out.innerHTML = '<div class="err">'+esc(d.error)+'</div>'; return; }
  const re = d.reanalysis;
  const c = re.counts || {};
  let h = '';
  if(save && d.document){
    const full = await (await fetch('/api/cases/'+encodeURIComponent(ACTIVE_CASE.name)+'?all_runs=true')).json();
    ACTIVE_CASE.doc = full.error ? d.document : full;
    ACTIVE_CASE.selectedRun = re.rerun.saved_as_run;
    renderCaseDetail();
    const box = $('case-reanalyze-box');
    if(box) box.style.display = 'block';
    h += '<div class="ok">Saved as Run '+esc(re.rerun.saved_as_run)+' (compared with Run '+esc(re.compared_with.run)+').</div>';
    loadCases();
  }
  h += '<div class="kpi-strip">';
  for(const [k, lbl] of [['new_top10','New Top 10'],['move','Rank Moves'],['dropped','Dropped'],['acmg','ACMG Changes'],['assertion','ClinVar Changes'],['untraced','Untraced']]){
    h += '<div class="kpi"><div class="k-num">'+esc(c[k]||0)+'</div><div class="k-lbl">'+lbl+'</div></div>';
  }
  h += '</div>';
  const srcs = (re.source_changes || []).filter(s => s.status !== 'unchanged');
  if(srcs.length){
    h += '<div class="meta">Annotation release changes:</div>';
    h += renderTable(['source','old','new','status'], srcs.map(s => [s.source, s.old_release||'—', s.new_release||'—', s.status]));
  }
  const ch = re.changes || [];
  if(!ch.length){
    h += '<div class="meta">No rank, ACMG, or ClinVar assertion changes since Run '+esc(re.compared_with.run)+'.</div>';
  } else {
    h += renderTable(
      ['kind','gene / variant','old → new','traced to'],
      ch.map(x => [
        x.kind,
        x.variant || ((x.gene||'') + ' ' + (x.variants||[]).join(', ')),
        x.kind === 'acmg' ? (x.old.points+'('+x.old.class+') → '+x.new.points+'('+x.new.class+')')
          : (x.kind === 'assertion' ? ((x.old&&x.old.clin_sig||'none')+' → '+(x.new&&x.new.clin_sig||'none'))
          : ((x.old_rank||'—')+' → '+(x.new_rank||'—'))),
        (x.traced_to||[]).join(', ') || (x.untraced ? 'untraced' : '—'),
      ])
    );
  }
  const target = $('case-reanalyze-out');
  if(target) target.innerHTML = h;
}

$('t-proband').addEventListener('change', renderTrioPedigree);

// Keyboard shortcuts in Case workbench (j/k or Up/Down, 1-5 sub-tabs, c/r/x quick-tag)
document.addEventListener('keydown', (ev) => {
  if(!ACTIVE_CASE || !$('panel-cases').classList.contains('active')) return;
  const tag = (ev.target && ev.target.tagName) || '';
  if(tag === 'INPUT' || tag === 'TEXTAREA' || tag === 'SELECT' || ev.metaKey || ev.ctrlKey || ev.altKey) return;
  const list = ACTIVE_CASE.visibleVariants || [];
  if((ev.key === 'j' || ev.key === 'ArrowDown') && list.length){
    ev.preventDefault();
    const i = list.indexOf(ACTIVE_CASE.selectedVariant);
    selectCaseVariant(list[(i + 1) % list.length]);
  } else if((ev.key === 'k' || ev.key === 'ArrowUp') && list.length){
    ev.preventDefault();
    const i = list.indexOf(ACTIVE_CASE.selectedVariant);
    selectCaseVariant(list[(i - 1 + list.length) % list.length]);
  } else if(['1','2','3','4','5','6'].includes(ev.key)){
    const order = ['graph','acmg','evidence','literature','log','pileup'];
    setCaseSubtab(order[Number(ev.key) - 1]);
  } else if(CURATE_ENABLED && !(ACTIVE_CASE.doc.summary||{}).finalized){
    if(ev.key === 'c') quickTagVariant('candidate');
    else if(ev.key === 'r') quickTagVariant('reported');
    else if(ev.key === 'x') quickTagVariant('excluded');
  }
});

document.querySelectorAll('nav.top-tabs button').forEach(b => b.onclick = () => switchTab(b.dataset.tab));
$('a-key').value = localStorage.getItem('vcfclick_key') || '';
if(localStorage.getItem('vcfclick_provider')) $('a-provider').value = localStorage.getItem('vcfclick_provider');
updateModeUi();
loadMeta();
loadPresets();
loadCases();
</script>
</body>
</html>
"""

_BASE_HTML = _PAGE
for _token, _value in {
    "__TRIO_CATEGORY_OPTIONS__": _TRIO_CATEGORY_OPTIONS,
    "__PHASE_OPTIONS__": _PHASE_OPTIONS,
    # max AF left blank: the default, which the cohort-derived-AF probe may skip
    "__GATE_DEFAULTS__": json.dumps(
        {**{k: DEFAULTS[k] for k in _GATE_KEYS}, "max_af": None}
    ),
    "__MIN_GQ__": str(DEFAULTS["min_gq"]),
    "__MIN_DP__": str(DEFAULTS["min_dp"]),
    "__MAX_AF__": f"{DEFAULTS['max_af']:g}",
    "__MIN_AB__": f"{DEFAULTS['min_ab']:g}",
    "__MAX_AB__": f"{DEFAULTS['max_ab']:g}",
    "__PRESET_SCHEMA__": SCHEMA,
    "__PRESET_SCHEMA_VERSION__": str(SCHEMA_VERSION),
}.items():
    _BASE_HTML = _BASE_HTML.replace(_token, _value)


def render_index_html(*, csrf_token: str = "", curate: bool = False) -> str:
    """Render the SPA with the per-session CSRF token (empty when read-only)."""
    return _BASE_HTML.replace("__CSRF_TOKEN__", json.dumps(csrf_token)).replace(
        "__CURATE_ENABLED__", json.dumps(bool(curate))
    )


INDEX_HTML = render_index_html()
