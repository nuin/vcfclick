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
<title>vcfclick</title>
<style>
  :root { --fg:#1f2328; --muted:#6b7280; --pri:#b45309; --bg:#faf9f7; --line:#e7e5e4; --code:#1f2328; }
  * { box-sizing: border-box; }
  body { margin:0; font:14px/1.5 -apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif; color:var(--fg); background:var(--bg); }
  header { display:flex; align-items:center; gap:12px; padding:10px 16px; border-bottom:1px solid var(--line); background:#fff; }
  header h1 { font-size:16px; margin:0; font-weight:700; }
  header .db { font:12px ui-monospace,Menlo,monospace; color:var(--pri); background:#fff7ed; padding:2px 8px; border-radius:4px; }
  .layout { display:flex; min-height:calc(100vh - 49px); }
  aside { width:230px; border-right:1px solid var(--line); padding:12px; background:#fff; overflow:auto; }
  aside h2 { font-size:11px; text-transform:uppercase; letter-spacing:.04em; color:var(--muted); margin:0 0 6px; }
  .tbl { margin-bottom:10px; }
  .tbl > .name { font:12px ui-monospace,monospace; font-weight:600; cursor:pointer; }
  .tbl .cols { font:11px ui-monospace,monospace; color:var(--muted); padding-left:8px; display:none; }
  .tbl.open .cols { display:block; }
  main { flex:1; padding:16px; overflow:auto; }
  nav { display:flex; gap:4px; margin-bottom:14px; border-bottom:1px solid var(--line); }
  nav button { border:0; background:none; padding:8px 14px; font-size:13px; cursor:pointer; color:var(--muted); border-bottom:2px solid transparent; }
  nav button.active { color:var(--fg); border-bottom-color:var(--pri); font-weight:600; }
  .panel { display:none; }
  .panel.active { display:block; }
  textarea, input, select { font-family:ui-monospace,Menlo,monospace; font-size:13px; border:1px solid var(--line); border-radius:6px; padding:8px; width:100%; background:#fff; }
  textarea { resize:vertical; }
  .row { display:flex; gap:10px; flex-wrap:wrap; align-items:flex-end; margin-bottom:10px; }
  .row > div { flex:1; min-width:120px; }
  label { display:block; font-size:11px; color:var(--muted); margin-bottom:3px; }
  button.run { background:var(--pri); color:#fff; border:0; border-radius:6px; padding:8px 18px; font-size:13px; font-weight:600; cursor:pointer; }
  button.run:hover { background:#92400e; }
  pre.sql { background:#1f2328; color:#e7e5e4; padding:10px 12px; border-radius:6px; overflow:auto; font-size:12px; margin:10px 0; }
  .err { color:#b91c1c; background:#fef2f2; border:1px solid #fecaca; padding:8px 12px; border-radius:6px; margin:10px 0; font-size:13px; }
  .note { color:#92400e; background:#fffbeb; border:1px solid #fde68a; padding:8px 12px; border-radius:6px; margin:10px 0; font-size:13px; }
  .results { overflow:auto; border:1px solid var(--line); border-radius:6px; background:#fff; }
  table { border-collapse:collapse; width:100%; font:12px ui-monospace,monospace; }
  th, td { text-align:left; padding:5px 9px; border-bottom:1px solid var(--line); white-space:nowrap; }
  th { background:#f5f5f4; color:var(--muted); position:sticky; top:0; }
  .meta { font-size:12px; color:var(--muted); margin:6px 2px; }
  .hint { font-size:12px; color:var(--muted); }
  .grid2 { display:grid; grid-template-columns:1fr 1fr; gap:10px; }
  .chip-set { color:var(--pri); }
</style>
</head>
<body>
<header>
  <h1>vcfclick</h1>
  <span class="db" id="dbname">—</span>
  <span class="hint" style="margin-left:auto">local web UI · localhost only</span>
</header>
<div class="layout">
  <aside>
    <h2>Schema</h2>
    <div id="schema"></div>
  </aside>
  <main>
    <nav>
      <button data-tab="query" class="active">SQL</button>
      <button data-tab="ask">Ask</button>
      <button data-tab="trio">Trio</button>
      <button data-tab="rank">Rank</button>
      <button data-tab="combine">Combine</button>
      <a href="/cases" target="_blank" rel="noopener">Cases</a>
    </nav>

    <section class="panel active" id="panel-query">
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
        <button onclick="downloadPreset()">Download current gates as preset</button>
        <span class="hint">read-only: save it with <code>vcfclick preset import FILE --as NAME</code></span></div>
      <div id="t-preset-info" class="hint"></div>
      <div id="t-out"></div>
    </section>

    <section class="panel" id="panel-rank">
      <p class="hint">Research preview, not clinical: one ranked list per proband (<code>vcfclick db rank</code>). Read-only.</p>
      <div class="row">
        <div style="max-width:220px"><label>proband</label><select id="r-proband"></select></div>
        <div><label>HPO terms (comma separated)</label><input id="r-hpo" placeholder="HP:0001250, HP:0001263" /></div>
        <div style="max-width:130px"><label>mode</label>
          <select id="r-mode"><option>focused</option><option>discovery</option></select></div>
        <div style="max-width:140px"><label>phase</label>
          <select id="r-phase">__PHASE_OPTIONS__</select></div>
        <div style="max-width:90px"><label>limit</label><input id="r-limit" type="number" value="50" min="1" max="1000" /></div>
      </div>
      <div style="margin:8px 0"><button class="run" onclick="runRank()">Rank</button></div>
      <div id="r-out"></div>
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

function esc(s){ return String(s).replace(/[&<>]/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;'}[c])); }

function renderTable(cols, rows){
  if(!rows || !rows.length) return '<div class="meta">0 rows</div>';
  let h = '<div class="results"><table><thead><tr>' + cols.map(c=>'<th>'+esc(c)+'</th>').join('') + '</tr></thead><tbody>';
  for(const r of rows){ h += '<tr>' + r.map(v=>'<td>'+esc(v===null?'∅':v)+'</td>').join('') + '</tr>'; }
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
async function postJson(url, body){
  const r = await fetch(url, {method:'POST', headers:{'content-type':'application/json'}, body:JSON.stringify(body)});
  return r.json();
}

async function loadMeta(){
  const m = await (await fetch('/api/meta')).json();
  $('dbname').textContent = m.db || '(default)';
  $('schema').innerHTML = m.tables.map(t =>
    '<div class="tbl"><div class="name" onclick="this.parentNode.classList.toggle(\'open\')">'+esc(t.name)+
    '</div><div class="cols">'+t.columns.map(esc).join('<br>')+'</div></div>').join('') || '<div class="hint">empty database</div>';
  $('t-proband').innerHTML = (m.probands.length?m.probands:m.samples).map(s=>'<option>'+esc(s)+'</option>').join('');
  $('r-proband').innerHTML = (m.probands.length?m.probands:m.samples).map(s=>'<option>'+esc(s)+'</option>').join('');
}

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
  const p = new URLSearchParams(q);
  showResult($('t-out'), await (await fetch('/api/trio?'+p)).json());
}
async function runRank(){
  const body = {proband:$('r-proband').value, mode:$('r-mode').value, limit:Number($('r-limit').value) || 50,
    hpo:$('r-hpo').value.split(/[\s,]+/).filter(Boolean)};
  if($('r-phase').value) body.phase = $('r-phase').value;
  $('r-out').innerHTML = '<div class="meta">ranking…</div>';
  const d = await postJson('/api/rank', body);
  if(d.error){ $('r-out').innerHTML = '<div class="err">'+esc(d.error)+'</div>'; return; }
  let h = '<div class="note">'+esc(d.banner)+'</div>';
  if(d.notes && d.notes.length) h += '<div class="meta">'+d.notes.map(esc).join('<br>')+'</div>';
  if(d.phase) h += '<div class="meta">phase: '+esc(d.phase.mode)+' (hint '+esc(d.phase.hint)+'; proband phased hets: '+d.phase.proband_phased_hets.read_backed+' read-backed, '+d.phase.proband_phased_hets.statistical+' statistical)</div>';
  const rows = d.candidates.map(c => [c.rank, c.tier, c.score, c.gene, c.model,
    c.variants.map(v => v.chrom+':'+v.pos+':'+v.ref+':'+v.alt+(v.side?' ('+v.side+')':'')).join(', '),
    (c.best_disease||{}).id || '', phaseCell(c.phase), phaseFlags(c.phase)]);
  h += renderTable(['rank','tier','score','gene','model','variants','best disease','phase','flags'], rows);
  h += '<div class="meta">'+d.attribution.map(esc).join('<br>')+'</div>';
  $('r-out').innerHTML = h;
}
async function runCombine(){
  const d = await postJson('/api/combine', {first:$('c-a').value, second:$('c-b').value, min_callsets:Number($('c-min').value)});
  if(d.error){ $('c-out').innerHTML = '<div class="err">'+esc(d.error)+'</div>'; return; }
  const cols = ['pos','set=', ...d.samples];
  const rows = d.records.map(r => [r.chrom+':'+r.pos, r.set, ...d.samples.map(s=>r.cells[s]||'./.')]);
  $('c-out').innerHTML = renderTable(cols, rows);
}

document.querySelectorAll('nav button').forEach(b => b.onclick = () => {
  document.querySelectorAll('nav button').forEach(x=>x.classList.remove('active'));
  document.querySelectorAll('.panel').forEach(x=>x.classList.remove('active'));
  b.classList.add('active'); $('panel-'+b.dataset.tab).classList.add('active');
});
$('a-key').value = localStorage.getItem('vcfclick_key') || '';
if(localStorage.getItem('vcfclick_provider')) $('a-provider').value = localStorage.getItem('vcfclick_provider');
loadMeta();
loadPresets();
</script>
</body>
</html>
"""

INDEX_HTML = _PAGE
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
    INDEX_HTML = INDEX_HTML.replace(_token, _value)
