"""Self-contained HTML/CSS/JS launcher page and workbench session bar."""

from __future__ import annotations

import html
import json

from playground.config import PlaygroundConfig
from playground.seed_data import DEMOS


def render_landing_html(config: PlaygroundConfig, *, annotations_mode: str) -> str:
    demos_json = json.dumps(
        [
            {
                "id": d.id,
                "title": d.title,
                "subtitle": d.subtitle,
                "badge": d.badge,
                "description": d.description,
                "highlights": list(d.highlights),
                "proband": d.proband,
                "hpo": list(d.hpo),
                "clinical_note": d.clinical_note,
            }
            for d in DEMOS.values()
        ]
    )
    cfg_json = json.dumps(
        {
            "max_upload_mb": config.max_upload_mb,
            "ttl_minutes": config.session_ttl_minutes,
            "max_sessions": config.max_sessions,
            "annotations_mode": annotations_mode,
        }
    )

    return _LANDING_TEMPLATE.replace("__DEMOS_JSON__", demos_json).replace(
        "__CONFIG_JSON__", cfg_json
    )


def inject_session_workbench_html(
    base_html: str,
    *,
    session_id: str,
    csrf_token: str,
    label: str,
    expires_at: int,
    variant_count: int,
    sample_count: int,
) -> str:
    """Scope `/api/` paths to `/s/{session_id}/api/` and add the playground bar."""
    prefix = f"/s/{session_id}/api/"
    scoped = (
        base_html.replace("'/api/", f"'{prefix}")
        .replace('"/api/', f'"{prefix}')
    )

    safe_label = html.escape(label)
    bar_html = f"""
<style>
  .pg-bar {{
    display:flex; align-items:center; justify-content:space-between; gap:10px; flex-wrap:wrap;
    padding:6px 16px; background:#0b1220; color:#cbd5e1; border-bottom:1px solid #1e293b;
    font:12px/1.4 -apple-system,BlinkMacSystemFont,"Segoe UI",Inter,sans-serif;
  }}
  .pg-bar .pg-left {{ display:flex; align-items:center; gap:8px; flex-wrap:wrap; }}
  .pg-bar .pg-right {{ display:flex; align-items:center; gap:8px; flex-wrap:wrap; }}
  .pg-pill {{
    font:11px ui-monospace,Menlo,monospace; padding:2px 7px; border-radius:999px;
    background:#1e293b; border:1px solid #334155; color:#93c5fd;
  }}
  .pg-warn {{
    font:11px ui-monospace,Menlo,monospace; padding:2px 7px; border-radius:999px;
    background:#451a03; border:1px solid #92400e; color:#fcd34d;
  }}
  .pg-link {{
    color:#e2e8f0; text-decoration:none; background:#1e293b; border:1px solid #334155;
    padding:3px 9px; border-radius:5px; font-size:11.5px; cursor:pointer;
  }}
  .pg-link:hover {{ background:#334155; color:#fff; }}
  .pg-del {{
    color:#fecaca; background:#450a0a; border:1px solid #991b1b;
    padding:3px 9px; border-radius:5px; font-size:11.5px; cursor:pointer;
  }}
  .pg-del:hover {{ background:#7f1d1d; color:#fff; }}
</style>
<div class="pg-bar" id="pg-session-bar">
  <div class="pg-left">
    <span class="pg-warn">RESEARCH PREVIEW · EPHEMERAL SANDBOX</span>
    <strong style="color:#f8fafc">{safe_label}</strong>
    <span class="pg-pill">{variant_count} variants · {sample_count} samples</span>
    <span class="pg-pill" id="pg-ttl">expires soon</span>
  </div>
  <div class="pg-right">
    <a class="pg-link" href="/">← New session</a>
    <button type="button" class="pg-del" id="pg-del-btn">Delete session now</button>
  </div>
</div>
<script>
(function(){{
  const exp = {int(expires_at)};
  const sid = {json.dumps(session_id)};
  const tok = {json.dumps(csrf_token)};
  function tick(){{
    const rem = Math.max(0, exp - Math.floor(Date.now()/1000));
    const m = Math.floor(rem / 60), s = rem % 60;
    const el = document.getElementById('pg-ttl');
    if(el) el.textContent = rem > 0 ? ('auto-deletes in ' + m + 'm ' + String(s).padStart(2,'0') + 's') : 'session expired';
  }}
  tick();
  setInterval(tick, 1000);
  const btn = document.getElementById('pg-del-btn');
  if(btn) btn.onclick = async function(){{
    btn.disabled = true; btn.textContent = 'Deleting...';
    try {{
      await fetch('/api/playground/sessions/' + encodeURIComponent(sid), {{
        method: 'DELETE',
        headers: {{'X-VCFClick-CSRF': tok}}
      }});
    }} finally {{
      window.location.href = '/?deleted=1';
    }}
  }};
}})();
</script>
"""
    return scoped.replace("<body>", f"<body>{bar_html}", 1)


_LANDING_TEMPLATE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>vcfclick Playground — Run vcfclick v0.18.0 Online</title>
<style>
  :root {
    --bg:#fafaf9; --card:#ffffff; --fg:#1c1917; --muted:#57534e; --line:#e7e5e4;
    --pri:#1d4ed8; --pri-dark:#1e40af; --accent:#eff6ff; --warn-bg:#fffbeb;
    --warn-line:#fde68a; --warn-fg:#92400e; --ok-bg:#f0fdf4; --ok-fg:#166534;
    --err-bg:#fef2f2; --err-fg:#991b1b;
  }
  * { box-sizing:border-box; }
  body {
    margin:0; background:var(--bg); color:var(--fg);
    font:15px/1.6 -apple-system,BlinkMacSystemFont,"Segoe UI",Inter,sans-serif;
  }
  a { color:var(--pri); text-decoration:none; }
  a:hover { text-decoration:underline; }
  code, pre, .mono { font-family:ui-monospace,SFMono-Regular,Menlo,Monaco,Consolas,monospace; }
  header.top {
    background:#0f172a; color:#f8fafc; padding:14px 20px; border-bottom:1px solid #1e293b;
  }
  header.top .inner {
    max-width:1040px; margin:0 auto; display:flex; align-items:center; justify-content:space-between; gap:12px; flex-wrap:wrap;
  }
  header.top .brand { display:flex; align-items:center; gap:10px; font-weight:700; font-size:17px; color:#fff; }
  header.top .dot { width:10px; height:10px; border-radius:50%; background:#38bdf8; display:inline-block; }
  header.top .ver { font-size:11.5px; padding:2px 8px; border-radius:999px; background:#1e293b; color:#93c5fd; border:1px solid #334155; }
  header.top nav { display:flex; gap:14px; font-size:13px; }
  header.top nav a { color:#cbd5e1; }
  header.top nav a:hover { color:#fff; text-decoration:none; }

  .wrap { max-width:1040px; margin:0 auto; padding:28px 20px 60px; }
  .hero h1 { font-size:32px; line-height:1.2; margin:0 0 10px; letter-spacing:-.02em; }
  .hero p.lead { font-size:17px; color:var(--muted); margin:0 0 18px; max-width:780px; }
  .chips { display:flex; flex-wrap:wrap; gap:8px; margin-bottom:20px; }
  .chip { font-size:12px; padding:3px 10px; border-radius:999px; background:#f5f5f4; border:1px solid var(--line); color:#44403c; }

  .banner {
    background:var(--warn-bg); border:1px solid var(--warn-line); color:var(--warn-fg);
    border-radius:10px; padding:12px 16px; font-size:13.5px; margin-bottom:28px;
  }
  .notice-ok {
    background:var(--ok-bg); border:1px solid #bbf7d0; color:var(--ok-fg);
    border-radius:10px; padding:10px 14px; font-size:13.5px; margin-bottom:20px;
  }
  .notice-err {
    background:var(--err-bg); border:1px solid #fecaca; color:var(--err-fg);
    border-radius:10px; padding:10px 14px; font-size:13.5px; margin-top:12px;
  }

  h2 { font-size:20px; margin:28px 0 8px; letter-spacing:-.01em; }
  p.sub { color:var(--muted); font-size:14px; margin:0 0 16px; }

  .grid3 { display:grid; grid-template-columns:repeat(auto-fit, minmax(290px, 1fr)); gap:16px; }
  .card {
    background:var(--card); border:1px solid var(--line); border-radius:12px; padding:18px;
    display:flex; flex-direction:column; justify-content:space-between;
  }
  .card-head { display:flex; align-items:flex-start; justify-content:space-between; gap:8px; margin-bottom:6px; }
  .card h3 { margin:0; font-size:16px; }
  .badge {
    font-size:11px; padding:2px 8px; border-radius:999px; background:var(--accent);
    color:var(--pri); border:1px solid #bfdbfe; white-space:nowrap; font-weight:600;
  }
  .card .subtitle { font-size:12px; color:var(--muted); margin:0 0 10px; }
  .card .desc { font-size:13.5px; color:#44403c; margin:0 0 12px; }
  .tags { display:flex; flex-wrap:wrap; gap:5px; margin-bottom:14px; }
  .tag { font-size:11px; padding:2px 7px; border-radius:6px; background:#f5f5f4; color:#44403c; border:1px solid var(--line); }

  button.btn {
    background:var(--pri); color:#fff; border:0; border-radius:8px; padding:9px 15px;
    font-size:13.5px; font-weight:600; cursor:pointer; width:100%;
  }
  button.btn:hover { background:var(--pri-dark); }
  button.btn:disabled { opacity:.55; cursor:not-allowed; }
  button.btn-sec {
    background:#fff; color:var(--fg); border:1px solid var(--line); border-radius:8px;
    padding:7px 12px; font-size:13px; font-weight:500; cursor:pointer;
  }
  button.btn-sec:hover { background:#f5f5f4; }

  .upload-box {
    background:var(--card); border:1px solid var(--line); border-radius:12px; padding:22px; margin-top:12px;
  }
  .dropzone {
    border:2px dashed #d6d3d1; border-radius:10px; padding:22px; text-align:center;
    background:#fafaf9; cursor:pointer; transition:border-color .15s, background .15s;
  }
  .dropzone.drag { border-color:var(--pri); background:var(--accent); }
  .form-grid { display:grid; grid-template-columns:repeat(auto-fit, minmax(220px, 1fr)); gap:12px; margin-top:14px; }
  label.fld { display:block; font-size:12px; font-weight:600; color:#44403c; margin-bottom:4px; }
  input[type=text], textarea, input[type=file] {
    width:100%; border:1px solid #d6d3d1; border-radius:7px; padding:8px 10px;
    font:13px ui-monospace,Menlo,monospace; background:#fff; color:var(--fg);
  }
  textarea { resize:vertical; min-height:76px; font-family:inherit; font-size:13.5px; }
  .checks { display:flex; flex-wrap:wrap; gap:16px; margin:14px 0; font-size:13px; color:#44403c; }
  .checks label { display:inline-flex; align-items:center; gap:6px; cursor:pointer; }

  .hpo-box {
    background:var(--card); border:1px solid var(--line); border-radius:12px; padding:18px; margin-top:12px;
  }
  .hpo-out { margin-top:12px; font-size:13px; }
  .hpo-pill {
    display:inline-block; margin:3px 6px 3px 0; padding:3px 8px; border-radius:6px;
    font-size:12px; font-family:ui-monospace,Menlo,monospace;
  }
  .hpo-obs { background:#dcfce7; color:#166534; border:1px solid #86efac; }
  .hpo-exc { background:#fee2e2; color:#991b1b; border:1px solid #fca5a5; text-decoration:line-through; }

  footer {
    margin-top:44px; padding-top:18px; border-top:1px solid var(--line);
    font-size:13px; color:var(--muted); display:flex; justify-content:space-between; flex-wrap:wrap; gap:12px;
  }
</style>
</head>
<body>
<header class="top">
  <div class="inner">
    <div class="brand">
      <span class="dot"></span>
      <span>vcfclick playground</span>
      <span class="ver mono">v0.18.0</span>
    </div>
    <nav>
      <a href="https://bioinformat.org/projects/vcfclick" target="_blank" rel="noopener">Docs</a>
      <a href="https://bioinformat.org/projects/vcfclick/workbench" target="_blank" rel="noopener">Workbench Guide</a>
      <a href="https://github.com/nuin/vcfclick" target="_blank" rel="noopener">GitHub</a>
      <a href="https://pypi.org/project/vcfclick/" target="_blank" rel="noopener">PyPI</a>
    </nav>
  </div>
</header>

<div class="wrap">
  <div id="deleted-banner" class="notice-ok" style="display:none">
    Your ephemeral session and all uploaded/generated data have been permanently deleted.
  </div>

  <section class="hero">
    <h1>Run vcfclick in your browser</h1>
    <p class="lead">
      Launch an isolated, real <strong>vcfclick v0.18.0</strong> sandbox backed by embedded DuckDB:
      explore preloaded rare-disease cases or upload a research VCF to run pedigree segregation,
      phenotype-aware ranking, ACMG/AMP + 43 ClinGen VCEP CSpecs, CNV/SV, STR, ROH/UPD, mtDNA,
      CPIC PGx, and SQL queries — with zero local install.
    </p>
    <div class="chips" id="limit-chips"></div>
  </section>

  <div class="banner">
    <strong>Research preview — not for clinical use.</strong>
    Do <strong>not</strong> upload protected health information (PHI) or identifiable patient VCFs.
    Use synthetic, public, or de-identified research files only. Every session runs in an isolated
    ephemeral database that is automatically wiped after <span id="ttl-text">120</span> minutes (or immediately via
    <em>Delete session now</em>). For clinical or private data, run locally:
    <code>pipx install "vcfclick[web]" &amp;&amp; vcfclick web &lt;db&gt; --curate</code>.
  </div>

  <section>
    <h2>1. Launch a preloaded demo workbench</h2>
    <p class="sub">
      Each launch clones a private ephemeral sandbox copy in milliseconds, so you can tag variants,
      edit ACMG criteria, reanalyze cases, and export HTML/JSON/Markdown reports freely.
    </p>
    <div class="grid3" id="demo-grid"></div>
    <div id="demo-err" class="notice-err" style="display:none"></div>
  </section>

  <section>
    <h2>2. Upload &amp; analyze your own research VCF</h2>
    <p class="sub">
      Upload a <code>.vcf</code>, <code>.vcf.gz</code>, or <code>.vcf.bgz</code> (plus an optional
      <code>.ped</code> pedigree). We run real <code>vcfclick db ingest</code> + optional
      <code>db ped</code> + <code>db case create --extended-screens</code> and open the workbench.
    </p>
    <form class="upload-box" id="upload-form">
      <div class="dropzone" id="dropzone">
        <div style="font-weight:600; margin-bottom:4px" id="drop-label">
          Drop a research .vcf / .vcf.gz here, or click to choose a file
        </div>
        <div style="font-size:12px; color:var(--muted)" id="drop-hint">
          Max <span id="max-mb">25</span> MB · synthetic / public / de-identified data only
        </div>
        <input type="file" id="vcf-input" name="vcf" accept=".vcf,.gz,.bgz" style="display:none" required />
      </div>

      <div class="form-grid">
        <div>
          <label class="fld" for="ped-input">Optional PED / FAM file</label>
          <input type="file" id="ped-input" name="ped" accept=".ped,.fam,.tsv,.txt" />
        </div>
        <div>
          <label class="fld" for="proband-input">Proband sample ID (optional)</label>
          <input type="text" id="proband-input" name="proband" placeholder="auto-detect from PED or first sample" />
        </div>
        <div>
          <label class="fld" for="hpo-input">HPO terms (comma-separated, optional)</label>
          <input type="text" id="hpo-input" name="hpo" placeholder="HP:0001250, HP:0001263" />
        </div>
      </div>

      <div style="margin-top:12px">
        <label class="fld" for="note-input">Optional synthetic phenotype note (auto-extracted offline via NegEx)</label>
        <textarea id="note-input" name="clinical_note" placeholder="e.g. Pediatric patient with febrile seizures and global developmental delay; no hearing loss."></textarea>
      </div>

      <div class="checks">
        <label><input type="checkbox" name="keep_reference" checked /> Store 0/0 reference calls (<code>--keep-reference</code>)</label>
        <label><input type="checkbox" name="split_multiallelic" /> Split multi-allelic sites (<code>--split-multiallelic</code>)</label>
        <label><input type="checkbox" name="run_case" checked /> Create tertiary case (<code>db case create</code>)</label>
        <label><input type="checkbox" name="extended_screens" checked /> Run extended screens (SV, STR, ROH/UPD, mtDNA, PGx)</label>
        <label><input type="checkbox" name="secondary_findings" checked /> Include ACMG SF v3.2</label>
      </div>

      <button type="submit" class="btn" id="upload-btn">Ingest &amp; Open Workbench →</button>
      <div id="upload-err" class="notice-err" style="display:none"></div>
    </form>
  </section>

  <section>
    <h2>3. Try offline clinical notes → HPO extraction</h2>
    <p class="sub">
      Deterministic NegEx-style negation-aware extractor (<code>vcfclick annotations extract-hpo</code>) — separates observed from explicitly negated phenotypes with no LLM call.
    </p>
    <div class="hpo-box">
      <textarea id="hpo-test-text">3-year-old proband presenting with recurrent febrile seizures, epilepsy, and global developmental delay (GDD). No history of sensorineural hearing loss; hypertrophic cardiomyopathy ruled out.</textarea>
      <div style="display:flex; gap:10px; margin-top:10px; align-items:center; flex-wrap:wrap">
        <button type="button" class="btn-sec" id="hpo-test-btn">Extract HPO Terms</button>
        <span style="font-size:12px; color:var(--muted)">Runs locally against the playground's DuckDB HPO tables</span>
      </div>
      <div class="hpo-out" id="hpo-test-out"></div>
    </div>
  </section>

  <footer>
    <div>
      <strong>Self-host for private lab cohorts:</strong>
      <code>docker compose -f playground/docker-compose.yml up --build</code>
    </div>
    <div>Apache-2.0 · vcfclick v0.18.0</div>
  </footer>
</div>

<script>
const DEMOS = __DEMOS_JSON__;
const CFG = __CONFIG_JSON__;

function esc(s) {
  return String(s ?? '').replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
}

if (new URLSearchParams(window.location.search).get('deleted') === '1') {
  document.getElementById('deleted-banner').style.display = 'block';
}
document.getElementById('ttl-text').textContent = CFG.ttl_minutes;
document.getElementById('max-mb').textContent = CFG.max_upload_mb;

document.getElementById('limit-chips').innerHTML = [
  'Engine: embedded DuckDB',
  'References: ' + (CFG.annotations_mode === 'mounted' ? 'full mounted bundle' : 'curated demo seed'),
  'Upload limit: ' + CFG.max_upload_mb + ' MB',
  'Auto-wipe TTL: ' + CFG.ttl_minutes + ' min',
  'BAM/CRAM pileup: local CLI only'
].map(t => '<span class="chip mono">' + esc(t) + '</span>').join('');

const grid = document.getElementById('demo-grid');
grid.innerHTML = DEMOS.map(d => `
  <article class="card">
    <div>
      <div class="card-head">
        <h3>${esc(d.title)}</h3>
        <span class="badge">${esc(d.badge)}</span>
      </div>
      <p class="subtitle mono">${esc(d.subtitle)}</p>
      <p class="desc">${esc(d.description)}</p>
      <div class="tags">${d.highlights.map(h => '<span class="tag">' + esc(h) + '</span>').join('')}</div>
    </div>
    <button type="button" class="btn" data-demo="${esc(d.id)}">Launch Workbench →</button>
  </article>
`).join('');

grid.querySelectorAll('button[data-demo]').forEach(btn => {
  btn.onclick = async () => {
    const id = btn.dataset.demo;
    const errEl = document.getElementById('demo-err');
    errEl.style.display = 'none';
    btn.disabled = true;
    const orig = btn.textContent;
    btn.textContent = 'Creating sandbox...';
    try {
      const r = await fetch('/api/playground/demo/' + encodeURIComponent(id), { method: 'POST' });
      const data = await r.json().catch(() => ({}));
      if (!r.ok) throw new Error(data.error || ('Launch failed (' + r.status + ')'));
      window.location.href = data.url;
    } catch (e) {
      errEl.textContent = e.message;
      errEl.style.display = 'block';
      btn.disabled = false;
      btn.textContent = orig;
    }
  };
});

// Drag & drop upload
const dz = document.getElementById('dropzone');
const vcfInput = document.getElementById('vcf-input');
const dropLabel = document.getElementById('drop-label');
dz.onclick = () => vcfInput.click();
dz.ondragover = e => { e.preventDefault(); dz.classList.add('drag'); };
dz.ondragleave = () => dz.classList.remove('drag');
dz.ondrop = e => {
  e.preventDefault(); dz.classList.remove('drag');
  if (e.dataTransfer.files && e.dataTransfer.files[0]) {
    vcfInput.files = e.dataTransfer.files;
    dropLabel.textContent = 'Selected: ' + e.dataTransfer.files[0].name;
  }
};
vcfInput.onchange = () => {
  if (vcfInput.files && vcfInput.files[0]) {
    dropLabel.textContent = 'Selected: ' + vcfInput.files[0].name;
  }
};

document.getElementById('upload-form').onsubmit = async (e) => {
  e.preventDefault();
  const errEl = document.getElementById('upload-err');
  errEl.style.display = 'none';
  if (!vcfInput.files || !vcfInput.files[0]) {
    errEl.textContent = 'Please select a .vcf, .vcf.gz, or .vcf.bgz file.';
    errEl.style.display = 'block';
    return;
  }
  const btn = document.getElementById('upload-btn');
  btn.disabled = true;
  btn.textContent = 'Ingesting VCF & running vcfclick...';
  try {
    const fd = new FormData(e.target);
    const r = await fetch('/api/playground/upload', { method: 'POST', body: fd });
    const data = await r.json().catch(() => ({}));
    if (!r.ok) throw new Error(data.error || ('Upload failed (' + r.status + ')'));
    window.location.href = data.url;
  } catch (err) {
    errEl.textContent = err.message;
    errEl.style.display = 'block';
    btn.disabled = false;
    btn.textContent = 'Ingest & Open Workbench →';
  }
};

document.getElementById('hpo-test-btn').onclick = async () => {
  const out = document.getElementById('hpo-test-out');
  const text = document.getElementById('hpo-test-text').value;
  out.textContent = 'Extracting...';
  try {
    const r = await fetch('/api/playground/extract-hpo', {
      method: 'POST',
      headers: {'Content-Type': 'application/json'},
      body: JSON.stringify({text})
    });
    const d = await r.json();
    if (!r.ok) throw new Error(d.error || 'Extraction failed');
    const obs = (d.observed || []).map(x => `<span class="hpo-pill hpo-obs">+ ${esc(x.id)} ${esc(x.name || '')}</span>`).join('');
    const exc = (d.excluded || []).map(x => `<span class="hpo-pill hpo-exc">− ${esc(x.id)} ${esc(x.name || '')}</span>`).join('');
    out.innerHTML =
      '<div><strong>Observed (--hpo):</strong> ' + (obs || '<em>none</em>') + '</div>' +
      '<div style="margin-top:6px"><strong>Excluded (--hpo-exclude):</strong> ' + (exc || '<em>none</em>') + '</div>';
  } catch (err) {
    out.innerHTML = '<div class="notice-err">' + esc(err.message) + '</div>';
  }
};
</script>
</body>
</html>
"""
