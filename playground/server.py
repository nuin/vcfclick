"""FastAPI gateway for the hosted multi-session vcfclick playground.

Exposes:
  GET  /                                      Launcher UI (demos + upload + notes->HPO)
  GET  /health                                Container health check
  GET  /api/playground/config                 Limits & demo catalog
  POST /api/playground/demo/{demo_id}         Instant ephemeral demo sandbox
  POST /api/playground/upload                 Upload research VCF (+ optional PED)
  POST /api/playground/extract-hpo            Stateless offline NegEx notes -> HPO
  DELETE /api/playground/sessions/{sid}       Immediate session wipe (CSRF protected)
  GET  /s/{sid}/                              Full v0.18.0 vcfclick web workbench
  ALL  /s/{sid}/api/{path:path}               Session-isolated proxy to vcfclick_web.app
"""

from __future__ import annotations

import asyncio
import contextlib
import hmac
import logging
from urllib.parse import urlparse

import httpx
from fastapi import FastAPI, File, Form, Request, UploadFile
from fastapi.responses import HTMLResponse, JSONResponse, RedirectResponse, Response
from pydantic import BaseModel, Field

from playground.config import PlaygroundConfig
from playground.landing import inject_session_workbench_html, render_landing_html
from playground.seed_data import DEMOS
from playground.sessions import SessionError, SessionManager, SessionRecord

log = logging.getLogger("vcfclick.playground")

CSRF_HEADER = "x-vcfclick-csrf"
_MUTATING_METHODS = frozenset({"POST", "PUT", "PATCH", "DELETE"})
# Routes inside vcfclick_web that mutate case state and require CSRF.
_CASE_WRITE_SUFFIXES = ("/create", "/tag", "/finalize")


class HpoTextBody(BaseModel):
    text: str = Field(..., max_length=50_000)


def _client_ip(request: Request) -> str:
    forwarded = request.headers.get("x-forwarded-for", "").strip()
    if forwarded:
        return forwarded.split(",")[0].strip()
    return request.client.host if request.client else "unknown"


def _check_origin(request: Request, allowed_origins: tuple[str, ...]) -> str | None:
    """Verify Origin/Referer matches Host or PLAYGROUND_ALLOWED_ORIGINS."""
    host_hdr = request.headers.get("host", "")
    req_host = (urlparse(f"http://{host_hdr}").hostname or "").lower()
    allowed_hosts = {
        (urlparse(o).hostname or "").lower()
        for o in allowed_origins
        if o
    }
    for header in ("origin", "referer"):
        val = request.headers.get(header)
        if not val:
            continue
        parsed = urlparse(val)
        hdr_host = (parsed.hostname or "").lower()
        if parsed.scheme not in ("http", "https") or not hdr_host:
            return f"invalid {header} header"
        if allowed_hosts:
            if hdr_host not in allowed_hosts and hdr_host != req_host:
                return f"refused: {header} host {hdr_host!r} is not allowed"
        elif req_host and hdr_host != req_host:
            return f"refused: cross-origin {header} ({hdr_host!r} != {req_host!r})"
    return None


def _requires_session_csrf(method: str, api_subpath: str) -> bool:
    if method not in _MUTATING_METHODS:
        return False
    norm = "/" + api_subpath.lstrip("/")
    if norm.startswith("/cases/") and (
        norm.endswith(_CASE_WRITE_SUFFIXES) or norm.endswith("/reanalyze")
    ):
        return True
    return False


def create_app(config: PlaygroundConfig | None = None) -> FastAPI:
    """Build the FastAPI playground app (accepts custom config for tests)."""
    cfg = config or PlaygroundConfig.from_env()
    manager = SessionManager(cfg)
    exec_lock = asyncio.Lock()

    @contextlib.asynccontextmanager
    async def lifespan(_app: FastAPI):
        manager.bootstrap()

        async def _reaper():
            while True:
                await asyncio.sleep(60)
                try:
                    n = manager.reap_expired()
                    if n:
                        log.info("Reaped %d expired playground session(s)", n)
                except Exception:
                    log.exception("Session reaper error")

        reaper_task = asyncio.create_task(_reaper())
        try:
            yield
        finally:
            reaper_task.cancel()
            with contextlib.suppress(asyncio.CancelledError):
                await reaper_task

    app = FastAPI(
        title="vcfclick Playground",
        docs_url=None,
        redoc_url=None,
        lifespan=lifespan,
    )
    app.state.config = cfg
    app.state.manager = manager

    @app.middleware("http")
    async def _security_headers(request: Request, call_next):
        resp = await call_next(request)
        resp.headers.setdefault("X-Content-Type-Options", "nosniff")
        resp.headers.setdefault("X-Frame-Options", "DENY")
        resp.headers.setdefault("Referrer-Policy", "no-referrer")
        resp.headers.setdefault("Permissions-Policy", "camera=(), microphone=(), geolocation=()")
        return resp

    @app.exception_handler(SessionError)
    async def _session_error_handler(_request: Request, exc: SessionError):
        return JSONResponse({"error": exc.message}, status_code=exc.status_code)

    # ───────────────────────── launcher & public API ─────────────────────────

    @app.get("/", response_class=HTMLResponse)
    async def landing() -> str:
        return render_landing_html(cfg, annotations_mode=manager.annotations_mode)

    @app.get("/health")
    async def health() -> dict:
        from playground import __version__

        return {
            "status": "ok",
            "version": __version__,
            "demos_ready": manager.templates_ready,
            "annotations_mode": manager.annotations_mode,
            "active_sessions": manager.active_count(),
            "max_sessions": cfg.max_sessions,
        }

    @app.get("/api/playground/config")
    async def playground_config() -> dict:
        return {
            "max_upload_mb": cfg.max_upload_mb,
            "session_ttl_minutes": cfg.session_ttl_minutes,
            "max_sessions": cfg.max_sessions,
            "active_sessions": manager.active_count(),
            "annotations_mode": manager.annotations_mode,
            "demos": [
                {
                    "id": d.id,
                    "title": d.title,
                    "subtitle": d.subtitle,
                    "badge": d.badge,
                    "highlights": list(d.highlights),
                }
                for d in DEMOS.values()
            ],
        }

    @app.post("/api/playground/demo/{demo_id}")
    async def launch_demo(demo_id: str, request: Request) -> JSONResponse:
        origin_err = _check_origin(request, cfg.allowed_origins)
        if origin_err:
            return JSONResponse({"error": origin_err}, status_code=403)
        async with exec_lock:
            rec = await asyncio.to_thread(
                manager.create_demo_session, demo_id, client_ip=_client_ip(request)
            )
        return JSONResponse(rec.to_public_dict(), status_code=201)

    @app.post("/api/playground/upload")
    async def upload_vcf(
        request: Request,
        vcf: UploadFile = File(...),
        ped: UploadFile | None = File(None),
        proband: str | None = Form(None),
        hpo: str | None = Form(None),
        clinical_note: str | None = Form(None),
        keep_reference: bool = Form(True),
        split_multiallelic: bool = Form(False),
        run_case: bool = Form(True),
        extended_screens: bool = Form(True),
        secondary_findings: bool = Form(True),
    ) -> JSONResponse:
        origin_err = _check_origin(request, cfg.allowed_origins)
        if origin_err:
            return JSONResponse({"error": origin_err}, status_code=403)

        # Enforce upload cap while reading chunks so an oversized file never eats RAM.
        chunks: list[bytes] = []
        total = 0
        limit = cfg.max_upload_bytes
        while True:
            chunk = await vcf.read(256 * 1024)
            if not chunk:
                break
            total += len(chunk)
            if total > limit:
                return JSONResponse(
                    {"error": f"VCF exceeds the {cfg.max_upload_mb} MB playground limit."},
                    status_code=413,
                )
            chunks.append(chunk)
        vcf_bytes = b"".join(chunks)

        ped_bytes: bytes | None = None
        if ped is not None and ped.filename:
            ped_bytes = await ped.read(1024 * 1024 + 1)
            if len(ped_bytes) > 1024 * 1024:
                return JSONResponse({"error": "PED file exceeds 1 MB limit."}, status_code=413)

        hpo_list = [t.strip() for t in (hpo or "").replace("\n", ",").split(",") if t.strip()]

        async with exec_lock:
            rec = await asyncio.to_thread(
                manager.create_upload_session,
                vcf_filename=vcf.filename or "upload.vcf",
                vcf_bytes=vcf_bytes,
                ped_bytes=ped_bytes,
                proband=proband,
                hpo_terms=hpo_list,
                clinical_note=clinical_note,
                keep_reference=keep_reference,
                split_multiallelic=split_multiallelic,
                run_case=run_case,
                extended_screens=extended_screens,
                secondary_findings=secondary_findings,
                client_ip=_client_ip(request),
            )
        return JSONResponse(rec.to_public_dict(), status_code=201)

    @app.post("/api/playground/extract-hpo")
    async def extract_hpo_public(body: HpoTextBody) -> dict:
        async with exec_lock:
            def _run() -> dict:
                prev = manager._apply_env()
                try:
                    from annotations.hpo_extract import extract_hpo

                    return extract_hpo(body.text)
                finally:
                    manager._restore_env(prev)

            return await asyncio.to_thread(_run)

    @app.delete("/api/playground/sessions/{session_id}")
    async def delete_session(session_id: str, request: Request) -> JSONResponse:
        origin_err = _check_origin(request, cfg.allowed_origins)
        if origin_err:
            return JSONResponse({"error": origin_err}, status_code=403)
        rec = manager.get_session(session_id)
        token = request.headers.get(CSRF_HEADER, "")
        if not token or not hmac.compare_digest(token, rec.csrf_token):
            return JSONResponse({"error": "missing or invalid CSRF token"}, status_code=403)
        async with exec_lock:
            manager.delete_session(session_id)
        return JSONResponse({"deleted": True, "session_id": session_id})

    # ───────────────────────── session workbench & API proxy ─────────────────────────

    @app.get("/s/{session_id}")
    async def workbench_redirect(session_id: str):
        manager.get_session(session_id)
        return RedirectResponse(url=f"/s/{session_id}/", status_code=307)

    @app.get("/s/{session_id}/", response_class=HTMLResponse)
    async def workbench_page(session_id: str) -> HTMLResponse:
        from vcfclick_web.page import render_index_html

        rec: SessionRecord = manager.get_session(session_id)
        base_html = render_index_html(csrf_token=rec.csrf_token, curate=True)
        html_doc = inject_session_workbench_html(
            base_html,
            session_id=rec.session_id,
            csrf_token=rec.csrf_token,
            label=rec.label,
            expires_at=int(rec.expires_at),
            variant_count=rec.variant_count,
            sample_count=rec.sample_count,
        )
        return HTMLResponse(html_doc)

    @app.api_route(
        "/s/{session_id}/api/{api_path:path}",
        methods=["GET", "POST", "PUT", "PATCH", "DELETE"],
    )
    async def proxy_workbench_api(
        session_id: str, api_path: str, request: Request
    ) -> Response:
        rec = manager.get_session(session_id)
        norm_subpath = "/" + api_path.lstrip("/")

        # Hosted playground never exposes server-side BAM/CRAM paths.
        if norm_subpath == "/pileup" or norm_subpath.startswith("/pileup/"):
            return JSONResponse(
                {
                    "error": "BAM/CRAM pileup is disabled in the hosted playground. "
                    "Run `vcfclick web <db> --bam-dir ./bams` locally to inspect read alignments."
                },
                status_code=403,
            )

        if request.method in _MUTATING_METHODS:
            origin_err = _check_origin(request, cfg.allowed_origins)
            if origin_err:
                return JSONResponse({"error": origin_err}, status_code=403)

        # Require the per-session CSRF token for case-mutating routes.
        # Note: `/cases/{case}/reanalyze` can be read-only (`save=false`) or write (`save=true`),
        # so check body/header appropriately; requiring CSRF whenever `save` is true or on write endpoints.
        body_bytes = await request.body()
        if _requires_session_csrf(request.method, api_path):
            require_csrf = True
            if norm_subpath.endswith("/reanalyze"):
                try:
                    import json

                    parsed = json.loads(body_bytes or b"{}")
                    require_csrf = bool(parsed.get("save", False))
                except Exception:
                    require_csrf = True
            if require_csrf:
                tok = request.headers.get(CSRF_HEADER, "")
                if not tok or not hmac.compare_digest(tok, rec.csrf_token):
                    return JSONResponse(
                        {"error": "missing or invalid CSRF token"},
                        status_code=403,
                    )

        # Forward to the real vcfclick_web FastAPI app inside the session lock.
        from vcfclick_web.app import app as inner_app
        from vcfclick_web.curate import _CSRF_TOKEN as inner_csrf

        forward_headers: dict[str, str] = {}
        for k in ("content-type", "accept"):
            if k in request.headers:
                forward_headers[k] = request.headers[k]
        # Outer gateway already verified same-origin + per-session CSRF; pass internal
        # loopback host + internal CSRF token so vcfclick_web's localhost guard succeeds.
        forward_headers["host"] = "localhost"
        forward_headers["origin"] = "http://localhost"
        forward_headers["x-vcfclick-csrf"] = inner_csrf

        target_url = f"http://localhost/api{norm_subpath}"
        if request.url.query:
            target_url = f"{target_url}?{request.url.query}"

        async with exec_lock:
            prev = manager._apply_env(rec.db_name)
            try:
                transport = httpx.ASGITransport(app=inner_app)
                async with httpx.AsyncClient(transport=transport) as client:
                    inner_resp = await client.request(
                        method=request.method,
                        url=target_url,
                        headers=forward_headers,
                        content=body_bytes,
                    )
            finally:
                manager._restore_env(prev)

        out_headers: dict[str, str] = {}
        for k in ("content-disposition", "cache-control"):
            if k in inner_resp.headers:
                out_headers[k] = inner_resp.headers[k]
        return Response(
            content=inner_resp.content,
            status_code=inner_resp.status_code,
            media_type=inner_resp.headers.get("content-type"),
            headers=out_headers,
        )

    return app


app = create_app()
