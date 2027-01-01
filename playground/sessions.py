"""Ephemeral session manager for the hosted vcfclick playground.

Each visitor session receives:
  - an unguessable DB identifier (`s_<20hex>`), valid for storage `_DB_NAME_RE`
  - a per-session CSRF token (validated by the gateway before forwarding writes)
  - an isolated DuckDB cohort database under `$VCFCLICK_HOME/dbs/<session_id>/`
  - an isolated case directory under `$VCFCLICK_HOME/cases/<session_id>/`
  - automatic TTL expiry + immediate user-triggered deletion
"""

from __future__ import annotations

import logging
import os
import secrets
import shutil
import threading
import time
from collections import defaultdict, deque
from dataclasses import dataclass, field
from pathlib import Path

from click.testing import CliRunner

from playground.config import PlaygroundConfig
from playground.seed_data import DEMOS, DemoSpec, build_seed_annotations_db

log = logging.getLogger("vcfclick.playground.sessions")


@dataclass
class SessionRecord:
    session_id: str
    db_name: str
    csrf_token: str
    label: str
    source: str  # "demo:<id>" or "upload"
    created_at: float
    expires_at: float
    last_accessed: float
    proband: str | None = None
    case_name: str | None = None
    sample_count: int = 0
    variant_count: int = 0
    extracted_hpo: list[str] = field(default_factory=list)

    def to_public_dict(self) -> dict:
        now = time.time()
        return {
            "session_id": self.session_id,
            "label": self.label,
            "source": self.source,
            "url": f"/s/{self.session_id}/",
            "created_at": int(self.created_at),
            "expires_at": int(self.expires_at),
            "ttl_remaining_seconds": max(0, int(self.expires_at - now)),
            "proband": self.proband,
            "case_name": self.case_name,
            "sample_count": self.sample_count,
            "variant_count": self.variant_count,
            "extracted_hpo": list(self.extracted_hpo),
        }


class SessionError(Exception):
    """Domain error mapped to an HTTP status by the playground server."""

    def __init__(self, message: str, status_code: int = 400):
        super().__init__(message)
        self.message = message
        self.status_code = status_code


class SessionManager:
    """Manages prebuilt demo templates, uploaded VCF ingestion, and TTL cleanup."""

    def __init__(self, config: PlaygroundConfig):
        self.config = config
        self._lock = threading.RLock()
        self._sessions: dict[str, SessionRecord] = {}
        self._rate_hits: dict[str, deque[float]] = defaultdict(deque)
        self._templates_ready = False
        self._annotations_mode = "seed"

    # ───────────────────────── initialization ─────────────────────────

    def bootstrap(self) -> None:
        """Prepare directories, reference annotations DB, and demo templates."""
        with self._lock:
            self.config.data_dir.mkdir(parents=True, exist_ok=True)
            self.config.vcfclick_home.mkdir(parents=True, exist_ok=True)
            self.config.templates_dir.mkdir(parents=True, exist_ok=True)
            self.config.uploads_dir.mkdir(parents=True, exist_ok=True)

            if self.config.annotations_db and self.config.annotations_db.exists():
                self._annotations_mode = "mounted"
            else:
                if not self.config.seed_annotations_path.exists():
                    build_seed_annotations_db(self.config.seed_annotations_path)
                self._annotations_mode = "seed"

            self._prepare_demo_templates()
            self._templates_ready = True

    @property
    def templates_ready(self) -> bool:
        return self._templates_ready

    @property
    def annotations_mode(self) -> str:
        return self._annotations_mode

    def _base_env(self) -> dict[str, str]:
        return {
            "VCFCLICK_HOME": str(self.config.vcfclick_home),
            "VCFCLICK_BACKEND": "duckdb",
            "VCFCLICK_ANNOTATIONS_DB": str(self.config.effective_annotations_db),
            "VCFCLICK_WEB_CURATE": "1",
            "VCFCLICK_WEB_BAM_DIR": "",
        }

    def _apply_env(self, db_name: str | None = None) -> dict[str, str | None]:
        updates = self._base_env()
        if db_name is not None:
            updates["VCFCLICK_DB_NAME"] = db_name
        previous: dict[str, str | None] = {}
        for k, v in updates.items():
            previous[k] = os.environ.get(k)
            os.environ[k] = v
        return previous

    @staticmethod
    def _restore_env(previous: dict[str, str | None]) -> None:
        for k, v in previous.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v

    def _run_cli(self, args: list[str], *, env_overrides: dict[str, str] | None = None) -> str:
        from cli.main import cli

        env = self._base_env()
        if env_overrides:
            env.update(env_overrides)
        prev: dict[str, str | None] = {}
        for k, v in env.items():
            prev[k] = os.environ.get(k)
            os.environ[k] = v
        try:
            runner = CliRunner()
            result = runner.invoke(cli, args, catch_exceptions=False)
            if result.exit_code != 0:
                detail = (result.output or "").strip() or f"exit code {result.exit_code}"
                raise SessionError(f"vcfclick {' '.join(args[:3])} failed: {detail}", 400)
            return result.output
        finally:
            self._restore_env(prev)

    def _template_home(self, demo_id: str) -> Path:
        return self.config.templates_dir / demo_id

    def _prepare_demo_templates(self) -> None:
        from storage.db import close_session

        for demo_id, spec in DEMOS.items():
            t_home = self._template_home(demo_id)
            db_name = f"tpl_{demo_id.replace('-', '_')}"
            marker = t_home / ".ready"
            if marker.exists() and (t_home / "dbs" / db_name).exists():
                continue
            if t_home.exists():
                shutil.rmtree(t_home, ignore_errors=True)
            t_home.mkdir(parents=True, exist_ok=True)
            src_dir = t_home / "_inputs"
            src_dir.mkdir(parents=True, exist_ok=True)

            vcf_path = src_dir / f"{demo_id}.vcf"
            vcf_path.write_text(spec.vcf_text, encoding="utf-8")
            ped_path: Path | None = None
            if spec.ped_text:
                ped_path = src_dir / f"{demo_id}.ped"
                ped_path.write_text(spec.ped_text, encoding="utf-8")

            overrides = {"VCFCLICK_HOME": str(t_home)}
            prev_pre = self._apply_env(db_name)
            try:
                close_session(db_name)
            finally:
                self._restore_env(prev_pre)

            try:
                self._run_cli(["db", "create", db_name], env_overrides=overrides)
                ingest_args = [
                    "db",
                    "ingest",
                    db_name,
                    str(vcf_path),
                    "--cohort",
                    spec.cohort,
                    "--ingest-id",
                    "demo",
                    "--serial",
                ]
                if spec.keep_reference:
                    ingest_args.append("--keep-reference")
                self._run_cli(ingest_args, env_overrides=overrides)

                if ped_path is not None:
                    self._run_cli(["db", "ped", db_name, str(ped_path)], env_overrides=overrides)

                if spec.create_case and spec.proband and spec.case_name:
                    case_args = [
                        "db",
                        "case",
                        "create",
                        db_name,
                        spec.case_name,
                        "--proband",
                        spec.proband,
                    ]
                    for term in spec.hpo:
                        case_args.extend(["--hpo", term])
                    if spec.secondary_findings:
                        case_args.append("--secondary-findings")
                    if spec.extended_screens:
                        case_args.append("--extended-screens")
                    self._run_cli(case_args, env_overrides=overrides)
            finally:
                # Always release DuckDB handle before copying template files or on error.
                prev = self._apply_env(db_name)
                try:
                    os.environ["VCFCLICK_HOME"] = str(t_home)
                    close_session(db_name)
                finally:
                    self._restore_env(prev)

            shutil.rmtree(src_dir, ignore_errors=True)
            marker.write_text("ok", encoding="utf-8")

    # ───────────────────────── rate limiting & capacity ─────────────────────────

    def check_rate_limit(self, client_ip: str) -> None:
        now = time.time()
        cutoff = now - 60.0
        with self._lock:
            dq = self._rate_hits[client_ip]
            while dq and dq[0] < cutoff:
                dq.popleft()
            if len(dq) >= self.config.rate_limit_per_min:
                raise SessionError(
                    "Rate limit exceeded for creating sessions. Please wait a minute and try again.",
                    status_code=429,
                )
            dq.append(now)

    def _ensure_capacity(self) -> None:
        self.reap_expired()
        if len(self._sessions) >= self.config.max_sessions:
            raise SessionError(
                f"Playground is at capacity ({self.config.max_sessions} active sessions). "
                "Please retry shortly or delete an old session.",
                status_code=429,
            )

    def _new_session_id(self) -> str:
        return f"s_{secrets.token_hex(10)}"

    def _inspect_counts(self, db_name: str) -> tuple[int, int]:
        from storage import get_session, query_json

        prev = self._apply_env(db_name)
        try:
            sess = get_session(db_name)
            v_rows = query_json(sess, "SELECT count() FROM variants FORMAT JSONCompact").get("data", [])
            s_rows = query_json(sess, "SELECT count() FROM samples FORMAT JSONCompact").get("data", [])
            variants = int(v_rows[0][0]) if v_rows and v_rows[0] else 0
            samples = int(s_rows[0][0]) if s_rows and s_rows[0] else 0
            return samples, variants
        except Exception:
            return 0, 0
        finally:
            self._restore_env(prev)

    # ───────────────────────── session creation ─────────────────────────

    def create_demo_session(self, demo_id: str, *, client_ip: str = "local") -> SessionRecord:
        if demo_id not in DEMOS:
            raise SessionError(f"Unknown demo {demo_id!r}", status_code=404)
        self.check_rate_limit(client_ip)
        spec: DemoSpec = DEMOS[demo_id]

        with self._lock:
            self._ensure_capacity()
            session_id = self._new_session_id()
            db_name = session_id
            t_home = self._template_home(demo_id)
            tpl_db_name = f"tpl_{demo_id.replace('-', '_')}"

            dst_db = self.config.vcfclick_home / "dbs" / db_name
            dst_db.parent.mkdir(parents=True, exist_ok=True)
            shutil.copytree(t_home / "dbs" / tpl_db_name, dst_db)

            src_cases = t_home / "cases" / tpl_db_name
            if src_cases.exists():
                dst_cases = self.config.vcfclick_home / "cases" / db_name
                dst_cases.parent.mkdir(parents=True, exist_ok=True)
                shutil.copytree(src_cases, dst_cases)

            samples, variants = self._inspect_counts(db_name)
            now = time.time()
            rec = SessionRecord(
                session_id=session_id,
                db_name=db_name,
                csrf_token=secrets.token_urlsafe(32),
                label=spec.title,
                source=f"demo:{demo_id}",
                created_at=now,
                expires_at=now + self.config.session_ttl_seconds,
                last_accessed=now,
                proband=spec.proband,
                case_name=spec.case_name,
                sample_count=samples,
                variant_count=variants,
                extracted_hpo=list(spec.hpo),
            )
            self._sessions[session_id] = rec
            return rec

    def create_upload_session(
        self,
        *,
        vcf_filename: str,
        vcf_bytes: bytes,
        ped_bytes: bytes | None = None,
        proband: str | None = None,
        hpo_terms: list[str] | None = None,
        clinical_note: str | None = None,
        keep_reference: bool = True,
        split_multiallelic: bool = False,
        run_case: bool = True,
        extended_screens: bool = True,
        secondary_findings: bool = True,
        client_ip: str = "local",
    ) -> SessionRecord:
        self.check_rate_limit(client_ip)
        if not vcf_bytes:
            raise SessionError("Uploaded VCF file is empty.", status_code=400)
        if len(vcf_bytes) > self.config.max_upload_bytes:
            raise SessionError(
                f"VCF exceeds the {self.config.max_upload_mb} MB playground limit.",
                status_code=413,
            )

        lower = vcf_filename.lower()
        if not (lower.endswith(".vcf") or lower.endswith(".vcf.gz") or lower.endswith(".vcf.bgz")):
            raise SessionError(
                "Unsupported file type. Upload a .vcf, .vcf.gz, or .vcf.bgz file.",
                status_code=400,
            )

        # Basic magic-byte sanity check (gzip starts with 1f 8b; plain VCF starts with ##fileformat=VCF)
        if lower.endswith((".gz", ".bgz")):
            if not vcf_bytes.startswith(b"\x1f\x8b"):
                raise SessionError("File ends with .gz/.bgz but is not valid gzip/BGZF data.", 400)
        else:
            head = vcf_bytes[:2048]
            if b"##fileformat=VCF" not in head and b"#CHROM" not in head:
                raise SessionError("File does not appear to be a valid VCF header.", 400)

        with self._lock:
            self._ensure_capacity()
            session_id = self._new_session_id()
            db_name = session_id
            stage_dir = self.config.uploads_dir / session_id
            stage_dir.mkdir(parents=True, exist_ok=True)
            safe_ext = ".vcf.gz" if lower.endswith((".gz", ".bgz")) else ".vcf"
            vcf_path = stage_dir / f"input{safe_ext}"
            vcf_path.write_bytes(vcf_bytes)

            ped_path: Path | None = None
            if ped_bytes:
                if len(ped_bytes) > 1024 * 1024:
                    shutil.rmtree(stage_dir, ignore_errors=True)
                    raise SessionError("PED file exceeds 1 MB limit.", status_code=413)
                ped_path = stage_dir / "family.ped"
                ped_path.write_bytes(ped_bytes)

            # Optional offline HPO extraction from pasted synthetic/research note
            terms: list[str] = [t.strip() for t in (hpo_terms or []) if t.strip()]
            if clinical_note and clinical_note.strip():
                prev = self._apply_env()
                try:
                    from annotations.hpo_extract import extract_hpo

                    res = extract_hpo(clinical_note)
                    for hid in res.get("hpo_ids", []):
                        if hid and hid not in terms:
                            terms.append(hid)
                finally:
                    self._restore_env(prev)

            try:
                self._run_cli(["db", "create", db_name])
                ingest_args = [
                    "db",
                    "ingest",
                    db_name,
                    str(vcf_path),
                    "--cohort",
                    "uploaded",
                    "--ingest-id",
                    "upload",
                    "--serial",
                ]
                if keep_reference or ped_path is not None:
                    ingest_args.append("--keep-reference")
                if split_multiallelic:
                    ingest_args.append("--split-multiallelic")
                self._run_cli(ingest_args)

                if ped_path is not None:
                    self._run_cli(["db", "ped", db_name, str(ped_path)])

                samples, variants = self._inspect_counts(db_name)

                resolved_proband = (proband or "").strip() or None
                if resolved_proband is None and run_case:
                    resolved_proband = self._guess_proband(db_name)

                created_case: str | None = None
                if run_case and resolved_proband:
                    case_name = "uploaded_case"
                    case_args = [
                        "db",
                        "case",
                        "create",
                        db_name,
                        case_name,
                        "--proband",
                        resolved_proband,
                    ]
                    for term in terms:
                        case_args.extend(["--hpo", term])
                    if secondary_findings:
                        case_args.append("--secondary-findings")
                    if extended_screens:
                        case_args.append("--extended-screens")
                    try:
                        self._run_cli(case_args)
                        created_case = case_name
                    except SessionError as exc:
                        # Keep the ingested DB usable even if case creation had no proband match
                        log.warning("Case creation skipped for %s: %s", session_id, exc.message)

                now = time.time()
                clean_label = Path(vcf_filename).name[:64]
                rec = SessionRecord(
                    session_id=session_id,
                    db_name=db_name,
                    csrf_token=secrets.token_urlsafe(32),
                    label=clean_label,
                    source="upload",
                    created_at=now,
                    expires_at=now + self.config.session_ttl_seconds,
                    last_accessed=now,
                    proband=resolved_proband,
                    case_name=created_case,
                    sample_count=samples,
                    variant_count=variants,
                    extracted_hpo=terms,
                )
                self._sessions[session_id] = rec
                return rec
            except Exception:
                # Roll back partial DB/case files on ingest error
                self._cleanup_files(db_name)
                raise
            finally:
                shutil.rmtree(stage_dir, ignore_errors=True)

    def _guess_proband(self, db_name: str) -> str | None:
        from storage import get_session, query_json

        prev = self._apply_env(db_name)
        try:
            sess = get_session(db_name)
            # Prefer an affected sample from pedigree, else first sample in samples table.
            try:
                rows = query_json(
                    sess,
                    "SELECT sample_id FROM pedigree WHERE phenotype = 2 LIMIT 1 FORMAT JSONCompact",
                ).get("data", [])
                if rows and rows[0]:
                    return str(rows[0][0])
            except Exception:
                pass
            rows = query_json(
                sess,
                "SELECT sample_id FROM samples ORDER BY sample_id LIMIT 1 FORMAT JSONCompact",
            ).get("data", [])
            if rows and rows[0]:
                return str(rows[0][0])
            return None
        finally:
            self._restore_env(prev)

    # ───────────────────────── lookup & cleanup ─────────────────────────

    def get_session(self, session_id: str) -> SessionRecord:
        with self._lock:
            rec = self._sessions.get(session_id)
            if rec is None:
                raise SessionError("Session not found or already deleted.", status_code=404)
            now = time.time()
            if now >= rec.expires_at:
                self._delete_locked(session_id)
                raise SessionError(
                    "This ephemeral session has expired and its data was deleted.",
                    status_code=410,
                )
            rec.last_accessed = now
            return rec

    def delete_session(self, session_id: str) -> bool:
        with self._lock:
            return self._delete_locked(session_id)

    def _delete_locked(self, session_id: str) -> bool:
        rec = self._sessions.pop(session_id, None)
        if rec is None:
            return False
        self._cleanup_files(rec.db_name)
        return True

    def _cleanup_files(self, db_name: str) -> None:
        from storage.db import close_session

        prev = self._apply_env(db_name)
        try:
            close_session(db_name)
        except Exception:
            pass
        finally:
            self._restore_env(prev)

        for target in (
            self.config.vcfclick_home / "dbs" / db_name,
            self.config.vcfclick_home / "cases" / db_name,
            self.config.uploads_dir / db_name,
        ):
            if target.exists():
                shutil.rmtree(target, ignore_errors=True)

    def reap_expired(self) -> int:
        now = time.time()
        removed = 0
        with self._lock:
            expired = [sid for sid, rec in self._sessions.items() if now >= rec.expires_at]
            for sid in expired:
                if self._delete_locked(sid):
                    removed += 1
        return removed

    def active_count(self) -> int:
        with self._lock:
            return len(self._sessions)
