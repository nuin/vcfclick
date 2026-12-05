from __future__ import annotations

from textual import work
from textual.app import ComposeResult
from textual.containers import Vertical
from textual.widgets import Button, Checkbox, Input, Log, Static

from tui import services


class IngestPane(Vertical):
    """Load a VCF into a new or existing database via `vcfclick db ingest`."""

    def compose(self) -> ComposeResult:
        yield Static("Ingest", id="mode-title")
        yield Input(placeholder="VCF path (.vcf.gz)", id="ingest-vcf")
        yield Input(
            value=getattr(self.app, "active_db", None) or "",
            placeholder="database name",
            id="ingest-db",
        )
        yield Checkbox("Create new database", id="ingest-create")
        yield Input(value="default", placeholder="cohort", id="ingest-cohort")
        yield Checkbox("--serial (single process)", id="ingest-serial")
        yield Checkbox("--keep-reference (store 0/0 calls)", id="ingest-keep-ref")
        yield Button("Run Ingest", id="ingest-run")
        yield Static("", id="ingest-status")
        yield Log(id="ingest-log")

    def _flag(self, widget_id: str) -> bool:
        return self.query_one(widget_id, Checkbox).value

    def on_button_pressed(self, event: Button.Pressed) -> None:
        if event.button.id != "ingest-run":
            return
        event.stop()
        event.button.disabled = True
        self.query_one("#ingest-log", Log).clear()
        self.query_one("#ingest-status", Static).update("Running...")
        self._run(
            self.query_one("#ingest-db", Input).value,
            self.query_one("#ingest-vcf", Input).value,
            cohort=self.query_one("#ingest-cohort", Input).value,
            create=self._flag("#ingest-create"),
            serial=self._flag("#ingest-serial"),
            keep_reference=self._flag("#ingest-keep-ref"),
        )

    @work(thread=True, exclusive=True)
    def _run(self, name: str, vcf: str, **options) -> None:
        log = self.query_one("#ingest-log", Log)
        try:
            result = services.ingest_vcf(
                name,
                vcf,
                on_line=lambda line: self.app.call_from_thread(log.write_line, line),
                **options,
            )
        except services.TuiServiceError as exc:
            self.app.call_from_thread(self._finish, f"Failed: {exc}", None)
            return
        s = result.summary
        text = (
            f"Done. {result.name}: {s.variants} variants, {s.genotypes} genotypes, "
            f"{s.samples} samples, {s.ingestions} ingestions."
            if s
            else f"Done. {result.name}."
        )
        self.app.call_from_thread(self._finish, text, result.name)

    def _finish(self, text: str, active: str | None) -> None:
        if active is not None:
            self.app.active_db = active
        self.query_one("#ingest-status", Static).update(text)
        self.query_one("#ingest-run", Button).disabled = False
