"""Categorized Click help formatter for `vcfclick`, `db`, and `annotations`.

Groups subcommands under task-oriented headings instead of one flat
alphabetical list. Any command not named in a section still renders under
"Other", so newly registered commands are never silently hidden.
"""

from __future__ import annotations

from collections.abc import Sequence

import click


class SectionedGroup(click.Group):
    """Click Group that displays subcommands in ordered task sections."""

    def __init__(
        self,
        *args,
        sections: Sequence[tuple[str, Sequence[str]]] = (),
        **kwargs,
    ) -> None:
        super().__init__(*args, **kwargs)
        self._sections = tuple((title, tuple(names)) for title, names in sections)

    def format_commands(
        self, ctx: click.Context, formatter: click.HelpFormatter
    ) -> None:
        if not self._sections:
            super().format_commands(ctx, formatter)
            return

        listed = set(self.list_commands(ctx))
        resolved: dict[str, click.Command] = {}
        for name in listed:
            cmd = self.get_command(ctx, name)
            if cmd is None or cmd.hidden:
                continue
            resolved[name] = cmd

        if not resolved:
            return

        limit = formatter.width - 6 - max(len(n) for n in resolved)
        placed: set[str] = set()

        for title, names in self._sections:
            rows = []
            for name in names:
                cmd = resolved.get(name)
                if cmd is None:
                    continue
                placed.add(name)
                rows.append((name, cmd.get_short_help_str(limit)))
            if rows:
                with formatter.section(title):
                    formatter.write_dl(rows)

        leftover = sorted(set(resolved) - placed)
        if leftover:
            rows = [
                (name, resolved[name].get_short_help_str(limit)) for name in leftover
            ]
            with formatter.section("Other"):
                formatter.write_dl(rows)
