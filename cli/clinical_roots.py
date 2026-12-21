"""Clinical roots: directories under which `db case report --summary`
refuses to run.

A clinical root is a directory that holds real patient data. The summary
sends a case's facts to a language model; even a local one is a new
reader, so a case whose database, case directory or VCFCLICK_HOME resolves
under a clinical root never gets one.

The roots are the union of:

- `VCFCLICK_CLINICAL_ROOTS`: directories separated by `:` (os.pathsep);
- `clinical_roots` in the config files, a TOML list of strings: the file
  `VCFCLICK_CONFIG` names when it is set (it must exist: a missing file
  would silently drop every root it lists); else both `~/.vcfclick/config.toml`
  (the default home, read even when VCFCLICK_HOME points elsewhere, so a
  home moved under a root is still refused) and
  `$VCFCLICK_HOME/config.toml`.

Every root must be an absolute path (or start with `~`): a relative one
would resolve against the working directory of each run. Every path is
resolved (symlinks followed, `~` expanded) before the
comparison, which is by path components: `/data/clinic2` is not under
`/data/clinic`.
"""

from __future__ import annotations

import os
import tomllib
from pathlib import Path

ROOTS_ENV = "VCFCLICK_CLINICAL_ROOTS"
CONFIG_ENV = "VCFCLICK_CONFIG"
CONFIG_KEY = "clinical_roots"


class ConfigError(ValueError):
    """The config file cannot be read or has a malformed key."""


def config_paths() -> list[Path]:
    """The config files read, in order, duplicates removed."""
    import storage

    env = os.environ.get(CONFIG_ENV)
    if env:
        path = Path(env).expanduser()
        if not path.is_file():
            raise ConfigError(
                f"{CONFIG_ENV}={env}: no such file; unset it or point it at the "
                "config file"
            )
        return [path]
    out = [Path.home() / ".vcfclick" / "config.toml"]
    home = Path(storage.VCFCLICK_HOME) / "config.toml"
    if _resolve(home) != _resolve(out[0]):
        out.append(home)
    return out


def _resolve(p: str | Path) -> Path:
    return Path(os.path.realpath(Path(p).expanduser()))


def _root(raw: str, where: str) -> Path:
    path = Path(raw).expanduser()
    if not path.is_absolute():
        raise ConfigError(
            f"{where}: clinical root {raw!r} is a relative path; give it in full"
        )
    return _resolve(path)


def configured_roots() -> list[tuple[Path, str]]:
    """(resolved root, where it was set) for every configured root, env
    first. Raises ConfigError for an unreadable config file, a missing
    VCFCLICK_CONFIG file, a relative root, or a `clinical_roots` that is
    not a list of strings."""
    out: list[tuple[Path, str]] = []
    for part in (os.environ.get(ROOTS_ENV) or "").split(os.pathsep):
        if part.strip():
            out.append((_root(part.strip(), ROOTS_ENV), ROOTS_ENV))
    for cfg in config_paths():
        if not cfg.is_file():
            continue
        try:
            doc = tomllib.loads(cfg.read_text(encoding="utf-8"))
        except (OSError, UnicodeDecodeError, tomllib.TOMLDecodeError) as e:
            raise ConfigError(f"{cfg}: {e}") from e
        roots = doc.get(CONFIG_KEY, [])
        if not isinstance(roots, list) or not all(isinstance(r, str) for r in roots):
            raise ConfigError(f"{cfg}: {CONFIG_KEY} must be a list of strings")
        out += [(_root(r.strip(), str(cfg)), str(cfg)) for r in roots if r.strip()]
    return out


def under_root(paths: dict[str, Path]) -> list[str]:
    """One line per (label, path) that resolves at or under a configured
    root; empty when none does."""
    roots = configured_roots()
    hits = []
    for label, p in paths.items():
        real = _resolve(p)
        chain = [real, *real.parents]
        for root, where in roots:
            if root in chain or _same_file(root, chain):
                hits.append(f"{label} {real} is under clinical root {root} ({where})")
                break
    return hits


def _same_file(root: Path, chain: list[Path]) -> bool:
    """A root that names an existing directory of the chain in another
    spelling (a case-insensitive file system: /Data/Clinic and /data/clinic)."""
    if not root.exists():
        return False
    for p in chain:
        try:
            if p.exists() and os.path.samefile(p, root):
                return True
        except OSError:
            continue
    return False
