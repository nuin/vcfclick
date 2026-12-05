"""More of chDB's text formats for DuckDB result rows, byte for byte.

`_duckdb_format` renders JSON, JSONCompact, JSONEachRow, TSV and CSV.
This module adds the other text formats `db query --format` accepts on
chDB: the raw, `WithNamesAndTypes` and `Strings` families, `Values`,
`Markdown`, `SQLInsert`, `XML`, `Null` and the column-wise and
compact JSON layouts. The same limits apply: a type name has no
`Nullable(...)` wrapper, and `statistics` holds `elapsed` only.

A Tuple column spreads over one CSV header name per element (`t.a`,
`t.b`), as on chDB.
"""

from __future__ import annotations

import re

from storage._duckdb_format import (
    _INT_IDS,
    _Type,
    _as_str,
    _csv_quote,
    _datetime_text,
    _escape,
    _is_temporal,
    _json_fn,
    _json_meta,
    _json_tail,
    _map_items,
    _number_text,
    _quoted_text,
    _tsv_field,
    clickhouse_type_name,
    json_string,
)

# `Strings` formats print NULL as this text.
_NULL_STRING = "ᴺᵁᴸᴸ"


def _names(columns) -> str:
    return "\t".join(columns)


def _type_names(types: list[_Type]) -> list[str]:
    return [clickhouse_type_name(t) for t in types]


# ------------------------------------------------------------ raw text


def _raw_text(v, t: _Type) -> str:
    """A value as TSVRaw prints it: no escapes, NULL as `\\N`, nested
    values in their quoted text form."""
    if v is None:
        return "\\N"
    if t.id in ("list", "map", "struct"):
        return _quoted_text(v, t)
    num = _number_text(v, t)
    if num is not None:
        return num
    return _datetime_text(v) if _is_temporal(v) else _as_str(v)


def _strings_text(v, t: _Type) -> str:
    return _NULL_STRING if v is None else _raw_text(v, t)


def render_tsv_raw(columns, types, rows, names: bool, with_types: bool) -> str:
    lines = []
    if names or with_types:
        lines.append(_names(columns))
    if with_types:
        lines.append("\t".join(_type_names(types)))
    lines += [
        "\t".join(_raw_text(v, t) for v, t in zip(r, types, strict=True)) for r in rows
    ]
    return "".join(line + "\n" for line in lines)


def render_tsv_types(columns, types, rows) -> str:
    """TSVWithNamesAndTypes: escaped names, type names, escaped rows."""
    lines = ["\t".join(_escape(c) for c in columns), "\t".join(_type_names(types))]
    lines += [
        "\t".join(_tsv_field(v, t) for v, t in zip(r, types, strict=True)) for r in rows
    ]
    return "".join(line + "\n" for line in lines)


def _csv_leaf_columns(columns, types) -> tuple[list[str], list[str]]:
    """CSV header names and type names: a Tuple spreads over its elements."""
    names: list[str] = []
    type_names: list[str] = []

    def walk(prefix: str, t: _Type) -> None:
        if t.id == "struct":
            for n, ct in t.children:
                walk(f"{prefix}.{n}", ct)
        else:
            names.append(prefix)
            type_names.append(clickhouse_type_name(t))

    for c, t in zip(columns, types, strict=True):
        walk(c, t)
    return names, type_names


def render_csv_types(columns, types, rows, csv_fn) -> str:
    """CSVWithNamesAndTypes; `csv_fn(types)` gives the per-column formatters."""
    names, type_names = _csv_leaf_columns(columns, types)
    fns = csv_fn(types)
    lines = [
        ",".join(_csv_quote(n) for n in names),
        ",".join(_csv_quote(n) for n in type_names),
    ]
    lines += [",".join(f(v) for f, v in zip(fns, r, strict=True)) for r in rows]
    return "".join(line + "\n" for line in lines)


# ------------------------------------------------- Values / SQLInsert


def _sql_row(r, types) -> str:
    return (
        "(" + ",".join(_quoted_text(v, t) for v, t in zip(r, types, strict=True)) + ")"
    )


def render_values(columns, types, rows) -> str:
    """Values: rows as `(..)` tuples joined by commas, no final newline."""
    return ",".join(_sql_row(r, types) for r in rows)


def render_sql_insert(columns, types, rows) -> str:
    if not rows:
        return ";\n"
    cols = ", ".join(f"`{c}`" for c in columns)
    body = ", ".join(
        "(" + ", ".join(_quoted_text(v, t) for v, t in zip(r, types, strict=True)) + ")"
        for r in rows
    )
    return f"INSERT INTO table ({cols}) VALUES {body};\n"


# ------------------------------------------------------------ Markdown

_RIGHT_ALIGNED = _INT_IDS | {"float", "double", "decimal", "date"}


def _right_aligned(t: _Type) -> bool:
    return t.id in _RIGHT_ALIGNED or t.id.startswith("timestamp")


def render_markdown(columns, types, rows) -> str:
    lines = ["| " + " | ".join(_escape(c) for c in columns) + " |"]
    lines.append(
        "|" + "|".join("-:" if _right_aligned(t) else ":-" for t in types) + "|"
    )
    lines += [
        "| "
        + " | ".join(_tsv_field(v, t) for v, t in zip(r, types, strict=True))
        + " |"
        for r in rows
    ]
    return "".join(line + "\n" for line in lines)


# ----------------------------------------------------------------- XML

_XML_NAME = re.compile(r"[A-Za-z_][A-Za-z0-9_.-]*\Z")


def _xml_text(s: str) -> str:
    return s.replace("&", "&amp;").replace("<", "&lt;")


def _xml_value(v, t: _Type) -> str:
    if v is None:
        return "\\N"
    if t.id == "list":
        inner = "".join(f"<elem>{_xml_value(x, t.children[0])}</elem>" for x in v)
        return f"<array>{inner}</array>"
    if t.id == "map":
        kt, vt = t.children
        inner = "".join(
            f"<elem><key>{_xml_value(k, kt)}</key><value>{_xml_value(x, vt)}</value></elem>"
            for k, x in _map_items(v)
        )
        return f"<map>{inner}</map>"
    if t.id == "struct":
        inner = "".join(
            f"<elem>{_xml_value(v.get(n), ct)}</elem>" for n, ct in t.children
        )
        return f"<tuple>{inner}</tuple>"
    num = _number_text(v, t)
    if num is not None:
        return num
    return _xml_text(_datetime_text(v) if _is_temporal(v) else _as_str(v))


def render_xml(columns, types, rows, elapsed: float) -> str:
    from storage._duckdb_format import float_text

    out = [
        "<?xml version='1.0' encoding='UTF-8' ?>\n<result>\n\t<meta>\n\t\t<columns>\n"
    ]
    for c, t in zip(columns, types, strict=True):
        out.append(
            "\t\t\t<column>\n"
            f"\t\t\t\t<name>{_xml_text(c)}</name>\n"
            f"\t\t\t\t<type>{_xml_text(clickhouse_type_name(t))}</type>\n"
            "\t\t\t</column>\n"
        )
    out.append("\t\t</columns>\n\t</meta>\n\t<data>\n")
    tags = [c if _XML_NAME.match(c) else "field" for c in columns]
    for r in rows:
        out.append("\t\t<row>\n")
        for tag, v, t in zip(tags, r, types, strict=True):
            out.append(f"\t\t\t<{tag}>{_xml_value(v, t)}</{tag}>\n")
        out.append("\t\t</row>\n")
    out.append(
        f"\t</data>\n\t<rows>{len(rows)}</rows>\n"
        f"\t<statistics>\n\t\t<elapsed>{float_text(elapsed)}</elapsed>\n"
        "\t</statistics>\n</result>\n"
    )
    return "".join(out)


# ----------------------------------------------------- JSON families


def _string_fns(types):
    return [lambda v, t=t: json_string(_strings_text(v, t)) for t in types]


def _meta_data_doc(columns, types, data: list[str], elapsed: float, n_rows: int) -> str:
    return (
        "{\n"
        + _json_meta(columns, types)
        + '\t"data":\n\t[\n'
        + ",\n".join(data)
        + "\n\t],\n\n"
        + _json_tail(n_rows, elapsed)
    )


def render_json_strings(columns, types, rows, elapsed: float) -> str:
    keys = [f"\t\t\t{json_string(c)}: " for c in columns]
    fns = _string_fns(types)
    data = [
        "\t\t{\n"
        + ",\n".join(k + f(v) for k, f, v in zip(keys, fns, r, strict=True))
        + "\n\t\t}"
        for r in rows
    ]
    return _meta_data_doc(columns, types, data, elapsed, len(rows))


def render_json_compact_strings(columns, types, rows, elapsed: float) -> str:
    fns = _string_fns(types)
    data = [
        "\t\t[" + ", ".join(f(v) for f, v in zip(fns, r, strict=True)) + "]"
        for r in rows
    ]
    return _meta_data_doc(columns, types, data, elapsed, len(rows))


def render_json_strings_each_row(columns, types, rows) -> str:
    keys = [f"{json_string(c)}:" for c in columns]
    fns = _string_fns(types)
    return "".join(
        "{" + ",".join(k + f(v) for k, f, v in zip(keys, fns, r, strict=True)) + "}\n"
        for r in rows
    )


def _compact_lines(columns, types, rows, fns, names: bool, with_types: bool) -> str:
    lines = []
    if names or with_types:
        lines.append("[" + ", ".join(json_string(c) for c in columns) + "]")
    if with_types:
        lines.append("[" + ", ".join(json_string(n) for n in _type_names(types)) + "]")
    lines += [
        "[" + ", ".join(f(v) for f, v in zip(fns, r, strict=True)) + "]" for r in rows
    ]
    return "".join(line + "\n" for line in lines)


def render_json_compact_each_row(
    columns, types, rows, names: bool, with_types: bool
) -> str:
    return _compact_lines(
        columns, types, rows, [_json_fn(t) for t in types], names, with_types
    )


def render_json_compact_strings_each_row(
    columns, types, rows, names: bool, with_types: bool
) -> str:
    return _compact_lines(columns, types, rows, _string_fns(types), names, with_types)


def _column_lists(types, rows) -> list[str]:
    fns = [_json_fn(t) for t in types]
    return ["[" + ", ".join(f(r[i]) for r in rows) + "]" for i, f in enumerate(fns)]


def render_json_columns(columns, types, rows) -> str:
    lists = _column_lists(types, rows)
    body = ",\n".join(
        f"\t{json_string(c)}: {x}" for c, x in zip(columns, lists, strict=True)
    )
    return "{\n" + body + "\n}\n"


def render_json_compact_columns(columns, types, rows) -> str:
    if not rows:
        return "[\n\n]\n"
    return "[\n" + ",\n".join(f"\t{x}" for x in _column_lists(types, rows)) + "\n]\n"


def render_json_columns_with_metadata(columns, types, rows, elapsed: float) -> str:
    lists = _column_lists(types, rows)
    if rows:
        body = ",\n".join(
            f"\t\t{json_string(c)}: {x}" for c, x in zip(columns, lists, strict=True)
        )
    else:
        body = ""
    return (
        "{\n"
        + _json_meta(columns, types)
        + '\t"data":\n\t{\n'
        + body
        + "\n\t},\n\n"
        + _json_tail(len(rows), elapsed)
    )


def render_json_object_each_row(columns, types, rows) -> str:
    keys = [f"{json_string(c)}:" for c in columns]
    fns = [_json_fn(t) for t in types]
    objs = [
        f'\t"row_{i}": {{'
        + ",".join(k + f(v) for k, f, v in zip(keys, fns, r, strict=True))
        + "}"
        for i, r in enumerate(rows, 1)
    ]
    return "{\n" + ",\n".join(objs) + "\n}\n"


# ------------------------------------------------------------ dispatch


def render(fmt: str, columns, types, rows, elapsed: float, csv_fn) -> str:
    """Render in canonical format `fmt` (an EXTRA_ALIASES value). `types`
    are `_Type`s; `csv_fn` builds the CSV column formatters."""
    if fmt == "TSVRaw":
        return render_tsv_raw(columns, types, rows, False, False)
    if fmt == "TSVRawWithNames":
        return render_tsv_raw(columns, types, rows, True, False)
    if fmt == "TSVRawWithNamesAndTypes":
        return render_tsv_raw(columns, types, rows, True, True)
    if fmt == "TSVWithNamesAndTypes":
        return render_tsv_types(columns, types, rows)
    if fmt == "CSVWithNamesAndTypes":
        return render_csv_types(columns, types, rows, csv_fn)
    if fmt == "Values":
        return render_values(columns, types, rows)
    if fmt == "SQLInsert":
        return render_sql_insert(columns, types, rows)
    if fmt == "Markdown":
        return render_markdown(columns, types, rows)
    if fmt == "XML":
        return render_xml(columns, types, rows, elapsed)
    if fmt == "Null":
        return ""
    if fmt == "JSONStrings":
        return render_json_strings(columns, types, rows, elapsed)
    if fmt == "JSONCompactStrings":
        return render_json_compact_strings(columns, types, rows, elapsed)
    if fmt == "JSONStringsEachRow":
        return render_json_strings_each_row(columns, types, rows)
    if fmt.startswith("JSONCompactEachRow"):
        return render_json_compact_each_row(
            columns, types, rows, "WithNames" in fmt, "AndTypes" in fmt
        )
    if fmt.startswith("JSONCompactStringsEachRow"):
        return render_json_compact_strings_each_row(
            columns, types, rows, "WithNames" in fmt, "AndTypes" in fmt
        )
    if fmt == "JSONColumns":
        return render_json_columns(columns, types, rows)
    if fmt == "JSONCompactColumns":
        return render_json_compact_columns(columns, types, rows)
    if fmt == "JSONColumnsWithMetadata":
        return render_json_columns_with_metadata(columns, types, rows, elapsed)
    if fmt == "JSONObjectEachRow":
        return render_json_object_each_row(columns, types, rows)
    raise ValueError(f"Unknown format {fmt}")  # pragma: no cover
