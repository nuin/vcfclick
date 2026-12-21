"""Server-side natural-language → SQL for the web UI.

The browser sends the question plus a bring-your-own API key (never
stored server-side); this turns it into a single read-only SQL query
using the same SCHEMA_DESCRIPTION briefing the MCP server hands an LLM.
Uses stdlib urllib so the `[web]` extra needs no HTTP client dependency.

The second half is the local-model adapter of `db case report --summary`
(an OpenAI-compatible endpoint on this machine); the summary prompt lives
in cli/case_summary.py. The two paths share only LLMError.
"""

from __future__ import annotations

import json
import urllib.error
import urllib.request

DEFAULT_MODEL = {
    "gemini": "gemini-flash-latest",
    "anthropic": "claude-haiku-4-5-20251001",
}

_INSTRUCTION = (
    "You translate the user's question into ONE read-only SQL query for the "
    "schema described above, to run on an embedded ClickHouse (chDB) / DuckDB "
    "backend. Output ONLY the SQL — no prose, no explanation, no markdown "
    "fences. Prefer a LIMIT on row-returning queries. Never write INSERT, "
    "UPDATE, DELETE, DROP, ALTER, or CREATE."
)


class LLMError(RuntimeError):
    """Raised when the provider call fails or returns no usable SQL."""


def _post(url: str, payload: dict, headers: dict, timeout: float = 45.0) -> dict:
    body = json.dumps(payload).encode()
    req = urllib.request.Request(url, data=body, headers=headers, method="POST")
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return json.loads(resp.read().decode())
    except urllib.error.HTTPError as e:
        detail = e.read().decode(errors="replace")[:400]
        raise LLMError(f"{e.code} {e.reason}: {detail}") from e
    except urllib.error.URLError as e:
        raise LLMError(f"could not reach the LLM provider: {e.reason}") from e


def _strip_sql(text: str) -> str:
    """Pull the bare SQL out of a model reply that may wrap it in fences."""
    t = text.strip()
    if t.startswith("```"):
        t = t.split("\n", 1)[1] if "\n" in t else t[3:]
        if t.endswith("```"):
            t = t[:-3]
        if t.lstrip().lower().startswith("sql"):
            t = t.lstrip()[3:]
    return t.strip().rstrip(";").strip()


def _gemini(key: str, model: str, system: str, question: str) -> str:
    url = (
        f"https://generativelanguage.googleapis.com/v1beta/models/"
        f"{model}:generateContent?key={key}"
    )
    payload = {
        "systemInstruction": {"parts": [{"text": system}]},
        "contents": [{"role": "user", "parts": [{"text": question}]}],
        "generationConfig": {
            "temperature": 0,
            "maxOutputTokens": 2048,
            "thinkingConfig": {"thinkingBudget": 0},
        },
    }
    data = _post(url, payload, {"content-type": "application/json"})
    candidates = data.get("candidates") or []
    if not candidates:
        raise LLMError("Gemini returned no candidates (check the API key / model).")
    content = candidates[0].get("content") or {}
    parts = content.get("parts") or []
    text = "".join(p.get("text", "") for p in parts)
    if not text.strip():
        raise LLMError("Gemini returned an empty response.")
    return _strip_sql(text)


def _anthropic(key: str, model: str, system: str, question: str) -> str:
    payload = {
        "model": model,
        "max_tokens": 1024,
        "temperature": 0,
        "system": system,
        "messages": [{"role": "user", "content": question}],
    }
    headers = {
        "content-type": "application/json",
        "x-api-key": key,
        "anthropic-version": "2023-06-01",
    }
    data = _post("https://api.anthropic.com/v1/messages", payload, headers)
    blocks = data.get("content") or []
    text = "".join(b.get("text", "") for b in blocks if b.get("type") == "text")
    if not text.strip():
        raise LLMError("Anthropic returned an empty response.")
    return _strip_sql(text)


def generate_sql(
    provider: str, key: str, model: str, question: str, schema: str
) -> str:
    """Turn `question` into a SQL string via the chosen provider.

    `schema` is the SCHEMA_DESCRIPTION briefing. Raises LLMError on any
    provider/auth/parse failure so the route can surface a clean message.
    """
    if not key:
        raise LLMError("No API key provided.")
    provider = provider.lower()
    model = model or DEFAULT_MODEL.get(provider, "")
    system = f"{schema}\n\n{_INSTRUCTION}"
    if provider == "gemini":
        return _gemini(key, model, system, question)
    if provider == "anthropic":
        return _anthropic(key, model, system, question)
    raise LLMError(f"unknown provider: {provider!r} (expected 'gemini' or 'anthropic')")


# ───────────────────── local model: the case summary path ─────────────────────
#
# A second, separate path: `db case report --summary` sends a case's facts
# sheet to an OpenAI-compatible chat-completions endpoint the user runs
# (Ollama, llama.cpp, vLLM, LM Studio). It shares nothing with the NL-to-SQL
# path above: no provider list, no API key, no fallback to a hosted
# service. The opener ignores HTTP(S)_PROXY and refuses redirects, so the
# request goes to the host named and nowhere else.

LOCAL_ENDPOINT_ENV = "VCFCLICK_LLM_ENDPOINT"
LOCAL_MODEL_ENV = "VCFCLICK_LLM_MODEL"
LOCAL_DEFAULT_ENDPOINT = "http://localhost:11434/v1"
LOCAL_TIMEOUT_S = 600.0
MAX_TOKENS = 1024  # a longer answer is cut; its last sentence then has no citation


class _NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        raise urllib.error.HTTPError(
            req.full_url, code, f"redirect to {newurl} refused", headers, fp
        )


def endpoint_host(url: str) -> tuple[str, bool]:
    """(host, is_loopback) of an endpoint URL. Raises LLMError for a URL
    that is not plain http(s)://host[:port][/path], or that carries a user
    name, password, query or fragment. Loopback: `localhost` or an IP
    address in 127.0.0.0/8 or ::1; any other name is not loopback, even
    one that resolves to it."""
    import ipaddress
    import urllib.parse

    try:
        parts = urllib.parse.urlsplit(str(url))
        parts.port  # noqa: B018  (raises on a bad port)
    except ValueError as e:
        raise LLMError(f"endpoint {url!r}: {e}") from e
    if parts.scheme not in ("http", "https"):
        raise LLMError(f"endpoint {url!r}: the scheme must be http or https")
    if "@" in parts.netloc:
        raise LLMError(f"endpoint {url!r}: a user name or password is not allowed")
    if parts.query or parts.fragment:
        raise LLMError(f"endpoint {url!r}: a query or fragment is not allowed")
    host = (parts.hostname or "").lower()
    if not host:
        raise LLMError(f"endpoint {url!r}: no host")
    if host == "localhost":
        return host, True
    try:
        ip = ipaddress.ip_address(host)
    except ValueError:
        return host, False
    mapped = getattr(ip, "ipv4_mapped", None)
    return host, (mapped or ip).is_loopback


def _check_host(endpoint: str, allow_remote: bool) -> None:
    host, loopback = endpoint_host(endpoint)
    if not loopback and not allow_remote:
        raise LLMError(
            f"endpoint host {host!r} is not loopback: the case facts would leave "
            "this machine"
        )


def _opener() -> urllib.request.OpenerDirector:
    """No proxy (a proxy would see the facts), no redirect."""
    return urllib.request.build_opener(urllib.request.ProxyHandler({}), _NoRedirect)


def model_digest(
    endpoint: str, model: str, *, allow_remote: bool = False, timeout: float = 20.0
) -> str | None:
    """The digest of `model` as the server lists it, or None when the server
    has no such list. Ollama lists its models with digests at /api/tags,
    beside its OpenAI-compatible /v1; a name such as qwen2.5:7b-instruct
    can be retagged to another build, the digest cannot. Sends no facts."""
    _check_host(endpoint, allow_remote)
    root = endpoint.rstrip("/")
    if root.endswith("/v1"):
        root = root[: -len("/v1")]
    req = urllib.request.Request(
        root + "/api/tags", headers={"user-agent": "vcfclick"}, method="GET"
    )
    try:
        with _opener().open(req, timeout=timeout) as resp:
            data = json.loads(resp.read().decode())
    except (urllib.error.URLError, OSError, ValueError):
        return None
    names = {model, model + ":latest"}
    for m in (data or {}).get("models") or []:
        if not isinstance(m, dict):
            continue
        if m.get("name") in names or m.get("model") in names:
            d = m.get("digest")
            return str(d) if d else None
    return None


def chat_completion(
    endpoint: str,
    model: str,
    messages: list[dict],
    *,
    allow_remote: bool = False,
    timeout: float = LOCAL_TIMEOUT_S,
) -> dict:
    """POST `messages` to `<endpoint>/chat/completions` and return the
    decoded response body. Temperature 0, seed 0, no API key. A host that
    is not loopback raises LLMError unless `allow_remote` (the CLI's
    --allow-remote-endpoint). Raises LLMError."""
    _check_host(endpoint, allow_remote)
    url = endpoint.rstrip("/") + "/chat/completions"
    payload = {
        "model": model,
        "messages": messages,
        "temperature": 0,
        "seed": 0,
        "max_tokens": MAX_TOKENS,
        "stream": False,
    }
    req = urllib.request.Request(
        url,
        data=json.dumps(payload).encode(),
        headers={"content-type": "application/json", "user-agent": "vcfclick"},
        method="POST",
    )
    try:
        with _opener().open(req, timeout=timeout) as resp:
            raw = resp.read().decode()
    except urllib.error.HTTPError as e:
        detail = ""
        if e.fp is not None:
            detail = e.read().decode(errors="replace")[:400]
        raise LLMError(f"{url}: {e.code} {e.reason} {detail}".rstrip()) from e
    except (urllib.error.URLError, OSError) as e:
        reason = getattr(e, "reason", e)
        raise LLMError(f"could not reach the local model at {url}: {reason}") from e
    try:
        data = json.loads(raw)
    except json.JSONDecodeError as e:
        raise LLMError(f"{url}: the response is not JSON") from e
    if not isinstance(data, dict):
        raise LLMError(f"{url}: the response is not a JSON object")
    return data


def completion_text(data: dict) -> str:
    """The assistant message of a chat-completions response."""
    try:
        text = data["choices"][0]["message"]["content"]
    except (KeyError, IndexError, TypeError) as e:
        raise LLMError("the local model returned no choices[0].message") from e
    if not isinstance(text, str) or not text.strip():
        raise LLMError("the local model returned an empty message")
    return text
