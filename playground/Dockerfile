# Multi-stage Dockerfile for the hosted vcfclick v0.18.0 Playground
# Build from the repository root:
#   docker build -f playground/Dockerfile -t vcfclick-playground:0.18.0 .

FROM python:3.12-slim AS builder

ENV PIP_NO_CACHE_DIR=1 \
    PYTHONDONTWRITEBYTECODE=1

WORKDIR /build

RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    libcurl4-openssl-dev \
    libssl-dev \
    zlib1g-dev \
    libbz2-dev \
    liblzma-dev \
    && rm -rf /var/lib/apt/lists/*

# Copy package metadata + all wheel packages and playground source
COPY pyproject.toml README.md LICENSE ./
COPY annotations ./annotations
COPY benchmark ./benchmark
COPY cli ./cli
COPY export ./export
COPY ingest ./ingest
COPY popgen ./popgen
COPY schema ./schema
COPY storage ./storage
COPY tui ./tui
COPY vcfclick_mcp ./vcfclick_mcp
COPY vcfclick_web ./vcfclick_web
COPY playground ./playground

RUN python -m venv /opt/venv \
    && /opt/venv/bin/pip install --upgrade pip \
    && /opt/venv/bin/pip install ".[web]" -r playground/requirements.txt


FROM python:3.12-slim AS runtime

ENV PATH="/opt/venv/bin:$PATH" \
    PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1 \
    VCFCLICK_BACKEND=duckdb \
    PLAYGROUND_DATA_DIR=/data/playground \
    PLAYGROUND_MAX_UPLOAD_MB=25 \
    PLAYGROUND_SESSION_TTL_MIN=120 \
    PLAYGROUND_MAX_SESSIONS=40

WORKDIR /app

RUN apt-get update && apt-get install -y --no-install-recommends \
    libcurl4 \
    libssl3 \
    zlib1g \
    libbz2-1.0 \
    liblzma5 \
    && rm -rf /var/lib/apt/lists/* \
    && useradd -m -u 1001 -s /usr/sbin/nologin appuser \
    && mkdir -p /data/playground /data/annotations \
    && chown -R appuser:appuser /app /data

COPY --from=builder --chown=appuser:appuser /opt/venv /opt/venv
COPY --chown=appuser:appuser playground /app/playground

USER appuser

EXPOSE 8080

HEALTHCHECK --interval=30s --timeout=5s --start-period=20s --retries=3 \
    CMD python -c "import urllib.request; urllib.request.urlopen('http://127.0.0.1:8080/health', timeout=3)" || exit 1

CMD ["uvicorn", "playground.server:app", "--host", "0.0.0.0", "--port", "8080", "--workers", "1", "--proxy-headers"]
