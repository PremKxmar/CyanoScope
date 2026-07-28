# syntax=docker/dockerfile:1
#
# Two stages so the runtime image carries no build toolchain and no uv binary.

FROM python:3.12-slim AS builder

COPY --from=ghcr.io/astral-sh/uv:0.5.11 /uv /usr/local/bin/uv

ENV UV_COMPILE_BYTECODE=1 \
    UV_LINK_MODE=copy \
    UV_PYTHON_DOWNLOADS=never \
    VIRTUAL_ENV=/opt/venv

WORKDIR /build
RUN uv venv /opt/venv

# Install dependencies against a stub package first. Hatchling needs the package
# directory to exist to build a wheel at all, so without the stub this layer
# cannot be separated from the source -- and every source edit would then
# reinstall NumPy and FastAPI from scratch.
COPY pyproject.toml README.md ./
RUN mkdir -p src/cyanoscope && touch src/cyanoscope/__init__.py
RUN --mount=type=cache,target=/root/.cache/uv \
    uv pip install .

# Now the real source, reinstalled without re-resolving dependencies.
COPY src/ ./src/
RUN --mount=type=cache,target=/root/.cache/uv \
    uv pip install --no-deps --force-reinstall .


FROM python:3.12-slim AS runtime

LABEL org.opencontainers.image.title="CyanoScope" \
      org.opencontainers.image.description="Comparative genomics for cyanobacterial genomes" \
      org.opencontainers.image.source="https://github.com/PremKxmar/CyanoScope" \
      org.opencontainers.image.licenses="MIT"

# Run unprivileged: nothing here needs root.
RUN groupadd --system --gid 1001 cyano && \
    useradd --system --uid 1001 --gid cyano --create-home cyano

ENV PATH="/opt/venv/bin:$PATH" \
    PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1 \
    PORT=8000 \
    # Explicit because the installed package sits in site-packages, nowhere near
    # the data. Without this the service starts fine and serves nothing.
    CYANOSCOPE_DATA_DIR=/app/data

COPY --from=builder /opt/venv /opt/venv

WORKDIR /app
# Marker genes and the 250 kb demo regions are committed, so every tool in the
# web UI works with no network and no download. Full genomes are fetched at
# runtime if wanted.
COPY --chown=cyano:cyano data/fixtures/ ./data/fixtures/
COPY --chown=cyano:cyano data/regions/ ./data/regions/
COPY --chown=cyano:cyano data/genomes.yaml ./data/
RUN mkdir -p /app/data/genomes && chown -R cyano:cyano /app/data

USER cyano
EXPOSE 8000

HEALTHCHECK --interval=30s --timeout=5s --start-period=20s --retries=3 \
    CMD python -c 'import os,sys,urllib.request; sys.exit(0 if urllib.request.urlopen("http://127.0.0.1:%s/api/health" % os.environ.get("PORT","8000"), timeout=4).status == 200 else 1)'

# Render supplies $PORT; default to 8000 for a bare `docker run`.
# One worker: the analyses are NumPy-bound and the free tier has one CPU, so
# extra workers would only multiply memory use.
CMD ["sh", "-c", "exec uvicorn cyanoscope.api.main:app --host 0.0.0.0 --port ${PORT:-8000} --workers 1"]
