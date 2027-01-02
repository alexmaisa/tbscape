FROM python:3.12-slim

LABEL org.opencontainers.image.title="TBScape" \
      org.opencontainers.image.description="Deterministic, offline MTBC WGS diagnostic-escape and epistasis auditor." \
      org.opencontainers.image.version="1.2.1" \
      org.opencontainers.image.source="https://github.com/alexmaisa/tbscape" \
      org.opencontainers.image.licenses="MIT"

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PATH="/app/.venv/bin:$PATH"

WORKDIR /app

RUN pip install --no-cache-dir "uv==0.13.15" && \
    useradd --create-home --shell /bin/sh tbscape

COPY pyproject.toml uv.lock README.md LICENSE ./
COPY rules ./rules
COPY src ./src

RUN uv sync --frozen --no-dev && \
    /app/.venv/bin/tbscape validate-rules && \
    /app/.venv/bin/tbscape --version && \
    chmod -R a+rX /app

USER tbscape

ENTRYPOINT ["/app/.venv/bin/tbscape"]
CMD ["--help"]
