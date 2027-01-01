FROM python:3.12-slim

LABEL org.opencontainers.image.title="TBScape" \
      org.opencontainers.image.description="Deterministic, offline MTBC WGS diagnostic-escape and epistasis auditor." \
      org.opencontainers.image.version="1.0.0" \
      org.opencontainers.image.source="https://github.com/alexmaisa/tbscape" \
      org.opencontainers.image.licenses="MIT"

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    UV_SYSTEM_PYTHON=1

WORKDIR /app

RUN pip install --no-cache-dir uv && \
    useradd --create-home --shell /bin/sh tbscape

COPY pyproject.toml uv.lock README.md LICENSE ./
COPY rules ./rules
COPY src ./src

RUN uv sync --frozen --no-dev && \
    uv run tbscape validate-rules && \
    uv run tbscape --version && \
    chown -R tbscape:tbscape /app

USER tbscape

ENTRYPOINT ["uv", "run", "--no-sync", "tbscape"]
CMD ["--help"]
