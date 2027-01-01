# syntax=docker/dockerfile:1

# External aligners, installed from a lock file with exact builds and checksums.
FROM mambaorg/micromamba:2.10.0@sha256:e1476182cd40eb1f7c0cfae4adec9bfd78f3d7f05c61368306abfdc8939c1198 AS tools
ARG TARGETARCH
USER root
COPY docker/tools-*.lock /locks/
RUN case "$TARGETARCH" in \
        amd64) platform=linux-64 ;; \
        arm64) platform=linux-aarch64 ;; \
        *) echo "Unsupported architecture: $TARGETARCH" >&2; exit 1 ;; \
    esac \
    && micromamba create --yes --quiet --prefix /opt/tools --file "/locks/tools-$platform.lock"
# Keep only the programs in use and the libraries they link to (1.1 GB otherwise).
RUN mkdir -p /opt/slim/bin /opt/slim/lib \
    && cd /opt/tools/bin \
    && cp -p blastn makeblastdb samtools bowtie bowtie-* /opt/slim/bin/ \
    && ldd blastn makeblastdb samtools bowtie-align-* bowtie-build-* \
        | awk '$3 ~ "^/opt/tools/" { print $3 }' | sort -u \
        | xargs cp -L -t /opt/slim/lib/

FROM ghcr.io/astral-sh/uv:0.14.0@sha256:63f073253f2826c7776cfd6072c08003422c4ada0ed87c7edc734ad2358f2c7f AS uv

FROM python:3.14-slim-trixie@sha256:6d1ef73b35eb9aa9e2e268517bc82e2e8ec7a74dbac397b46c70b020331084d0 AS base
ENV PYTHONUNBUFFERED=1 \
    PATH=/app/.venv/bin:$PATH:/opt/tools/bin
WORKDIR /app

FROM base AS builder
# primer3-py has no Linux arm64 wheel and is compiled there.
RUN apt-get update && apt-get install --yes --no-install-recommends gcc libc6-dev make \
    && rm -rf /var/lib/apt/lists/*
COPY --from=uv /uv /usr/local/bin/uv
ENV UV_COMPILE_BYTECODE=1 UV_LINK_MODE=copy UV_PYTHON_DOWNLOADS=never UV_NO_CACHE=1
COPY pyproject.toml uv.lock ./
RUN uv sync --locked --no-dev --no-install-project
COPY README.md LICENSE ./
COPY src ./src
RUN uv sync --locked --no-dev --no-editable

# docker build --target test . runs lint, type checks and the full test suite.
FROM builder AS test
COPY --from=tools /opt/slim /opt/tools
RUN uv sync --locked
COPY tests ./tests
RUN ruff format --check && ruff check && mypy
RUN PRIMEVAL_REQUIRE_TOOLS=1 pytest -p no:cacheprovider

FROM base AS runtime
COPY --from=tools /opt/slim /opt/tools
COPY --from=builder /app/.venv /app/.venv
RUN useradd --uid 10001 --create-home primeval \
    && install --directory --owner primeval --group primeval /data
USER primeval
ENV PRIMEVAL_WORKDIR=/data
WORKDIR /data
VOLUME /data
ENTRYPOINT ["primeval"]
CMD ["--help"]
