"""Deployment settings, read from ``PRIMEVAL_*`` environment variables."""

import os
from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Self


def _available_cpus() -> int:
    return os.process_cpu_count() or 1


@dataclass(frozen=True, slots=True)
class Tools:
    """Executables of the external aligners, looked up on ``PATH`` unless absolute."""

    makeblastdb: str = "makeblastdb"
    blastn: str = "blastn"
    bowtie_build: str = "bowtie-build"
    bowtie: str = "bowtie"
    samtools: str = "samtools"


@dataclass(frozen=True, slots=True)
class Settings:
    workdir: Path = field(default_factory=Path.cwd)
    threads: int = field(default_factory=_available_cpus)
    prebuilt_dbs: tuple[str, ...] = ()
    tools: Tools = field(default_factory=Tools)

    @classmethod
    def from_env(cls, env: Mapping[str, str] = os.environ) -> Self:
        defaults = Tools()
        return cls(
            workdir=Path(env.get("PRIMEVAL_WORKDIR") or Path.cwd()).resolve(),
            threads=int(env.get("PRIMEVAL_THREADS") or _available_cpus()),
            prebuilt_dbs=tuple(
                name.strip()
                for name in env.get("PRIMEVAL_PREBUILT_DBS", "").split(",")
                if name.strip()
            ),
            tools=Tools(
                makeblastdb=env.get("PRIMEVAL_MAKEBLASTDB") or defaults.makeblastdb,
                blastn=env.get("PRIMEVAL_BLASTN") or defaults.blastn,
                bowtie_build=env.get("PRIMEVAL_BOWTIE_BUILD") or defaults.bowtie_build,
                bowtie=env.get("PRIMEVAL_BOWTIE") or defaults.bowtie,
                samtools=env.get("PRIMEVAL_SAMTOOLS") or defaults.samtools,
            ),
        )

    @property
    def runs_dir(self) -> Path:
        return self.workdir / "runs"

    @property
    def downloads_dir(self) -> Path:
        return self.workdir / "downloads"

    @property
    def prebuilt_dir(self) -> Path:
        return self.workdir / "prebuilt"


@dataclass(frozen=True, slots=True)
class ServerSettings:
    """Frontend endpoints and Redis connection; only needed by ``primeval serve``."""

    download_url: str
    update_url: str
    upload_url: str
    redis_url: str = "redis://localhost:6379/0"

    @classmethod
    def from_env(cls, env: Mapping[str, str] = os.environ) -> Self:
        required = (
            "PRIMEVAL_API_KEY",
            "PRIMEVAL_DOWNLOAD_URL",
            "PRIMEVAL_UPDATE_URL",
            "PRIMEVAL_UPLOAD_URL",
        )
        if missing := [name for name in required if not env.get(name)]:
            raise ValueError(f"Missing environment variables: {', '.join(missing)}")
        return cls(
            download_url=f"{env['PRIMEVAL_DOWNLOAD_URL'].rstrip('/')}/{env['PRIMEVAL_API_KEY']}",
            update_url=env["PRIMEVAL_UPDATE_URL"].rstrip("/"),
            upload_url=env["PRIMEVAL_UPLOAD_URL"].rstrip("/"),
            redis_url=env.get("PRIMEVAL_REDIS_URL") or "redis://localhost:6379/0",
        )
