"""Runtime configuration, read from the environment."""

from __future__ import annotations

from functools import lru_cache
from pathlib import Path

from pydantic_settings import BaseSettings, SettingsConfigDict

ROOT = Path(__file__).resolve().parent.parent.parent


class Settings(BaseSettings):
    """Application settings. Every field can be overridden by a ``CYANOSCOPE_`` env var."""

    model_config = SettingsConfigDict(env_prefix="CYANOSCOPE_", env_file=".env", extra="ignore")

    data_dir: Path = ROOT / "data"
    genome_dir: Path = ROOT / "data" / "genomes"
    fixture_dir: Path = ROOT / "data" / "fixtures"
    region_dir: Path = ROOT / "data" / "regions"
    """Committed 250 kb demo regions, each containing a real rRNA operon.

    Full genomes are fetched from NCBI and are absent from hosted deployments, so
    without these every genome-scale tool in the web UI would be dead on the
    deployed site. When a full genome *is* present it takes precedence.
    """

    cors_origins: str = "*"
    """Comma-separated allowed origins. Set explicitly in production."""

    ncbi_api_key: str | None = None

    max_upload_bases: int = 20_000_000
    """Reject sequence payloads larger than this. Guards the free-tier memory limit."""

    max_alignment_cells: int = 16_000_000
    """Largest full-traceback DP matrix the API will attempt (~48 MB of pointers)."""

    max_sequences_per_msa: int = 50

    job_ttl_seconds: int = 3600
    """How long finished job results stay retrievable."""

    max_concurrent_jobs: int = 2
    """CPU-bound work is serialised; this bounds it so one request cannot starve the rest."""

    @property
    def origins(self) -> list[str]:
        return [o.strip() for o in self.cors_origins.split(",") if o.strip()]


@lru_cache
def get_settings() -> Settings:
    return Settings()
