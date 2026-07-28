"""Runtime configuration, read from the environment."""

from __future__ import annotations

from functools import lru_cache
from pathlib import Path

from pydantic import model_validator
from pydantic_settings import BaseSettings, SettingsConfigDict

ROOT = Path(__file__).resolve().parent.parent.parent
"""Repository root -- but only under the ``src/`` layout.

Installed into site-packages this points at the interpreter's library directory,
which is why the data directory must not be derived from it unconditionally.
"""


def _default_data_dir() -> Path:
    """Locate the data directory for whichever layout is in play.

    Running from a checkout, ``data/`` sits beside ``src/``. Installed as a wheel
    there is no such sibling -- in the container the package is in site-packages
    while the data is at ``/app/data`` -- so fall back to the working directory.
    Deployments should set ``CYANOSCOPE_DATA_DIR`` and not rely on either.
    """
    for candidate in (ROOT / "data", Path.cwd() / "data"):
        if candidate.is_dir():
            return candidate
    return ROOT / "data"


class Settings(BaseSettings):
    """Application settings. Every field can be overridden by a ``CYANOSCOPE_`` env var."""

    model_config = SettingsConfigDict(env_prefix="CYANOSCOPE_", env_file=".env", extra="ignore")

    data_dir: Path = _default_data_dir()
    genome_dir: Path = Path()
    fixture_dir: Path = Path()
    region_dir: Path = Path()
    """Committed 250 kb demo regions, each containing a real rRNA operon.

    Full genomes are fetched from NCBI and are absent from hosted deployments, so
    without these every genome-scale tool in the web UI would be dead on the
    deployed site. When a full genome *is* present it takes precedence.

    This and its two siblings default to subdirectories of :attr:`data_dir`; the
    placeholders above are replaced in :meth:`_derive_subdirectories`. Setting
    ``CYANOSCOPE_DATA_DIR`` therefore moves all three, which is what a deployment
    wants -- three separate variables that must agree is three chances to be
    wrong.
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

    @model_validator(mode="after")
    def _derive_subdirectories(self) -> Settings:
        """Point the unset subdirectory fields at ``data_dir``.

        Only fields the caller did not supply are filled in, so an explicit
        ``CYANOSCOPE_GENOME_DIR`` (a mounted disk, say) still wins over the
        directory its siblings live in.
        """
        for field, name in (
            ("genome_dir", "genomes"),
            ("fixture_dir", "fixtures"),
            ("region_dir", "regions"),
        ):
            if field not in self.model_fields_set:
                setattr(self, field, self.data_dir / name)
        return self

    @property
    def origins(self) -> list[str]:
        return [o.strip() for o in self.cors_origins.split(",") if o.strip()]


@lru_cache
def get_settings() -> Settings:
    return Settings()
