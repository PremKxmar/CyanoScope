"""Where the service looks for its data.

These exist because of a deployment bug that every other test was blind to.
``ROOT`` is derived from ``__file__``, which under the ``src/`` layout is the
repository root -- but the container installs the package into site-packages,
where the same expression yields the interpreter's library directory. The API
came up healthy and served an empty dataset list, because "no fixtures" and
"fixtures I cannot find" look identical from the outside.

Running the suite from a checkout can never reproduce that, so instead these
tests pin the property that makes the layout irrelevant: one variable relocates
all three directories.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from cyanoscope.config import Settings


def test_subdirectories_follow_data_dir(tmp_path: Path) -> None:
    settings = Settings(data_dir=tmp_path)
    assert settings.genome_dir == tmp_path / "genomes"
    assert settings.fixture_dir == tmp_path / "fixtures"
    assert settings.region_dir == tmp_path / "regions"


def test_data_dir_is_read_from_the_environment(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """How the container points the service at /app/data."""
    monkeypatch.setenv("CYANOSCOPE_DATA_DIR", str(tmp_path))
    settings = Settings()
    assert settings.fixture_dir == tmp_path / "fixtures"


def test_an_explicit_subdirectory_wins(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Genomes may live on a mounted disk while the rest ships in the image."""
    monkeypatch.setenv("CYANOSCOPE_DATA_DIR", str(tmp_path))
    monkeypatch.setenv("CYANOSCOPE_GENOME_DIR", "/mnt/genomes")
    settings = Settings()
    assert settings.genome_dir == Path("/mnt/genomes")
    assert settings.fixture_dir == tmp_path / "fixtures"


def test_the_checkout_default_finds_the_committed_data() -> None:
    """The bundled data has to be discoverable with no configuration at all."""
    settings = Settings()
    assert settings.fixture_dir.is_dir(), "fixtures missing; the API would serve an empty list"
    assert list(settings.fixture_dir.glob("*.fasta"))
    assert list(settings.region_dir.glob("*.fasta"))
