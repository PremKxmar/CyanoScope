"""Bundled datasets served to the UI so it has something to work with immediately.

Fixtures (marker genes, a few kilobases) are always available -- they are committed.
Genomes are only present once ``make data`` has downloaded them, so anything that
depends on them degrades gracefully rather than 500-ing.
"""

from __future__ import annotations

from functools import lru_cache
from pathlib import Path

from ..config import get_settings
from ..io import fasta, ncbi

DATASET_LABELS = {
    "16S_rRNA": (
        "16S ribosomal RNA",
        "The universal phylogenetic marker. Slow-evolving, present in every "
        "bacterium, and the basis of prokaryotic taxonomy.",
    ),
    "psbA": (
        "psbA (Photosystem II D1)",
        "Core subunit of the water-splitting reaction centre. Present in all "
        "cyanobacteria and, by descent, in every chloroplast.",
    ),
    "rbcL": (
        "rbcL (RuBisCO large subunit)",
        "Carbon fixation. RuBisCO is generally reckoned the most abundant enzyme on the planet.",
    ),
    "nifH": (
        "nifH (Nitrogenase iron protein)",
        "Nitrogen fixation. Only present in diazotrophs -- of the five genomes "
        "here, only Nostoc 7120 carries it.",
    ),
}


@lru_cache
def list_fixtures() -> list[dict[str, object]]:
    """Marker gene datasets, read once and cached."""
    settings = get_settings()
    out: list[dict[str, object]] = []
    for path in sorted(settings.fixture_dir.glob("*.fasta")):
        key = path.stem
        label, description = DATASET_LABELS.get(key, (key, ""))
        records = fasta.read(path)
        out.append(
            {
                "key": key,
                "label": label,
                "description": description,
                "sequences": [
                    {
                        "id": r.id,
                        "name": r.description.split(" | ")[0] if r.description else r.id,
                        "description": r.description,
                        "length": len(r.seq),
                    }
                    for r in records
                ],
            }
        )
    return out


@lru_cache
def load_fixture(key: str) -> list[fasta.Record]:
    """Load one marker gene dataset by key."""
    settings = get_settings()
    path = settings.fixture_dir / f"{key}.fasta"
    if not path.exists():
        raise KeyError(f"unknown dataset {key!r}; available: {[d['key'] for d in list_fixtures()]}")
    return fasta.read(path)


def _resolve_genome_path(accession: str) -> tuple[Path, bool] | None:
    """Locate sequence for an accession, preferring the full genome over the region.

    Returns ``(path, is_region)``, or None when neither is present.
    """
    settings = get_settings()
    full = settings.genome_dir / f"{accession}.fasta"
    if full.exists() and full.stat().st_size > 0:
        return full, False
    region = settings.region_dir / f"{accession}.fasta"
    if region.exists() and region.stat().st_size > 0:
        return region, True
    return None


def list_genomes() -> list[dict[str, object]]:
    """Genome manifest, annotated with what this instance can actually serve."""
    out: list[dict[str, object]] = []
    for spec in ncbi.GENOMES:
        resolved = _resolve_genome_path(spec.accession)
        out.append(
            {
                "accession": spec.accession,
                "organism": spec.organism,
                "short_name": spec.short_name,
                "notes": spec.notes,
                "available": resolved is not None,
                "length": _sequence_length(str(resolved[0])) if resolved else None,
                "is_region": resolved[1] if resolved else False,
                "full_length": spec.length,
            }
        )
    return out


@lru_cache
def _sequence_length(path: str) -> int:
    """Total sequence length, counted without holding the file in memory."""
    total = 0
    with Path(path).open() as handle:
        for line in handle:
            if not line.startswith(">"):
                total += len(line.strip())
    return total


def load_genome(accession: str, max_length: int | None = None) -> fasta.Record:
    """Load a genome, falling back to its committed demo region."""
    resolved = _resolve_genome_path(accession)
    if resolved is None:
        raise KeyError(
            f"no sequence available for {accession!r}. Run `make data` (or "
            f"`cyanoscope fetch`) to retrieve the full genome from NCBI."
        )
    records = fasta.read(resolved[0], limit=1, max_length=max_length)
    if not records:
        raise KeyError(f"sequence file for {accession!r} is empty")
    return records[0]
