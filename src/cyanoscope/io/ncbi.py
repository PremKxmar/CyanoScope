"""Fetch sequences from NCBI Entrez.

Genome FASTA files are tens of megabytes, which does not belong in a git
repository. The repo ships a manifest of accessions instead and this module
retrieves them on demand, so a clone stays small and the data provenance is an
accession number rather than "a file someone downloaded once".
"""

from __future__ import annotations

import time
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

import httpx

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

#: NCBI asks for no more than three requests per second without an API key.
#: Exceeding it gets an IP blocked, so the delay is not optional politeness.
MIN_INTERVAL = 0.34

_last_request = 0.0


@dataclass(frozen=True, slots=True)
class GenomeSpec:
    """One entry from the genome manifest."""

    accession: str
    organism: str
    short_name: str
    notes: str = ""
    length: int = 0
    """Published assembly length, for reporting when the file is not present."""

    @property
    def filename(self) -> str:
        return f"{self.accession}.fasta"


#: The five genomes this project was built around. Chosen to span the phylum:
#: a model unicellular strain, a filamentous nitrogen-fixer with differentiated
#: cells, the smallest and most abundant photosynthetic organism on Earth, and a
#: fast-growing freshwater strain.
GENOMES: tuple[GenomeSpec, ...] = (
    GenomeSpec(
        accession="NC_000911.1",
        length=3573470,
        organism="Synechocystis sp. PCC 6803",
        short_name="Synechocystis 6803",
        notes="The model cyanobacterium; first photosynthetic organism ever sequenced (1996).",
    ),
    GenomeSpec(
        accession="NC_003272.1",
        length=6413771,
        organism="Nostoc sp. PCC 7120",
        short_name="Nostoc 7120",
        notes="Filamentous; differentiates nitrogen-fixing heterocysts. Largest genome here.",
    ),
    GenomeSpec(
        accession="NC_005071.1",
        length=2410873,
        organism="Prochlorococcus marinus str. MIT 9313",
        short_name="Prochlorococcus MIT9313",
        notes="Streamlined open-ocean lineage; the most abundant photosynthetic cell on Earth.",
    ),
    GenomeSpec(
        accession="NC_006576.1",
        length=2696255,
        organism="Synechococcus elongatus PCC 6301",
        short_name="Synechococcus 6301",
        notes="Freshwater; classic circadian-clock model organism.",
    ),
    GenomeSpec(
        accession="CP182899.1",
        length=3122734,
        organism="Cyanobacterium sp. IPPAS B-1200",
        short_name="Cyanobacterium IPPAS",
        notes="Halotolerant strain of biotechnological interest.",
    ),
)

GENOMES_BY_ACCESSION = {g.accession: g for g in GENOMES}


def _throttle() -> None:
    global _last_request
    elapsed = time.monotonic() - _last_request
    if elapsed < MIN_INTERVAL:
        time.sleep(MIN_INTERVAL - elapsed)
    _last_request = time.monotonic()


def fetch(
    accession: str,
    *,
    start: int | None = None,
    end: int | None = None,
    api_key: str | None = None,
    timeout: float = 120.0,
) -> str:
    """Fetch one record as FASTA text.

    :param start: 1-based inclusive start coordinate; fetches a slice server-side
        rather than downloading a whole genome to read one gene.
    """
    params: dict[str, str | int] = {
        "db": "nuccore",
        "id": accession,
        "rettype": "fasta",
        "retmode": "text",
    }
    if start is not None:
        params["seq_start"] = start
    if end is not None:
        params["seq_stop"] = end
    if api_key:
        params["api_key"] = api_key

    _throttle()
    response = httpx.get(
        f"{EUTILS}/efetch.fcgi", params=params, timeout=timeout, follow_redirects=True
    )
    response.raise_for_status()
    text = response.text
    if not text.lstrip().startswith(">"):
        raise ValueError(f"NCBI did not return FASTA for {accession!r}: {text[:200]!r}")
    return text


def download_genomes(
    destination: Path,
    specs: tuple[GenomeSpec, ...] = GENOMES,
    *,
    api_key: str | None = None,
    force: bool = False,
) -> Iterator[tuple[GenomeSpec, Path, bool]]:
    """Download each genome to ``destination``, skipping files already present.

    Yields ``(spec, path, downloaded)`` as it goes, so a caller can show progress.
    """
    destination.mkdir(parents=True, exist_ok=True)
    for spec in specs:
        path = destination / spec.filename
        if path.exists() and not force and path.stat().st_size > 0:
            yield spec, path, False
            continue
        text = fetch(spec.accession, api_key=api_key)
        path.write_text(text)
        yield spec, path, True


def search(
    term: str, *, db: str = "nuccore", retmax: int = 10, api_key: str | None = None
) -> list[str]:
    """Run an Entrez search, returning matching UIDs."""
    params: dict[str, str | int] = {"db": db, "term": term, "retmax": retmax, "retmode": "json"}
    if api_key:
        params["api_key"] = api_key
    _throttle()
    response = httpx.get(
        f"{EUTILS}/esearch.fcgi", params=params, timeout=60.0, follow_redirects=True
    )
    response.raise_for_status()
    return list(response.json()["esearchresult"]["idlist"])
