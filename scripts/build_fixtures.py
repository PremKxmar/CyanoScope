#!/usr/bin/env python3
"""Extract marker genes from the downloaded genomes into committed test fixtures.

Run this after ``make data``. It uses the seed-and-extend search to locate each
marker in every genome, so the fixtures are derived from the real assemblies
rather than pasted in from somewhere. The results are small enough to commit,
which is what lets the test suite and the demo run with no network access.

Usage::

    python scripts/build_fixtures.py [--force]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from cyanoscope.core import chain  # noqa: E402
from cyanoscope.io import fasta, ncbi  # noqa: E402

GENOME_DIR = ROOT / "data" / "genomes"
FIXTURE_DIR = ROOT / "data" / "fixtures"

#: Reference sequences used to locate each marker, pinned by accession. Every one
#: comes from an organism *outside* this project's five genomes, so a successful
#: extraction is genuine homology detection rather than an exact self-match.
MARKERS = {
    "16S_rRNA": (
        "NR_024570.1",
        "16S ribosomal RNA",
        "Universal phylogenetic marker (E. coli reference)",
    ),
    "psbA": (
        "KC493138.1",
        "Photosystem II D1 protein",
        "Core of the oxygen-evolving reaction centre",
    ),
    "rbcL": (
        "MZ826140.1",
        "RuBisCO large subunit",
        "Carbon fixation; the most abundant enzyme on Earth",
    ),
    "nifH": (
        "MW562852.1",
        "Nitrogenase iron protein",
        "Present only in nitrogen fixers -- a presence/absence test",
    ),
}


def load_reference(name: str, api_key: str | None) -> str | None:
    accession, _, _ = MARKERS[name]
    return fasta.read(ncbi.fetch(accession, api_key=api_key))[0].seq


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--force", action="store_true", help="rebuild fixtures that already exist")
    parser.add_argument("--api-key", default=None, help="NCBI API key (raises the rate limit)")
    args = parser.parse_args()

    FIXTURE_DIR.mkdir(parents=True, exist_ok=True)
    genomes = sorted(GENOME_DIR.glob("*.fasta"))
    if not genomes:
        print("No genomes found. Run `make data` first.", file=sys.stderr)
        return 1

    loaded = {}
    for path in genomes:
        accession = path.stem
        spec = ncbi.GENOMES_BY_ACCESSION.get(accession)
        loaded[accession] = (spec.short_name if spec else accession, fasta.read(path)[0].seq)

    for marker in MARKERS:
        out_path = FIXTURE_DIR / f"{marker}.fasta"
        if out_path.exists() and not args.force:
            print(f"{marker}: exists, skipping (use --force to rebuild)")
            continue

        reference = load_reference(marker, args.api_key)
        if not reference:
            print(f"{marker}: could not fetch reference, skipping", file=sys.stderr)
            continue
        print(f"{marker}: reference {len(reference)} bp")

        records = []
        for accession, (label, genome) in loaded.items():
            hits = chain.search(reference, genome, max_hits=1, min_identity=0.6)
            if not hits:
                print(f"  {label:26s} not found")
                continue
            hit = hits[0]
            region = genome[hit.target_start : hit.target_end]
            if hit.strand == "-":
                from cyanoscope.core.alphabet import reverse_complement

                region = reverse_complement(region)
            print(f"  {label:26s} {len(region):>5} bp  {hit.identity:.1%} id  E={hit.e_value:.1e}")
            records.append(
                fasta.Record(
                    id=f"{accession}_{marker}",
                    description=(
                        f"{label} | {MARKERS[marker][1]} | "
                        f"{hit.target_start}-{hit.target_end}({hit.strand}) | "
                        f"{hit.identity:.1%} id to {MARKERS[marker][0]}"
                    ),
                    seq=region,
                )
            )

        if records:
            out_path.write_text(fasta.to_string(records))
            print(f"  -> wrote {out_path.relative_to(ROOT)} ({len(records)} sequences)")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
