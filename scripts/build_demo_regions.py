#!/usr/bin/env python3
"""Extract a demo region from each genome, containing a real rRNA operon.

The deployed instance has no genomes: they are 18 MB, fetched from NCBI on
demand, and a free-tier container has an ephemeral filesystem. Without something
committed, every genome-scale tool in the web UI is dead on the hosted site.

These regions are ~250 kb slices centred on a ribosomal RNA operon, so the
search and genome-analysis tools have real, biologically meaningful sequence to
work on out of the box. Total committed size is about 1.2 MB.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "src"))

from cyanoscope.core import chain  # noqa: E402
from cyanoscope.io import fasta, ncbi  # noqa: E402

GENOME_DIR = ROOT / "data" / "genomes"
OUT = ROOT / "data" / "regions"
HALF_WINDOW = 125_000


def main() -> int:
    genomes = sorted(GENOME_DIR.glob("*.fasta"))
    if not genomes:
        print("No genomes found. Run `make data` first.", file=sys.stderr)
        return 1

    reference = fasta.read(ROOT / "data" / "fixtures" / "16S_rRNA.fasta")[0].seq
    OUT.mkdir(parents=True, exist_ok=True)

    for path in genomes:
        accession = path.stem
        spec = ncbi.GENOMES_BY_ACCESSION.get(accession)
        label = spec.short_name if spec else accession
        genome = fasta.read(path)[0].seq

        hits = chain.search(reference, genome, max_hits=1, min_identity=0.6)
        if not hits:
            print(f"  {label:26s} no rRNA operon located, skipping", file=sys.stderr)
            continue

        centre = (hits[0].target_start + hits[0].target_end) // 2
        start = max(0, centre - HALF_WINDOW)
        end = min(len(genome), centre + HALF_WINDOW)
        region = genome[start:end]

        record = fasta.Record(
            id=f"{accession}_region",
            description=(
                f"{label} | demo region {start}-{end} of {len(genome)} bp | "
                f"contains a 16S rRNA operon at {hits[0].target_start}"
            ),
            seq=region,
        )
        out_path = OUT / f"{accession}.fasta"
        out_path.write_text(fasta.to_string([record]))
        print(f"  {label:26s} {len(region):>8,} bp  ->  {out_path.relative_to(ROOT)}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
