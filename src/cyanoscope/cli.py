"""Command line interface.

Every command accepts either a literal sequence or a path to a FASTA file, so the
same invocation works for a quick test and for a real genome.
"""

from __future__ import annotations

from pathlib import Path
from typing import Annotated

import numpy as np
import typer
from rich.console import Console
from rich.progress import Progress, SpinnerColumn, TextColumn
from rich.table import Table

from . import __version__
from .config import get_settings
from .core import chain, conservation, genomics, hmm, msa, pssm, sketch, stats
from .core.pairwise import METHOD_TO_MODE, PairwiseMethod, align
from .core.scoring import AlignmentParams
from .io import fasta, ncbi

app = typer.Typer(
    name="cyanoscope",
    help="Comparative genomics for cyanobacterial genomes.",
    no_args_is_help=True,
    add_completion=False,
)
console = Console()


def _load(value: str, *, limit: int | None = None) -> list[fasta.Record]:
    """Interpret an argument as a FASTA path or as a literal sequence."""
    path = Path(value)
    if path.exists():
        records = fasta.read(path, limit=limit)
        if not records:
            raise typer.BadParameter(f"{value} contains no FASTA records")
        return records
    cleaned = "".join(value.split()).upper()
    if not cleaned or set(cleaned) - set("ACGTUNRYSWKMBDHV-"):
        raise typer.BadParameter(f"{value!r} is neither an existing file nor a nucleotide sequence")
    return [fasta.Record(id="input", description="", seq=cleaned)]


def _one(value: str) -> fasta.Record:
    return _load(value, limit=1)[0]


def _params(matrix: str, gap_open: float, gap_extend: float) -> AlignmentParams:
    return AlignmentParams.named(matrix, gap_open, gap_extend)


@app.command()
def version() -> None:
    """Print the version."""
    console.print(f"cyanoscope {__version__}")


@app.command(name="align")
def align_(
    query: Annotated[str, typer.Argument(help="Sequence or FASTA path")],
    target: Annotated[str, typer.Argument(help="Sequence or FASTA path")],
    method: Annotated[PairwiseMethod, typer.Option(help="Alignment mode")] = "needleman-wunsch",
    matrix: Annotated[str, typer.Option(help="EDNAFULL, SIMPLE or TRANSITION")] = "EDNAFULL",
    gap_open: Annotated[float, typer.Option(help="First-residue gap penalty")] = 10.0,
    gap_extend: Annotated[float, typer.Option(help="Per-residue gap extension penalty")] = 0.5,
    width: Annotated[int, typer.Option(help="Alignment display width")] = 70,
) -> None:
    """Align two sequences optimally under affine gap penalties."""
    q, t = _one(query), _one(target)
    params = _params(matrix, gap_open, gap_extend)
    result = align(q.seq, t.seq, params, mode=METHOD_TO_MODE[method])
    ka = stats.calibrate_gapped(params)
    console.print(result.format(width=width, query_name=q.id[:14], target_name=t.id[:14]))
    console.print(
        f"[dim]bit score {ka.bit_score(result.score):.1f}  "
        f"E-value {ka.e_value(result.score, len(q.seq) * len(t.seq)):.2e}  "
        f"CIGAR {result.cigar[:80]}[/dim]"
    )


@app.command()
def search(
    query: Annotated[str, typer.Argument(help="Gene sequence or FASTA path")],
    target: Annotated[str, typer.Argument(help="Genome sequence or FASTA path")],
    seed_k: Annotated[int, typer.Option(help="Exact-match seed length")] = 11,
    max_hits: Annotated[int, typer.Option()] = 10,
    min_identity: Annotated[float, typer.Option(help="Reject hits below this identity")] = 0.65,
    show_alignment: Annotated[bool, typer.Option(help="Print the best alignment")] = False,
) -> None:
    """Find a gene inside a genome by seed-and-extend homology search."""
    queries = _load(query)
    genome = _one(target)

    for q in queries:
        with Progress(
            SpinnerColumn(), TextColumn("{task.description}"), console=console, transient=True
        ) as bar:
            bar.add_task(f"searching {len(genome.seq):,} bp for {q.id}...", total=None)
            hits = chain.search(
                q.seq, genome.seq, k=seed_k, max_hits=max_hits, min_identity=min_identity
            )

        table = Table(title=f"{q.id} vs {genome.id}", title_style="bold")
        for column in ("strand", "start", "end", "length", "identity", "bits", "E-value", "seeds"):
            table.add_column(column, justify="right")
        for hit in hits:
            table.add_row(
                hit.strand,
                f"{hit.target_start:,}",
                f"{hit.target_end:,}",
                str(hit.length),
                f"{hit.identity:.1%}",
                f"{hit.bit_score:.0f}",
                f"{hit.e_value:.1e}",
                str(hit.seeds),
            )
        console.print(table)
        if not hits:
            console.print(
                "[yellow]No significant hits.[/yellow] Try --min-identity 0.5 or --seed-k 9."
            )
        elif show_alignment:
            console.print(
                hits[0].alignment.format(query_name=q.id[:14], target_name=genome.id[:14])
            )


@app.command(name="msa")
def msa_(
    source: Annotated[str, typer.Argument(help="FASTA path with two or more sequences")],
    method: Annotated[str, typer.Option(help="progressive or star")] = "progressive",
    out: Annotated[Path | None, typer.Option(help="Write the alignment as FASTA")] = None,
    clustal: Annotated[bool, typer.Option(help="Print CLUSTAL block format")] = True,
) -> None:
    """Align many sequences."""
    records = _load(source)
    if len(records) < 2:
        raise typer.BadParameter("need at least two sequences")
    names = [r.description.split(" | ")[0] if r.description else r.id for r in records]
    result = msa.align([r.seq for r in records], names, method=method)  # type: ignore[arg-type]
    if clustal:
        console.print(result.to_clustal())
    console.print(
        f"[dim]{result.depth} sequences, {result.length} columns, "
        f"sum-of-pairs {result.score:,.0f}, method {result.method}[/dim]"
    )
    if out:
        out.write_text(result.to_fasta())
        console.print(f"[green]wrote {out}[/green]")


@app.command(name="tree")
def build_tree(
    source: Annotated[str, typer.Argument(help="FASTA path with three or more sequences")],
    method: Annotated[str, typer.Option(help="nj or upgma")] = "nj",
    distance: Annotated[
        str, typer.Option(help="jukes-cantor, kimura-2p or identity")
    ] = "jukes-cantor",
    bootstrap: Annotated[int, typer.Option(help="Bootstrap replicates (0 disables)")] = 0,
    newick_out: Annotated[Path | None, typer.Option(help="Write the tree in Newick format")] = None,
) -> None:
    """Build a phylogenetic tree from a marker gene alignment."""
    from .api import analysis, schemas

    records = _load(source)
    if len(records) < 3:
        raise typer.BadParameter("need at least three sequences to build a tree")

    request = schemas.PhylogenyRequest(
        sequences=[
            schemas.SequenceInput(
                name=(r.description.split(" | ")[0] if r.description else r.id)[:40], seq=r.seq
            )
            for r in records
        ],
        method=method,
        distance=distance,
        bootstrap=bootstrap,
    )
    with Progress(
        SpinnerColumn(), TextColumn("{task.description}"), console=console, transient=True
    ) as bar:
        bar.add_task("aligning and building tree...", total=None)
        result = analysis.run_phylogeny(request)

    matrix = Table(title=f"{distance} distances", title_style="bold")
    matrix.add_column("")
    for name in result.names:
        matrix.add_column(name[:11], justify="right")
    for i, name in enumerate(result.names):
        matrix.add_row(name[:24], *[f"{v:.4f}" for v in result.distance_matrix[i]])
    console.print(matrix)
    console.print()
    console.print(result.ascii)
    console.print()
    console.print(f"[dim]tree fit R² = {result.fit_r_squared}[/dim]")
    console.print(f"[dim]{result.newick}[/dim]")
    if newick_out:
        newick_out.write_text(result.newick + "\n")
        console.print(f"[green]wrote {newick_out}[/green]")


@app.command()
def genome(
    source: Annotated[str, typer.Argument(help="Genome FASTA path")],
    window: Annotated[int, typer.Option(help="Window size for GC and skew")] = 20_000,
    orfs: Annotated[bool, typer.Option(help="Also find open reading frames")] = False,
    min_orf_aa: Annotated[int, typer.Option()] = 100,
) -> None:
    """Composition, GC skew and replication origin for one genome."""
    record = _one(source)
    comp = genomics.composition(record.seq)
    skew = genomics.gc_skew(record.seq, window=window)

    table = Table(title=record.description[:70] or record.id, title_style="bold")
    table.add_column("metric")
    table.add_column("value", justify="right")
    table.add_row("length", f"{comp.length:,} bp")
    table.add_row("GC content", f"{comp.gc_content:.2%}")
    table.add_row("ambiguous bases", f"{comp.ambiguous:,}")
    table.add_row("skew strength", f"{skew.strength:.1f}x random walk")
    if skew.confident:
        table.add_row("predicted oriC", f"{skew.origin:,}")
        table.add_row("predicted terminus", f"{skew.terminus:,}")
    else:
        table.add_row("replication origin", "[yellow]not resolvable[/yellow] (weak skew)")
    console.print(table)

    if orfs:
        with Progress(
            SpinnerColumn(), TextColumn("{task.description}"), console=console, transient=True
        ) as bar:
            bar.add_task("scanning six reading frames...", total=None)
            found = genomics.find_orfs(record.seq, min_length_aa=min_orf_aa)
        console.print(f"\n[bold]{len(found):,} ORFs[/bold] of at least {min_orf_aa} codons")
        orf_table = Table()
        for column in ("start", "end", "strand", "frame", "aa", "protein (first 40)"):
            orf_table.add_column(column, justify="right")
        for orf in found[:15]:
            orf_table.add_row(
                f"{orf.start:,}",
                f"{orf.end:,}",
                orf.strand,
                str(orf.frame),
                str(orf.length_aa),
                orf.protein[:40],
            )
        console.print(orf_table)


@app.command()
def compare(
    sources: Annotated[list[str], typer.Argument(help="Two or more genome FASTA paths")],
    k: Annotated[int, typer.Option(help="k-mer size for sketching")] = 21,
    sketch_size: Annotated[int, typer.Option()] = 5000,
) -> None:
    """Compare whole genomes by MinHash sketching and estimate ANI."""
    if len(sources) < 2:
        raise typer.BadParameter("need at least two genomes")
    sketches = []
    with Progress(
        SpinnerColumn(), TextColumn("{task.description}"), console=console, transient=True
    ) as bar:
        task = bar.add_task("sketching...", total=None)
        for source in sources:
            record = _one(source)
            label = ncbi.GENOMES_BY_ACCESSION.get(record.id)
            name = label.short_name if label else record.id
            bar.update(task, description=f"sketching {name}...")
            sketches.append(sketch.sketch(record.seq, name=name, k=k, size=sketch_size))

    table = Table(title="Average nucleotide identity", title_style="bold")
    table.add_column("")
    for s in sketches:
        table.add_column(s.name[:11], justify="right")
    for a in sketches:
        row = [a.name[:24]]
        for b in sketches:
            if a is b:
                row.append("[dim]—[/dim]")
                continue
            result = sketch.compare(a, b)
            row.append("[yellow]saturated[/yellow]" if result.saturated else f"{result.ani:.1f}%")
        table.add_row(*row)
    console.print(table)
    console.print(
        "[dim]'saturated' means the genomes share too few k-mers for the estimate to "
        "mean anything (below ~80% ANI). Use a marker gene tree for relationships "
        "that deep: cyanoscope tree data/fixtures/16S_rRNA.fasta[/dim]"
    )


@app.command()
def motif(
    source: Annotated[str, typer.Argument(help="FASTA of equal-length aligned sites")],
    scan_target: Annotated[
        str | None, typer.Option(help="Also scan this sequence for matches")
    ] = None,
    p_value: Annotated[float, typer.Option()] = 1e-4,
) -> None:
    """Build a PSSM from aligned sites and optionally scan a sequence with it."""
    sites = [r.seq for r in _load(source)]
    matrix = pssm.build(sites)
    console.print(f"[bold]consensus[/bold]  {matrix.consensus()}")
    console.print(f"[bold]degenerate[/bold] {matrix.degenerate_consensus()}")
    console.print(
        f"[bold]information[/bold] {matrix.total_information():.2f} bits over {matrix.width} positions\n"
    )

    logo = Table(title="information content per position")
    logo.add_column("pos", justify="right")
    logo.add_column("bits", justify="right")
    logo.add_column("")
    for i, bits in enumerate(matrix.information_content()):
        logo.add_row(str(i + 1), f"{bits:.2f}", "█" * round(bits * 20))
    console.print(logo)

    if scan_target:
        target = _one(scan_target)
        hits = pssm.scan(matrix, target.seq, p_value=p_value)
        console.print(f"\n[bold]{len(hits)} matches[/bold] in {target.id} at p < {p_value}")
        for hit in hits[:20]:
            console.print(
                f"  {hit.strand} {hit.position:>10,}  {hit.sequence}  score {hit.score:6.2f}"
            )


@app.command(name="hmm")
def build_hmm(
    source: Annotated[str, typer.Argument(help="FASTA of an existing alignment")],
    score: Annotated[
        list[str] | None, typer.Option(help="Sequences or FASTA paths to score")
    ] = None,
) -> None:
    """Train a profile HMM on an alignment and score sequences against it."""
    rows = [r.seq for r in _load(source)]
    if len({len(r) for r in rows}) != 1:
        console.print("[yellow]Input is not aligned; aligning first.[/yellow]")
        rows = msa.align(rows).rows
    model = hmm.build(rows)
    console.print(f"[bold]model length[/bold] {model.length} match states")
    console.print(f"[bold]consensus[/bold] {model.consensus}\n")

    for item in score or []:
        for record in _load(item):
            decoded = hmm.viterbi(model, record.seq)
            forward = hmm.forward(model, record.seq)
            verdict = "[green]match[/green]" if forward > 0 else "[red]not a member[/red]"
            console.print(
                f"{record.id[:30]:30s} forward {forward:8.2f} bits  viterbi {decoded.log_odds:8.2f}  {verdict}"
            )


@app.command()
def conserve(
    source: Annotated[str, typer.Argument(help="FASTA of an alignment")],
    min_posterior: Annotated[float, typer.Option()] = 0.9,
    min_length: Annotated[int, typer.Option()] = 10,
) -> None:
    """Find conserved regions in an alignment."""
    rows = [r.seq for r in _load(source)]
    if len({len(r) for r in rows}) != 1:
        console.print("[yellow]Input is not aligned; aligning first.[/yellow]")
        rows = msa.align(rows).rows
    profile = conservation.profile(rows)
    regions = conservation.conserved_regions(
        profile, min_posterior=min_posterior, min_length=min_length
    )
    console.print(
        f"[bold]{len(regions)} conserved regions[/bold] "
        f"(posterior >= {min_posterior}, length >= {min_length}) "
        f"across {profile.length} columns\n"
    )
    if not regions:
        best = float(np.max(profile.posterior)) if profile.length else 0.0
        console.print(
            f"[dim]Highest column posterior is {best:.2f}. With few sequences the "
            f"posterior is capped by the evidence available -- try "
            f"--min-posterior {max(best - 0.05, 0.5):.2f}.[/dim]"
        )
    table = Table()
    for column in ("start", "end", "length", "bits", "posterior", "consensus"):
        table.add_column(column, justify="right")
    for region in regions[:25]:
        table.add_row(
            str(region.start),
            str(region.end),
            str(region.length),
            f"{region.mean_information:.2f}",
            f"{region.mean_posterior:.3f}",
            region.consensus[:40],
        )
    if regions:
        console.print(table)


@app.command()
def fetch(
    accession: Annotated[
        str | None, typer.Argument(help="Accession; omit to fetch the whole panel")
    ] = None,
    force: Annotated[bool, typer.Option(help="Re-download files that already exist")] = False,
) -> None:
    """Download genomes from NCBI into data/genomes."""
    settings = get_settings()
    specs = (
        (ncbi.GENOMES_BY_ACCESSION[accession],)
        if accession and accession in ncbi.GENOMES_BY_ACCESSION
        else ncbi.GENOMES
        if not accession
        else (ncbi.GenomeSpec(accession=accession, organism=accession, short_name=accession),)
    )
    with Progress(SpinnerColumn(), TextColumn("{task.description}"), console=console) as bar:
        task = bar.add_task("starting...", total=None)
        for spec, path, downloaded in ncbi.download_genomes(
            settings.genome_dir, specs, api_key=settings.ncbi_api_key, force=force
        ):
            size = path.stat().st_size / 1e6
            state = "downloaded" if downloaded else "already present"
            bar.update(task, description=f"{spec.short_name}: {state} ({size:.1f} MB)")
            console.print(
                f"[green]{spec.short_name:26s}[/green] {state:16s} {size:6.1f} MB  {path}"
            )


@app.command()
def serve(
    host: Annotated[str, typer.Option()] = "127.0.0.1",
    port: Annotated[int, typer.Option()] = 8000,
    reload: Annotated[bool, typer.Option(help="Reload on source changes")] = False,
) -> None:
    """Run the API server."""
    import uvicorn

    uvicorn.run("cyanoscope.api.main:app", host=host, port=port, reload=reload)


@app.command()
def demo() -> None:
    """Run the analyses shown in the README, against the bundled marker genes."""
    settings = get_settings()
    fixture = settings.fixture_dir / "16S_rRNA.fasta"
    if not fixture.exists():
        console.print("[red]Marker gene fixtures are missing.[/red] Run `make data` first.")
        raise typer.Exit(1)

    console.rule("[bold]1. 16S rRNA phylogeny of the panel")
    build_tree(str(fixture), method="nj", distance="jukes-cantor", bootstrap=0, newick_out=None)

    console.rule("[bold]2. nifH presence/absence")
    nif = settings.fixture_dir / "nifH.fasta"
    if nif.exists():
        found = [r.description.split(" | ")[0] for r in fasta.read(nif)]
        console.print(
            f"nifH (nitrogenase) recovered from [bold]{len(found)}[/bold] of 5 genomes: "
            f"{', '.join(found)}"
        )
        console.print(
            "[dim]Correct: Nostoc 7120 is the only nitrogen fixer in this panel. The "
            "other four are not diazotrophs and genuinely lack the gene.[/dim]"
        )

    console.rule("[bold]3. Whole-genome composition")
    genomes = sorted(settings.genome_dir.glob("*.fasta"))
    if not genomes:
        console.print(
            "[yellow]No genomes downloaded.[/yellow] Run `cyanoscope fetch` for this section."
        )
        return
    table = Table()
    for column in ("genome", "length", "GC", "skew strength", "oriC"):
        table.add_column(column, justify="right")
    for path in genomes:
        record = fasta.read(path, limit=1)[0]
        spec = ncbi.GENOMES_BY_ACCESSION.get(path.stem)
        comp = genomics.composition(record.seq)
        skew = genomics.gc_skew(record.seq, window=20_000)
        table.add_row(
            (spec.short_name if spec else path.stem)[:24],
            f"{comp.length:,}",
            f"{comp.gc_content:.1%}",
            f"{skew.strength:.1f}x",
            f"{skew.origin:,}" if skew.confident else "[yellow]weak skew[/yellow]",
        )
    console.print(table)


if __name__ == "__main__":
    app()
