"""FastAPI application.

Every analysis endpoint is CPU-bound NumPy work, so each one runs in a worker
thread (FastAPI does this automatically for ``def`` handlers, which is why they
are deliberately *not* ``async def``) and is guarded by a semaphore. Without the
guard, a handful of concurrent whole-genome requests would saturate a free-tier
container's CPU and time out every other request including the health check.
"""

from __future__ import annotations

import asyncio
import logging
from collections.abc import Callable
from contextlib import asynccontextmanager
from typing import TYPE_CHECKING, TypeVar

from fastapi import Depends, FastAPI, HTTPException, Request
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import JSONResponse, PlainTextResponse

from .. import __version__
from ..config import Settings, get_settings
from ..io import fasta
from . import analysis, datasets, schemas

if TYPE_CHECKING:  # pragma: no cover
    from collections.abc import AsyncIterator

logger = logging.getLogger("cyanoscope")

T = TypeVar("T")

_semaphores: dict[asyncio.AbstractEventLoop, asyncio.Semaphore] = {}


def _get_semaphore() -> asyncio.Semaphore:
    """Concurrency guard for the running loop, created on first use.

    Keyed by event loop rather than built once at import: a semaphore binds to the
    loop that created it, and tests spin up a fresh loop per case. Creating it
    lazily also means the guard works when the app is mounted without its lifespan
    having run.
    """
    loop = asyncio.get_running_loop()
    if loop not in _semaphores:
        _semaphores[loop] = asyncio.Semaphore(get_settings().max_concurrent_jobs)
    return _semaphores[loop]


@asynccontextmanager
async def lifespan(app: FastAPI) -> AsyncIterator[None]:
    logger.info(
        "cyanoscope %s starting; %d genomes, %d marker datasets available",
        __version__,
        sum(1 for g in datasets.list_genomes() if g["available"]),
        len(datasets.list_fixtures()),
    )
    yield


app = FastAPI(
    title="CyanoScope API",
    version=__version__,
    lifespan=lifespan,
    description=(
        "Comparative genomics for cyanobacteria: affine-gap alignment, "
        "seed-and-extend homology search, MinHash sketching, progressive MSA, "
        "profile HMMs, motif discovery and phylogenetics."
    ),
    docs_url="/docs",
    openapi_url="/openapi.json",
)

app.add_middleware(
    CORSMiddleware,
    allow_origins=get_settings().origins,
    allow_credentials=False,
    allow_methods=["GET", "POST", "OPTIONS"],
    allow_headers=["*"],
)


async def _guarded(fn: Callable[[], T]) -> T:
    """Run CPU-bound work in a thread, bounded by the concurrency semaphore.

    Generic in the return type so each endpoint keeps its concrete response model
    rather than degrading to ``Any`` the moment it goes through the guard.
    """
    async with _get_semaphore():
        return await asyncio.to_thread(fn)


@app.exception_handler(ValueError)
async def value_error_handler(request: Request, exc: ValueError) -> JSONResponse:
    """Surface domain validation errors as 400s rather than 500s.

    The core modules raise ``ValueError`` with actionable messages ("all sites
    must be the same length; got [4, 5]"); losing those to a generic 500 would
    make the API much harder to use.
    """
    return JSONResponse(status_code=400, content={"detail": str(exc)})


@app.exception_handler(MemoryError)
async def memory_error_handler(request: Request, exc: MemoryError) -> JSONResponse:
    return JSONResponse(status_code=413, content={"detail": str(exc)})


@app.exception_handler(KeyError)
async def key_error_handler(request: Request, exc: KeyError) -> JSONResponse:
    return JSONResponse(status_code=404, content={"detail": str(exc).strip("'\"")})


def check_size(*sequences: str, settings: Settings) -> None:
    total = sum(len(s) for s in sequences)
    if total > settings.max_upload_bases:
        raise HTTPException(
            status_code=413,
            detail=(
                f"payload is {total:,} bases; this deployment accepts up to "
                f"{settings.max_upload_bases:,}. Use a region of the genome, or run "
                f"the CLI locally where no such limit applies."
            ),
        )


# --------------------------------------------------------------------------- #
# Metadata
# --------------------------------------------------------------------------- #


@app.get("/api/health", response_model=schemas.HealthResponse, tags=["meta"])
def health() -> schemas.HealthResponse:
    """Liveness probe, also reporting which data is present on this instance."""
    return schemas.HealthResponse(
        status="ok",
        version=__version__,
        genomes_available=sum(1 for g in datasets.list_genomes() if g["available"]),
        fixtures_available=len(datasets.list_fixtures()),
    )


@app.get("/api/datasets", response_model=list[schemas.Dataset], tags=["meta"])
def list_datasets() -> list[dict[str, object]]:
    """Marker gene datasets bundled with the deployment."""
    return datasets.list_fixtures()


@app.get("/api/datasets/{key}", response_class=PlainTextResponse, tags=["meta"])
def get_dataset(key: str) -> str:
    """Raw FASTA for one bundled dataset."""
    return fasta.to_string(datasets.load_fixture(key))


@app.get("/api/genomes", response_model=list[schemas.GenomeInfo], tags=["meta"])
def list_genomes() -> list[dict[str, object]]:
    """The genome manifest, with availability on this instance."""
    return datasets.list_genomes()


@app.get("/api/genomes/{accession}", response_class=PlainTextResponse, tags=["meta"])
def get_genome(accession: str, max_length: int | None = None) -> str:
    """FASTA for one downloaded genome, optionally truncated to ``max_length`` bases."""
    record = datasets.load_genome(accession, max_length=max_length)
    return fasta.to_string([record])


# --------------------------------------------------------------------------- #
# Analysis
# --------------------------------------------------------------------------- #


@app.post("/api/align/pairwise", response_model=schemas.PairwiseResponse, tags=["align"])
async def pairwise(
    request: schemas.PairwiseRequest, settings: Settings = Depends(get_settings)
) -> schemas.PairwiseResponse:
    """Optimal pairwise alignment under affine gap penalties.

    Exact Gotoh dynamic programming in all four modes -- no heuristics.
    """
    check_size(request.query, request.target, settings=settings)
    cells = (len(request.query) + 1) * (len(request.target) + 1)
    if cells > settings.max_alignment_cells:
        raise HTTPException(
            status_code=413,
            detail=(
                f"full alignment needs {cells:,} DP cells; this deployment allows "
                f"{settings.max_alignment_cells:,}. For a gene against a genome use "
                f"/api/search, which is seeded and runs in seconds."
            ),
        )
    return await _guarded(lambda: analysis.run_pairwise(request))


@app.post("/api/align/msa", response_model=schemas.MSAResponse, tags=["align"])
async def multiple_alignment(
    request: schemas.MSARequest, settings: Settings = Depends(get_settings)
) -> schemas.MSAResponse:
    """Multiple sequence alignment, progressive (default) or centre-star."""
    check_size(*[s.seq for s in request.sequences], settings=settings)
    return await _guarded(lambda: analysis.run_msa(request))


@app.post("/api/search", response_model=schemas.SearchResponse, tags=["search"])
async def search(
    request: schemas.SearchRequest, settings: Settings = Depends(get_settings)
) -> schemas.SearchResponse:
    """Find a gene inside a genome by seed-and-extend homology search.

    Indexes the query's k-mers, bins hits by diagonal, then runs exact alignment
    only in windows around promising loci -- BLAST's strategy, so a 1.5 kb gene
    against a 6 Mbp genome takes about a second.
    """
    check_size(request.query, request.target, settings=settings)
    return await _guarded(lambda: analysis.run_search(request))


@app.post("/api/sketch", response_model=schemas.SketchResponse, tags=["compare"])
async def sketch_compare(
    request: schemas.SketchRequest, settings: Settings = Depends(get_settings)
) -> schemas.SketchResponse:
    """Whole-genome comparison by MinHash sketching, with ANI estimates.

    Each comparison reports whether it saturated: below roughly 80% ANI too few
    k-mers survive for the estimate to carry information, and the response says
    so rather than returning a number that looks precise and is not.
    """
    check_size(*[s.seq for s in request.sequences], settings=settings)
    return await _guarded(lambda: analysis.run_sketch(request))


@app.post("/api/phylogeny", response_model=schemas.PhylogenyResponse, tags=["compare"])
async def phylogeny(
    request: schemas.PhylogenyRequest, settings: Settings = Depends(get_settings)
) -> schemas.PhylogenyResponse:
    """Build a phylogenetic tree, optionally with bootstrap support."""
    check_size(*[s.seq for s in request.sequences], settings=settings)
    return await _guarded(lambda: analysis.run_phylogeny(request))


@app.post("/api/motif/build", response_model=schemas.MotifResponse, tags=["motif"])
async def build_motif(request: schemas.MotifRequest) -> schemas.MotifResponse:
    """Build a PSSM from aligned sites, with sequence-logo heights."""
    return await _guarded(lambda: analysis.run_motif(request))


@app.post("/api/motif/scan", response_model=schemas.ScanResponse, tags=["motif"])
async def scan_motif(
    request: schemas.ScanRequest, settings: Settings = Depends(get_settings)
) -> schemas.ScanResponse:
    """Scan a sequence for motif occurrences above a p-value-derived threshold."""
    check_size(request.target, settings=settings)
    return await _guarded(lambda: analysis.run_scan(request))


@app.post("/api/conservation", response_model=schemas.ConservationResponse, tags=["analyse"])
async def conservation(request: schemas.ConservationRequest) -> schemas.ConservationResponse:
    """Per-column conservation: entropy, information content and Bayesian posterior."""
    return await _guarded(lambda: analysis.run_conservation(request))


@app.post("/api/hmm", response_model=schemas.HMMResponse, tags=["analyse"])
async def profile_hmm(request: schemas.HMMRequest) -> schemas.HMMResponse:
    """Train a profile HMM on an alignment and optionally score sequences against it."""
    return await _guarded(lambda: analysis.run_hmm(request))


@app.post("/api/genome", response_model=schemas.GenomeResponse, tags=["analyse"])
async def genome_analysis(
    request: schemas.GenomeRequest, settings: Settings = Depends(get_settings)
) -> schemas.GenomeResponse:
    """Composition, GC skew with origin prediction, and optional ORF finding."""
    check_size(request.seq, settings=settings)
    return await _guarded(lambda: analysis.run_genome(request))


@app.get("/", tags=["meta"])
def root() -> dict[str, str]:
    return {
        "name": "CyanoScope",
        "version": __version__,
        "docs": "/docs",
        "health": "/api/health",
    }
