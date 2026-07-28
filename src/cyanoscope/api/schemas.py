"""Pydantic request and response models.

These are the contract the web UI is written against; every field carries a
description so the generated OpenAPI page is usable on its own.
"""

from __future__ import annotations

from typing import Annotated, Any, Literal

from pydantic import BaseModel, Field, field_validator

from ..core.pairwise import PairwiseMethod
from ..core.scoring import MATRICES

MatrixName = Literal["EDNAFULL", "SIMPLE", "TRANSITION"]
Sequence = Annotated[str, Field(min_length=1, description="Raw nucleotide sequence, no header")]


class ScoringConfig(BaseModel):
    """Shared scoring parameters."""

    matrix: MatrixName = Field("EDNAFULL", description="Substitution matrix name")
    gap_open: float = Field(
        10.0, ge=0, le=100, description="Penalty for the first residue of a gap"
    )
    gap_extend: float = Field(0.5, ge=0, le=100, description="Penalty for each further gap residue")

    @field_validator("matrix")
    @classmethod
    def known_matrix(cls, v: str) -> str:
        if v.upper() not in MATRICES:
            raise ValueError(f"unknown matrix; choose one of {sorted(MATRICES)}")
        return v.upper()


class SequenceInput(BaseModel):
    """A sequence supplied either inline or by reference to a bundled dataset."""

    name: str = Field("sequence", max_length=200)
    seq: Sequence


class PairwiseRequest(BaseModel):
    query: Sequence
    target: Sequence
    method: PairwiseMethod = Field(
        "needleman-wunsch",
        description="needleman-wunsch (global), smith-waterman (local), semiglobal, or glocal",
    )
    scoring: ScoringConfig = ScoringConfig()
    query_name: str = "query"
    target_name: str = "target"


class PairwiseResponse(BaseModel):
    score: float
    bit_score: float
    e_value: float
    identity: float
    gap_fraction: float
    length: int
    matches: int
    mismatches: int
    cigar: str
    query_aligned: str
    target_aligned: str
    query_start: int
    query_end: int
    target_start: int
    target_end: int
    formatted: str = Field(description="BLAST-style rendered alignment block")
    elapsed_ms: float


class MSARequest(BaseModel):
    sequences: list[SequenceInput] = Field(min_length=2, max_length=50)
    method: Literal["progressive", "star"] = "progressive"
    guide: Literal["upgma", "nj"] = "upgma"
    scoring: ScoringConfig = ScoringConfig()


class MSAResponse(BaseModel):
    names: list[str]
    rows: list[str]
    length: int
    depth: int
    sum_of_pairs: float
    consensus: str
    method: str
    clustal: str
    guide_tree_newick: str | None
    elapsed_ms: float


class SearchRequest(BaseModel):
    query: Sequence = Field(description="The gene or motif to look for")
    target: Sequence = Field(description="The genome or contig to search")
    seed_k: int = Field(11, ge=6, le=24, description="Exact-match seed length")
    max_hits: int = Field(10, ge=1, le=100)
    min_identity: float = Field(0.65, ge=0.0, le=1.0)
    e_cutoff: float = Field(1e-3, gt=0)
    both_strands: bool = True
    scoring: ScoringConfig = ScoringConfig()


class HitModel(BaseModel):
    target_start: int
    target_end: int
    query_start: int
    query_end: int
    strand: str
    score: float
    bit_score: float
    e_value: float
    identity: float
    length: int
    seeds: int
    query_aligned: str
    target_aligned: str


class SearchResponse(BaseModel):
    hits: list[HitModel]
    query_length: int
    target_length: int
    elapsed_ms: float


class SketchRequest(BaseModel):
    sequences: list[SequenceInput] = Field(min_length=2, max_length=20)
    k: int = Field(21, ge=7, le=32)
    sketch_size: int = Field(5000, ge=100, le=50000)


class ComparisonModel(BaseModel):
    a: str
    b: str
    jaccard: float
    shared_hashes: int
    sketch_size: int
    mash_distance: float
    ani: float
    saturated: bool
    verdict: str


class SketchResponse(BaseModel):
    comparisons: list[ComparisonModel]
    names: list[str]
    distance_matrix: list[list[float]]
    elapsed_ms: float


class PhylogenyRequest(BaseModel):
    sequences: list[SequenceInput] = Field(min_length=3, max_length=50)
    method: Literal["nj", "upgma"] = "nj"
    distance: Literal["jukes-cantor", "kimura-2p", "identity", "mash"] = "jukes-cantor"
    align_first: bool = Field(True, description="Build an MSA before computing distances")
    bootstrap: int = Field(0, ge=0, le=500, description="Bootstrap replicates; 0 disables")


class PhylogenyResponse(BaseModel):
    newick: str
    ascii: str
    tree: dict[str, Any]
    names: list[str]
    distance_matrix: list[list[float]]
    fit_r_squared: float | None
    alignment: MSAResponse | None
    elapsed_ms: float


class MotifRequest(BaseModel):
    sites: list[str] = Field(min_length=2, description="Equal-length aligned sites")
    background: list[float] | None = Field(None, description="A, C, G, T frequencies")
    pseudocount: float | None = None


class MotifResponse(BaseModel):
    width: int
    n_sites: int
    consensus: str
    degenerate_consensus: str
    total_information_bits: float
    information_content: list[float]
    log_odds: list[list[float]]
    probabilities: list[list[float]]
    logo: list[dict[str, Any]]
    alphabet: list[str]


class ScanRequest(BaseModel):
    sites: list[str] = Field(min_length=2)
    target: Sequence
    p_value: float = Field(1e-4, gt=0, lt=1)
    both_strands: bool = True
    max_hits: int = Field(200, ge=1, le=5000)


class ScanHit(BaseModel):
    position: int
    end: int
    strand: str
    score: float
    sequence: str


class ScanResponse(BaseModel):
    hits: list[ScanHit]
    threshold: float
    consensus: str
    elapsed_ms: float


class ConservationRequest(BaseModel):
    rows: list[str] = Field(min_length=2, description="Aligned rows, all the same length")
    min_posterior: float = Field(0.9, ge=0, le=1)
    min_length: int = Field(10, ge=1)
    window: int = Field(20, ge=1, le=500)


class RegionModel(BaseModel):
    start: int
    end: int
    length: int
    mean_information: float
    mean_posterior: float
    consensus: str


class ConservationResponse(BaseModel):
    length: int
    consensus: str
    entropy: list[float]
    information: list[float]
    posterior: list[float]
    gap_fraction: list[float]
    identity: list[float]
    smoothed_information: list[float]
    regions: list[RegionModel]
    elapsed_ms: float


class HMMRequest(BaseModel):
    rows: list[str] = Field(min_length=2, description="Aligned rows used to train the model")
    match_threshold: float = Field(0.5, ge=0, le=1)
    pseudocount: float = Field(1.0, ge=0)
    score: list[str] | None = Field(
        None, description="Optional sequences to score against the model"
    )


class HMMScore(BaseModel):
    sequence_index: int
    forward_bits: float
    viterbi_bits: float
    path: str


class HMMResponse(BaseModel):
    length: int
    consensus: str
    match_columns: list[int]
    match_emissions: list[list[float]]
    transitions: list[dict[str, Any]]
    scores: list[HMMScore]
    alphabet: list[str]
    elapsed_ms: float


class GenomeRequest(BaseModel):
    seq: Sequence
    window: int = Field(10000, ge=100, le=1_000_000)
    find_orfs: bool = False
    min_orf_aa: int = Field(100, ge=10, le=5000)


class ORFModel(BaseModel):
    start: int
    end: int
    strand: str
    frame: int
    length_nt: int
    length_aa: int
    protein: str


class GenomeResponse(BaseModel):
    length: int
    gc_content: float
    composition: dict[str, Any]
    skew_positions: list[int]
    skew: list[float]
    cumulative_skew: list[float]
    gc_windows: list[float]
    origin: int
    terminus: int
    skew_strength: float
    skew_confident: bool
    orfs: list[ORFModel]
    elapsed_ms: float


class DatasetSequence(BaseModel):
    id: str
    name: str
    description: str
    length: int


class Dataset(BaseModel):
    key: str
    label: str
    description: str
    sequences: list[DatasetSequence]


class GenomeInfo(BaseModel):
    accession: str
    organism: str
    short_name: str
    notes: str
    available: bool
    length: int | None
    is_region: bool = False
    """True when only the committed 250 kb demo region is being served."""
    full_length: int = 0


class HealthResponse(BaseModel):
    status: str
    version: str
    genomes_available: int
    fixtures_available: int
