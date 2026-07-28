"""The analysis layer: pure functions from request models to response models.

Kept separate from the HTTP routes so the same code paths are exercised by the
CLI and by unit tests without going through a web server.
"""

from __future__ import annotations

import time
from collections.abc import Callable
from typing import TypeVar

import numpy as np

from ..core import chain, conservation, genomics, hmm, msa, pssm, sketch, stats, tree
from ..core.alphabet import PROFILE_ALPHABET
from ..core.pairwise import METHOD_TO_MODE, align
from ..core.scoring import AlignmentParams
from . import schemas

T = TypeVar("T")


def _timed(fn: Callable[[], T]) -> tuple[T, float]:
    start = time.perf_counter()
    result = fn()
    return result, (time.perf_counter() - start) * 1000.0


def _params(scoring: schemas.ScoringConfig) -> AlignmentParams:
    return AlignmentParams.named(scoring.matrix, scoring.gap_open, scoring.gap_extend)


def run_pairwise(request: schemas.PairwiseRequest) -> schemas.PairwiseResponse:
    params = _params(request.scoring)
    mode = METHOD_TO_MODE[request.method]
    aln, elapsed = _timed(lambda: align(request.query, request.target, params, mode=mode))
    ka = stats.calibrate_gapped(params)
    search_space = len(request.query) * len(request.target)
    return schemas.PairwiseResponse(
        score=aln.score,
        bit_score=ka.bit_score(aln.score),
        e_value=ka.e_value(aln.score, search_space),
        identity=aln.identity,
        gap_fraction=aln.gap_fraction,
        length=aln.length,
        matches=aln.matches,
        mismatches=aln.mismatches,
        cigar=aln.cigar,
        query_aligned=aln.query_aligned,
        target_aligned=aln.target_aligned,
        query_start=aln.query_start,
        query_end=aln.query_end,
        target_start=aln.target_start,
        target_end=aln.target_end,
        formatted=aln.format(query_name=request.query_name, target_name=request.target_name),
        elapsed_ms=elapsed,
    )


def run_msa(request: schemas.MSARequest) -> schemas.MSAResponse:
    params = _params(request.scoring)
    seqs = [s.seq for s in request.sequences]
    names = [s.name for s in request.sequences]
    result, elapsed = _timed(
        lambda: msa.align(seqs, names, params, method=request.method, guide=request.guide)
    )
    return schemas.MSAResponse(
        names=result.names,
        rows=result.rows,
        length=result.length,
        depth=result.depth,
        sum_of_pairs=result.score,
        consensus=result.consensus(),
        method=result.method,
        clustal=result.to_clustal(),
        guide_tree_newick=result.guide_tree.to_newick() if result.guide_tree else None,
        elapsed_ms=elapsed,
    )


def run_search(request: schemas.SearchRequest) -> schemas.SearchResponse:
    params = _params(request.scoring)
    hits, elapsed = _timed(
        lambda: chain.search(
            request.query,
            request.target,
            params,
            k=request.seed_k,
            max_hits=request.max_hits,
            min_identity=request.min_identity,
            e_cutoff=request.e_cutoff,
            both_strands=request.both_strands,
        )
    )
    return schemas.SearchResponse(
        hits=[
            schemas.HitModel(
                target_start=h.target_start,
                target_end=h.target_end,
                query_start=h.query_start,
                query_end=h.query_end,
                strand=h.strand,
                score=h.score,
                bit_score=h.bit_score,
                e_value=h.e_value,
                identity=h.identity,
                length=h.length,
                seeds=h.seeds,
                query_aligned=h.alignment.query_aligned,
                target_aligned=h.alignment.target_aligned,
            )
            for h in hits
        ],
        query_length=len(request.query),
        target_length=len(request.target),
        elapsed_ms=elapsed,
    )


def run_sketch(request: schemas.SketchRequest) -> schemas.SketchResponse:
    def work() -> tuple[list[sketch.Comparison], list[sketch.Sketch]]:
        sketches = [
            sketch.sketch(s.seq, name=s.name, k=request.k, size=request.sketch_size)
            for s in request.sequences
        ]
        comparisons = [
            sketch.compare(sketches[i], sketches[j])
            for i in range(len(sketches))
            for j in range(i + 1, len(sketches))
        ]
        return comparisons, sketches

    (comparisons, sketches), elapsed = _timed(work)
    matrix = sketch.distance_matrix(sketches)
    return schemas.SketchResponse(
        comparisons=[
            schemas.ComparisonModel(
                a=c.a,
                b=c.b,
                jaccard=c.jaccard,
                shared_hashes=c.shared_hashes,
                sketch_size=c.sketch_size,
                mash_distance=c.mash_distance,
                ani=c.ani,
                saturated=c.saturated,
                verdict=c.verdict,
            )
            for c in comparisons
        ],
        names=[s.name for s in sketches],
        distance_matrix=[[round(float(v), 6) for v in row] for row in matrix],
        elapsed_ms=elapsed,
    )


def _pairwise_distance(a: str, b: str, model: str) -> float:
    """Distance between two aligned rows under the requested substitution model."""
    pairs = [
        (x, y) for x, y in zip(a, b, strict=True) if x != "-" and y != "-" and x != "N" and y != "N"
    ]
    if not pairs:
        return 1.0
    if model == "identity":
        return sum(x != y for x, y in pairs) / len(pairs)
    if model == "kimura-2p":
        transitions = sum(1 for x, y in pairs if x != y and {x, y} in ({"A", "G"}, {"C", "T"}))
        transversions = sum(1 for x, y in pairs if x != y) - transitions
        return stats.kimura_2p(transitions, transversions, len(pairs))
    return stats.jukes_cantor(sum(x != y for x, y in pairs) / len(pairs))


def run_phylogeny(request: schemas.PhylogenyRequest) -> schemas.PhylogenyResponse:
    seqs = [s.seq for s in request.sequences]
    names = [s.name for s in request.sequences]

    def work() -> tuple[np.ndarray, tree.Clade, schemas.MSAResponse | None]:
        alignment_response: schemas.MSAResponse | None = None
        if request.distance == "mash":
            sketches = [sketch.sketch(s, name=n) for s, n in zip(seqs, names, strict=True)]
            matrix = sketch.distance_matrix(sketches)
        elif request.align_first:
            aligned = msa.align(seqs, names)
            order = [aligned.names.index(n) for n in names]
            rows = [aligned.rows[i] for i in order]
            n = len(rows)
            matrix = np.zeros((n, n))
            for i in range(n):
                for j in range(i + 1, n):
                    matrix[i, j] = matrix[j, i] = _pairwise_distance(
                        rows[i], rows[j], request.distance
                    )
            alignment_response = schemas.MSAResponse(
                names=aligned.names,
                rows=aligned.rows,
                length=aligned.length,
                depth=aligned.depth,
                sum_of_pairs=aligned.score,
                consensus=aligned.consensus(),
                method=aligned.method,
                clustal=aligned.to_clustal(),
                guide_tree_newick=aligned.guide_tree.to_newick() if aligned.guide_tree else None,
                elapsed_ms=0.0,
            )
        else:
            matrix = msa.alignment_distance_matrix(seqs)

        built = (
            tree.neighbor_joining(matrix, names)
            if request.method == "nj"
            else tree.upgma(matrix, names)
        )
        return matrix, built, alignment_response

    (matrix, built, alignment_response), elapsed = _timed(work)

    if request.bootstrap and request.align_first and request.distance != "mash":
        built = _bootstrap(seqs, names, request, built)

    rooted = tree.midpoint_root(built) if request.method == "nj" else built
    fit = tree.tree_fit(matrix, built, names)
    return schemas.PhylogenyResponse(
        newick=rooted.to_newick(),
        ascii=rooted.ascii_art(),
        tree=rooted.to_dict(),
        names=names,
        distance_matrix=[[round(float(v), 6) for v in row] for row in matrix],
        fit_r_squared=None if np.isnan(fit) else round(float(fit), 5),
        alignment=alignment_response,
        elapsed_ms=elapsed,
    )


def _bootstrap(
    seqs: list[str],
    names: list[str],
    request: schemas.PhylogenyRequest,
    reference: tree.Clade,
) -> tree.Clade:
    """Resample alignment columns with replacement and re-infer, to gauge support."""
    aligned = msa.align(seqs, names)
    order = [aligned.names.index(n) for n in names]
    rows = [aligned.rows[i] for i in order]
    width = len(rows[0])
    rng = np.random.default_rng(0)
    replicates: list[tree.Clade] = []
    for _ in range(request.bootstrap):
        columns = rng.integers(0, width, width)
        resampled = ["".join(row[c] for c in columns) for row in rows]
        n = len(resampled)
        matrix = np.zeros((n, n))
        for i in range(n):
            for j in range(i + 1, n):
                matrix[i, j] = matrix[j, i] = _pairwise_distance(
                    resampled[i], resampled[j], request.distance
                )
        replicates.append(
            tree.neighbor_joining(matrix, names)
            if request.method == "nj"
            else tree.upgma(matrix, names)
        )
    return tree.bootstrap_support(replicates, reference)


def run_motif(request: schemas.MotifRequest) -> schemas.MotifResponse:
    background = np.asarray(request.background) if request.background else None
    matrix = pssm.build(request.sites, background=background, pseudocount=request.pseudocount)
    data = matrix.as_dict()
    return schemas.MotifResponse(
        width=matrix.width,
        n_sites=matrix.n_sites,
        consensus=matrix.consensus(),
        degenerate_consensus=matrix.degenerate_consensus(),
        total_information_bits=round(matrix.total_information(), 4),
        information_content=data["information_content"],
        log_odds=data["log_odds"],
        probabilities=data["probabilities"],
        logo=matrix.logo_data(),
        alphabet=list(PROFILE_ALPHABET),
    )


def run_scan(request: schemas.ScanRequest) -> schemas.ScanResponse:
    matrix = pssm.build(request.sites)
    threshold = matrix.score_threshold(request.p_value)

    hits, elapsed = _timed(
        lambda: pssm.scan(
            matrix,
            request.target,
            threshold=threshold,
            both_strands=request.both_strands,
            max_hits=request.max_hits,
        )
    )
    return schemas.ScanResponse(
        hits=[
            schemas.ScanHit(
                position=h.position, end=h.end, strand=h.strand, score=h.score, sequence=h.sequence
            )
            for h in hits
        ],
        threshold=threshold,
        consensus=matrix.degenerate_consensus(),
        elapsed_ms=elapsed,
    )


def run_conservation(request: schemas.ConservationRequest) -> schemas.ConservationResponse:
    profile, elapsed = _timed(lambda: conservation.profile(request.rows))
    regions = conservation.conserved_regions(
        profile, min_posterior=request.min_posterior, min_length=request.min_length
    )
    return schemas.ConservationResponse(
        length=profile.length,
        consensus=profile.consensus,
        entropy=[round(float(x), 4) for x in profile.entropy],
        information=[round(float(x), 4) for x in profile.information],
        posterior=[round(float(x), 4) for x in profile.posterior],
        gap_fraction=[round(float(x), 4) for x in profile.gap_fraction],
        identity=[round(float(x), 4) for x in profile.identity],
        smoothed_information=[round(float(x), 4) for x in profile.windowed(request.window)],
        regions=[
            schemas.RegionModel(
                start=r.start,
                end=r.end,
                length=r.length,
                mean_information=round(r.mean_information, 4),
                mean_posterior=round(r.mean_posterior, 4),
                consensus=r.consensus,
            )
            for r in regions
        ],
        elapsed_ms=elapsed,
    )


def run_hmm(request: schemas.HMMRequest) -> schemas.HMMResponse:
    model, elapsed = _timed(
        lambda: hmm.build(
            request.rows, match_threshold=request.match_threshold, pseudocount=request.pseudocount
        )
    )
    data = model.as_dict()
    scores: list[schemas.HMMScore] = []
    for i, seq in enumerate(request.score or []):
        decoded = hmm.viterbi(model, seq)
        scores.append(
            schemas.HMMScore(
                sequence_index=i,
                forward_bits=round(hmm.forward(model, seq), 4),
                viterbi_bits=round(decoded.log_odds, 4),
                path=decoded.path,
            )
        )
    return schemas.HMMResponse(
        length=model.length,
        consensus=model.consensus,
        match_columns=model.match_columns,
        match_emissions=data["match_emissions"],
        transitions=data["transitions"],
        scores=scores,
        alphabet=list(PROFILE_ALPHABET),
        elapsed_ms=elapsed,
    )


def run_genome(request: schemas.GenomeRequest) -> schemas.GenomeResponse:
    def work() -> tuple[genomics.Composition, genomics.SkewResult, np.ndarray, list[genomics.ORF]]:
        comp = genomics.composition(request.seq)
        skew = genomics.gc_skew(request.seq, window=request.window)
        _, gc_windows = genomics.sliding_gc(request.seq, window=request.window)
        orfs = (
            genomics.find_orfs(request.seq, min_length_aa=request.min_orf_aa)[:200]
            if request.find_orfs
            else []
        )
        return comp, skew, gc_windows, orfs

    (comp, skew, gc_windows, orfs), elapsed = _timed(work)
    return schemas.GenomeResponse(
        length=comp.length,
        gc_content=round(comp.gc_content, 6),
        composition=comp.as_dict(),
        skew_positions=[int(p) for p in skew.positions],
        skew=[round(float(v), 6) for v in skew.skew],
        cumulative_skew=[round(float(v), 6) for v in skew.cumulative],
        gc_windows=[round(float(v), 6) if np.isfinite(v) else 0.0 for v in gc_windows],
        origin=skew.origin,
        terminus=skew.terminus,
        skew_strength=round(skew.strength, 4),
        skew_confident=skew.confident,
        orfs=[
            schemas.ORFModel(
                start=o.start,
                end=o.end,
                strand=o.strand,
                frame=o.frame,
                length_nt=o.length_nt,
                length_aa=o.length_aa,
                protein=o.protein[:2000],
            )
            for o in orfs
        ],
        elapsed_ms=elapsed,
    )
