"""Alphabet, k-mers, sketching, MSA, PSSM, HMM, conservation and genomics."""

from __future__ import annotations

import numpy as np
import pytest

from cyanoscope.core import conservation, genomics, hmm, msa, pssm, sketch
from cyanoscope.core.alphabet import AMBIGUOUS, GAP, decode, encode, reverse_complement
from cyanoscope.core.kmers import encode_kmers
from cyanoscope.io import fasta

# --------------------------------------------------------------------------- #
# Alphabet and k-mers
# --------------------------------------------------------------------------- #


def test_encode_decode_round_trip() -> None:
    assert encode("ACGTN-").tolist() == [0, 1, 2, 3, AMBIGUOUS, GAP]
    assert decode(encode("ACGTACGT")) == "ACGTACGT"


def test_lowercase_and_uracil_normalise() -> None:
    assert encode("acgt").tolist() == encode("ACGT").tolist()
    assert encode("ACGU").tolist() == encode("ACGT").tolist()


def test_unknown_characters_become_ambiguous_not_errors() -> None:
    """Real assemblies contain runs of N; refusing to parse them is useless."""
    assert encode("ACGTXYZ")[4:].tolist() == [AMBIGUOUS] * 3


def test_reverse_complement_preserves_case_and_ambiguity() -> None:
    assert reverse_complement("ATGC") == "GCAT"
    assert reverse_complement("acgt") == "acgt"
    assert reverse_complement("ATGCryn") == "nryGCAT"
    assert reverse_complement(reverse_complement("ACGTRYN")) == "ACGTRYN"


def test_kmer_encoding_is_strand_independent_when_canonical() -> None:
    seq = "ACGTTGCAACGT"
    forward, _ = encode_kmers(seq, 6, canonical=True)
    reverse, _ = encode_kmers(reverse_complement(seq), 6, canonical=True)
    assert sorted(forward.tolist()) == sorted(reverse.tolist())


def test_kmer_encoding_packs_two_bits_per_base() -> None:
    codes, valid = encode_kmers("ACGT", 4, canonical=False)
    assert int(codes[0]) == 0b00_01_10_11
    assert valid.all()


def test_kmer_windows_spanning_ambiguity_are_invalid() -> None:
    _, valid = encode_kmers("ACGTNACGT", 4, canonical=False)
    assert not valid.all()
    assert valid[0]


def test_kmer_rejects_out_of_range_k() -> None:
    with pytest.raises(ValueError, match=r"1\.\.32"):
        encode_kmers("ACGT", 40)


# --------------------------------------------------------------------------- #
# Sketching
# --------------------------------------------------------------------------- #


def test_identical_sequences_have_jaccard_one() -> None:
    seq = "".join(np.random.default_rng(0).choice(list("ACGT"), 5000))
    a = sketch.sketch(seq, "a", k=21)
    b = sketch.sketch(seq, "b", k=21)
    assert sketch.jaccard(a, b) == pytest.approx(1.0)
    assert sketch.ani(a, b) == pytest.approx(100.0)


def test_unrelated_sequences_saturate_and_say_so() -> None:
    rng = np.random.default_rng(1)
    a = sketch.sketch("".join(rng.choice(list("ACGT"), 20000)), "a")
    b = sketch.sketch("".join(rng.choice(list("ACGT"), 20000)), "b")
    result = sketch.compare(a, b)
    assert result.saturated
    assert "divergent" in result.verdict


def test_ani_tracks_a_known_mutation_rate() -> None:
    """A 2% mutated copy should be estimated near 98% ANI."""
    rng = np.random.default_rng(7)
    original = list(rng.choice(list("ACGT"), 60000))
    mutated = list(original)
    for i in rng.choice(len(mutated), size=len(mutated) // 50, replace=False):
        mutated[i] = rng.choice(list("ACGT"))
    a = sketch.sketch("".join(original), "a")
    b = sketch.sketch("".join(mutated), "b")
    assert sketch.ani(a, b) == pytest.approx(98.0, abs=1.5)


def test_containment_is_asymmetric() -> None:
    """A short gene inside a long genome: containment sees it, Jaccard does not."""
    rng = np.random.default_rng(3)
    genome = "".join(rng.choice(list("ACGT"), 40000))
    gene = genome[1000:2500]
    g = sketch.sketch(genome, "genome")
    n = sketch.sketch(gene, "gene")
    assert sketch.containment(n, g) > 0.9
    assert sketch.jaccard(n, g) < 0.2


def test_mismatched_k_is_rejected() -> None:
    a = sketch.sketch("ACGT" * 100, "a", k=15)
    b = sketch.sketch("ACGT" * 100, "b", k=21)
    with pytest.raises(ValueError, match="different k"):
        sketch.jaccard(a, b)


def test_kmer_profile_sums_to_one() -> None:
    profile = sketch.kmer_profile("ACGTACGTTGCAACGT", k=4)
    assert profile.shape == (256,)
    assert profile.sum() == pytest.approx(1.0)


def test_tnf_distance_separates_composition() -> None:
    at_rich = "AT" * 5000
    gc_rich = "GC" * 5000
    matrix = sketch.tnf_distance_matrix([at_rich, at_rich, gc_rich])
    assert matrix[0, 1] < matrix[0, 2]


# --------------------------------------------------------------------------- #
# Multiple sequence alignment
# --------------------------------------------------------------------------- #


def test_msa_rows_are_equal_length_and_project_back() -> None:
    seqs = ["ACGTACGTTGCA", "ACGTCGTTGCA", "ACGTACGTTGCT", "ACGTACGATGCA"]
    result = msa.align(seqs, ["a", "b", "c", "d"])
    assert len({len(r) for r in result.rows}) == 1
    for name, row in zip(result.names, result.rows, strict=True):
        assert row.replace("-", "") == seqs[["a", "b", "c", "d"].index(name)]


def test_star_alignment_is_column_consistent() -> None:
    """The original implementation's rows did not line up; this pins the fix."""
    seqs = ["ACGTACGTTGCA", "ACGTCGTTGCA", "ACGTACGTTGCTAA", "AACGTACGATGCA"]
    result = msa.align(seqs, ["a", "b", "c", "d"], method="star")
    assert len({len(r) for r in result.rows}) == 1
    for name, row in zip(result.names, result.rows, strict=True):
        assert row.replace("-", "") == seqs[["a", "b", "c", "d"].index(name)]


def test_progressive_alignment_scores_at_least_as_well_as_star() -> None:
    seqs = [
        "ACGTACGTTGCAACGTTGCA",
        "ACGTACGTTGCAACGTTGCA",
        "ACGTACGATGCAACGTTGCA",
        "TTACGTACGTTGCAACGTTG",
    ]
    progressive = msa.align(seqs, method="progressive")
    star = msa.align(seqs, method="star")
    assert progressive.score >= star.score


def test_msa_consensus_and_counts() -> None:
    result = msa.align(["ACGT", "ACGT", "ACGA"], ["a", "b", "c"])
    assert result.consensus() == "ACGT"
    assert result.counts().shape == (result.length, 5)


def test_msa_rejects_too_few_sequences() -> None:
    with pytest.raises(ValueError, match="at least two"):
        msa.align(["ACGT"])


def test_msa_rejects_mismatched_names() -> None:
    with pytest.raises(ValueError, match="names"):
        msa.align(["ACGT", "ACGT"], ["only-one"])


def test_msa_outputs_parse_as_fasta() -> None:
    result = msa.align(["ACGTACGT", "ACGTCGT", "ACGTACGA"], ["a", "b", "c"])
    parsed = fasta.read(result.to_fasta())
    assert [r.id for r in parsed] == result.names
    assert "CLUSTAL" in result.to_clustal()


# --------------------------------------------------------------------------- #
# PSSM
# --------------------------------------------------------------------------- #


def test_pssm_consensus_and_information() -> None:
    matrix = pssm.build(["ACGT", "ACGT", "ACGA", "ACGT"])
    assert matrix.consensus() == "ACGT"
    assert matrix.width == 4
    # An invariant column carries close to 2 bits; a variable one carries less.
    ic = matrix.information_content()
    assert ic[0] > ic[3]


def test_pssm_pseudocounts_prevent_infinite_scores() -> None:
    """Without smoothing, an unobserved base scores -inf and vetoes real matches."""
    matrix = pssm.build(["AAAA", "AAAA"])
    assert np.isfinite(matrix.log_odds).all()
    assert np.isfinite(matrix.score_sequence("CCCC")).all()


def test_pssm_rejects_ragged_sites() -> None:
    with pytest.raises(ValueError, match="same length"):
        pssm.build(["ACGT", "ACG"])


def test_pssm_scan_finds_a_planted_motif() -> None:
    sites = ["ACGTACGT"] * 8
    matrix = pssm.build(sites)
    rng = np.random.default_rng(5)
    background = "".join(rng.choice(list("ACGT"), 3000))
    genome = background[:1500] + "ACGTACGT" + background[1500:]
    hits = pssm.scan(matrix, genome, p_value=1e-5)
    assert any(h.position == 1500 and h.strand == "+" for h in hits)


def test_pssm_scan_finds_reverse_strand_motif() -> None:
    matrix = pssm.build(["ACGTTGCA"] * 8)
    rng = np.random.default_rng(6)
    background = "".join(rng.choice(list("ACGT"), 2000))
    planted = reverse_complement("ACGTTGCA")
    genome = background[:800] + planted + background[800:]
    hits = pssm.scan(matrix, genome, p_value=1e-4)
    assert any(h.strand == "-" for h in hits)


def test_pssm_ambiguous_windows_never_score() -> None:
    matrix = pssm.build(["ACGT"] * 4)
    scores = matrix.score_sequence("ACNT")
    assert not np.isfinite(scores).any()


def test_pssm_from_alignment_drops_gappy_columns() -> None:
    rows = ["ACGT", "ACGT", "A--T", "ACGT"]
    # Columns 1 and 2 are 75% occupied, columns 0 and 3 are fully occupied.
    assert pssm.from_alignment(rows, min_occupancy=0.7).width == 4
    assert pssm.from_alignment(rows, min_occupancy=0.8).width == 2


def test_pssm_from_alignment_errors_when_nothing_survives() -> None:
    with pytest.raises(ValueError, match="occupancy"):
        pssm.from_alignment(["-A--", "A---", "--A-"], min_occupancy=0.9)


def test_degenerate_consensus_uses_iupac_codes() -> None:
    matrix = pssm.build(["AAAA", "TAAA", "AAAA", "TAAA"])
    assert matrix.degenerate_consensus()[0] == "W"  # A or T


# --------------------------------------------------------------------------- #
# Profile HMM
# --------------------------------------------------------------------------- #


def test_hmm_scores_members_above_non_members() -> None:
    rows = ["ACGTTGCAACGTA"] * 3 + ["ACGT-GCAACGTA", "ACGTTGCTACGTA"]
    model = hmm.build(rows)
    assert hmm.forward(model, "ACGTTGCAACGTA") > 0
    assert hmm.forward(model, "TTTTATATGCGCG") < 0


def test_hmm_places_insert_state_at_the_insertion() -> None:
    model = hmm.build(["ACGTTGCA"] * 4)
    decoded = hmm.viterbi(model, "ACGTATGCA")  # one extra base after position 4
    assert "I" in decoded.path
    assert decoded.path.count("M") == 8


def test_hmm_handles_deletion() -> None:
    model = hmm.build(["ACGTTGCA"] * 4)
    decoded = hmm.viterbi(model, "ACGTGCA")  # one base missing
    assert "D" in decoded.path


def test_forward_is_at_least_viterbi() -> None:
    """Summing over all paths cannot score below the single best path."""
    rows = ["ACGTTGCAACGTA"] * 3 + ["ACGT-GCAACGTA"]
    model = hmm.build(rows)
    seq = "ACGTTGCAACGTA"
    assert hmm.forward(model, seq) >= hmm.viterbi(model, seq).log_odds - 1e-9


def test_hmm_transitions_are_learned_not_hardcoded() -> None:
    """The original returned 0.33 for every transition regardless of the input.

    A model built from an alignment containing deletions must assign a higher
    match-to-delete probability than one built from gap-free sequences.
    """
    clean = hmm.build(["ACGTTGCA"] * 8)
    gappy = hmm.build(["ACGTTGCA", "AC-TTGCA", "AC-TTGCA", "AC-TTGCA"], match_threshold=0.4)

    clean_transitions = np.exp(clean.log_transitions)
    assert not np.allclose(clean_transitions, 1 / 3), "transitions must reflect the data"
    # Deletions are essentially never taken in the gap-free model.
    assert clean_transitions[2, hmm.MATCH, hmm.DELETE] < 0.2
    # The gappy model has seen deletions at column 3 and must allow for them.
    assert (
        np.exp(gappy.log_transitions[2, hmm.MATCH, hmm.DELETE])
        > clean_transitions[2, hmm.MATCH, hmm.DELETE]
    )


def test_hmm_transition_rows_are_probability_distributions() -> None:
    model = hmm.build(["ACGTTGCA", "ACGT-GCA", "ACGTTGCA"])
    rows = np.exp(model.log_transitions)
    assert np.allclose(rows.sum(axis=2), 1.0)


def test_hmm_rejects_ragged_input() -> None:
    with pytest.raises(ValueError, match="differing lengths"):
        hmm.build(["ACGT", "ACG"])


def test_hmm_rejects_alignment_with_no_occupied_column() -> None:
    with pytest.raises(ValueError, match=r"too gappy|occupancy"):
        hmm.build(["----", "----"], match_threshold=0.5)


# --------------------------------------------------------------------------- #
# Conservation
# --------------------------------------------------------------------------- #


def test_conservation_posterior_grows_with_evidence() -> None:
    """The central fix: more sequences supporting a column means more confidence.

    The original computed ``conservation * (1 - prior) + prior``, which returns
    the same number for 2 sequences as for 200.
    """
    shallow = conservation.profile(["ACG", "ACG"]).posterior[0]
    medium = conservation.profile(["ACG"] * 5).posterior[0]
    deep = conservation.profile(["ACG"] * 20).posterior[0]
    assert shallow < medium < deep
    assert deep > 0.95
    assert shallow < 0.6


def test_variable_column_scores_low() -> None:
    profile = conservation.profile(["ACGT", "TCGT", "GCGT", "CCGT"])
    assert profile.posterior[0] < profile.posterior[1]
    assert profile.entropy[0] == pytest.approx(2.0)
    assert profile.entropy[1] == pytest.approx(0.0)


def test_conserved_regions_tolerate_a_single_variable_column() -> None:
    rows = ["AAAAACAAAAA"] * 12
    rows[0] = "AAAAAGAAAAA"
    profile = conservation.profile(rows)
    regions = conservation.conserved_regions(profile, min_posterior=0.9, min_length=8)
    assert regions, "a single variable site should not split one conserved block"
    assert regions[0].length >= 8


def test_conservation_rejects_ragged_rows() -> None:
    with pytest.raises(ValueError, match="differing lengths"):
        conservation.profile(["ACGT", "ACG"])


def test_jensen_shannon_is_symmetric_and_bounded() -> None:
    p = np.array([1.0, 0.0, 0.0, 0.0])
    q = np.array([0.0, 1.0, 0.0, 0.0])
    assert conservation.jensen_shannon(p, q) == pytest.approx(conservation.jensen_shannon(q, p))
    assert conservation.jensen_shannon(p, p) == pytest.approx(0.0)
    assert conservation.jensen_shannon(p, q) == pytest.approx(1.0)


# --------------------------------------------------------------------------- #
# Genomics
# --------------------------------------------------------------------------- #


def test_gc_content() -> None:
    assert genomics.gc_content("GCGC") == pytest.approx(1.0)
    assert genomics.gc_content("ATAT") == pytest.approx(0.0)
    assert genomics.gc_content("ACGT") == pytest.approx(0.5)


def test_gc_content_ignores_ambiguous_bases() -> None:
    assert genomics.gc_content("GCNN") == pytest.approx(1.0)


def test_translation_uses_bacterial_table() -> None:
    assert genomics.translate("ATGGCTTAA") == "MA*"
    assert genomics.translate("ATGGCTTAA", to_stop=True) == "MA"
    assert genomics.BACTERIAL_CODE["TGG"] == "W"
    assert genomics.BACTERIAL_CODE["TGA"] == "*"


def test_translation_marks_ambiguous_codons() -> None:
    assert genomics.translate("ATGNNNGCT") == "MXA"


def test_find_orfs_recovers_a_planted_gene() -> None:
    protein_dna = "ATG" + "GCT" * 120 + "TAA"
    genome = "TTTTTTTTT" + protein_dna + "TTTTTTTTT"
    orfs = genomics.find_orfs(genome, min_length_aa=100)
    assert orfs
    best = orfs[0]
    assert best.strand == "+"
    assert best.protein.startswith("MA")
    assert best.length_aa == 121


def test_find_orfs_searches_the_reverse_strand() -> None:
    protein_dna = "ATG" + "GCT" * 120 + "TAA"
    genome = "TTTTTT" + reverse_complement(protein_dna) + "TTTTTT"
    orfs = genomics.find_orfs(genome, min_length_aa=100)
    assert orfs and orfs[0].strand == "-"


def test_gc_skew_locates_a_synthetic_origin() -> None:
    """Build a genome with a deliberate strand asymmetry and recover the switch point."""
    rng = np.random.default_rng(42)
    leading = "".join(rng.choice(list("ACGT"), 50000, p=[0.2, 0.15, 0.45, 0.2]))
    lagging = "".join(rng.choice(list("ACGT"), 50000, p=[0.2, 0.45, 0.15, 0.2]))
    genome = lagging + leading
    result = genomics.gc_skew(genome, window=2000)
    assert result.confident
    assert abs(result.origin - 50000) < 6000


def test_weak_skew_is_reported_as_not_confident() -> None:
    rng = np.random.default_rng(9)
    genome = "".join(rng.choice(list("ACGT"), 60000))
    result = genomics.gc_skew(genome, window=2000)
    assert not result.confident


def test_codon_usage_rscu_centres_on_one() -> None:
    """Uniform synonymous usage must give RSCU of exactly 1."""
    # Leucine has six codons; use each once.
    seq = "TTATTGCTTCTCCTACTG"
    usage = genomics.codon_usage(seq)
    assert all(
        usage[c]["rscu"] == pytest.approx(1.0) for c in ("TTA", "TTG", "CTT", "CTC", "CTA", "CTG")
    )


def test_melting_temperature_rises_with_gc() -> None:
    assert genomics.melting_temperature("GCGCGCGCGCGCGCGCGCGC") > genomics.melting_temperature(
        "ATATATATATATATATATAT"
    )
