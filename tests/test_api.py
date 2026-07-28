"""API contract tests.

Covers the shapes the web UI depends on, and — more importantly — that bad input
produces an actionable 4xx rather than a 500.
"""

from __future__ import annotations

import pytest
from fastapi.testclient import TestClient

from cyanoscope.api.main import app


@pytest.fixture(scope="module")
def client() -> TestClient:
    return TestClient(app)


def test_health(client: TestClient) -> None:
    body = client.get("/api/health").json()
    assert body["status"] == "ok"
    assert body["fixtures_available"] >= 1


def test_root_points_at_the_docs(client: TestClient) -> None:
    assert client.get("/").json()["docs"] == "/docs"


def test_openapi_schema_is_generated(client: TestClient) -> None:
    schema = client.get("/openapi.json").json()
    assert "/api/align/pairwise" in schema["paths"]
    assert schema["info"]["title"] == "CyanoScope API"


def test_datasets_are_listed_and_downloadable(client: TestClient) -> None:
    datasets = client.get("/api/datasets").json()
    assert datasets, "marker gene fixtures should be committed"
    keys = {d["key"] for d in datasets}
    assert "16S_rRNA" in keys
    raw = client.get("/api/datasets/16S_rRNA")
    assert raw.status_code == 200
    assert raw.text.startswith(">")


def test_unknown_dataset_is_404(client: TestClient) -> None:
    assert client.get("/api/datasets/does-not-exist").status_code == 404


def test_genomes_manifest_reports_availability(client: TestClient) -> None:
    genomes = client.get("/api/genomes").json()
    assert len(genomes) == 5
    assert all("available" in g for g in genomes)


def test_pairwise_alignment(client: TestClient) -> None:
    response = client.post(
        "/api/align/pairwise",
        json={"query": "ACGTACGTTGCA", "target": "ACGTCGTTGCA", "method": "needleman-wunsch"},
    )
    assert response.status_code == 200
    body = response.json()
    assert body["length"] == len(body["query_aligned"]) == len(body["target_aligned"])
    assert 0 <= body["identity"] <= 1
    assert body["cigar"]
    assert body["formatted"]


def test_pairwise_rejects_unknown_method(client: TestClient) -> None:
    response = client.post(
        "/api/align/pairwise", json={"query": "ACGT", "target": "ACGT", "method": "nonsense"}
    )
    assert response.status_code == 422


def test_pairwise_rejects_oversized_matrix(client: TestClient) -> None:
    response = client.post("/api/align/pairwise", json={"query": "A" * 9000, "target": "C" * 9000})
    assert response.status_code == 413
    assert "/api/search" in response.json()["detail"]


def test_msa(client: TestClient) -> None:
    response = client.post(
        "/api/align/msa",
        json={
            "sequences": [
                {"name": "a", "seq": "ACGTACGTTGCA"},
                {"name": "b", "seq": "ACGTCGTTGCA"},
                {"name": "c", "seq": "ACGTACGTTGCT"},
            ]
        },
    )
    assert response.status_code == 200
    body = response.json()
    assert len({len(r) for r in body["rows"]}) == 1
    assert len(body["consensus"]) == body["length"]
    assert body["guide_tree_newick"].endswith(";")


def test_msa_needs_two_sequences(client: TestClient) -> None:
    response = client.post("/api/align/msa", json={"sequences": [{"name": "a", "seq": "ACGT"}]})
    assert response.status_code == 422


def test_search_finds_a_planted_gene(client: TestClient) -> None:
    gene = "ACGTTGCAACGTTGCAACGTACGTTGCAACGTTGCAACGTACGTTGCAACGTTGCAACGTA"
    genome = "TTTTTTTTTTTT" + gene + "GGGGGGGGGGGG"
    response = client.post(
        "/api/search", json={"query": gene, "target": genome, "seed_k": 8, "min_identity": 0.9}
    )
    assert response.status_code == 200
    hits = response.json()["hits"]
    assert hits
    assert hits[0]["target_start"] == 12
    assert hits[0]["identity"] == pytest.approx(1.0)


def test_sketch_reports_saturation(client: TestClient) -> None:
    import numpy as np

    rng = np.random.default_rng(0)
    a = "".join(rng.choice(list("ACGT"), 8000))
    b = "".join(rng.choice(list("ACGT"), 8000))
    response = client.post(
        "/api/sketch",
        json={"sequences": [{"name": "a", "seq": a}, {"name": "b", "seq": b}]},
    )
    assert response.status_code == 200
    comparison = response.json()["comparisons"][0]
    assert comparison["saturated"] is True
    assert "divergent" in comparison["verdict"]


def test_phylogeny_returns_newick_and_matrix(client: TestClient) -> None:
    response = client.post(
        "/api/phylogeny",
        json={
            "sequences": [
                {"name": "a", "seq": "ACGTACGTTGCAACGTTGCAACGT"},
                {"name": "b", "seq": "ACGTACGTTGCAACGTTGCAACGA"},
                {"name": "c", "seq": "ACGTTCGTTGCAACGTTGCAACGT"},
                {"name": "d", "seq": "TCGTACGATGCAACGTTGCAACGT"},
            ]
        },
    )
    assert response.status_code == 200
    body = response.json()
    assert body["newick"].endswith(";")
    assert len(body["distance_matrix"]) == 4
    assert body["tree"]["children"]


def test_phylogeny_with_bootstrap_annotates_support(client: TestClient) -> None:
    response = client.post(
        "/api/phylogeny",
        json={
            "sequences": [
                {"name": "a", "seq": "ACGTACGTTGCAACGTTGCAACGTACGT"},
                {"name": "b", "seq": "ACGTACGTTGCAACGTTGCAACGTACGA"},
                {"name": "c", "seq": "TTGTTCGATGCTACGATGCTTCGTACGT"},
                {"name": "d", "seq": "TTGTTCGATGCTACGATGCTTCGTACGA"},
            ],
            "bootstrap": 20,
        },
    )
    assert response.status_code == 200
    assert response.json()["newick"]


def test_motif_build_returns_logo_data(client: TestClient) -> None:
    response = client.post("/api/motif/build", json={"sites": ["ACGT", "ACGT", "ACGA", "ACGT"]})
    assert response.status_code == 200
    body = response.json()
    assert body["consensus"] == "ACGT"
    assert len(body["logo"]) == 4
    assert {"base", "height"} <= set(body["logo"][0]["letters"][0])


def test_motif_rejects_ragged_sites_with_a_useful_message(client: TestClient) -> None:
    response = client.post("/api/motif/build", json={"sites": ["ACGT", "ACG"]})
    assert response.status_code == 400
    assert "same length" in response.json()["detail"]


def test_motif_scan(client: TestClient) -> None:
    response = client.post(
        "/api/motif/scan",
        json={"sites": ["ACGTACGT"] * 6, "target": "TTTTTTTTACGTACGTTTTTTTTT", "p_value": 1e-3},
    )
    assert response.status_code == 200
    assert any(h["position"] == 8 for h in response.json()["hits"])


def test_conservation(client: TestClient) -> None:
    response = client.post("/api/conservation", json={"rows": ["ACGTTGCA", "ACGTTGCA", "ACGATGCA"]})
    assert response.status_code == 200
    body = response.json()
    assert len(body["posterior"]) == body["length"] == 8
    assert len(body["smoothed_information"]) == 8


def test_conservation_rejects_ragged_rows(client: TestClient) -> None:
    response = client.post("/api/conservation", json={"rows": ["ACGT", "ACG"]})
    assert response.status_code == 400


def test_hmm_scores_members_and_non_members(client: TestClient) -> None:
    response = client.post(
        "/api/hmm",
        json={
            "rows": ["ACGTTGCAACGT", "ACGTTGCAACGT", "ACGT-GCAACGT"],
            "score": ["ACGTTGCAACGT", "TTTTATATGCGC"],
        },
    )
    assert response.status_code == 200
    scores = response.json()["scores"]
    assert scores[0]["forward_bits"] > scores[1]["forward_bits"]


def test_genome_analysis(client: TestClient) -> None:
    response = client.post("/api/genome", json={"seq": "ACGT" * 5000, "window": 2000})
    assert response.status_code == 200
    body = response.json()
    assert body["gc_content"] == pytest.approx(0.5)
    assert len(body["skew"]) == len(body["skew_positions"]) == len(body["cumulative_skew"])
    assert body["skew_confident"] is False


def test_genome_orf_finding(client: TestClient) -> None:
    gene = "ATG" + "GCT" * 120 + "TAA"
    response = client.post(
        "/api/genome",
        json={
            "seq": "TTTTTT" + gene + "TTTTTT",
            "window": 100,
            "find_orfs": True,
            "min_orf_aa": 100,
        },
    )
    assert response.status_code == 200
    orfs = response.json()["orfs"]
    assert orfs and orfs[0]["protein"].startswith("MA")


def test_empty_sequence_is_rejected(client: TestClient) -> None:
    response = client.post("/api/align/pairwise", json={"query": "", "target": "ACGT"})
    assert response.status_code == 422
