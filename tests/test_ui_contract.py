"""Pin the response fields the web UI depends on.

``web/src/lib/api.ts`` destructures snake_case fields out of each endpoint and
maps them to the camelCase view models the components render. TypeScript cannot
check those names against the Python service, so renaming a field here would not
fail any build — it would surface as ``undefined`` in the browser, usually as a
blank cell rather than an error.

These tests are the missing link: they assert the exact key set the adapter
reads. If one fails, update the adapter in the same commit.
"""

from __future__ import annotations

import pytest
from fastapi.testclient import TestClient

from cyanoscope.api.main import app


@pytest.fixture(scope="module")
def client() -> TestClient:
    return TestClient(app)


@pytest.fixture(scope="module")
def marker_sequences(client: TestClient) -> list[str]:
    """The bundled 16S set, as the UI loads it."""
    text = client.get("/api/datasets/16S_rRNA").text
    sequences: list[str] = []
    chunk: list[str] = []
    for line in text.splitlines():
        if line.startswith(">"):
            if chunk:
                sequences.append("".join(chunk))
            chunk = []
        elif line.strip():
            chunk.append(line.strip())
    if chunk:
        sequences.append("".join(chunk))
    assert len(sequences) >= 3
    return sequences


def assert_fields(payload: dict, fields: set[str]) -> None:
    missing = fields - set(payload)
    assert not missing, f"response is missing {sorted(missing)}; update web/src/lib/api.ts"


def test_health_contract(client: TestClient) -> None:
    assert_fields(client.get("/api/health").json(), {"status", "version"})


def test_datasets_contract(client: TestClient) -> None:
    datasets = client.get("/api/datasets").json()
    assert datasets
    assert_fields(datasets[0], {"key", "label", "description", "sequences"})
    assert_fields(datasets[0]["sequences"][0], {"id", "name", "description", "length"})


def test_genomes_contract(client: TestClient) -> None:
    genomes = client.get("/api/genomes").json()
    assert genomes
    assert_fields(
        genomes[0],
        {
            "accession",
            "organism",
            "short_name",
            "notes",
            "available",
            "length",
            "is_region",
            "full_length",
        },
    )


def test_every_genome_is_servable_from_a_committed_region(client: TestClient) -> None:
    """The deployed instance has no full genomes; the UI must still work.

    Demo regions are committed precisely so the genome-backed tools are not dead
    on a hosted deployment. If this fails, `data/regions/` is incomplete.
    """
    for genome in client.get("/api/genomes").json():
        assert genome["available"], f"{genome['accession']} has neither a genome nor a region"
        body = client.get(f"/api/genomes/{genome['accession']}?max_length=500").text
        assert body.startswith(">")


def test_pairwise_contract(client: TestClient, marker_sequences: list[str]) -> None:
    response = client.post(
        "/api/align/pairwise",
        json={
            "query": marker_sequences[0][:300],
            "target": marker_sequences[1][:300],
            "method": "needleman-wunsch",
            "scoring": {"matrix": "EDNAFULL", "gap_open": 10, "gap_extend": 2},
        },
    )
    assert response.status_code == 200
    assert_fields(
        response.json(),
        {
            "score",
            "bit_score",
            "e_value",
            "identity",
            "gap_fraction",
            "length",
            "matches",
            "mismatches",
            "cigar",
            "query_aligned",
            "target_aligned",
            "query_start",
            "query_end",
            "target_start",
            "target_end",
            "formatted",
            "elapsed_ms",
        },
    )


def test_search_contract(client: TestClient, marker_sequences: list[str]) -> None:
    response = client.post(
        "/api/search",
        json={
            "query": marker_sequences[0][:400],
            "target": marker_sequences[1],
            "seed_k": 11,
            "min_identity": 0.6,
        },
    )
    assert response.status_code == 200
    body = response.json()
    assert_fields(body, {"hits", "target_length", "elapsed_ms"})
    assert body["hits"], "expected the 16S query to hit a related 16S sequence"
    assert_fields(
        body["hits"][0],
        {
            "target_start",
            "target_end",
            "strand",
            "score",
            "bit_score",
            "e_value",
            "identity",
            "length",
            "seeds",
            "query_aligned",
            "target_aligned",
        },
    )


def test_sketch_contract(client: TestClient, marker_sequences: list[str]) -> None:
    response = client.post(
        "/api/sketch",
        json={
            "sequences": [{"name": f"s{i}", "seq": s} for i, s in enumerate(marker_sequences[:3])]
        },
    )
    assert response.status_code == 200
    body = response.json()
    assert_fields(body, {"comparisons", "names", "elapsed_ms"})
    assert_fields(
        body["comparisons"][0],
        {"a", "b", "jaccard", "shared_hashes", "ani", "saturated", "verdict"},
    )


def test_phylogeny_contract(client: TestClient, marker_sequences: list[str]) -> None:
    response = client.post(
        "/api/phylogeny",
        json={
            "sequences": [{"name": f"s{i}", "seq": s} for i, s in enumerate(marker_sequences)],
            "method": "nj",
            "distance": "jukes-cantor",
        },
    )
    assert response.status_code == 200
    body = response.json()
    assert_fields(
        body, {"newick", "tree", "names", "distance_matrix", "fit_r_squared", "elapsed_ms"}
    )
    # The SVG cladogram walks this shape recursively.
    assert_fields(body["tree"], {"name", "branch_length", "support", "children"})


def test_msa_contract(client: TestClient, marker_sequences: list[str]) -> None:
    response = client.post(
        "/api/align/msa",
        json={
            "sequences": [{"name": f"s{i}", "seq": s} for i, s in enumerate(marker_sequences[:3])]
        },
    )
    assert response.status_code == 200
    assert_fields(
        response.json(),
        {"names", "rows", "length", "depth", "sum_of_pairs", "consensus", "elapsed_ms"},
    )


def test_motif_contract(client: TestClient) -> None:
    response = client.post(
        "/api/motif/build", json={"sites": ["ACGTAC", "ACGTAC", "ACGTAG", "ACGTAC"]}
    )
    assert response.status_code == 200
    body = response.json()
    assert_fields(
        body,
        {
            "width",
            "n_sites",
            "consensus",
            "degenerate_consensus",
            "total_information_bits",
            "log_odds",
            "probabilities",
            "logo",
        },
    )
    # The sequence-logo SVG reads these directly.
    assert_fields(body["logo"][0], {"position", "bits", "letters"})
    assert_fields(body["logo"][0]["letters"][0], {"base", "height"})


def test_genome_contract(client: TestClient, marker_sequences: list[str]) -> None:
    response = client.post(
        "/api/genome",
        json={"seq": marker_sequences[0], "window": 100, "find_orfs": True, "min_orf_aa": 100},
    )
    assert response.status_code == 200
    body = response.json()
    assert_fields(
        body,
        {
            "length",
            "gc_content",
            "composition",
            "skew_positions",
            "cumulative_skew",
            "gc_windows",
            "origin",
            "terminus",
            "skew_strength",
            "skew_confident",
            "orfs",
            "elapsed_ms",
        },
    )
    assert_fields(body["composition"], {"A", "C", "G", "T", "ambiguous"})
    # The chart pairs positions with values by index.
    assert len(body["skew_positions"]) == len(body["cumulative_skew"]) == len(body["gc_windows"])


def test_hmm_contract(client: TestClient, marker_sequences: list[str]) -> None:
    msa = client.post(
        "/api/align/msa",
        json={
            "sequences": [{"name": f"s{i}", "seq": s} for i, s in enumerate(marker_sequences[:3])]
        },
    ).json()
    response = client.post("/api/hmm", json={"rows": msa["rows"], "score": [marker_sequences[0]]})
    assert response.status_code == 200
    body = response.json()
    assert_fields(body, {"length", "consensus", "scores", "elapsed_ms"})
    assert_fields(body["scores"][0], {"sequence_index", "forward_bits", "viterbi_bits", "path"})
