# API reference

Base URL: your deployment, or `http://localhost:8000` locally.
Interactive docs generated from the type annotations: **`/docs`**.
Machine-readable schema: **`/openapi.json`**.

All analysis endpoints are `POST` with a JSON body and return JSON. Every
response includes `elapsed_ms`.

## Conventions

**Scoring.** Endpoints that align accept an optional `scoring` object:

```json
{ "matrix": "EDNAFULL", "gap_open": 10.0, "gap_extend": 0.5 }
```

`matrix` is `EDNAFULL` (+5/−4, the default), `SIMPLE` (+1/−1) or `TRANSITION`
(transitions penalised less than transversions). A gap run of length *L* costs
`gap_open + gap_extend × (L − 1)`.

**Errors.**

| Status | Meaning |
|---|---|
| 400 | Domain error — `detail` explains it ("all sites must be the same length; got [3, 4]") |
| 404 | Unknown dataset or genome |
| 413 | Payload or DP matrix exceeds this deployment's limits; `detail` suggests an alternative |
| 422 | Schema validation failure, with the offending field |

---

## Metadata

### `GET /api/health`
```json
{ "status": "ok", "version": "0.1.0", "genomes_available": 5, "fixtures_available": 4 }
```

### `GET /api/datasets`
Bundled marker gene sets (`16S_rRNA`, `psbA`, `rbcL`, `nifH`), each with its
sequences' names, descriptions and lengths.

### `GET /api/datasets/{key}`
Raw FASTA text for one dataset.

### `GET /api/genomes`
The five-genome manifest with an `available` flag per entry. Hosted deployments
generally report `false`; see [DEPLOYMENT.md](DEPLOYMENT.md).

### `GET /api/genomes/{accession}?max_length=N`
FASTA for a downloaded genome, optionally truncated.

---

## Alignment

### `POST /api/align/pairwise`

Exact Gotoh alignment with affine gaps.

```json
{
  "query": "ACGTACGTTGCA",
  "target": "ACGTCGTTGCA",
  "method": "needleman-wunsch",
  "scoring": { "matrix": "EDNAFULL", "gap_open": 10, "gap_extend": 0.5 }
}
```

`method` is one of `needleman-wunsch` (global), `smith-waterman` (local),
`semiglobal` (free end gaps both sides) or `glocal` (query placed inside target,
free target ends).

Returns `score`, `bit_score`, `e_value`, `identity`, `cigar`, the two aligned
strings, coordinates into the originals, and `formatted` — a ready-to-display
BLAST-style block.

> Limited by `CYANOSCOPE_MAX_ALIGNMENT_CELLS`. For a gene against a genome use
> `/api/search`.

### `POST /api/align/msa`

```json
{
  "sequences": [{ "name": "a", "seq": "ACGT..." }, { "name": "b", "seq": "ACGT..." }],
  "method": "progressive",
  "guide": "upgma"
}
```

Returns aligned `rows` (all equal length), `consensus`, `sum_of_pairs`,
a `clustal` block view, and `guide_tree_newick`.

---

## Search and comparison

### `POST /api/search`

Seed-and-extend homology search — find a gene inside a genome.

```json
{
  "query": "ACGT...",
  "target": "ACGT...",
  "seed_k": 11,
  "min_identity": 0.65,
  "e_cutoff": 1e-3,
  "both_strands": true
}
```

Each hit carries `target_start`/`target_end` in the original target, `strand`,
`identity`, `bit_score`, `e_value`, `seeds` (how many exact k-mer matches
supported the locus) and the aligned strings.

Lower `seed_k` for more remote homology; raise `min_identity` to suppress
spurious low-identity paths.

### `POST /api/sketch`

MinHash comparison of whole genomes.

```json
{ "sequences": [{ "name": "a", "seq": "..." }, { "name": "b", "seq": "..." }], "k": 21 }
```

Each comparison returns `ani`, `jaccard`, `shared_hashes` **and `saturated`**.
When `saturated` is true the genomes share too few k-mers for the ANI figure to
carry information — display `verdict` instead of the number.

### `POST /api/phylogeny`

```json
{
  "sequences": [{ "name": "...", "seq": "..." }],
  "method": "nj",
  "distance": "jukes-cantor",
  "align_first": true,
  "bootstrap": 100
}
```

Returns `newick`, a nested `tree` object for rendering, `ascii`, the
`distance_matrix`, `fit_r_squared` (how much of the matrix the tree explains —
near 1 is good), and the underlying `alignment`.

`distance` is `jukes-cantor`, `kimura-2p`, `identity` or `mash`. Bootstrap
support is attached to internal nodes as `support`; below ~0.7 the data do not
really distinguish that grouping.

---

## Motifs

### `POST /api/motif/build`

```json
{ "sites": ["ACGTAC", "ACGTAC", "ACGTAG"], "background": [0.3, 0.2, 0.2, 0.3] }
```

Returns the PSSM plus `logo` — per-position letter heights (probability × column
information content, in bits) ready to render as a sequence logo. Letters are
ascending by height, so the dominant base is last.

### `POST /api/motif/scan`

```json
{ "sites": ["ACGTAC", "..."], "target": "ACGT...", "p_value": 1e-4 }
```

The threshold is derived from the null distribution, not guessed. Positions are
relative to the forward strand for both strands.

---

## Analysis

### `POST /api/conservation`

```json
{ "rows": ["ACGT-A", "ACGTAA", "ACGTAA"], "min_posterior": 0.9, "window": 20 }
```

Per column: `entropy`, `information`, `posterior`, `gap_fraction`, `identity`,
plus `smoothed_information` and merged `regions`.

> The posterior is evidence-dependent by design. With few sequences no column can
> reach 0.9 — lower `min_posterior` rather than reading an empty `regions` as
> "nothing is conserved".

### `POST /api/hmm`

```json
{ "rows": ["ACGTTGCA", "ACGT-GCA"], "match_threshold": 0.5, "score": ["ACGTTGCA"] }
```

Trains a profile HMM and optionally scores sequences. Each score has
`forward_bits` (sum over all alignments — the number to threshold on),
`viterbi_bits`, and `path` as a string of `M`/`I`/`D`. Positive bits means the
sequence looks like a family member.

### `POST /api/genome`

```json
{ "seq": "ACGT...", "window": 10000, "find_orfs": false, "min_orf_aa": 100 }
```

Returns composition, `gc_windows`, `skew`, `cumulative_skew`, predicted `origin`
and `terminus`, and `skew_strength` with `skew_confident`.

> **Only plot the origin when `skew_confident` is true.** A random walk produces a
> V-shaped curve with a clear minimum by chance; `skew_strength` is how far the
> observed range exceeds that. Of this project's five genomes only
> *Prochlorococcus* clears the bar.

---

## Example

```bash
curl -s -X POST localhost:8000/api/phylogeny \
  -H 'content-type: application/json' \
  -d @- <<'JSON' | jq -r '.ascii, .newick, .fit_r_squared'
{
  "sequences": [
    {"name": "Synechocystis", "seq": "..."},
    {"name": "Nostoc", "seq": "..."},
    {"name": "Prochlorococcus", "seq": "..."}
  ],
  "method": "nj",
  "distance": "jukes-cantor"
}
JSON
```

The typed TypeScript client in [`web/src/lib/api.ts`](../web/src/lib/api.ts)
covers every endpoint above.
