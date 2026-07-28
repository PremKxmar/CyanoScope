# CyanoScope

A comparative genomics workbench for cyanobacteria. It implements the algorithms
behind BLAST, CLUSTAL, HMMER and Mash from first principles in NumPy, wraps them
in a typed REST API, and puts a browser front end on top.

The point is not that these algorithms exist. It is that this implementation gets
the same answers as the reference tools, and says so when it cannot.

![Python](https://img.shields.io/badge/python-3.11%2B-3776AB?logo=python&logoColor=white)
![FastAPI](https://img.shields.io/badge/FastAPI-009688?logo=fastapi&logoColor=white)
![React](https://img.shields.io/badge/React-19-61DAFB?logo=react&logoColor=black)
![TypeScript](https://img.shields.io/badge/TypeScript-3178C6?logo=typescript&logoColor=white)
![NumPy](https://img.shields.io/badge/NumPy-013243?logo=numpy&logoColor=white)
![License](https://img.shields.io/badge/license-MIT-green)

**[Live workbench →](#)**  ·  **[Backend API →](#)**

Both run on Render's free tier and sleep when idle, so the first request after a
quiet spell takes ~50 seconds to cold-start. Load the backend link first, then
the workbench.

<!-- SCREENSHOT: main workbench view -->

## Table of Contents

- [Screenshots](#screenshots)
- [Why this exists](#why-this-exists)
- [Features](#features)
- [Architecture](#architecture)
- [Tech stack](#tech-stack)
- [The genomes](#the-genomes)
- [Results it produces](#results-it-produces)
- [What it refuses to guess](#what-it-refuses-to-guess)
- [Correctness](#correctness)
- [Performance](#performance)
- [Project structure](#project-structure)
- [Getting started](#getting-started)
- [API reference](#api-reference)
- [Deployment](#deployment)
- [Known limitations](#known-limitations)
- [License](#license)

## Screenshots

<!--
  Replace each placeholder with a real screenshot after deploying.
  Suggested: save them under docs/screenshots/ and link relatively.
-->

**Pairwise alignment** — exact Gotoh dynamic programming with affine gaps, in
four modes. Identity, bit score and E-value beside the rendered alignment.

<!-- SCREENSHOT: docs/screenshots/pairwise.png -->

**Genome search** — a gene located inside a genome by seed-and-extend. Hits
plotted along the target with strand, coordinates, identity and E-value.

<!-- SCREENSHOT: docs/screenshots/search.png -->

**Phylogeny** — a 16S tree over the five genomes, drawn as an SVG cladogram with
branch lengths to scale and bootstrap support on internal nodes.

<!-- SCREENSHOT: docs/screenshots/phylogeny.png -->

**Compare genomes** — MinHash ANI matrix. Cells that saturated are shown as
saturated, not as a number.

<!-- SCREENSHOT: docs/screenshots/compare.png -->

**Motifs** — a PSSM built from aligned sites, rendered as a sequence logo where
letter height is information content in bits.

<!-- SCREENSHOT: docs/screenshots/motifs.png -->

**Genome analysis** — composition, GC content in sliding windows, and cumulative
GC skew with the replication origin marked *only* when the signal beats a random
walk.

<!-- SCREENSHOT: docs/screenshots/genome.png -->

## Why this exists

This started as a first-year assignment: five textbook alignment algorithms in
pure Python behind a Tkinter window. It had one structural problem.

The input is five complete cyanobacterial genomes, 2.4 to 6.4 megabases each. The
code was `O(n²)` in interpreted Python, so it could not process them — and its
solution was `MAX_LINES = 20`. It read the first twenty lines of each FASTA
record: **1,400 of *Synechocystis*'s 3,573,470 bases, or 0.04% of the file.**
Every analysis ran on a fragment chosen for no reason except that it fit.

Making the full genomes usable meant rewriting the alignment core, and then
adding the methods that exist precisely because dynamic programming does not
scale: k-mer seeding, MinHash sketching, progressive alignment.

Four components also turned out to be not merely slow but wrong. Those are
documented in [`legacy/README.md`](legacy/README.md) next to the original code,
because the difference between the two versions is the interesting part.

## Features

**Alignment**

- Exact Gotoh affine-gap dynamic programming in four modes: global, local,
  semi-global, glocal
- Row-vectorised in NumPy — the true optimum, not a heuristic or a band
- Progressive multiple alignment with a guide tree and profile-profile scoring
- Centre-star alignment kept alongside it, so the two can be compared directly

**Search and comparison**

- Seed-and-extend homology search: a 1.5 kb gene against a 6.4 Mb genome in ~1 s
- Karlin-Altschul E-values, with gapped parameters fitted by simulation
- MinHash sketching, Mash distance and ANI, with explicit saturation reporting
- Neighbour joining and UPGMA, Newick output, bootstrap support, midpoint rooting

**Analysis**

- Profile HMMs: build from an alignment, Viterbi and forward scoring in log space
- PSSMs with pseudocounts, information content, sequence logos, motif scanning
- Per-column conservation via a Dirichlet-multinomial posterior
- GC content, GC skew with origin prediction, ORF finding, codon usage

**Interfaces**

- REST API with typed schemas, size limits and a concurrency guard
- React workbench, eight tools, deep-linkable by URL hash
- `cyanoscope` CLI covering everything the API does, without the size limits
- Docker image, Render blueprint, GitHub Actions across Python 3.11–3.13

## Architecture

```
                     BROWSER                              TERMINAL
              (React workbench)                     (cyanoscope CLI)
                      │                                    │
                      │  JSON over HTTP                    │  direct import
                      ▼                                    │
  ┌───────────────────────────────────────────┐            │
  │            FASTAPI  :8000                 │            │
  │                                           │            │
  │  api/main.py                              │            │
  │    routes · size limits · CORS            │            │
  │    concurrency semaphore ─► to_thread     │            │
  │            │                              │            │
  │            ▼                              │            │
  │  api/analysis.py                          │            │
  │    request model ──► response model       │◄───────────┘
  │    (no FastAPI import; shared with CLI)   │
  └────────────┬──────────────────────────────┘
               │
               ▼
  ┌───────────────────────────────────────────────────────────────┐
  │                        core/  — the maths                     │
  │                                                               │
  │   alphabet ─► kmers ─► sketch          pairwise ◄─┐           │
  │      2-bit encoding     MinHash/ANI     Gotoh DP  │           │
  │                                            │      │           │
  │                             chain ─────────┘      │           │
  │                          seed & extend            │           │
  │                                                   │           │
  │   msa ────────────────────────────────────────────┘           │
  │    progressive, reuses the same recurrence                    │
  │                    │                                          │
  │                    ▼                                          │
  │   tree      pssm      hmm      conservation      genomics     │
  │    NJ       logos    Plan-7      Dirichlet      skew · ORFs   │
  │                                                               │
  │   stats — Karlin-Altschul λ, K, H                             │
  └───────────────────────────────────────────────────────────────┘
               │
               ▼
      io/fasta · io/ncbi          data/fixtures · data/regions
     streaming parse, Entrez        committed, work offline
```

Two seams are load-bearing.

`core/` is pure functions over strings and arrays — no I/O, no HTTP, no framework
imports. Every algorithm is usable as a library and testable without a server.

`api/analysis.py` maps request models to response models with no FastAPI
dependency, and both the HTTP routes and the CLI call it. The two interfaces
cannot drift apart because there is only one implementation beneath them.

A third, less obvious: `pairwise._fill()` takes a *callback* supplying each DP
row's substitution scores rather than the sequences themselves. Sequence
alignment passes a lookup into the substitution matrix; profile-profile alignment
for MSA passes a row of a precomputed profile-similarity grid. Gotoh with affine
gaps is subtle enough that one validated implementation is worth the indirection.

## Tech stack

| Layer | Choice | Why |
|---|---|---|
| Numerics | NumPy | The whole point — the DP recurrence vectorises into it |
| API | FastAPI + Pydantic v2 | Schemas generate the OpenAPI docs and validate input for free |
| CLI | Typer + Rich | Tables and progress without hand-rolling terminal output |
| Frontend | React 19 + TypeScript + Vite | Typed API surface, fast builds |
| Styling | Tailwind v4 | Compiled ahead of time, no runtime CSS generation |
| Charts | Hand-written inline SVG | Trees, logos and skew plots are bespoke; a chart library would fight them |
| Testing | pytest + Biopython | Biopython is a test-only *oracle*, never a runtime dependency |
| Lint / types | Ruff + mypy `--strict` | Both clean across the package |
| Container | Docker on `python:3.12-slim` | Two-stage, non-root, ~180 MB |
| Hosting | Render — web service + static site | Free tier, deploys from `render.yaml` |

No SciPy: the one special function needed (`lgamma`) is in the standard library,
and pulling in 30 MB for it would be silly. No Biopython at runtime either — it
sits in the dev extras purely so the tests can check alignment scores against it.

## The genomes

Five complete assemblies, chosen to span the phylum rather than sample one clade
deeply. Fetched from NCBI by `make data`, not committed.

| Accession | Organism | Size | GC | Why it is here |
|---|---|---|---|---|
| `NC_000911.1` | *Synechocystis* sp. PCC 6803 | 3.57 Mb | 47.7% | The model cyanobacterium; first photosynthetic organism ever sequenced (1996) |
| `NC_003272.1` | *Nostoc* sp. PCC 7120 | 6.41 Mb | 41.3% | Filamentous; differentiates nitrogen-fixing heterocysts |
| `NC_005071.1` | *Prochlorococcus marinus* MIT 9313 | 2.41 Mb | 50.7% | The most abundant photosynthetic cell on Earth |
| `NC_006576.1` | *Synechococcus elongatus* PCC 6301 | 2.70 Mb | 55.5% | Circadian clock model organism |
| `CP182899.1` | *Cyanobacterium* sp. IPPAS B-1200 | 3.12 Mb | 38.0% | Halotolerant, of biotechnological interest |

Every GC figure in that table was computed by this project and matches the
published value for the assembly.

Two things *are* committed, so the tests and the deployed site work with no
download:

- `data/fixtures/` (28 KB) — four marker genes, extracted from the genomes by the
  project's own homology search
- `data/regions/` (1.2 MB) — a 250 kb slice of each genome centred on a real rRNA
  operon, so the genome-backed tools are not dead on a free-tier host

## Results it produces

All reproducible with `make demo`.

**Homology search finds real genes in unannotated genomes.** Given the *E. coli*
16S rRNA reference — a different phylum, ~73% identity — it recovers the
ribosomal RNA operons from each genome in about a second. The counts are a check
on the method, because they are independently known:

| Genome | Operons found | Identity | Known count |
|---|---|---|---|
| *Synechocystis* 6803 | 2 | 99.8% | 2 ✓ |
| *Nostoc* 7120 | 4 | 87.5% | 4 ✓ |
| *Prochlorococcus* MIT9313 | 2 | 86.6% | 2 ✓ |
| *Synechococcus* 6301 | 2 | 88.7% | 2 ✓ |

**Presence and absence recovers real biology.** Searching all five genomes for
`nifH`, the nitrogenase iron protein, returns exactly one hit: *Nostoc* 7120.
That is correct. *Nostoc* is the only diazotroph in this panel — the only one
that builds heterocysts and fixes atmospheric nitrogen. The other four genuinely
do not carry the gene, so finding nothing in them is the right answer, not a miss.

**The 16S phylogeny recovers the expected topology.** From a 1,488-column
alignment, Jukes-Cantor corrected, neighbour joining, midpoint rooted:

```
├── Prochlorococcus MIT9313  [0.0501]  ┐ marine picocyanobacteria
├── Synechococcus 6301       [0.0349]  ┘
└──┬── Cyanobacterium IPPAS  [0.0681]
   ├── Synechocystis 6803    [0.0409]
   └── Nostoc 7120           [0.0468]

tree fit R² = 0.974
```

## What it refuses to guess

Three places where the honest answer is "not determinable", and the tool gives it
rather than a number that merely looks precise.

**MinHash ANI saturates on this panel.** Two genomes 80% identical share 0.8²¹ ≈
1% of their 21-mers; by 75% it is 0.2%, and the sketch is measuring sampling
noise. These five genera diverged over a billion years ago, so most pairs share
**zero or one hash out of 5,000**. The raw output was "0.0%" and "62.7%" ANI —
numbers with no information in them. The API now returns `saturated: true` and
"too divergent to quantify by k-mer sketching", and the UI renders those cells as
saturated rather than as a value.

**Ungapped E-values were lying.** Karlin-Altschul λ and K have a closed form only
for *ungapped* alignment; gapped alignment explores a larger space, so its true λ
is smaller and ungapped E-values are optimistic. This was not academic — with
EDNAFULL (+5/−4), a long, gap-riddled, 40%-identity path scored **E = 10⁻²⁷**,
apparently overwhelming evidence for what was pure noise. `calibrate_gapped()`
fits λ and K by simulation, the way BLAST's parameter tables were built. The same
junk alignment now scores E ≈ 10⁻², and is rejected.

**GC skew locates an origin in only two of five genomes.** Cumulative GC skew
traces a V whose minimum marks the replication origin — but a random walk of *n*
steps wanders σ√n from its start, producing a convincing V with a clear minimum
by chance. `skew_strength` divides the observed range by that expectation.
Cyanobacteria are known to have unusually weak strand asymmetry, and only
*Prochlorococcus* (7.7×) and *Synechococcus* 6301 (3.3×) clear the threshold. The
other three report "weak skew" and no coordinate.

## Correctness

Where an external reference exists, the tests check against it. A test that only
compares the code to itself cannot catch a wrong algorithm.

| Component | Oracle | Result |
|---|---|---|
| Alignment scores | `Bio.Align.PairwiseAligner`, randomised inputs, four modes | exact match |
| Alignment tracebacks | independent re-scoring of the emitted alignment | exact match |
| Karlin-Altschul λ, K, H | NCBI's published ungapped tables | 4 significant figures |
| Neighbour joining | additive matrices from known trees | Robinson-Foulds 0, R² = 1.0 |
| Genetic code | known translations, table 11 | exact |
| GC content | published assembly values | exact |

Reproducing NCBI's parameters is the strongest single check, since λ, K and H are
three independent numbers falling out of a root-find and a renewal-theory sum:

| reward/penalty | λ (this / NCBI) | K (this / NCBI) | H (this / NCBI) |
|---|---|---|---|
| +1/−2 | 1.3327 / 1.33 | 0.6210 / 0.621 | 1.1241 / 1.12 |
| +1/−3 | 1.3741 / 1.37 | 0.7106 / 0.711 | 1.3072 / 1.31 |
| +2/−3 | 0.6337 / 0.634 | 0.4080 / 0.408 | 0.9124 / 0.912 |

Where no oracle exists, behaviour is pinned instead: that the conservation
posterior grows with sample size, that HMM transitions differ between gappy and
clean alignments, that MSA rows project back to their inputs, that affine gaps
prefer one long gap to several short ones.

`tests/test_ui_contract.py` additionally asserts the exact response fields the
frontend reads. TypeScript cannot check field names against a Python service, so
without it a rename would surface as a blank cell in the browser rather than a
failing build.

**140 tests. Ruff and `mypy --strict` clean across the package.**

## Performance

The `Iy` gap matrix depends on earlier columns of the *same* DP row, which looks
inherently sequential. It is a linear recurrence in the (max, +) semiring, so it
unrolls to

```
Iy[i,j] = e·j + max over k < j of ( M[i,k] + o − e(k+1) )
```

whose inner term is a running maximum — one `np.maximum.accumulate`. Together
with row-wise vectorisation of `M` and `Ix`, the entire inner loop leaves the
interpreter while still computing the exact optimum:

| Sequence length | Original | CyanoScope | Speedup |
|---|---|---|---|
| 200 bp | 0.051 s | 0.0024 s | 21× |
| 400 bp | 0.201 s | 0.0050 s | 40× |
| 800 bp | 0.796 s | 0.0129 s | 62× |
| 1600 bp | 3.266 s | 0.0357 s | 91× |

For gene-versus-genome work, dynamic programming is the wrong tool at any
constant factor — 1.5 kb against 6.4 Mb is 10¹⁰ cells. Seed-and-extend brings
that to about a second by paying for DP only where exact k-mer matches say it is
worth it. Searching the full *Nostoc* genome for a 16S gene finds all four
operons in **2.4 seconds**.

One memory note, because it decided a design choice: the obvious k-mer encoding
(`sliding_window_view`, then reduce) materialises an `(n−k+1, k)` array on first
arithmetic — over a gigabyte for a 6.4 Mb genome at k=21. Shifting a single 1-D
accumulator `k` times instead keeps peak memory at a few multiples of `n`, which
is what lets the whole panel be sketched inside a 512 MB container.

## Project structure

```
.
├── src/cyanoscope/
│   ├── core/                   The algorithms. Pure functions, no I/O.
│   │   ├── alphabet.py         2-bit encoding, IUPAC, reverse complement
│   │   ├── kmers.py            Rolling k-mer encoder (the memory fix above)
│   │   ├── scoring.py          Substitution matrices, affine gap parameters
│   │   ├── pairwise.py         Gotoh DP, four modes, vectorised
│   │   ├── chain.py            Seed-and-extend homology search
│   │   ├── stats.py            Karlin-Altschul E-values, distance corrections
│   │   ├── sketch.py           MinHash, Mash distance, ANI, saturation
│   │   ├── msa.py              Progressive and centre-star multiple alignment
│   │   ├── tree.py             NJ, UPGMA, Newick, bootstrap, midpoint rooting
│   │   ├── pssm.py             PSSMs, information content, logos, scanning
│   │   ├── hmm.py              Profile HMM, Viterbi, forward
│   │   ├── conservation.py     Entropy, Dirichlet-multinomial posterior
│   │   └── genomics.py         Composition, GC skew, ORFs, codon usage
│   ├── api/
│   │   ├── main.py             Routes, limits, error mapping, concurrency
│   │   ├── analysis.py         Request → response; shared with the CLI
│   │   ├── schemas.py          Pydantic models (these generate /docs)
│   │   └── datasets.py         Bundled fixtures and genome resolution
│   ├── io/
│   │   ├── fasta.py            Streaming parser, no dependencies
│   │   └── ncbi.py             Entrez retrieval, rate-limited
│   ├── cli.py                  Typer commands
│   └── config.py               Environment-driven settings
│
├── web/
│   ├── src/lib/api.ts          Typed client + snake_case → view-model adapter
│   ├── src/lib/types.ts        View models the components render
│   ├── src/components/tools/   One component per tool
│   ├── src/components/common/  Panel, DataTable, Heatmap, ErrorPanel, …
│   └── src/index.css           Palette and base styles
│
├── data/
│   ├── genomes.yaml            Accession manifest; `make data` fetches these
│   ├── fixtures/               Marker genes, committed (28 KB)
│   └── regions/                250 kb demo regions, committed (1.2 MB)
│
├── tests/                      140 tests; external oracles where they exist
├── scripts/                    Fixture and region builders
├── legacy/                     The original project, and what was wrong with it
└── docs/                       SCIENCE · API · ARCHITECTURE · DEPLOYMENT
```

## Getting started

Prerequisites: Python 3.11+, Node.js 18+

### 1. Clone and install

```bash
git clone https://github.com/PremKxmar/CyanoScope.git
cd CyanoScope

make install        # creates .venv and installs the package
```

`make install` uses [uv](https://docs.astral.sh/uv/) when present and falls back
to `venv` + `pip` otherwise.

### 2. Try it without downloading anything

The marker genes and demo regions are committed, so this works immediately:

```bash
make demo                                        # the analyses shown above
cyanoscope tree data/fixtures/16S_rRNA.fasta     # 16S phylogeny
cyanoscope search data/fixtures/nifH.fasta data/regions/NC_003272.1.fasta
```

### 3. Full genomes (optional)

```bash
make data           # ~18 MB from NCBI, one time
cyanoscope genome data/genomes/NC_005071.1.fasta
cyanoscope compare data/genomes/*.fasta
```

### 4. Run the workbench

Two terminals:

```bash
make dev            # API on http://localhost:8000, docs at /docs
make web            # workbench on http://localhost:5173
```

Vite proxies `/api` to the backend in development, so there is no CORS setup
locally. Or run both in containers with `docker compose up`.

### 5. Tests

```bash
make test           # 140 tests
make lint           # ruff format, ruff check, mypy --strict
```

## API reference

Interactive docs are generated from the type annotations at `/docs`. Full
reference in [docs/API.md](docs/API.md).

| Method | Endpoint | Purpose |
|---|---|---|
| GET | `/api/health` | Liveness, plus what data this instance has |
| GET | `/api/datasets` | Bundled marker gene sets |
| GET | `/api/datasets/{key}` | One set as FASTA |
| GET | `/api/genomes` | Genome manifest with availability |
| GET | `/api/genomes/{accession}` | Genome or demo region as FASTA |
| POST | `/api/align/pairwise` | Optimal pairwise alignment |
| POST | `/api/align/msa` | Multiple sequence alignment |
| POST | `/api/search` | Seed-and-extend homology search |
| POST | `/api/sketch` | MinHash comparison and ANI |
| POST | `/api/phylogeny` | Tree with optional bootstrap |
| POST | `/api/motif/build` | PSSM and sequence logo data |
| POST | `/api/motif/scan` | Scan a sequence for motif hits |
| POST | `/api/conservation` | Per-column conservation |
| POST | `/api/hmm` | Train a profile HMM and score sequences |
| POST | `/api/genome` | Composition, GC skew, ORFs |

```bash
curl -s -X POST localhost:8000/api/phylogeny \
  -H 'content-type: application/json' \
  -d '{"sequences":[{"name":"a","seq":"ACGT..."}],"method":"nj"}' \
  | jq -r '.ascii, .newick, .fit_r_squared'
```

Errors carry a readable `detail`: 400 for domain errors ("all sites must be the
same length; got [3, 4]"), 413 when input exceeds the deployment's limits, with
the message naming the cheaper endpoint or the CLI.

## Deployment

Two Render services from [`render.yaml`](render.yaml): a Docker web service for
the API and a static site for the workbench, both on the free tier. Full
walkthrough in [docs/DEPLOYMENT.md](docs/DEPLOYMENT.md).

**Backend** — New → Web Service, runtime Docker, root directory `.`, health check
path `/api/health`. Set `CYANOSCOPE_CORS_ORIGINS` to the static site's URL once
it exists; left as `*` the API is an open compute endpoint for anyone's page.

**Frontend** — New → Static Site, root directory `web`, build command
`npm ci && npm run build`, publish directory `dist`, rewrite `/*` →
`/index.html`. Set `VITE_API_URL` to the backend's URL **before the first
build** — Vite bakes it in at build time, so changing it later needs "Clear build
cache & deploy", not a restart. The rewrite rule is what stops a page refresh on
`#/phylogeny` from 404ing.

Key environment variables:

| Variable | Default | Purpose |
|---|---|---|
| `CYANOSCOPE_CORS_ORIGINS` | `*` | Allowed origins; set explicitly in production |
| `CYANOSCOPE_MAX_UPLOAD_BASES` | `20000000` | Reject larger payloads (8 M on the free tier) |
| `CYANOSCOPE_MAX_ALIGNMENT_CELLS` | `16000000` | Largest full-traceback DP matrix |
| `CYANOSCOPE_MAX_CONCURRENT_JOBS` | `2` | Bound on simultaneous CPU-bound work |
| `VITE_API_URL` | — | Backend URL, baked into the frontend at build time |

On the free tier both services sleep after ~15 minutes idle, so the first request
back takes roughly 50 seconds. Worth warming both URLs before a demo.

## Known limitations

Being straight about what this is and is not.

- **Nucleotides only.** No protein alignment, no BLOSUM or PAM. The scoring
  matrices are 5×5 over A/C/G/T plus an ambiguous class.
- **Gapped E-values are fitted, not derived.** `calibrate_gapped()` runs 300
  replicates by default, putting roughly 5% standard error on λ. Enough to
  separate signal from noise, not a substitute for BLAST's tabulated values.
- **ORF finding is purely *ab initio*.** No ribosome binding site model, no
  coding-potential score. The output is candidates, not a gene set.
- **Progressive MSA is greedy.** No iterative refinement, so it inherits the
  standard failure mode: an early mistake in the guide tree cannot be undone.
- **The deployed instance serves 250 kb regions, not whole genomes.** A free
  container has 512 MB of RAM and an ephemeral filesystem. Whole-genome work
  belongs on the CLI, where no size limit applies.
- **Single worker.** The API runs one uvicorn worker behind a concurrency
  semaphore, sized for a one-CPU free instance. Scaling out would need a real job
  queue rather than `asyncio.to_thread`.
- **No authentication.** Every endpoint is open. Fine for a public demo, not for
  anything with a cost attached.

## License

MIT © Prem Kumar R

Genome sequences are retrieved from NCBI GenBank and are in the public domain.
Biopython is used in the test suite as a reference oracle, under its own licence.
