# UI generation prompt

Paste the block below into Google AI Studio (or any UI-generating tool) to
produce the frontend. It is written against the real API contract in
[`API.md`](API.md), so the generated components will wire up to the running
backend without rework.

**After generating:** drop the files into `web/src/`, replacing `App.tsx` and
`index.css`. Keep `web/src/lib/api.ts` and `web/src/lib/types.ts` — they are the
typed client, already complete for every endpoint. Then `cd web && npm run build`.

---

## The prompt

````text
Build a React + TypeScript single-page web application called **CyanoScope**, a
comparative genomics workbench for cyanobacterial genomes. Use Vite, React 18,
TypeScript and Tailwind CSS. No component library — write the components.

## Context

The backend is a FastAPI service that implements sequence alignment, homology
search, genome sketching, phylogenetics, motif discovery and profile HMMs from
scratch. This UI is the interface to it. The audience is biologists and
bioinformaticians; the tone should be that of a serious scientific instrument,
not a consumer app. It must look credible to someone who uses BLAST daily.

## Design direction

- **Dark, technical, precise.** Near-black background (#0A0E1A), elevated panels
  (#121828), hairline borders (#1F2937). A single cyan-to-teal accent
  (#22D3EE → #2DD4BF) used sparingly — it should read as instrumentation, not
  decoration. Cyanobacteria are blue-green; lean into that without being literal.
- **Typography.** Inter or system sans for the interface; a monospace
  (JetBrains Mono, ui-monospace) for every sequence, alignment, score and
  coordinate. Sequence data must NEVER render in a proportional font.
- **Density over whitespace.** This is a tool. Show numbers. Tables with
  right-aligned numerics and tabular figures (`font-variant-numeric: tabular-nums`).
- Rounded corners no larger than 8px. Subtle 150ms transitions. No gradients on
  large surfaces, no drop shadows on dark panels, no emoji anywhere.
- Fully responsive down to 768px; below that, stack panels vertically and let
  wide content scroll horizontally inside its own container. The page body must
  never scroll sideways.
- Respect `prefers-reduced-motion`.
- Accessible: visible focus rings, labelled inputs, ARIA on custom controls,
  contrast at least 4.5:1 for body text.

## Layout

A persistent left sidebar (collapsible below 1024px) listing the tools, and a
main content area. A slim top bar shows the app name and a live API status dot
(green when `/api/health` succeeds, amber while loading, red on failure with the
error message on hover).

## Tools (one view each)

### 1. Pairwise Alignment
Two large monospace textareas (query, target) that accept raw sequence or pasted
FASTA. A "load example" control populating from the bundled datasets.
Controls: method (segmented control — Global / Local / Semi-global / Glocal),
substitution matrix (select), gap open and gap extend (number inputs).

Results: a stat row (score, bit score, E-value, identity %, gaps %, length,
elapsed ms), then the alignment rendered in monospace blocks of 60 columns with
coordinates on both sides, exactly as `formatted` returns — but rendered as real
DOM so you can colour it: identical positions in default text, mismatches in
amber, gaps dimmed. Show the CIGAR string in a copyable field.

### 2. Genome Search
"Find a gene inside a genome." Query textarea plus a genome selector. Controls:
seed length k (slider 6–24, default 11), minimum identity (slider), E-value
cutoff, both-strands toggle.

Results: a sortable table of hits — strand, start, end, length, identity,
bit score, E-value, seed count. Above it, a horizontal track representing the
target sequence with each hit drawn as a mark at its coordinate, plus-strand
above the line and minus-strand below. Clicking a row expands its alignment
inline.

### 3. Compare Genomes
Select two or more sequences. Shows a symmetric ANI matrix as a heatmap.

**Critical:** each comparison has a `saturated` boolean. When it is true the
estimate is meaningless — render that cell in a neutral grey with the label
"saturated", NOT a number, and surface the `verdict` string on hover. Include a
short explanatory note: below roughly 80% ANI too few k-mers survive for the
estimate to carry information. Getting this right is the point of the view; a
tool that displays a confident wrong number is worse than one that says it
does not know.

### 4. Phylogeny
Select three or more sequences (default to the bundled 16S rRNA set). Controls:
method (Neighbour joining / UPGMA), distance model (Jukes-Cantor / Kimura 2P /
identity), bootstrap replicates (0–500).

Results: a **rectangular cladogram rendered as inline SVG** — horizontal branches
whose lengths are proportional to `branch_length`, leaf labels right-aligned in
monospace, a scale bar. Draw the tree from the nested `tree` object (each node
has `name`, `branch_length`, `support`, `children`). When `support` is present,
show it at the node and de-emphasise branches below 0.7 (thinner stroke, muted)
— weak support must not look like fact. Beside it: the distance matrix as a
heatmap, the Newick string in a copyable field, and `fit_r_squared` labelled
"tree fit".

Write the SVG layout yourself: assign each leaf a y position in order, each
internal node the mean of its children's, and x by cumulative branch length.

### 5. Multiple Alignment
Select two or more sequences. Renders the alignment as a scrollable monospace
grid with sequence names in a frozen left column, base-coloured cells
(A green, C blue, G amber, T red, gaps dimmed — muted, not saturated), a
consensus row beneath, and a conservation bar above. Show depth, columns and
sum-of-pairs score.

### 6. Motifs
Input: a list of equal-length sites (textarea, one per line, or FASTA).

Results: a **sequence logo as inline SVG** — one stack per position, each letter
scaled vertically by its `height` from the `logo` array (already in bits), tallest
at top, y-axis labelled 0–2 bits. Use the same base colours as the alignment view.
Below: consensus, IUPAC degenerate consensus, total information in bits, and the
log-odds matrix as a heatmap table.

Second panel: scan a target sequence with the built matrix, showing hits with
position, strand, score and the matched subsequence.

### 7. Genome Analysis
Select or paste a genome. Shows length, GC content and base composition, then two
line charts as inline SVG: GC content in sliding windows, and cumulative GC skew.

**Critical:** on the cumulative skew chart, mark the predicted replication origin
and terminus **only when `skew_confident` is true**. When it is false, show the
curve with a note that the skew is too weak to locate an origin
(display `skew_strength` as "Nx a random walk"). A random walk produces a
V-shaped curve with a clear minimum by chance, so an unconditional marker would
be inventing a result.

Optional ORF finding, results in a table with a protein preview.

### 8. Profile HMM
Input: an alignment plus sequences to score. Shows model length and consensus,
and for each scored sequence: forward bits, Viterbi bits, and the state path
rendered as a coloured strip (M / I / D). Positive bits means the sequence looks
like a family member — label it as such rather than showing a bare number.

## Data loading

On mount, call `GET /api/datasets` for the bundled marker gene sets — 16S rRNA,
psbA, rbcL and nifH, each with sequences from the five genomes. Every sequence
input should offer these as one-click examples; the app must be immediately
usable with no typing.

`GET /api/genomes` returns the genome manifest, each entry with an `available`
flag. On the hosted deployment these are `false` — when a genome is unavailable,
show it greyed with a tooltip explaining it must be downloaded locally with
`make data`. Do not let the user select it and then fail.

## API integration

Import the existing typed client:

```ts
import { api, parseFasta, toBareSequence, formatEValue, formatBases, ApiError } from "./lib/api";
import type { PairwiseResponse, SearchResponse, TreeNode /* ... */ } from "./lib/types";
```

Do NOT call `fetch` directly and do NOT redefine these types — the client already
handles base URLs, timeouts and error extraction.

Available methods: `api.health()`, `api.listDatasets()`, `api.getDatasetFasta(key)`,
`api.listGenomes()`, `api.getGenomeFasta(accession, maxLength?)`, `api.pairwise()`,
`api.msa()`, `api.search()`, `api.sketch()`, `api.phylogeny()`, `api.buildMotif()`,
`api.scanMotif()`, `api.conservation()`, `api.hmm()`, `api.genome()`.

## States — treat these as first-class, not afterthoughts

- **Loading.** Analyses take 1–5 seconds and the free-tier backend cold-starts in
  30–60s. Show a determinate-feeling progress state with what is happening
  ("aligning 5 sequences…"), never a bare spinner. Disable submit while running.
- **Errors.** `ApiError` carries `message` written for humans, and `isTooLarge`
  for 413s. Render the message in a bordered panel with a suggested next step;
  for size errors, say the input is too large for the hosted instance and that
  the CLI has no such limit. Never show a raw status code alone.
- **Empty.** Before first run, show what the tool does and a one-click example.
  Never show an empty table with no explanation.
- **Zero results.** "No significant hits" plus a concrete suggestion (lower the
  minimum identity, reduce k).

## Non-negotiables

1. Sequence data always monospace.
2. Never display a saturated ANI value as a number.
3. Never mark a replication origin when `skew_confident` is false.
4. Never render bootstrap support below 0.7 as though it were certain.
5. Every number gets a unit or a label.
6. No fabricated data anywhere — if the API has not returned, show a loading or
   empty state, never a placeholder that looks like a result.

Produce complete, working TypeScript with no `any`, no TODO comments and no
placeholder handlers. Split into one component file per tool plus shared
primitives (Panel, StatRow, DataTable, SequenceInput, Heatmap, ErrorPanel).
````

---

## After generating

```bash
cd web
npm install
npm run typecheck   # must pass with no errors
npm run build
npm run dev         # http://localhost:5173, proxied to the API on :8000
```

Run the API in another terminal with `make dev`.

If the generated code invents its own `fetch` calls or duplicates the types,
point it back at `src/lib/api.ts` and `src/lib/types.ts` — those are already
correct and complete, and mismatches there are the most likely source of runtime
errors.
