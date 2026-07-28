# Methods

What each module computes, why that method and not an easier one, and where the
result stops being trustworthy. Every claim of correctness here is backed by a
test in `tests/`.

---

## 1. Pairwise alignment — `core/pairwise.py`

**Problem.** Find the arrangement of two sequences, with gaps, that maximises a
scoring function.

**Method.** Gotoh (1982) dynamic programming with affine gap penalties. Three
matrices are maintained: `M` (residues aligned), `Ix` (gap in target) and `Iy`
(gap in query), with a gap run of length *L* costing `open + extend·(L−1)`.

Affine penalties are not a refinement — they change what the alignment *means*.
A single insertion of 20 bases is one mutational event; 20 scattered
single-base gaps are twenty. A linear penalty prices those identically and so
prefers biologically absurd alignments.

**Modes.** The four differ only in which end gaps are free:

| Mode | Free end gaps | Use |
|---|---|---|
| `global` (Needleman-Wunsch) | none | two full genes of similar length |
| `local` (Smith-Waterman) | n/a — zero-floored | conserved island in two genomes |
| `semiglobal` | all four ends | overlapping reads, contig joins |
| `glocal` | target only | locate a gene inside a genome |

**Vectorisation.** `M` and `Ix` at row *i* depend only on row *i−1*, so they
vectorise directly. `Iy` depends on earlier columns of the *same* row, which
appears inherently sequential — but

$$I_y[i,j] = \max\big(M[i,j-1] + o,\; I_y[i,j-1] + e\big)$$

is a linear recurrence in the (max, +) semiring, and therefore unrolls to

$$I_y[i,j] = e\cdot j + \max_{k<j}\big(M[i,k] + o - e(k+1)\big)$$

whose inner term is a running maximum — one `np.maximum.accumulate`. The result
is **exact** Gotoh with no band and no heuristic, 20–90× faster than the
cell-by-cell version depending on length.

**Validation.** Scores match `Bio.Align.PairwiseAligner` on randomised inputs
across all four modes; tracebacks are independently re-scored and must equal the
reported optimum. Ungapped `M`↔`Ix`/`Iy` transitions are disallowed (standard),
so pathological adjacent-gap cases may differ from implementations that allow them.

**Limits.** Full traceback needs 3 bytes per DP cell, capped at 16M cells
(~48 MB). Beyond that use `core/chain.py`.

> Gotoh, O. (1982). *An improved algorithm for matching biological sequences.*
> J Mol Biol 162(3):705–708.

---

## 2. Homology search — `core/chain.py`

**Problem.** A 1.5 kb gene against a 6.4 Mbp genome is 10¹⁰ DP cells. Not viable.

**Method.** BLAST's seed-and-extend strategy:

1. index every k-mer of the query (k = 11 by default);
2. stream the target, collecting seed hits;
3. bin hits by diagonal `target_pos − query_pos` — a gap-free homology lies on one
   diagonal, and an indel merely shifts it, so a tolerance of ±32 keeps a hit
   together;
4. keep diagonal clusters carrying enough seeds to beat chance;
5. run **exact** Gotoh local alignment in a window around each cluster.

The heuristic is only in *where to look*. What gets reported at each locus is the
optimal local alignment, not an approximation.

**Why k = 11.** In a 3 Mbp genome, a given 11-mer occurs by chance ~0.7 times
(4¹¹ = 4.2 × 10⁶), keeping the candidate list short. At 75% identity — typical
between cyanobacterial genera — an 11-mer survives with probability 0.75¹¹ ≈ 4%,
which over a 1.5 kb gene still yields ~60 seeds. Lower k for more remote homology,
at the cost of more candidate windows.

**Validated result.** Given the *E. coli* 16S rRNA reference (a different phylum),
this recovers the rRNA operons from all five genomes at 72–75% identity, and the
operon counts match what is known for each organism.

---

## 3. Alignment statistics — `core/stats.py`

**Problem.** A raw score of 200 is excellent between two 1 kb genes and
unremarkable between two 6 Mbp genomes.

**Method.** Karlin-Altschul theory: optimal ungapped local alignment scores follow
a Gumbel distribution, so

$$E = K\,m\,n\,e^{-\lambda S}$$

is the number of alignments scoring ≥ *S* expected by chance. λ is the unique
positive root of $\sum_{i,j} p_i p_j e^{\lambda s_{ij}} = 1$, solved by bisection.
*K* comes from the renewal-theory sum

$$\sigma = \sum_{k\ge1}\frac1k\Big[P(S_k>0) + E\big(e^{\lambda S_k};S_k\le0\big)\Big],
\qquad K = \frac{\lambda\,d\,e^{-2\sigma}}{H(1-e^{-\lambda d})}$$

with the walk distribution obtained by repeated convolution.

**Validation.** Reproduces NCBI's published ungapped parameters to four
significant figures:

| reward/penalty | λ (ours / NCBI) | K (ours / NCBI) | H (ours / NCBI) |
|---|---|---|---|
| +1/−2 | 1.3327 / 1.33 | 0.6210 / 0.621 | 1.1241 / 1.12 |
| +1/−3 | 1.3741 / 1.37 | 0.7106 / 0.711 | 1.3072 / 1.31 |
| +2/−3 | 0.6337 / 0.634 | 0.4080 / 0.408 | 0.9124 / 0.912 |

**The gapped caveat, and why it matters.** Those parameters are for *ungapped*
alignment. Gapped alignment explores a larger space, so its true λ is smaller and
ungapped E-values are **optimistic**. This is not academic: with EDNAFULL (+5/−4),
a long, gap-riddled, ~40%-identity path scored E ≈ 10⁻²⁷ under ungapped
parameters — apparently overwhelming evidence for pure noise.

`calibrate_gapped()` fixes it by doing what BLAST's parameter tables were built
with: align many random sequence pairs, fit a Gumbel by moments
(λ = π/(σ√6), K = e^{λμ−γ}/mn). For EDNAFULL this gives λ = 0.066 versus 0.192
ungapped, and re-scores that same junk alignment at E ≈ 10⁻², correctly rejected.
Percent identity is enforced as a second, independent filter.

> Karlin, S. & Altschul, S.F. (1990). PNAS 87:2264–2268.

---

## 4. Genome sketching — `core/sketch.py`

**Method.** Bottom-*s* MinHash. Each genome reduces to the 5,000 smallest 64-bit
hashes of its canonical 21-mers (k-mer and reverse complement collapse to one
value, so strand orientation is irrelevant). Jaccard is estimated from the merged
sketch and converted to a mutation rate:

$$d = -\frac1k\ln\frac{2j}{1+j}, \qquad \text{ANI} = 100(1-d)$$

**Where it fails, and why the tool says so.** Two genomes 80% identical share
0.8²¹ ≈ 1% of their 21-mers; by 75% it is 0.2%, and the sketch is measuring
sampling noise. This project's five genera diverged over a billion years ago, so
**most pairs saturate** — the raw output was 0.0% and 62.7% ANI, values
corresponding to zero and one shared hash.

Rather than present those, `compare()` returns `saturated: true` and the verdict
"too divergent to quantify by k-mer sketching". For relationships that deep, use
marker-gene alignment (§2 + §6). Composition-based distance
(`tnf_distance_matrix`) degrades more gracefully but is a weak signal — convergent
GC content can pull unrelated genomes together.

> Ondov, B. et al. (2016). *Mash: fast genome and metagenome distance estimation.*
> Genome Biology 17:132.

---

## 5. Multiple sequence alignment — `core/msa.py`

**Method.** Progressive alignment (Feng-Doolittle / CLUSTAL): build a guide tree
from k-mer distances, then align along it from the closest pairs outward, carrying
whole **profiles** forward. Column-versus-column similarity is the expected
substitution score under the two columns' base distributions,

$$s(u,v) = \sum_{a,b} f_u(a)\,f_v(b)\,S_{ab}$$

which is one matrix product over all column pairs, damped by column occupancy so
two all-gap columns are not scored as a strong match. The DP itself reuses the
verified Gotoh recurrence from §1 rather than reimplementing it.

**Why not star alignment.** The original used centre-star: pick the sequence with
the best summed score, align everything to it. Two problems. Every sequence is
forced through one arbitrary centre, so two closely related sequences are only
aligned indirectly; and gaps introduced by a later pairwise alignment were never
propagated back into rows already merged, so the output columns did not line up —
it was not an alignment. Star alignment is retained (fixed) for comparison.

**Guide tree.** UPGMA by default. It assumes a molecular clock, which is wrong
here, but the guide tree only decides *merge order* and its strictly nested
clusters map directly onto the merge schedule. NJ is used for the reported
phylogeny, where the clock assumption would matter.

---

## 6. Phylogenetics — `core/tree.py`

**Method.** Neighbour joining (Saitou & Nei, 1987). At each step the pair
minimising

$$Q_{ij} = (r-2)d_{ij} - \sum_k d_{ik} - \sum_k d_{jk}$$

is joined. Subtracting the row sums is the essential part: it corrects for how far
each taxon sits from everything else, so two unrelated fast-evolving lineages are
not paired merely because both are far from the rest. That failure mode —
long-branch attraction — is what naive closest-pair clustering does, and it is a
live risk here because *Prochlorococcus* has undergone dramatic genome reduction
and evolves markedly faster than *Nostoc*.

**Distance correction.** Raw percent difference underestimates divergence, since a
site that mutated twice may look unchanged. Jukes-Cantor corrects this; Kimura
2-parameter additionally separates transitions from transversions. Note that K2P
implies *more* hidden change for a given number of transitions than for the same
number of transversions, because transitions saturate faster.

**Validation.** NJ is provably exact on an additive distance matrix, so feeding it
distances taken from a known tree must return that tree — Robinson-Foulds distance
0, R² = 1.0. Both are asserted in `tests/test_tree.py`, along with a
long-branch-attraction case.

**Rooting.** NJ produces an *unrooted* tree; where the root goes changes which
group looks basal. With no outgroup available, `midpoint_root()` places it halfway
along the tree's diameter and removes the degree-2 artefact left by rooting at the
final join.

**Result.** From a 1,488-column 16S alignment of the five genomes, R² = 0.974, and
the topology places *Prochlorococcus* with *Synechococcus* — the expected marine
picocyanobacterial grouping.

---

## 7. Motifs and PSSMs — `core/pssm.py`

**Method.** Log-odds scoring matrix from aligned sites, with a
√n/4 pseudocount per base (Lawrence/Liu). Pseudocounts are not cosmetic: without
them a base unobserved in five examples scores −∞ and vetoes otherwise perfect
matches, which is a claim the data does not support.

Information content per position,
$IC_i = \sum_a p_{ia}\log_2(p_{ia}/b_a)$, is the height of a sequence-logo column:
2 bits for a position fixed to one base under a uniform background, 0 for one
carrying no preference.

**Thresholds.** Score cutoffs are derived from the null by sampling random windows
from the background and taking the appropriate quantile, rather than being guessed.
Background composition matters — in a 31% GC genome, assuming 0.25 per base
systematically overstates how surprising an AT-rich motif is.

---

## 8. Profile HMMs — `core/hmm.py`

**Method.** Plan-7-style architecture: for each of *L* consensus columns a triple
(match, insert, delete), with transitions only within a column or to the next.
Columns with ≥ 50% occupancy become match states (HMMER's `symfrac` heuristic,
which stops ragged insertions in one sequence from inflating model length).
Emissions and transitions are counted from the alignment with Laplace
pseudocounts. Viterbi gives the best path; forward sums over **all** paths, which
is the statistically correct question for homology — a sequence matching the
family moderately well in many ways is real evidence, and Viterbi discards all but
one of those ways.

Everything runs in log space: a 1.5 kb sequence multiplies thousands of
probabilities and would otherwise underflow within a few hundred positions.

**What was wrong before.** The original `train_hmm` assigned every transition a
hardcoded 0.33 and never examined the data. Nothing was trained and no sequence
could be scored.

> Krogh, A. et al. (1994). *Hidden Markov models in computational biology.*
> J Mol Biol 235:1501–1531.

---

## 9. Conservation — `core/conservation.py`

Three views of the same alignment:

- **Shannon entropy** — how variable is this column on its own terms?
- **Information content** — how surprising relative to background composition?
- **Bayesian posterior** — given how few sequences we have, how confident are we
  that this column is genuinely constrained?

The posterior compares two models per column using the counts as evidence: a
*conserved* model (Dirichlet with concentration ≪ 1, favouring distributions
concentrated on one base) against a *variable* model matching the background.
Their marginal likelihoods are Dirichlet-multinomial, so the unknown base
frequencies are integrated out rather than fitted, and combined through Bayes' rule.

**Why this and not the original.** The original computed
`conservation × (1 − prior) + prior` — a linear rescaling of the observed
frequency, returning a confident-looking number bounded away from zero regardless
of the evidence. It gives the same answer for 2 sequences as for 200. The
Dirichlet-multinomial version does not:

| Sequences supporting an invariant column | Posterior |
|---|---|
| 2 | 0.457 |
| 3 | 0.596 |
| 5 | 0.778 |
| 20 | 0.986 |

That dependence on sample size is the entire point of doing this probabilistically.
A practical consequence: with five sequences, no column can reach a posterior of
0.9, so `conserved_regions()` returns nothing at the default threshold. That is
correct behaviour, and the CLI says so rather than silently returning an empty list.

---

## 10. Genome analysis — `core/genomics.py`

**GC skew.** The leading and lagging strands of a replicating chromosome
experience different mutational pressure — cytosine deaminates faster while single
stranded, which the leading strand spends more time being. The result is an excess
of G over C on the leading strand that flips sign at the origin and again at the
terminus, so the *cumulative* skew traces a V whose minimum marks *oriC*. No genes,
no annotation, just base composition.

**With a caveat this dataset forces.** A random walk of *n* steps wanders about
σ√n from its start, producing a V-shaped-looking curve with a clear minimum for
free. `SkewResult.strength` divides the observed range by that expectation.
Cyanobacteria are known to have unusually weak GC skew, and of these five genomes
only *Prochlorococcus* (7.7×) and *Synechococcus* 6301 (3.3×) clear the threshold
of 3×; the other three sit at 1.5–2.0×, not meaningfully different from a random
walk. Only the confident calls are reported as locations.

**ORF finding.** All six frames, translation table 11 (bacterial — also the
ancestor of the chloroplast code, chloroplasts being descended from an
endosymbiotic cyanobacterium). ATG, GTG and TTG are all accepted as starts, since
the latter two are common in cyanobacteria. Purely *ab initio*: no ribosome
binding site model and no coding-potential score, so the output is candidates, not
a gene set.

**Codon usage.** RSCU normalises each codon's frequency against equal use of its
synonyms, so 1.0 means "no preference" regardless of family size.

---

## Reproducing everything

```bash
make install && make data && make demo
make test-all
```
