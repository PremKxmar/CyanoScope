# Original implementation

The first-year version of this project, kept for provenance. It is not imported
by anything in `src/` and is not installed with the package.

| File | What it did |
|---|---|
| `main.py` | CLI menu; loaded FASTA and dispatched to the analyses |
| `app.py` | Tkinter GUI wrapping `main.py` by monkey-patching `input()` and capturing stdout |
| `pairwise_alignment.py` | Needleman-Wunsch and Smith-Waterman, linear gaps, pure-Python DP |
| `semiglobal.py` | Semi-global alignment |
| `MSA_Star.py` | Centre-star multiple alignment |
| `MSA_PSSM.py` | PSSM construction and scanning |

## What the rewrite changed, and why

**The truncation.** `main.py` set `MAX_LINES = 20` and read only the first 20
lines of each FASTA record — 1,400 of *Synechocystis*'s 3,573,470 bases, about
0.04% of the file. This was forced by the performance of interpreted `O(n²)` DP,
and it meant no analysis ever touched the data the project was ostensibly about.

Four components were not merely slow but incorrect:

**Bayesian conservation** (`main.py:compute_bayesian_posterior`) computed
`conservation * (1 - prior) + prior`. That is a linear rescaling of the observed
frequency, not a posterior: it returns the same confident-looking number for two
sequences as for two hundred. Replaced with a Dirichlet-multinomial posterior
that integrates over the unknown base frequencies, so confidence tracks evidence.

**HMM training** (`main.py:train_hmm`) assigned every transition a hardcoded
`0.33` and never examined the alignment. Nothing was trained, and the returned
object could not score a sequence. Replaced with a Plan-7 profile HMM with
counted transitions, pseudocounts, and Viterbi/forward decoding in log space.

**Star alignment** (`MSA_Star.py`) padded sequences to equal length after the
fact rather than propagating each pairwise alignment's gaps back into the rows
already merged, so the output columns did not correspond to alignment positions.
Superseded by progressive profile alignment; the star method is retained in
`core/msa.py` with the propagation fixed, so the two can be compared.

**PSSM scoring** (`MSA_PSSM.py:calc_score`, line 60) indexed
`pssm_profile[base][position]` while `fill_profile` returned
`profile[position][base]`. Any real input raised `KeyError`.

See [`docs/SCIENCE.md`](../docs/SCIENCE.md) for the methods that replaced these.
