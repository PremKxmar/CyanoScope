/**
 * Client for the CyanoScope API.
 *
 * The Python service speaks snake_case and reports identity as a 0-1 fraction;
 * the components in this app were written against camelCase view models with
 * percentages. Rather than rewrite either side, everything below the `request`
 * helper is an adapter: one place that knows both shapes, so a change to the
 * Python schema is a change to one file.
 *
 * Endpoint reference: docs/API.md
 */

import {
  AniMatrixResponse,
  ApiError,
  DatasetItem,
  FastaRecord,
  GenomeAnalysisRequest,
  GenomeAnalysisResponse,
  GenomeManifestItem,
  HmmRequest,
  HmmResponse,
  MotifBuildRequest,
  MotifBuildResponse,
  MotifScanRequest,
  MotifScanResponse,
  MsaRequest,
  MsaResponse,
  PairwiseRequest,
  PairwiseResponse,
  PhylogenyRequest,
  PhylogenyResponse,
  SearchRequest,
  SearchResponse,
} from './types';

export { ApiError };

/**
 * Empty in development: vite.config.ts proxies /api to the Python service.
 * Render injects the API host at build time via VITE_API_URL.
 */
const BASE_URL = (import.meta.env.VITE_API_URL ?? '').replace(/\/$/, '');

/** Render free instances cold-start in 30-60s, so give them room. */
const TIMEOUT_MS = 90_000;

const MATRIX_MAP: Record<string, string> = {
  'NUC.4.4': 'EDNAFULL',
  EDNAFULL: 'EDNAFULL',
  SIMPLE: 'SIMPLE',
  TRANSITION: 'TRANSITION',
};

const METHOD_MAP: Record<string, string> = {
  global: 'needleman-wunsch',
  local: 'smith-waterman',
  semiglobal: 'semiglobal',
  glocal: 'glocal',
};

const MODEL_MAP: Record<string, string> = {
  jc: 'jukes-cantor',
  k2p: 'kimura-2p',
  identity: 'identity',
};

// --------------------------------------------------------------------------
// Sequence helpers
// --------------------------------------------------------------------------

export function parseFasta(text: string): FastaRecord[] {
  if (!text?.trim()) return [];
  const records: FastaRecord[] = [];
  let header = '';
  let chunks: string[] = [];

  const flush = () => {
    if (!header && chunks.length === 0) return;
    const label = header || `Seq_${records.length + 1}`;
    records.push({
      id: label.split(/\s+/)[0],
      header: label,
      sequence: chunks.join('').toUpperCase().replace(/[^A-Z-]/g, ''),
    });
  };

  for (const raw of text.split(/\r?\n/)) {
    const line = raw.trim();
    if (!line) continue;
    if (line.startsWith('>')) {
      flush();
      header = line.slice(1).trim();
      chunks = [];
    } else {
      chunks.push(line);
    }
  }
  flush();
  return records.filter((r) => r.sequence.length > 0);
}

export function toBareSequence(text: string): string {
  if (!text) return '';
  const parsed = parseFasta(text);
  if (parsed.length > 0) return parsed[0].sequence;
  return text.toUpperCase().replace(/[^A-Z-]/g, '');
}

export function formatEValue(value: number): string {
  if (value === 0) return '0';
  if (value < 1e-4 || value > 1e4) return value.toExponential(1);
  return value.toPrecision(3);
}

export function formatBases(n: number): string {
  if (n >= 1e6) return `${(n / 1e6).toFixed(2)} Mb`;
  if (n >= 1e3) return `${(n / 1e3).toFixed(1)} kb`;
  return `${n} bp`;
}

/** The `|` character between aligned rows: identity, mismatch or gap. */
function matchLine(a: string, b: string): string {
  let out = '';
  for (let i = 0; i < Math.min(a.length, b.length); i++) {
    if (a[i] === '-' || b[i] === '-') out += ' ';
    else if (a[i] === b[i]) out += '|';
    else out += '.';
  }
  return out;
}

const pct = (fraction: number) => Math.round(fraction * 1000) / 10;

// --------------------------------------------------------------------------
// Transport
// --------------------------------------------------------------------------

async function request<T>(path: string, init?: RequestInit): Promise<T> {
  const controller = new AbortController();
  const timer = setTimeout(() => controller.abort(), TIMEOUT_MS);

  let response: Response;
  try {
    response = await fetch(`${BASE_URL}${path}`, {
      ...init,
      signal: controller.signal,
      headers: { 'Content-Type': 'application/json', ...(init?.headers ?? {}) },
    });
  } catch (error) {
    clearTimeout(timer);
    if (error instanceof DOMException && error.name === 'AbortError') {
      throw new ApiError(
        'The request timed out. Large inputs can exceed what the hosted instance allows — try a shorter sequence, or run the CLI locally.',
        408,
      );
    }
    throw new ApiError('Could not reach the API. It may be starting up; try again in a moment.', 0);
  } finally {
    clearTimeout(timer);
  }

  if (!response.ok) {
    throw new ApiError(await explain(response), response.status, response.status === 413);
  }
  const contentType = response.headers.get('content-type') ?? '';
  if (contentType.includes('application/json')) return (await response.json()) as T;
  return (await response.text()) as unknown as T;
}

/** FastAPI puts a readable reason in `detail`; validation errors put a list there. */
async function explain(response: Response): Promise<string> {
  try {
    const body = await response.json();
    if (typeof body.detail === 'string') return body.detail;
    if (Array.isArray(body.detail)) {
      return body.detail
        .map((d: { loc?: (string | number)[]; msg?: string }) =>
          `${d.loc?.slice(1).join('.') ?? 'input'}: ${d.msg ?? 'is invalid'}`,
        )
        .join('; ');
    }
    return JSON.stringify(body);
  } catch {
    return `Request failed with status ${response.status}.`;
  }
}

const post = <T>(path: string, body: unknown) =>
  request<T>(path, { method: 'POST', body: JSON.stringify(body) });

const scoring = (matrix: string, gapOpen: number, gapExtend: number) => ({
  matrix: MATRIX_MAP[matrix] ?? 'EDNAFULL',
  gap_open: gapOpen,
  gap_extend: gapExtend,
});

// --------------------------------------------------------------------------
// Metadata
// --------------------------------------------------------------------------

export async function getHealth(): Promise<{ status: string; version: string }> {
  return request('/api/health');
}

export async function getDatasets(): Promise<DatasetItem[]> {
  const raw = await request<
    Array<{
      key: string;
      label: string;
      description: string;
      sequences: Array<{ id: string; name: string; description: string; length: number }>;
    }>
  >('/api/datasets');

  return raw.map((d) => ({
    id: d.key,
    key: d.key,
    name: d.label,
    description: d.description,
    type: 'marker gene',
    count: d.sequences.length,
    lengthAvg: d.sequences.length
      ? Math.round(d.sequences.reduce((sum, s) => sum + s.length, 0) / d.sequences.length)
      : 0,
  }));
}

export async function getDatasetFasta(key: string): Promise<string> {
  return request<string>(`/api/datasets/${encodeURIComponent(key)}`);
}

export async function getGenomes(): Promise<GenomeManifestItem[]> {
  const raw = await request<
    Array<{
      accession: string;
      organism: string;
      short_name: string;
      notes: string;
      available: boolean;
      length: number | null;
      is_region: boolean;
      full_length: number | null;
    }>
  >('/api/genomes');

  return raw.map((g) => ({
    accession: g.accession,
    name: g.short_name,
    species: g.organism,
    strain: g.notes,
    length: g.length ?? g.full_length ?? 0,
    gcContent: 0,
    available: g.available,
    unavailableReason: g.available
      ? undefined
      : 'Not downloaded on this instance. Run `make data` locally for the full genome.',
    isRegion: g.is_region,
  }));
}

export async function getGenomeFasta(accession: string, maxLength?: number): Promise<string> {
  const query = maxLength ? `?max_length=${maxLength}` : '';
  return request<string>(`/api/genomes/${encodeURIComponent(accession)}${query}`);
}

// --------------------------------------------------------------------------
// Analyses
// --------------------------------------------------------------------------

export async function runPairwise(req: PairwiseRequest): Promise<PairwiseResponse> {
  const data = await post<{
    score: number;
    bit_score: number;
    e_value: number;
    identity: number;
    gap_fraction: number;
    length: number;
    matches: number;
    mismatches: number;
    cigar: string;
    query_aligned: string;
    target_aligned: string;
    query_start: number;
    query_end: number;
    target_start: number;
    target_end: number;
    formatted: string;
    elapsed_ms: number;
  }>('/api/align/pairwise', {
    query: toBareSequence(req.seq1),
    target: toBareSequence(req.seq2),
    method: METHOD_MAP[req.method] ?? 'needleman-wunsch',
    scoring: scoring(req.matrix, req.gapOpen, req.gapExtend),
    query_name: parseFasta(req.seq1)[0]?.id ?? 'query',
    target_name: parseFasta(req.seq2)[0]?.id ?? 'target',
  });

  return {
    score: data.score,
    bitScore: Math.round(data.bit_score * 10) / 10,
    eValue: data.e_value,
    identity: pct(data.identity),
    gaps: pct(data.gap_fraction),
    length: data.length,
    elapsedMs: Math.round(data.elapsed_ms),
    seq1Name: parseFasta(req.seq1)[0]?.id ?? 'query',
    seq2Name: parseFasta(req.seq2)[0]?.id ?? 'target',
    formatted: data.formatted,
    seq1Aligned: data.query_aligned,
    seq2Aligned: data.target_aligned,
    matchLine: matchLine(data.query_aligned, data.target_aligned),
    start1: data.query_start,
    end1: data.query_end,
    start2: data.target_start,
    end2: data.target_end,
    cigar: data.cigar,
  };
}

export async function runSearch(req: SearchRequest): Promise<SearchResponse> {
  // The API takes sequence, not an accession, so resolve the genome first.
  const fastaText = await getGenomeFasta(req.genomeAccession);
  const record = parseFasta(fastaText)[0];
  if (!record) throw new ApiError(`Genome ${req.genomeAccession} returned no sequence.`, 404);

  const data = await post<{
    hits: Array<{
      target_start: number;
      target_end: number;
      strand: '+' | '-';
      score: number;
      bit_score: number;
      e_value: number;
      identity: number;
      length: number;
      seeds: number;
      query_aligned: string;
      target_aligned: string;
    }>;
    target_length: number;
    elapsed_ms: number;
  }>('/api/search', {
    query: toBareSequence(req.query),
    target: record.sequence,
    seed_k: req.kmer,
    min_identity: req.minIdentity,
    e_cutoff: req.eValueCutoff,
    both_strands: req.bothStrands,
  });

  return {
    targetLength: data.target_length,
    genomeName: record.header.split(' | ')[0] ?? req.genomeAccession,
    elapsedMs: Math.round(data.elapsed_ms),
    hits: data.hits.map((h, i) => ({
      id: `hit-${i}`,
      strand: h.strand,
      start: h.target_start,
      end: h.target_end,
      length: h.length,
      identity: pct(h.identity),
      bitScore: Math.round(h.bit_score),
      eValue: h.e_value,
      seedCount: h.seeds,
      alignedQuery: h.query_aligned,
      alignedTarget: h.target_aligned,
      matchLine: matchLine(h.query_aligned, h.target_aligned),
    })),
  };
}

export async function runAniMatrix(
  sequences: { id: string; sequence: string }[],
): Promise<AniMatrixResponse> {
  const data = await post<{
    comparisons: Array<{
      a: string;
      b: string;
      jaccard: number;
      shared_hashes: number;
      ani: number;
      saturated: boolean;
      verdict: string;
    }>;
    names: string[];
    elapsed_ms: number;
  }>('/api/sketch', {
    sequences: sequences.map((s) => ({ name: s.id, seq: s.sequence })),
  });

  const labels = data.names;
  const lookup = new Map<string, (typeof data.comparisons)[number]>();
  for (const c of data.comparisons) {
    lookup.set(`${c.a} ${c.b}`, c);
    lookup.set(`${c.b} ${c.a}`, c);
  }

  const matrix = labels.map((rowName) =>
    labels.map((colName) => {
      if (rowName === colName) {
        return {
          seq1: rowName,
          seq2: colName,
          ani: 100,
          jaccard: 1,
          kmerCount: 0,
          saturated: false,
          verdict: 'identical',
        };
      }
      const c = lookup.get(`${rowName} ${colName}`);
      return {
        seq1: rowName,
        seq2: colName,
        // null means "do not render a number" — the estimate carries no information.
        ani: c && !c.saturated ? Math.round(c.ani * 10) / 10 : null,
        jaccard: c?.jaccard ?? 0,
        kmerCount: c?.shared_hashes ?? 0,
        saturated: c?.saturated ?? true,
        verdict: c?.verdict ?? 'no comparison',
      };
    }),
  );

  return { labels, matrix, elapsedMs: Math.round(data.elapsed_ms) };
}

export async function runPhylogeny(req: PhylogenyRequest): Promise<PhylogenyResponse> {
  const data = await post<{
    newick: string;
    tree: { name: string | null; branch_length: number; support: number | null; children: unknown[] };
    names: string[];
    distance_matrix: number[][];
    fit_r_squared: number | null;
    elapsed_ms: number;
  }>('/api/phylogeny', {
    sequences: req.sequences.map((s) => ({ name: s.id, seq: s.sequence })),
    method: req.method,
    distance: MODEL_MAP[req.model] ?? 'jukes-cantor',
    align_first: true,
    bootstrap: req.bootstraps,
  });

  return {
    tree: data.tree as PhylogenyResponse['tree'],
    newick: data.newick,
    distanceMatrix: { labels: data.names, matrix: data.distance_matrix },
    fit_r_squared: data.fit_r_squared ?? 0,
    elapsedMs: Math.round(data.elapsed_ms),
  };
}

export async function runMsa(req: MsaRequest): Promise<MsaResponse> {
  const data = await post<{
    names: string[];
    rows: string[];
    length: number;
    depth: number;
    sum_of_pairs: number;
    consensus: string;
    elapsed_ms: number;
  }>('/api/align/msa', {
    sequences: req.sequences.map((s) => ({ name: s.id, seq: s.sequence })),
  });

  // Conservation and mean identity are derived here rather than requested: they
  // are a direct function of the rows the API already returned, so a second
  // round trip would only add latency.
  const conservation: number[] = [];
  for (let col = 0; col < data.length; col++) {
    const counts: Record<string, number> = {};
    let called = 0;
    for (const row of data.rows) {
      const base = row[col];
      if (base && base !== '-') {
        counts[base] = (counts[base] ?? 0) + 1;
        called++;
      }
    }
    const best = Math.max(0, ...Object.values(counts));
    conservation.push(called > 0 ? best / data.rows.length : 0);
  }
  const avgIdentity = conservation.length
    ? pct(conservation.reduce((a, b) => a + b, 0) / conservation.length)
    : 0;

  return {
    alignedSequences: data.names.map((name, i) => ({ id: name, sequence: data.rows[i] })),
    consensus: data.consensus,
    conservation,
    columns: data.length,
    depth: data.depth,
    sumOfPairsScore: Math.round(data.sum_of_pairs),
    avgIdentity,
    elapsedMs: Math.round(data.elapsed_ms),
  };
}

export async function runMotifBuild(req: MotifBuildRequest): Promise<MotifBuildResponse> {
  const started = performance.now();
  const data = await post<{
    width: number;
    n_sites: number;
    consensus: string;
    degenerate_consensus: string;
    total_information_bits: number;
    log_odds: number[][];
    probabilities: number[][];
    logo: Array<{ position: number; bits: number; letters: Array<{ base: string; height: number }> }>;
  }>('/api/motif/build', { sites: req.sites });

  return {
    length: data.width,
    siteCount: data.n_sites,
    consensus: data.consensus,
    iupacConsensus: data.degenerate_consensus,
    totalInformationBits: Math.round(data.total_information_bits * 100) / 100,
    logo: data.logo.map((column, pos) =>
      column.letters.map((l) => ({
        letter: l.base,
        height: l.height,
        freq: data.probabilities[pos]?.['ACGT'.indexOf(l.base)] ?? 0,
      })),
    ),
    logOddsMatrix: data.log_odds.map((row, i) => ({
      position: i + 1,
      A: row[0],
      C: row[1],
      G: row[2],
      T: row[3],
    })),
    elapsedMs: Math.round(performance.now() - started),
  };
}

export async function runMotifScan(req: MotifScanRequest): Promise<MotifScanResponse> {
  const data = await post<{
    hits: Array<{ position: number; strand: '+' | '-'; score: number; sequence: string }>;
    threshold: number;
    elapsed_ms: number;
  }>('/api/motif/scan', {
    sites: req.sites,
    target: toBareSequence(req.targetSequence),
    p_value: req.threshold > 0 && req.threshold < 1 ? req.threshold : 1e-4,
  });

  return {
    hits: data.hits.map((h) => ({
      position: h.position,
      strand: h.strand,
      score: Math.round(h.score * 100) / 100,
      matchedSeq: h.sequence,
    })),
    elapsedMs: Math.round(data.elapsed_ms),
  };
}

export async function runGenomeAnalysis(
  req: GenomeAnalysisRequest,
): Promise<GenomeAnalysisResponse> {
  const sequence = toBareSequence(req.sequence);
  const data = await post<{
    length: number;
    gc_content: number;
    composition: Record<string, number>;
    skew_positions: number[];
    cumulative_skew: number[];
    gc_windows: number[];
    origin: number;
    terminus: number;
    skew_strength: number;
    skew_confident: boolean;
    orfs: Array<{
      start: number;
      end: number;
      strand: '+' | '-';
      frame: number;
      length_nt: number;
      length_aa: number;
      protein: string;
    }>;
    elapsed_ms: number;
  }>('/api/genome', {
    seq: sequence,
    window: req.windowSize ?? Math.max(1000, Math.floor(sequence.length / 200)),
    find_orfs: true,
    min_orf_aa: 100,
  });

  return {
    length: data.length,
    gcContent: pct(data.gc_content),
    baseCounts: {
      A: data.composition.A ?? 0,
      C: data.composition.C ?? 0,
      G: data.composition.G ?? 0,
      T: data.composition.T ?? 0,
      N: data.composition.ambiguous ?? 0,
    },
    gcWindow: data.skew_positions.map((position, i) => ({
      position,
      gc: pct(data.gc_windows[i] ?? 0),
    })),
    gcSkew: data.skew_positions.map((position, i) => ({
      position,
      cumulativeSkew: data.cumulative_skew[i] ?? 0,
    })),
    skew_confident: data.skew_confident,
    skew_strength: `${data.skew_strength.toFixed(1)}x a random walk`,
    // Only surfaced when the signal beats a random walk; otherwise the minimum
    // of the curve is noise and marking it would invent a result.
    predictedOriC: data.skew_confident ? data.origin : undefined,
    predictedTerC: data.skew_confident ? data.terminus : undefined,
    orfs: data.orfs.map((o, i) => ({
      id: `orf-${i}`,
      strand: o.strand,
      start: o.start,
      end: o.end,
      length: o.length_aa,
      frame: o.frame,
      protein: o.protein,
    })),
    elapsedMs: Math.round(data.elapsed_ms),
  };
}

export async function runHmm(req: HmmRequest): Promise<HmmResponse> {
  const data = await post<{
    length: number;
    consensus: string;
    scores: Array<{
      sequence_index: number;
      forward_bits: number;
      viterbi_bits: number;
      path: string;
    }>;
    elapsed_ms: number;
  }>('/api/hmm', {
    rows: req.alignment.map((a) => a.sequence),
    score: req.queries.map((q) => q.sequence),
  });

  return {
    modelLength: data.length,
    consensus: data.consensus,
    scores: data.scores.map((s) => ({
      id: req.queries[s.sequence_index]?.id ?? `query-${s.sequence_index}`,
      forwardBits: Math.round(s.forward_bits * 100) / 100,
      viterbiBits: Math.round(s.viterbi_bits * 100) / 100,
      statePath: s.path,
      isFamilyMember: s.forward_bits > 0,
      label: s.forward_bits > 0 ? 'family member' : 'not a member',
    })),
    elapsedMs: Math.round(data.elapsed_ms),
  };
}

/** Namespaced surface used throughout the components. */
export const api = {
  health: getHealth,
  listDatasets: getDatasets,
  listGenomes: getGenomes,
  getDatasets,
  getDatasetFasta,
  getGenomes,
  getGenomeFasta,
  pairwise: runPairwise,
  search: runSearch,
  sketch: runAniMatrix,
  phylogeny: runPhylogeny,
  msa: runMsa,
  buildMotif: runMotifBuild,
  scanMotif: runMotifScan,
  genome: runGenomeAnalysis,
  hmm: runHmm,
};
