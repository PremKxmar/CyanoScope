/**
 * CyanoScope - Comparative Genomics Workbench Types
 */

export interface DatasetItem {
  id: string;
  key: string;
  name: string;
  description: string;
  type: string;
  count: number;
  lengthAvg: number;
}

export interface GenomeManifestItem {
  accession: string;
  name: string;
  species: string;
  strain: string;
  length: number;
  gcContent: number;
  available: boolean;
  unavailableReason?: string;
  /** True when only the committed 250 kb demo region is served, not the full genome. */
  isRegion?: boolean;
}

export interface FastaRecord {
  id: string;
  header: string;
  sequence: string;
}

export interface PairwiseRequest {
  seq1: string;
  seq2: string;
  method: 'global' | 'local' | 'semiglobal' | 'glocal';
  matrix: 'NUC.4.4' | 'BLOSUM62' | 'EDNAFULL';
  gapOpen: number;
  gapExtend: number;
}

export interface PairwiseResponse {
  score: number;
  bitScore: number;
  eValue: number;
  identity: number; // percentage 0-100
  gaps: number;     // percentage 0-100
  length: number;
  elapsedMs: number;
  seq1Name: string;
  seq2Name: string;
  formatted: string; // 60-col formatted block
  seq1Aligned: string;
  seq2Aligned: string;
  matchLine: string;
  start1: number;
  end1: number;
  start2: number;
  end2: number;
  cigar: string;
}

export interface SearchHit {
  id: string;
  strand: '+' | '-';
  start: number;
  end: number;
  length: number;
  identity: number;
  bitScore: number;
  eValue: number;
  seedCount: number;
  alignedQuery: string;
  alignedTarget: string;
  matchLine: string;
}

export interface SearchRequest {
  query: string;
  genomeAccession: string;
  kmer: number;
  minIdentity: number;
  eValueCutoff: number;
  bothStrands: boolean;
}

export interface SearchResponse {
  targetLength: number;
  genomeName: string;
  hits: SearchHit[];
  elapsedMs: number;
}

export interface AniCell {
  seq1: string;
  seq2: string;
  ani: number | null; // null if saturated
  jaccard: number;
  kmerCount: number;
  saturated: boolean;
  verdict: string;
}

export interface AniMatrixResponse {
  labels: string[];
  matrix: AniCell[][];
  elapsedMs: number;
}

export interface TreeNode {
  name?: string;
  branch_length?: number;
  support?: number; // 0.0 - 1.0 or percentage
  children?: TreeNode[];
}

export interface PhylogenyRequest {
  sequences: { id: string; sequence: string }[];
  method: 'nj' | 'upgma';
  model: 'jc' | 'k2p' | 'identity';
  bootstraps: number;
}

export interface PhylogenyResponse {
  tree: TreeNode;
  newick: string;
  distanceMatrix: {
    labels: string[];
    matrix: number[][];
  };
  fit_r_squared: number;
  elapsedMs: number;
}

export interface MsaRequest {
  sequences: { id: string; sequence: string }[];
}

export interface MsaResponse {
  alignedSequences: { id: string; sequence: string }[];
  consensus: string;
  conservation: number[]; // 0 to 1 per column
  columns: number;
  depth: number;
  sumOfPairsScore: number;
  avgIdentity: number;
  elapsedMs: number;
}

export interface LogoLetter {
  letter: string;
  height: number; // in bits (0 - 2)
  freq: number;
}

export interface MotifBuildRequest {
  sites: string[];
}

export interface MotifBuildResponse {
  length: number;
  siteCount: number;
  consensus: string;
  iupacConsensus: string;
  totalInformationBits: number;
  logo: LogoLetter[][]; // logo[pos] -> array of 4 letters sorted by height asc
  logOddsMatrix: {
    position: number;
    A: number;
    C: number;
    G: number;
    T: number;
  }[];
  elapsedMs: number;
}

export interface MotifScanRequest {
  sites: string[];
  targetSequence: string;
  threshold: number;
}

export interface MotifHit {
  position: number;
  strand: '+' | '-';
  score: number;
  matchedSeq: string;
}

export interface MotifScanResponse {
  hits: MotifHit[];
  elapsedMs: number;
}

export interface Orf {
  id: string;
  strand: '+' | '-';
  start: number;
  end: number;
  length: number;
  frame: number;
  protein: string;
}

export interface GenomeAnalysisRequest {
  sequence: string;
  windowSize?: number;
  windowStep?: number;
}

export interface WindowData {
  position: number;
  gc: number;
}

export interface SkewData {
  position: number;
  cumulativeSkew: number;
}

export interface GenomeAnalysisResponse {
  length: number;
  gcContent: number;
  baseCounts: { A: number; C: number; G: number; T: number; N: number };
  gcWindow: WindowData[];
  gcSkew: SkewData[];
  skew_confident: boolean;
  skew_strength: string;
  predictedOriC?: number;
  predictedTerC?: number;
  orfs: Orf[];
  elapsedMs: number;
}

export interface HmmScoreItem {
  id: string;
  forwardBits: number;
  viterbiBits: number;
  statePath: string; // e.g. "MMMMIMMMDDDMMM"
  isFamilyMember: boolean;
  label: string;
}

export interface HmmRequest {
  alignment: { id: string; sequence: string }[];
  queries: { id: string; sequence: string }[];
}

export interface HmmResponse {
  modelLength: number;
  consensus: string;
  scores: HmmScoreItem[];
  elapsedMs: number;
}

export class ApiError extends Error {
  status: number;
  isTooLarge: boolean;

  constructor(message: string, status = 500, isTooLarge = false) {
    super(message);
    this.name = 'ApiError';
    this.status = status;
    this.isTooLarge = isTooLarge;
  }
}
