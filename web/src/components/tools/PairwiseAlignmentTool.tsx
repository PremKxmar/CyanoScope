import React, { useState } from 'react';
import { api, formatEValue } from '../../lib/api';
import { PairwiseResponse } from '../../lib/types';
import { CopyButton } from '../common/CopyButton';
import { ErrorPanel } from '../common/ErrorPanel';
import { LoadingProgress } from '../common/LoadingProgress';
import { Panel } from '../common/Panel';
import { SequenceInput } from '../common/SequenceInput';
import { StatRow } from '../common/StatRow';

const SAMPLE_QUERY = `>Synechocystis_PCC6803_psbA_query
ATGACCGCAACTATCATTACTAGAGGTAAAGCCACCGGTCGCAACGTCGAAGTTACCCAG
ATTTCCCCGGGTGCTACCCGTCTGTTCACCCACCTGTGGACCCCGAACACCAACGGTACT`;

const SAMPLE_TARGET = `>Anabaena_PCC7120_psbA_target
ATGACCGCAACTATCGTTACTAGAGGCAAAGCCACCGGCCGCAACGTCGAAGTTACACAG
ATCTCCCCCGGTGCTACCCGCCTTTTCACCCACCTGTGGACACCTAACACCAACGGTACT`;

export const PairwiseAlignmentTool: React.FC = () => {
  const [seq1, setSeq1] = useState(SAMPLE_QUERY);
  const [seq2, setSeq2] = useState(SAMPLE_TARGET);
  const [method, setMethod] = useState<'global' | 'local' | 'semiglobal' | 'glocal'>('global');
  const [matrix, setMatrix] = useState<'NUC.4.4' | 'BLOSUM62' | 'EDNAFULL'>('NUC.4.4');
  const [gapOpen, setGapOpen] = useState(10);
  const [gapExtend, setGapExtend] = useState(2);

  const [loading, setLoading] = useState(false);
  const [result, setResult] = useState<PairwiseResponse | null>(null);
  const [error, setError] = useState<Error | null>(null);

  const handleRun = async () => {
    setLoading(true);
    setError(null);
    try {
      const res = await api.pairwise({
        seq1,
        seq2,
        method,
        matrix,
        gapOpen,
        gapExtend,
      });
      setResult(res);
    } catch (err: unknown) {
      setError(err instanceof Error ? err : new Error(String(err)));
    } finally {
      setLoading(false);
    }
  };

  const handleLoadExample = () => {
    setSeq1(SAMPLE_QUERY);
    setSeq2(SAMPLE_TARGET);
  };

  const renderColoredAlignmentBlocks = (res: PairwiseResponse) => {
    const { seq1Aligned, seq2Aligned, start1, start2 } = res;
    const blockSize = 60;
    const blocks: React.ReactNode[] = [];

    let p1 = start1;
    let p2 = start2;

    for (let offset = 0; offset < seq1Aligned.length; offset += blockSize) {
      const chunk1 = seq1Aligned.slice(offset, offset + blockSize);
      const chunk2 = seq2Aligned.slice(offset, offset + blockSize);

      const len1InChunk = chunk1.replace(/-/g, '').length;
      const len2InChunk = chunk2.replace(/-/g, '').length;

      const endP1 = p1 + (len1InChunk > 0 ? len1InChunk - 1 : 0);
      const endP2 = p2 + (len2InChunk > 0 ? len2InChunk - 1 : 0);

      const line1Elements: React.ReactNode[] = [];
      const matchElements: React.ReactNode[] = [];
      const line2Elements: React.ReactNode[] = [];

      for (let i = 0; i < chunk1.length; i++) {
        const c1 = chunk1[i];
        const c2 = chunk2[i];

        if (c1 === '-' || c2 === '-') {
          line1Elements.push(
            <span key={i} className={c1 === '-' ? 'text-ink-600' : 'text-ink-200'}>
              {c1}
            </span>
          );
          matchElements.push(
            <span key={i} className="text-ink-600">
              {' '}
            </span>
          );
          line2Elements.push(
            <span key={i} className={c2 === '-' ? 'text-ink-600' : 'text-ink-200'}>
              {c2}
            </span>
          );
        } else if (c1 === c2) {
          line1Elements.push(
            <span key={i} className="text-ink-200 font-bold">
              {c1}
            </span>
          );
          matchElements.push(
            <span key={i} className="text-algae-400 font-bold">
              |
            </span>
          );
          line2Elements.push(
            <span key={i} className="text-ink-200 font-bold">
              {c2}
            </span>
          );
        } else {
          // mismatch
          line1Elements.push(
            <span key={i} className="text-warn font-bold">
              {c1}
            </span>
          );
          matchElements.push(
            <span key={i} className="text-warn font-bold">
              .
            </span>
          );
          line2Elements.push(
            <span key={i} className="text-warn font-bold">
              {c2}
            </span>
          );
        }
      }

      blocks.push(
        <div key={offset} className="flex flex-col font-mono text-xs leading-tight tracking-wider my-2">
          <div className="flex items-center gap-3">
            <span className="text-ink-500 w-28 shrink-0 text-right">
              Query {String(p1).padStart(5)}
            </span>
            <div className="flex">{line1Elements}</div>
            <span className="text-ink-500 w-12 text-left ml-2">{endP1}</span>
          </div>
          <div className="flex items-center gap-3 my-0.5">
            <span className="w-28 shrink-0"></span>
            <div className="flex">{matchElements}</div>
          </div>
          <div className="flex items-center gap-3">
            <span className="text-ink-500 w-28 shrink-0 text-right">
              Target {String(p2).padStart(5)}
            </span>
            <div className="flex">{line2Elements}</div>
            <span className="text-ink-500 w-12 text-left ml-2">{endP2}</span>
          </div>
        </div>
      );

      p1 += len1InChunk;
      p2 += len2InChunk;
    }

    return blocks;
  };

  return (
    <div className="flex flex-col gap-5">
      <Panel
        title="Pairwise Alignment"
        subtitle="Optimal alignment under affine gap penalties. Exact Gotoh dynamic programming, not a heuristic."
        actions={
          <button
            type="button"
            onClick={handleLoadExample}
            className="text-xs font-mono px-3 py-1.5 rounded bg-ink-800 hover:bg-ink-700 text-algae-300 transition-colors border border-ink-700/60"
          >
            Load example
          </button>
        }
      >
        <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
          <SequenceInput
            label="Query"
            value={seq1}
            onChange={setSeq1}
            rows={5}
          />
          <SequenceInput
            label="Target"
            value={seq2}
            onChange={setSeq2}
            rows={5}
          />
        </div>

        {/* Alignment Options */}
        <div className="grid grid-cols-1 sm:grid-cols-2 md:grid-cols-4 gap-4 mt-4 pt-4 border-t border-ink-800/80">
          {/* Method Segmented Control */}
          <div className="flex flex-col gap-1.5">
            <label className="text-xs font-mono text-ink-400">Method</label>
            <div className="flex rounded-md p-1 bg-ink-950 border border-ink-800 font-mono text-[11px]">
              {(['global', 'local', 'semiglobal', 'glocal'] as const).map((m) => (
                <button
                  key={m}
                  type="button"
                  onClick={() => setMethod(m)}
                  className={`flex-1 py-1 px-1.5 rounded text-center capitalize transition-colors ${
                    method === m
                      ? 'bg-algae-700 text-algae-300 font-semibold border border-algae-600/60'
                      : 'text-ink-400 hover:text-ink-200'
                  }`}
                >
                  {m}
                </button>
              ))}
            </div>
          </div>

          {/* Matrix Select */}
          <div className="flex flex-col gap-1.5">
            <label className="text-xs font-mono text-ink-400">Scoring matrix</label>
            <select
              value={matrix}
              onChange={(e) => setMatrix(e.target.value as any)}
              className="bg-ink-950 text-ink-200 border border-ink-800 rounded-md p-2 font-mono text-xs focus:outline-none focus:border-algae-500"
            >
              <option value="NUC.4.4">NUC.4.4 (+5/-4)</option>
              <option value="BLOSUM62">BLOSUM62 (Protein/Dna)</option>
              <option value="EDNAFULL">EDNAFULL (+5/-3)</option>
            </select>
          </div>

          {/* Gap Open */}
          <div className="flex flex-col gap-1.5">
            <label className="text-xs font-mono text-ink-400">Gap open</label>
            <input
              type="number"
              value={gapOpen}
              onChange={(e) => setGapOpen(Number(e.target.value))}
              className="bg-ink-950 text-ink-200 border border-ink-800 rounded-md p-2 font-mono text-xs focus:outline-none focus:border-algae-500"
            />
          </div>

          {/* Gap Extend */}
          <div className="flex flex-col gap-1.5">
            <label className="text-xs font-mono text-ink-400">Gap extend</label>
            <input
              type="number"
              value={gapExtend}
              onChange={(e) => setGapExtend(Number(e.target.value))}
              className="bg-ink-950 text-ink-200 border border-ink-800 rounded-md p-2 font-mono text-xs focus:outline-none focus:border-algae-500"
            />
          </div>
        </div>

        <div className="mt-5 flex justify-end">
          <button
            type="button"
            disabled={loading || !seq1.trim() || !seq2.trim()}
            onClick={handleRun}
            className="px-5 py-2.5 rounded-md font-mono text-xs font-semibold bg-algae-500 hover:bg-algae-400 text-ink-950 transition-colors disabled:opacity-50 disabled:cursor-not-allowed shadow-sm"
          >
            {loading ? 'Aligning...' : 'Align'}
          </button>
        </div>
      </Panel>

      {loading && <LoadingProgress statusText="Aligning query and target sequences..." />}
      {error && <ErrorPanel error={error} onRetry={handleRun} />}

      {result && (
        <Panel
          title="Alignment Results"
          subtitle={`Computed in ${result.elapsedMs} ms using ${method.toUpperCase()} alignment.`}
          actions={<CopyButton text={result.cigar} label="Copy CIGAR String" />}
        >
          {/* Stat Row */}
          <StatRow
            stats={[
              { label: 'Score', value: result.score, highlight: true },
              { label: 'Bit Score', value: result.bitScore, unit: 'bits' },
              { label: 'E-value', value: formatEValue(result.eValue) },
              { label: 'Identity', value: `${result.identity}%`, highlight: true },
              { label: 'Gaps', value: `${result.gaps}%` },
              { label: 'Length', value: result.length, unit: 'bp' },
              { label: 'Elapsed', value: result.elapsedMs, unit: 'ms' },
            ]}
          />

          {/* CIGAR Display */}
          <div className="mt-4 p-2.5 rounded bg-ink-950 border border-ink-800 flex items-center justify-between text-xs font-mono">
            <span className="text-ink-400 font-medium">CIGAR String:</span>
            <span className="text-algae-300 font-bold tracking-widest truncate ml-2">
              {result.cigar}
            </span>
          </div>

          {/* Color-coded DOM Alignment Grid */}
          <div className="mt-4 p-4 rounded-md bg-ink-950 border border-ink-800/90 overflow-x-auto">
            <div className="text-[11px] font-mono text-ink-400 mb-2 border-b border-ink-800/80 pb-1.5 flex items-center gap-4">
              <span>Align Blocks (60 col):</span>
              <span className="text-ink-200">Default = Match</span>
              <span className="text-warn">Amber = Mismatch</span>
              <span className="text-ink-600">Dimmed = Gap</span>
            </div>

            {renderColoredAlignmentBlocks(result)}
          </div>
        </Panel>
      )}
    </div>
  );
};
