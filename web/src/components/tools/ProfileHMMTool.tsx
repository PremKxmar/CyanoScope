import React, { useEffect, useState } from 'react';
import { api } from '../../lib/api';
import { DatasetItem, HmmResponse } from '../../lib/types';
import { ErrorPanel } from '../common/ErrorPanel';
import { LoadingProgress } from '../common/LoadingProgress';
import { Panel } from '../common/Panel';
import { StatRow } from '../common/StatRow';

export const ProfileHMMTool: React.FC = () => {
  const [datasets, setDatasets] = useState<DatasetItem[]>([]);
  const [selectedDsKey, setSelectedDsKey] = useState<string>('nifh');
  const [alignmentText, setAlignmentText] = useState<string>('');
  const [queryText, setQueryText] = useState<string>(
    `>Query_Candidate_1 Positive NifH Homolog
ATGCGTCAATGTGCGATCTACGGTAAAGGCGGTATCGGTAAATCCACCACCACACAGAACCTCACCGCAGCTCTCGCCCACACAGGAAAAACATTACTC

>Query_Candidate_2 Divergent Sequence
ATGACCGCAACTATCATTACTAGAGGTAAAGCCACCGGTCGCAACGTCGAAGTTACCCAGATTTCCCCGGGTGCTACCCGTCTGTTCACCCACCTGTGG`
  );

  const [loading, setLoading] = useState(false);
  const [result, setResult] = useState<HmmResponse | null>(null);
  const [error, setError] = useState<Error | null>(null);

  useEffect(() => {
    api
      .listDatasets()
      .then((ds) => {
        setDatasets(ds);
        if (ds.length > 0) loadDatasetFasta('nifh');
      })
      .catch(() => {});
  }, []);

  const loadDatasetFasta = async (key: string) => {
    setSelectedDsKey(key);
    try {
      const fasta = await api.getDatasetFasta(key);
      setAlignmentText(fasta);
    } catch {
      // fallback
    }
  };

  const parseInputSeqs = (text: string) => {
    const lines = text.split(/\r?\n/);
    const seqs: { id: string; sequence: string }[] = [];
    let currHeader = '';
    let currSeqLines: string[] = [];

    for (const line of lines) {
      const trimmed = line.trim();
      if (!trimmed) continue;
      if (trimmed.startsWith('>')) {
        if (currHeader || currSeqLines.length > 0) {
          seqs.push({
            id: currHeader.split(/\s+/)[0] || `Seq_${seqs.length + 1}`,
            sequence: currSeqLines.join('').toUpperCase().replace(/[^A-Z]/g, ''),
          });
        }
        currHeader = trimmed.slice(1).trim();
        currSeqLines = [];
      } else {
        currSeqLines.push(trimmed);
      }
    }

    if (currHeader || currSeqLines.length > 0) {
      seqs.push({
        id: currHeader.split(/\s+/)[0] || `Seq_${seqs.length + 1}`,
        sequence: currSeqLines.join('').toUpperCase().replace(/[^A-Z]/g, ''),
      });
    }

    return seqs;
  };

  const handleRun = async () => {
    const alignSeqs = parseInputSeqs(alignmentText);
    const querySeqs = parseInputSeqs(queryText);

    if (alignSeqs.length < 2) {
      setError(new Error('Profile HMM building requires at least 2 aligned training sequences.'));
      return;
    }
    if (querySeqs.length < 1) {
      setError(new Error('Please enter at least 1 query sequence to score against the HMM profile.'));
      return;
    }

    setLoading(true);
    setError(null);
    try {
      const res = await api.hmm({
        alignment: alignSeqs,
        queries: querySeqs,
      });
      setResult(res);
    } catch (err: unknown) {
      setError(err instanceof Error ? err : new Error(String(err)));
    } finally {
      setLoading(false);
    }
  };

  // Colored strip for M / I / D state path
  const renderStatePathStrip = (path: string) => {
    return (
      <div className="flex gap-[1px] overflow-x-auto py-1 max-w-full">
        {path.slice(0, 120).split('').map((state, idx) => {
          let bg = 'bg-algae-700/80 text-algae-200 border-algae-600/60';
          if (state === 'I') bg = 'bg-ink-850/80 text-warn border-warn/60/60';
          if (state === 'D') bg = 'bg-ink-850/80 text-bad border-bad/60/60';

          return (
            <span
              key={idx}
              title={`Pos ${idx + 1}: State ${state} (${state === 'M' ? 'Match' : state === 'I' ? 'Insertion' : 'Deletion'})`}
              className={`w-3.5 h-5 flex items-center justify-center text-[9px] font-mono font-bold rounded-xs border ${bg}`}
            >
              {state}
            </span>
          );
        })}
        {path.length > 120 && <span className="text-[10px] font-mono text-ink-500 self-center ml-1">...</span>}
      </div>
    );
  };

  return (
    <div className="flex flex-col gap-5">
      <Panel
        title="Profile Hidden Markov Model (HMM) Classifier"
        subtitle="Build Profile HMM (Match / Insertion / Deletion states) from seed alignments and score candidate sequences."
      >
        <div className="flex flex-col gap-4">
          <div className="flex flex-wrap items-center justify-between gap-2 border-b border-ink-800/80 pb-3">
            <span className="text-xs font-mono text-ink-300">Preset Seed Alignments:</span>
            <div className="flex flex-wrap gap-2">
              {datasets.map((ds) => (
                <button
                  key={ds.key}
                  type="button"
                  onClick={() => loadDatasetFasta(ds.key)}
                  className={`px-2.5 py-1 rounded text-xs font-mono transition-colors border ${
                    selectedDsKey === ds.key
                      ? 'bg-algae-700 text-algae-300 border-algae-600/80 font-medium'
                      : 'bg-ink-900 text-ink-400 hover:text-ink-200 border-ink-800'
                  }`}
                >
                  {ds.name} ({ds.count})
                </button>
              ))}
            </div>
          </div>

          <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
            <div className="flex flex-col gap-1.5">
              <label className="text-xs font-mono text-ink-300 font-medium">
                1. Seed Alignment for Profile HMM Training
              </label>
              <textarea
                value={alignmentText}
                onChange={(e) => setAlignmentText(e.target.value)}
                rows={6}
                className="w-full font-mono text-xs p-3 bg-ink-950 text-ink-200 border border-ink-800 rounded-md focus:outline-none focus:border-algae-500 uppercase leading-relaxed"
              />
            </div>

            <div className="flex flex-col gap-1.5">
              <label className="text-xs font-mono text-ink-300 font-medium">
                2. Query Sequences to Score
              </label>
              <textarea
                value={queryText}
                onChange={(e) => setQueryText(e.target.value)}
                rows={6}
                className="w-full font-mono text-xs p-3 bg-ink-950 text-ink-200 border border-ink-800 rounded-md focus:outline-none focus:border-algae-500 uppercase leading-relaxed"
              />
            </div>
          </div>

          <div className="flex justify-end mt-2">
            <button
              type="button"
              disabled={loading || !alignmentText.trim() || !queryText.trim()}
              onClick={handleRun}
              className="px-5 py-2.5 rounded-md font-mono text-xs font-semibold bg-algae-500 hover:bg-algae-400 text-ink-950 transition-colors disabled:opacity-50 shadow-sm"
            >
              {loading ? 'Scoring HMM...' : 'Build HMM & Score Queries'}
            </button>
          </div>
        </div>
      </Panel>

      {loading && <LoadingProgress statusText="Estimating Profile HMM state transition probabilities & running Viterbi trace..." />}
      {error && <ErrorPanel error={error} onRetry={handleRun} />}

      {result && (
        <Panel
          title="Profile HMM Classification Results"
          subtitle={`Model length: ${result.modelLength} match states in ${result.elapsedMs} ms.`}
        >
          <StatRow
            stats={[
              { label: 'Model Length', value: `${result.modelLength} M-states`, highlight: true },
              { label: 'Scored Queries', value: result.scores.length },
              { label: 'Family Matches', value: result.scores.filter((s) => s.isFamilyMember).length, highlight: true },
            ]}
          />

          {/* Model Consensus */}
          <div className="mt-4 p-3 rounded bg-ink-950 border border-ink-800 flex flex-col gap-1 text-xs font-mono">
            <span className="text-ink-400 text-[11px]">HMM Profile Consensus Sequence:</span>
            <div className="text-algae-300 font-mono break-all p-2 bg-[#05070E] rounded border border-ink-800">
              {result.consensus}
            </div>
          </div>

          {/* Scored Queries Table */}
          <div className="mt-5 flex flex-col gap-3">
            <h5 className="text-xs font-mono text-ink-300 font-semibold uppercase">
              Scored Query Sequences & State Paths
            </h5>

            <div className="divide-y divide-ink-800/80 rounded-md border border-ink-800 bg-ink-950">
              {result.scores.map((item) => (
                <div key={item.id} className="p-4 flex flex-col gap-2.5 hover:bg-algae-700/10 transition-colors font-mono">
                  <div className="flex flex-wrap items-center justify-between gap-2">
                    <span className="text-sm font-bold text-ink-100">{item.id}</span>
                    <span
                      className={`px-2.5 py-1 rounded text-xs font-bold border ${
                        item.isFamilyMember
                          ? 'bg-algae-700 text-algae-300 border-algae-600/80'
                          : 'bg-ink-900 text-ink-400 border-ink-800'
                      }`}
                    >
                      {item.label}
                    </span>
                  </div>

                  <div className="grid grid-cols-2 sm:grid-cols-4 gap-3 text-xs bg-[#0C101D] p-2.5 rounded border border-ink-800/80">
                    <div>
                      <span className="text-ink-500 text-[10px] block">Viterbi Score:</span>
                      <span className={`font-bold tabular-nums ${item.viterbiBits > 0 ? 'text-algae-300' : 'text-ink-400'}`}>
                        {item.viterbiBits} bits
                      </span>
                    </div>
                    <div>
                      <span className="text-ink-500 text-[10px] block">Forward Score:</span>
                      <span className="font-bold text-ink-200 tabular-nums">{item.forwardBits} bits</span>
                    </div>
                    <div>
                      <span className="text-ink-500 text-[10px] block">Homology Verdict:</span>
                      <span className={item.isFamilyMember ? 'text-algae-400 font-bold' : 'text-ink-400'}>
                        {item.isFamilyMember ? 'Confirmed Member' : 'Non-homologous'}
                      </span>
                    </div>
                  </div>

                  <div className="flex flex-col gap-1">
                    <span className="text-[10px] text-ink-400">
                      State Path Trace Strip (<span className="text-algae-400">M</span> = Match, <span className="text-warn">I</span> = Insertion, <span className="text-bad">D</span> = Deletion):
                    </span>
                    {renderStatePathStrip(item.statePath)}
                  </div>
                </div>
              ))}
            </div>
          </div>
        </Panel>
      )}
    </div>
  );
};
