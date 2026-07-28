import React, { useEffect, useState } from 'react';
import { api } from '../../lib/api';
import { DatasetItem, MsaResponse } from '../../lib/types';
import { CopyButton } from '../common/CopyButton';
import { ErrorPanel } from '../common/ErrorPanel';
import { LoadingProgress } from '../common/LoadingProgress';
import { Panel } from '../common/Panel';
import { StatRow } from '../common/StatRow';

export const MultipleAlignmentTool: React.FC = () => {
  const [datasets, setDatasets] = useState<DatasetItem[]>([]);
  const [selectedDsKey, setSelectedDsKey] = useState<string>('psba');
  const [fastaText, setFastaText] = useState<string>('');

  const [loading, setLoading] = useState(false);
  const [result, setResult] = useState<MsaResponse | null>(null);
  const [error, setError] = useState<Error | null>(null);

  useEffect(() => {
    api
      .listDatasets()
      .then((ds) => {
        setDatasets(ds);
        if (ds.length > 0) loadDatasetFasta('psba');
      })
      .catch(() => {});
  }, []);

  const loadDatasetFasta = async (key: string) => {
    setSelectedDsKey(key);
    try {
      const fasta = await api.getDatasetFasta(key);
      setFastaText(fasta);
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
    const seqs = parseInputSeqs(fastaText);
    if (seqs.length < 2) {
      setError(new Error('Multiple Sequence Alignment requires at least 2 sequences.'));
      return;
    }

    setLoading(true);
    setError(null);
    try {
      const res = await api.msa({ sequences: seqs });
      setResult(res);
    } catch (err: unknown) {
      setError(err instanceof Error ? err : new Error(String(err)));
    } bashFinally:
    setLoading(false);
  };

  // Cell coloring helper: A green, C blue, G amber, T red, gap dimmed
  const getBaseCellClass = (char: string) => {
    switch (char) {
      case 'A':
        return 'bg-algae-700/90 text-algae-300 border border-algae-600/60 font-bold';
      case 'C':
        return 'bg-blue-950/90 text-blue-300 border border-blue-800/60 font-bold';
      case 'G':
        return 'bg-ink-850/90 text-warn border border-warn/40/60 font-bold';
      case 'T':
      case 'U':
        return 'bg-ink-850/90 text-bad border border-bad/40/60 font-bold';
      default:
        return 'bg-ink-900 text-ink-600 border border-ink-800/80';
    }
  };

  return (
    <div className="flex flex-col gap-5">
      <Panel
        title="Multiple Sequence Alignment (MSA)"
        subtitle="Align multiple cyanobacterial marker genes with progressive profile consensus and conservation scoring."
      >
        <div className="flex flex-col gap-4">
          <div className="flex flex-wrap items-center justify-between gap-2 border-b border-ink-800/80 pb-3">
            <span className="text-xs font-mono text-ink-300">Marker genes</span>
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

          <div className="flex flex-col gap-1.5">
            <label className="text-xs font-mono text-ink-300 font-medium">
              Multi-record FASTA Input (2+ required)
            </label>
            <textarea
              value={fastaText}
              onChange={(e) => setFastaText(e.target.value)}
              rows={7}
              className="w-full font-mono text-xs p-3 bg-ink-950 text-ink-200 border border-ink-800 rounded-md focus:outline-none focus:border-algae-500 uppercase leading-relaxed"
            />
          </div>

          <div className="flex justify-end">
            <button
              type="button"
              disabled={loading || !fastaText.trim()}
              onClick={handleRun}
              className="px-5 py-2.5 rounded-md font-mono text-xs font-semibold bg-algae-500 hover:bg-algae-400 text-ink-950 transition-colors disabled:opacity-50 shadow-sm"
            >
              {loading ? 'Aligning Sequences...' : 'Compute MSA'}
            </button>
          </div>
        </div>
      </Panel>

      {loading && <LoadingProgress statusText="Performing progressive multiple alignment & calculating column conservation..." />}
      {error && <ErrorPanel error={error} onRetry={handleRun} />}

      {result && (
        <Panel
          title="Multiple Alignment Grid & Conservation"
          subtitle={`Aligned ${result.depth} sequences across ${result.columns} columns in ${result.elapsedMs} ms.`}
          actions={<CopyButton text={result.consensus} label="Copy Consensus" />}
        >
          {/* Stat Row */}
          <StatRow
            stats={[
              { label: 'Depth (Seq)', value: result.depth, highlight: true },
              { label: 'Columns (bp)', value: result.columns },
              { label: 'Sum-of-Pairs', value: result.sumOfPairsScore, highlight: true },
              { label: 'Avg Identity', value: `${result.avgIdentity}%` },
            ]}
          />

          {/* MSA Grid Container with Frozen Left Column */}
          <div className="mt-5 rounded-md border border-ink-800 bg-ink-950 p-3 flex flex-col gap-3 overflow-hidden">
            <div className="flex items-center justify-between text-xs font-mono text-ink-400 border-b border-ink-800 pb-2">
              <span className="font-semibold text-ink-200">Alignment Viewport</span>
              <div className="flex items-center gap-3 text-[11px]">
                <span className="flex items-center gap-1">
                  <span className="w-2.5 h-2.5 rounded bg-algae-700 border border-algae-500"></span> A
                </span>
                <span className="flex items-center gap-1">
                  <span className="w-2.5 h-2.5 rounded bg-blue-900 border border-blue-500"></span> C
                </span>
                <span className="flex items-center gap-1">
                  <span className="w-2.5 h-2.5 rounded bg-ink-850 border border-warn"></span> G
                </span>
                <span className="flex items-center gap-1">
                  <span className="w-2.5 h-2.5 rounded bg-ink-850 border border-bad"></span> T/U
                </span>
              </div>
            </div>

            <div className="overflow-x-auto relative">
              <table className="border-collapse font-mono text-xs">
                <thead>
                  {/* Conservation Bar Header */}
                  <tr>
                    <th className="sticky left-0 bg-ink-950 z-20 p-2 text-left text-ink-400 font-mono text-[10px] uppercase border-r border-ink-800 border-b border-ink-800 min-w-[180px] max-w-[180px]">
                      Conservation
                    </th>
                    <td className="p-2 border-b border-ink-800">
                      <div className="flex items-end gap-[1px] h-8">
                        {result.conservation.slice(0, 150).map((score, cIdx) => (
                          <div
                            key={cIdx}
                            style={{ height: `${Math.max(10, score * 100)}%` }}
                            title={`Col ${cIdx + 1}: ${(score * 100).toFixed(0)}% conservation`}
                            className={`w-3.5 rounded-t-xs transition-colors ${
                              score >= 0.9
                                ? 'bg-algae-400'
                                : score >= 0.7
                                ? 'bg-algae-500'
                                : 'bg-ink-700'
                            }`}
                          ></div>
                        ))}
                      </div>
                    </td>
                  </tr>
                </thead>
                <tbody>
                  {/* Aligned Sequence Rows */}
                  {result.alignedSequences.map((seqObj) => (
                    <tr key={seqObj.id} className="hover:bg-ink-900/40">
                      <td
                        title={seqObj.id}
                        className="sticky left-0 bg-[#0C101D] z-10 p-2 text-left font-bold text-ink-200 border-r border-ink-800 border-b border-ink-800/60 truncate min-w-[180px] max-w-[180px]"
                      >
                        {seqObj.id}
                      </td>
                      <td className="p-1 border-b border-ink-800/60">
                        <div className="flex gap-[1px]">
                          {seqObj.sequence.slice(0, 150).split('').map((char, charIdx) => (
                            <span
                              key={charIdx}
                              className={`w-3.5 h-5 flex items-center justify-center text-[10px] rounded-xs ${getBaseCellClass(
                                char
                              )}`}
                            >
                              {char}
                            </span>
                          ))}
                        </div>
                      </td>
                    </tr>
                  ))}

                  {/* Consensus Row */}
                  <tr className="bg-algae-700/30">
                    <td className="sticky left-0 bg-[#0B1222] z-20 p-2 text-left font-bold text-algae-300 border-r border-ink-800 border-t-2 border-algae-600/80 min-w-[180px] max-w-[180px]">
                      Consensus
                    </td>
                    <td className="p-1 border-t-2 border-algae-600/80">
                      <div className="flex gap-[1px]">
                        {result.consensus.slice(0, 150).split('').map((char, charIdx) => (
                          <span
                            key={charIdx}
                            className="w-3.5 h-5 flex items-center justify-center text-[10px] font-bold text-algae-300 bg-algae-700 border border-algae-600/60 rounded-xs"
                          >
                            {char}
                          </span>
                        ))}
                      </div>
                    </td>
                  </tr>
                </tbody>
              </table>
            </div>

            {result.columns > 150 && (
              <div className="text-[10px] font-mono text-ink-500 italic text-right pr-2">
                Showing first 150 columns of {result.columns} total alignment columns.
              </div>
            )}
          </div>
        </Panel>
      )}
    </div>
  );
};
