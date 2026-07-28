import React, { useEffect, useState } from 'react';
import { api, formatBases } from '../../lib/api';
import { GenomeAnalysisResponse, GenomeManifestItem, Orf } from '../../lib/types';
import { DataTable } from '../common/DataTable';
import { ErrorPanel } from '../common/ErrorPanel';
import { LoadingProgress } from '../common/LoadingProgress';
import { Panel } from '../common/Panel';
import { StatRow } from '../common/StatRow';

export const GenomeAnalysisTool: React.FC = () => {
  const [genomes, setGenomes] = useState<GenomeManifestItem[]>([]);
  const [selectedAcc, setSelectedAcc] = useState<string>('NC_000911.1');
  const [fastaText, setFastaText] = useState<string>('');

  const [loading, setLoading] = useState(false);
  const [result, setResult] = useState<GenomeAnalysisResponse | null>(null);
  const [error, setError] = useState<Error | null>(null);

  useEffect(() => {
    api
      .listGenomes()
      .then((res) => {
        setGenomes(res);
        if (res.length > 0) loadGenomeSequence('NC_000911.1');
      })
      .catch(() => {});
  }, []);

  const loadGenomeSequence = async (acc: string) => {
    setSelectedAcc(acc);
    try {
      const fasta = await api.getGenomeFasta(acc);
      setFastaText(fasta);
    } catch {
      // fallback
    }
  };

  const handleRun = async () => {
    if (!fastaText.trim()) return;
    setLoading(true);
    setError(null);
    try {
      const res = await api.genome({
        sequence: fastaText,
      });
      setResult(res);
    } catch (err: unknown) {
      setError(err instanceof Error ? err : new Error(String(err)));
    } finally {
      setLoading(false);
    }
  };

  // Inline SVG GC Content Chart
  const renderGcWindowChart = (res: GenomeAnalysisResponse) => {
    const data = res.gcWindow;
    if (data.length < 2) return null;

    const width = 640;
    const height = 160;
    const padding = 35;
    const drawW = width - padding * 2;
    const drawH = height - padding * 2;

    const minX = data[0].position;
    const maxX = data[data.length - 1].position || 1;
    const minY = Math.max(0, Math.min(...data.map((d) => d.gc)) - 5);
    const maxY = Math.min(100, Math.max(...data.map((d) => d.gc)) + 5);

    const points = data
      .map((d) => {
        const x = padding + ((d.position - minX) / (maxX - minX || 1)) * drawW;
        const y = height - padding - ((d.gc - minY) / (maxY - minY || 1)) * drawH;
        return `${x.toFixed(1)},${y.toFixed(1)}`;
      })
      .join(' ');

    const meanY = height - padding - ((res.gcContent - minY) / (maxY - minY || 1)) * drawH;

    return (
      <div className="flex flex-col bg-ink-950 p-3 rounded border border-ink-800">
        <div className="flex items-center justify-between text-xs font-mono text-ink-300 mb-2">
          <span className="font-semibold">Sliding Window GC Content (%)</span>
          <span className="text-algae-400">Mean GC: {res.gcContent}%</span>
        </div>
        <svg viewBox={`0 0 ${width} ${height}`} className="w-full h-auto font-mono">
          {/* Baseline Average Line */}
          <line x1={padding} y1={meanY} x2={width - padding} y2={meanY} stroke="#0284C7" strokeDasharray="3,3" strokeWidth={1} />

          {/* Line Path */}
          <polyline fill="none" stroke="#22D3EE" strokeWidth={2} points={points} />

          {/* X Axis */}
          <line x1={padding} y1={height - padding} x2={width - padding} y2={height - padding} stroke="#334155" />
          <text x={padding} y={height - 10} fill="#64748B" fontSize="9">
            {formatBases(minX)}
          </text>
          <text x={width - padding} y={height - 10} fill="#64748B" fontSize="9" textAnchor="end">
            {formatBases(maxX)}
          </text>

          {/* Y Axis */}
          <text x={padding - 5} y={padding + 5} fill="#64748B" fontSize="9" textAnchor="end">
            {maxY.toFixed(0)}%
          </text>
          <text x={padding - 5} y={height - padding} fill="#64748B" fontSize="9" textAnchor="end">
            {minY.toFixed(0)}%
          </text>
        </svg>
      </div>
    );
  };

  // Inline SVG Cumulative GC Skew Chart with CONDITIONAL oriC / terC markers
  const renderGcSkewChart = (res: GenomeAnalysisResponse) => {
    const data = res.gcSkew;
    if (data.length < 2) return null;

    const width = 640;
    const height = 180;
    const padding = 35;
    const drawW = width - padding * 2;
    const drawH = height - padding * 2;

    const minX = data[0].position;
    const maxX = data[data.length - 1].position || 1;
    const allSkew = data.map((d) => d.cumulativeSkew);
    const minY = Math.min(...allSkew);
    const maxY = Math.max(...allSkew);

    const points = data
      .map((d) => {
        const x = padding + ((d.position - minX) / (maxX - minX || 1)) * drawW;
        const y = height - padding - ((d.cumulativeSkew - minY) / (maxY - minY || 1)) * drawH;
        return `${x.toFixed(1)},${y.toFixed(1)}`;
      })
      .join(' ');

    const oriX = res.predictedOriC
      ? padding + ((res.predictedOriC - minX) / (maxX - minX || 1)) * drawW
      : undefined;
    const terX = res.predictedTerC
      ? padding + ((res.predictedTerC - minX) / (maxX - minX || 1)) * drawW
      : undefined;

    return (
      <div className="flex flex-col bg-ink-950 p-3 rounded border border-ink-800">
        <div className="flex items-center justify-between text-xs font-mono text-ink-300 mb-2">
          <span className="font-semibold">Cumulative GC Skew Σ(G-C)/(G+C)</span>
          <span className={`text-xs font-mono font-bold ${res.skew_confident ? 'text-algae-400' : 'text-warn'}`}>
            {res.skew_confident ? 'oriC / terC Confident Signal' : `Skew Unconfident (${res.skew_strength})`}
          </span>
        </div>

        {/* Critical Disclaimer when skew_confident is FALSE */}
        {!res.skew_confident && (
          <div className="p-2 mb-2 rounded bg-ink-850/40 border border-warn/40/50 text-[11px] font-sans text-warn">
            <strong className="font-mono text-warn">Confidence Disclaimer:</strong> The cumulative GC skew signal is too weak ({res.skew_strength}) to confidently locate a replication origin. Unconditional origin markers are omitted to avoid reporting false positives.
          </div>
        )}

        <svg viewBox={`0 0 ${width} ${height}`} className="w-full h-auto font-mono">
          {/* Zero baseline */}
          <line x1={padding} y1={height / 2} x2={width - padding} y2={height / 2} stroke="#1E293B" strokeDasharray="2,2" />

          {/* Skew Line */}
          <polyline fill="none" stroke="#2DD4BF" strokeWidth={2} points={points} />

          {/* MARK predictedOriC ONLY when skew_confident is true */}
          {res.skew_confident && oriX !== undefined && (
            <g>
              <line x1={oriX} y1={padding} x2={oriX} y2={height - padding} stroke="#22D3EE" strokeWidth={2} strokeDasharray="4,4" />
              <circle cx={oriX} cy={height - padding - 5} r={4} fill="#22D3EE" />
              <text x={oriX} y={padding - 5} fill="#22D3EE" fontSize="10" fontWeight="bold" textAnchor="middle">
                Predicted oriC ({formatBases(res.predictedOriC!)})
              </text>
            </g>
          )}

          {/* MARK predictedTerC ONLY when skew_confident is true */}
          {res.skew_confident && terX !== undefined && (
            <g>
              <line x1={terX} y1={padding} x2={terX} y2={height - padding} stroke="#F59E0B" strokeWidth={2} strokeDasharray="4,4" />
              <circle cx={terX} cy={padding + 5} r={4} fill="#F59E0B" />
              <text x={terX} y={height - 10} fill="#F59E0B" fontSize="10" fontWeight="bold" textAnchor="middle">
                Predicted terC ({formatBases(res.predictedTerC!)})
              </text>
            </g>
          )}

          {/* X Axis */}
          <line x1={padding} y1={height - padding} x2={width - padding} y2={height - padding} stroke="#334155" />
          <text x={padding} y={height - 5} fill="#64748B" fontSize="9">
            {formatBases(minX)}
          </text>
          <text x={width - padding} y={height - 5} fill="#64748B" fontSize="9" textAnchor="end">
            {formatBases(maxX)}
          </text>
        </svg>
      </div>
    );
  };

  return (
    <div className="flex flex-col gap-5">
      <Panel
        title="Whole Genome Composition & GC Skew Analysis"
        subtitle="Analyze base frequencies, sliding window GC content, cumulative GC skew, replication origins (oriC), and open reading frames (ORFs)."
      >
        <div className="flex flex-col gap-4">
          <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
            <div className="flex flex-col gap-1.5">
              <label className="text-xs font-mono text-ink-400">Select Preloaded Genome</label>
              <select
                value={selectedAcc}
                onChange={(e) => loadGenomeSequence(e.target.value)}
                className="bg-ink-950 text-ink-200 border border-ink-800 rounded-md p-2 font-mono text-xs focus:outline-none focus:border-algae-500"
              >
                {genomes.map((g) => (
                  <option key={g.accession} value={g.accession} disabled={!g.available}>
                    {g.name} ({g.accession}) {!g.available ? '[Unavailable]' : ''}
                  </option>
                ))}
              </select>
            </div>
          </div>

          <div className="flex flex-col gap-1.5">
            <label className="text-xs font-mono text-ink-300 font-medium">
              Genome FASTA Sequence
            </label>
            <textarea
              value={fastaText}
              onChange={(e) => setFastaText(e.target.value)}
              rows={6}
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
              {loading ? 'Analyzing Genome...' : 'Run Genome Analysis'}
            </button>
          </div>
        </div>
      </Panel>

      {loading && <LoadingProgress statusText="Computing GC content sliding window, cumulative skew, and predicting ORFs..." />}
      {error && <ErrorPanel error={error} onRetry={handleRun} />}

      {result && (
        <Panel
          title="Genome Composition & Skew Analysis Results"
          subtitle={`Analyzed ${formatBases(result.length)} genome sequence in ${result.elapsedMs} ms.`}
        >
          {/* Stat Row */}
          <StatRow
            stats={[
              { label: 'Length', value: formatBases(result.length), highlight: true },
              { label: 'GC Content', value: `${result.gcContent}%`, highlight: true },
              { label: 'Count A', value: result.baseCounts.A.toLocaleString() },
              { label: 'Count C', value: result.baseCounts.C.toLocaleString() },
              { label: 'Count G', value: result.baseCounts.G.toLocaleString() },
              { label: 'Count T', value: result.baseCounts.T.toLocaleString() },
              { label: 'ORFs Found', value: result.orfs.length },
            ]}
          />

          {/* SVG Line Charts */}
          <div className="grid grid-cols-1 md:grid-cols-2 gap-4 mt-5">
            {renderGcWindowChart(result)}
            {renderGcSkewChart(result)}
          </div>

          {/* ORF Finding Results Table */}
          <div className="mt-5 flex flex-col gap-2">
            <h5 className="text-xs font-mono text-ink-300 font-semibold uppercase">
              Predicted Open Reading Frames (ORFs)
            </h5>
            <DataTable<Orf>
              columns={[
                { header: 'ORF ID', accessor: 'id', isMono: true },
                {
                  header: 'Strand',
                  accessor: (o) => (
                    <span className={`px-1.5 py-0.5 rounded font-mono text-[10px] font-bold ${o.strand === '+' ? 'bg-algae-700 text-algae-300' : 'bg-algae-700 text-algae-300'}`}>
                      {o.strand}
                    </span>
                  ),
                  align: 'center',
                },
                { header: 'Start', accessor: (o) => o.start.toLocaleString(), align: 'right', sortable: true, sortKey: 'start' },
                { header: 'End', accessor: (o) => o.end.toLocaleString(), align: 'right', sortable: true, sortKey: 'end' },
                { header: 'Length', accessor: (o) => `${o.length} bp`, align: 'right', sortable: true, sortKey: 'length' },
                { header: 'Frame', accessor: 'frame', align: 'center' },
              ]}
              data={result.orfs}
              keyExtractor={(o) => o.id}
              renderExpandedRow={(orf) => (
                <div className="p-3 bg-[#05070E] rounded border border-ink-800 flex flex-col gap-1 font-mono text-xs">
                  <span className="text-ink-400 text-[11px]">Translated Protein Sequence Preview ({orf.protein.length} aa):</span>
                  <div className="text-algae-300 font-mono break-all p-2 bg-ink-950 rounded border border-ink-800">
                    {orf.protein}
                  </div>
                </div>
              )}
            />
          </div>
        </Panel>
      )}
    </div>
  );
};
