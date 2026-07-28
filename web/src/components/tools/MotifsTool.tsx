import React, { useState } from 'react';
import { api } from '../../lib/api';
import { MotifBuildResponse, MotifHit, MotifScanResponse } from '../../lib/types';
import { CopyButton } from '../common/CopyButton';
import { DataTable } from '../common/DataTable';
import { ErrorPanel } from '../common/ErrorPanel';
import { LoadingProgress } from '../common/LoadingProgress';
import { Panel } from '../common/Panel';
import { StatRow } from '../common/StatRow';

const SAMPLE_SITES = `TATGAT
TATAAT
TATACT
TATGAT
AATAAT
TATAAT
TATGAT`;

const SAMPLE_TARGET = `ATGACCGCAACTATCATTACTAGAGGTAAAGCCACCGGTCGCAACGTCGAAGTTACCCAGATTTCCCCGGGTGCTACCCGTCTGTTCACCCACCTGTGGACCCCGAACACCAACGGTACTTATAATGCATGC`;

export const MotifsTool: React.FC = () => {
  const [sitesText, setSitesText] = useState(SAMPLE_SITES);
  const [targetSeq, setTargetSeq] = useState(SAMPLE_TARGET);

  const [loading, setLoading] = useState(false);
  const [buildResult, setBuildResult] = useState<MotifBuildResponse | null>(null);
  const [scanResult, setScanResult] = useState<MotifScanResponse | null>(null);
  const [error, setError] = useState<Error | null>(null);

  const handleRun = async () => {
    const rawLines = sitesText
      .split(/\r?\n/)
      .map((l) => l.trim().toUpperCase().replace(/[^A-Z]/g, ''))
      .filter((l) => l.length > 0);

    if (rawLines.length === 0) {
      setError(new Error('Please enter at least one sequence site.'));
      return;
    }

    setLoading(true);
    setError(null);
    try {
      const bRes = await api.buildMotif({ sites: rawLines });
      setBuildResult(bRes);

      if (targetSeq.trim()) {
        const sRes = await api.scanMotif({
          sites: rawLines,
          targetSequence: targetSeq,
          threshold: 3.5,
        });
        setScanResult(sRes);
      }
    } catch (err: unknown) {
      setError(err instanceof Error ? err : new Error(String(err)));
    } finally {
      setLoading(false);
    }
  };

  // Color mapping matching MSA
  const getBaseColor = (letter: string) => {
    switch (letter) {
      case 'A':
        return '#22C55E'; // green
      case 'C':
        return '#3B82F6'; // blue
      case 'G':
        return '#F59E0B'; // amber
      case 'T':
      case 'U':
        return '#EF4444'; // red
      default:
        return '#94A3B8';
    }
  };

  // Inline SVG Sequence Logo Renderer (0-2 bits y-axis)
  const renderSequenceLogoSvg = (logoData: MotifBuildResponse['logo']) => {
    const colCount = logoData.length;
    const stackWidth = 36;
    const stackGap = 4;
    const marginTop = 20;
    const marginBottom = 30;
    const marginLeft = 45;
    const width = marginLeft + colCount * (stackWidth + stackGap) + 20;
    const height = 220;
    const plotHeight = height - marginTop - marginBottom;

    return (
      <div className="flex flex-col items-center bg-ink-950 p-4 rounded-md border border-ink-800 overflow-x-auto">
        <svg viewBox={`0 0 ${width} ${height}`} className="w-full h-auto min-w-[500px]">
          {/* Y-axis baseline & ticks */}
          <line x1={marginLeft} y1={marginTop} x2={marginLeft} y2={marginTop + plotHeight} stroke="#475569" strokeWidth={1.5} />
          <line x1={marginLeft} y1={marginTop + plotHeight} x2={width - 20} y2={marginTop + plotHeight} stroke="#475569" strokeWidth={1.5} />

          {/* Y-axis Ticks: 0, 1.0, 2.0 bits */}
          {[0, 1.0, 2.0].map((bits) => {
            const yPos = marginTop + plotHeight - (bits / 2.0) * plotHeight;
            return (
              <g key={bits}>
                <line x1={marginLeft - 4} y1={yPos} x2={marginLeft} y2={yPos} stroke="#94A3B8" strokeWidth={1.5} />
                <text
                  x={marginLeft - 8}
                  y={yPos + 3}
                  fill="#94A3B8"
                  fontSize="10"
                  fontFamily="monospace"
                  textAnchor="end"
                >
                  {bits.toFixed(1)}
                </text>
                {bits > 0 && (
                  <line
                    x1={marginLeft}
                    y1={yPos}
                    x2={width - 20}
                    y2={yPos}
                    stroke="#1F2937"
                    strokeDasharray="2,2"
                  />
                )}
              </g>
            );
          })}

          <text
            x={14}
            y={marginTop + plotHeight / 2}
            fill="#94A3B8"
            fontSize="10"
            fontFamily="monospace"
            textAnchor="middle"
            transform={`rotate(-90 14 ${marginTop + plotHeight / 2})`}
          >
            Information (bits)
          </text>

          {/* Render Position Stacks */}
          {logoData.map((stack, posIdx) => {
            const stackX = marginLeft + posIdx * (stackWidth + stackGap) + stackGap / 2;
            let currentY = marginTop + plotHeight; // build from bottom up

            return (
              <g key={posIdx}>
                {/* Position X Label */}
                <text
                  x={stackX + stackWidth / 2}
                  y={marginTop + plotHeight + 18}
                  fill="#E2E8F0"
                  fontSize="11"
                  fontFamily="monospace"
                  fontWeight="bold"
                  textAnchor="middle"
                >
                  {posIdx + 1}
                </text>

                {/* Stack Letters */}
                {stack.map((item, lIdx) => {
                  const letterHeight = (item.height / 2.0) * plotHeight;
                  if (letterHeight < 1) return null;

                  const yTop = currentY - letterHeight;
                  currentY = yTop;

                  return (
                    <text
                      key={lIdx}
                      x={stackX + stackWidth / 2}
                      y={yTop + letterHeight * 0.85}
                      fill={getBaseColor(item.letter)}
                      fontSize={Math.max(8, letterHeight * 1.1)}
                      fontFamily="Arial, Helvetica, sans-serif"
                      fontWeight="900"
                      textAnchor="middle"
                      style={{
                        transformOrigin: `${stackX + stackWidth / 2}px ${yTop + letterHeight / 2}px`,
                      }}
                    >
                      {item.letter}
                    </text>
                  );
                })}
              </g>
            );
          })}
        </svg>
      </div>
    );
  };

  return (
    <div className="flex flex-col gap-5">
      <Panel
        title="Motif Discovery & Sequence Logo"
        subtitle="Build Position Weight Matrix (PWM) and render 0–2 bit information content sequence logos."
      >
        <div className="grid grid-cols-1 md:grid-cols-2 gap-4">
          <div className="flex flex-col gap-1.5">
            <label className="text-xs font-mono text-ink-300 font-medium">
              Binding Sites (One site per line or raw sequences)
            </label>
            <textarea
              value={sitesText}
              onChange={(e) => setSitesText(e.target.value)}
              rows={6}
              className="w-full font-mono text-xs p-3 bg-ink-950 text-ink-200 border border-ink-800 rounded-md focus:outline-none focus:border-algae-500 uppercase leading-relaxed"
            />
          </div>

          <div className="flex flex-col gap-1.5">
            <label className="text-xs font-mono text-ink-300 font-medium">
              Target Scan Sequence (Optional)
            </label>
            <textarea
              value={targetSeq}
              onChange={(e) => setTargetSeq(e.target.value)}
              rows={6}
              placeholder="Paste nucleotide sequence to scan with built motif matrix..."
              className="w-full font-mono text-xs p-3 bg-ink-950 text-ink-200 border border-ink-800 rounded-md focus:outline-none focus:border-algae-500 uppercase leading-relaxed"
            />
          </div>
        </div>

        <div className="flex justify-end mt-4">
          <button
            type="button"
            disabled={loading || !sitesText.trim()}
            onClick={handleRun}
            className="px-5 py-2.5 rounded-md font-mono text-xs font-semibold bg-algae-500 hover:bg-algae-400 text-ink-950 transition-colors disabled:opacity-50 shadow-sm"
          >
            {loading ? 'Building Motif Logo...' : 'Build Motif Logo & Scan'}
          </button>
        </div>
      </Panel>

      {loading && <LoadingProgress statusText="Calculating information content bits and log-odds matrix..." />}
      {error && <ErrorPanel error={error} onRetry={handleRun} />}

      {buildResult && (
        <Panel
          title="Sequence Logo & Information Matrix"
          subtitle={`Motif length: ${buildResult.length} bp | Sites: ${buildResult.siteCount} | Total Information: ${buildResult.totalInformationBits} bits`}
          actions={<CopyButton text={buildResult.consensus} label="Copy Consensus" />}
        >
          <StatRow
            stats={[
              { label: 'Consensus', value: buildResult.consensus, highlight: true },
              { label: 'IUPAC Consensus', value: buildResult.iupacConsensus },
              { label: 'Total Bits', value: `${buildResult.totalInformationBits} bits`, highlight: true },
              { label: 'Sites Analyzed', value: buildResult.siteCount },
            ]}
          />

          {/* Inline SVG Sequence Logo */}
          <div className="mt-5">{renderSequenceLogoSvg(buildResult.logo)}</div>

          {/* Log-Odds Matrix Table */}
          <div className="mt-5 flex flex-col gap-2">
            <h5 className="text-xs font-mono text-ink-300 font-semibold uppercase">
              Log-Odds Weight Matrix Table
            </h5>
            <div className="overflow-x-auto rounded border border-ink-800 bg-ink-950 p-2">
              <table className="w-full text-xs font-mono border-collapse">
                <thead>
                  <tr className="border-b border-ink-800 text-ink-400 uppercase text-[10px]">
                    <th className="p-2 text-left">Pos</th>
                    <th className="p-2 text-right text-algae-400">A</th>
                    <th className="p-2 text-right text-blue-400">C</th>
                    <th className="p-2 text-right text-warn">G</th>
                    <th className="p-2 text-right text-bad">T</th>
                  </tr>
                </thead>
                <tbody className="divide-y divide-ink-800/60">
                  {buildResult.logOddsMatrix.map((row) => (
                    <tr key={row.position} className="hover:bg-algae-700/20">
                      <td className="p-2 text-left font-bold text-ink-300">Pos {row.position}</td>
                      <td className={`p-2 text-right tabular-nums ${row.A > 0 ? 'text-algae-300 font-bold' : 'text-ink-500'}`}>{row.A}</td>
                      <td className={`p-2 text-right tabular-nums ${row.C > 0 ? 'text-blue-300 font-bold' : 'text-ink-500'}`}>{row.C}</td>
                      <td className={`p-2 text-right tabular-nums ${row.G > 0 ? 'text-warn font-bold' : 'text-ink-500'}`}>{row.G}</td>
                      <td className={`p-2 text-right tabular-nums ${row.T > 0 ? 'text-bad font-bold' : 'text-ink-500'}`}>{row.T}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </div>
        </Panel>
      )}

      {scanResult && (
        <Panel
          title={`Target Sequence Scan Hits (${scanResult.hits.length})`}
          subtitle={`Scanned target sequence with PWM matrix.`}
        >
          <DataTable<MotifHit>
            columns={[
              { header: 'Pos (bp)', accessor: (h) => h.position.toLocaleString(), align: 'right', sortable: true, sortKey: 'position' },
              {
                header: 'Strand',
                accessor: (h) => (
                  <span className={`px-1.5 py-0.5 rounded font-mono text-[10px] font-bold ${h.strand === '+' ? 'bg-algae-700 text-algae-300' : 'bg-algae-700 text-algae-300'}`}>
                    {h.strand}
                  </span>
                ),
                align: 'center',
              },
              { header: 'Score', accessor: (h) => h.score, align: 'right', sortable: true, sortKey: 'score' },
              { header: 'Matched Sequence', accessor: (h) => <span className="font-mono text-algae-300 font-bold">{h.matchedSeq}</span> },
            ]}
            data={scanResult.hits}
            keyExtractor={(h, idx) => `scan_${idx}`}
            emptyMessage="No motif matches found above threshold."
          />
        </Panel>
      )}
    </div>
  );
};
