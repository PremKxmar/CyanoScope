import React from 'react';
import { AniCell } from '../../lib/types';

interface HeatmapProps {
  labels: string[];
  matrix: AniCell[][];
  title?: string;
  className?: string;
}

export const Heatmap: React.FC<HeatmapProps> = ({
  labels,
  matrix,
  title = 'Average Nucleotide Identity (ANI) Matrix Heatmap',
  className = '',
}) => {
  if (!matrix || matrix.length === 0) return null;

  const getCellColor = (cell: AniCell) => {
    if (cell.saturated) {
      return 'bg-ink-800/90 text-ink-400 border-ink-700/50';
    }
    const val = cell.ani ?? 0;
    if (val >= 99) return 'bg-algae-500 text-ink-950 font-bold border-algae-400/50';
    if (val >= 95) return 'bg-algae-500/90 text-ink-100 font-semibold border-algae-500/50';
    if (val >= 90) return 'bg-algae-600/80 text-algae-200 border-algae-500/50';
    if (val >= 85) return 'bg-algae-700/80 text-algae-200 border-algae-600/50';
    return 'bg-ink-900 text-ink-300 border-ink-800';
  };

  return (
    <div className={`flex flex-col gap-3 ${className}`}>
      {title && (
        <div className="flex items-center justify-between">
          <h4 className="text-xs font-mono uppercase tracking-wider text-ink-300 font-semibold">
            {title}
          </h4>
        </div>
      )}

      {/* Explanatory Note */}
      <div className="p-2.5 rounded bg-algae-700/30 border border-algae-600/40 text-xs text-algae-200/90 font-sans leading-relaxed">
        <strong className="font-mono text-algae-300">Note on ANI Saturation:</strong> Below roughly 80% ANI, too few k-mers survive for min-hash estimates to carry reliable sequence information. Cells in that range are flagged as <span className="font-mono text-warn">saturated</span> rather than presenting an ungrounded numerical score.
      </div>

      <div className="overflow-x-auto rounded-md border border-ink-800 p-3 bg-ink-950">
        <table className="w-full border-collapse text-xs font-mono">
          <thead>
            <tr>
              <th className="p-2 text-left text-[10px] text-ink-500 uppercase tracking-wider border-b border-ink-800/80"></th>
              {labels.map((lbl, idx) => (
                <th
                  key={idx}
                  className="p-2 text-center text-[10px] text-ink-300 uppercase tracking-wider border-b border-ink-800/80 max-w-[120px] truncate"
                  title={lbl}
                >
                  {lbl}
                </th>
              ))}
            </tr>
          </thead>
          <tbody>
            {matrix.map((row, rIdx) => (
              <tr key={rIdx}>
                <td className="p-2 text-left font-semibold text-ink-300 border-r border-ink-800/80 whitespace-nowrap max-w-[140px] truncate">
                  {labels[rIdx]}
                </td>
                {row.map((cell, cIdx) => (
                  <td key={cIdx} className="p-1 text-center">
                    <div
                      title={`${cell.seq1} vs ${cell.seq2}\nVerdict: ${cell.verdict}\nJaccard: ${cell.jaccard}\nShared k-mers: ${cell.kmerCount}`}
                      className={`p-2.5 rounded border transition-transform hover:scale-105 cursor-pointer flex flex-col items-center justify-center min-h-[50px] ${getCellColor(
                        cell
                      )}`}
                    >
                      {cell.saturated ? (
                        <span className="text-[11px] font-mono text-ink-400 italic">saturated</span>
                      ) : (
                        <>
                          <span className="text-xs font-mono font-bold tracking-tight">
                            {cell.ani !== null ? `${cell.ani.toFixed(1)}%` : '—'}
                          </span>
                          <span className="text-[9px] opacity-75 font-mono">
                            J={cell.jaccard}
                          </span>
                        </>
                      )}
                    </div>
                  </td>
                ))}
              </tr>
            ))}
          </tbody>
        </table>
      </div>
    </div>
  );
};
