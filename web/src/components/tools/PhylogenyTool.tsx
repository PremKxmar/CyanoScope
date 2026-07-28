import React, { useEffect, useState } from 'react';
import { api } from '../../lib/api';
import { DatasetItem, PhylogenyResponse, TreeNode } from '../../lib/types';
import { CopyButton } from '../common/CopyButton';
import { ErrorPanel } from '../common/ErrorPanel';
import { LoadingProgress } from '../common/LoadingProgress';
import { Panel } from '../common/Panel';
import { StatRow } from '../common/StatRow';

export const PhylogenyTool: React.FC = () => {
  const [datasets, setDatasets] = useState<DatasetItem[]>([]);
  const [selectedDsKey, setSelectedDsKey] = useState<string>('16s_rrna');
  const [fastaText, setFastaText] = useState<string>('');
  const [method, setMethod] = useState<'nj' | 'upgma'>('nj');
  const [model, setModel] = useState<'jc' | 'k2p' | 'identity'>('jc');
  const [bootstraps, setBootstraps] = useState<number>(100);

  const [loading, setLoading] = useState(false);
  const [result, setResult] = useState<PhylogenyResponse | null>(null);
  const [error, setError] = useState<Error | null>(null);

  useEffect(() => {
    api
      .listDatasets()
      .then((ds) => {
        setDatasets(ds);
        if (ds.length > 0) loadDatasetFasta('16s_rrna');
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
    if (seqs.length < 3) {
      setError(new Error('Phylogenetic tree reconstruction requires at least 3 sequences.'));
      return;
    }

    setLoading(true);
    setError(null);
    try {
      const res = await api.phylogeny({
        sequences: seqs,
        method,
        model,
        bootstraps,
      });
      setResult(res);
    } catch (err: unknown) {
      setError(err instanceof Error ? err : new Error(String(err)));
    } finally {
      setLoading(false);
    }
  };

  // Rectangular Cladogram SVG Layout Generator
  const renderRectangularCladogram = (root: TreeNode) => {
    // Collect all leaves in order to calculate y coordinates
    const leaves: TreeNode[] = [];
    const getLeaves = (node: TreeNode) => {
      if (node.name || !node.children || node.children.length === 0) {
        leaves.push(node);
      } else {
        node.children.forEach(getLeaves);
      }
    };
    getLeaves(root);

    const leafCount = leaves.length || 1;
    const rowHeight = 44;
    const marginTop = 35;
    const marginBottom = 45;
    const marginLeft = 30;
    const marginRight = 220; // right padding for labels
    const width = 680;
    const height = marginTop + leafCount * rowHeight + marginBottom;
    const drawWidth = width - marginLeft - marginRight;

    // Calculate max depth / cumulative distance to root
    let maxDistToRoot = 0;
    const calcDepth = (node: TreeNode, currentDepth: number) => {
      const d = currentDepth + (node.branch_length || 0.01);
      if (d > maxDistToRoot) maxDistToRoot = d;
      if (node.children) {
        node.children.forEach((c) => calcDepth(c, d));
      }
    };
    calcDepth(root, 0);

    if (maxDistToRoot === 0) maxDistToRoot = 0.1;

    // Assign positions
    let currentLeafY = 0;
    interface PosNode {
      x: number;
      y: number;
      node: TreeNode;
      parentX?: number;
      parentY?: number;
      isLeaf: boolean;
      support?: number;
    }

    const posNodes: PosNode[] = [];
    const linesToDraw: {
      x1: number;
      y1: number;
      x2: number;
      y2: number;
      support?: number;
      isVertical?: boolean;
    }[] = [];

    const layoutNode = (node: TreeNode, currentDist: number, parentX?: number, parentY?: number): { x: number; y: number } => {
      const dist = currentDist + (node.branch_length || 0.005);
      const x = marginLeft + (dist / maxDistToRoot) * drawWidth;

      let y = 0;
      if (node.name || !node.children || node.children.length === 0) {
        y = marginTop + currentLeafY * rowHeight + rowHeight / 2;
        currentLeafY++;
        posNodes.push({ x, y, node, parentX, parentY, isLeaf: true });
      } else {
        const childPositions = node.children.map((c) => layoutNode(c, dist, x, y));
        const minY = Math.min(...childPositions.map((p) => p.y));
        const maxY = Math.max(...childPositions.map((p) => p.y));
        y = (minY + maxY) / 2;

        posNodes.push({ x, y, node, parentX, parentY, isLeaf: false, support: node.support });

        // Draw vertical connector line between child Y's at this internal node's X
        linesToDraw.push({
          x1: x,
          y1: minY,
          x2: x,
          y2: maxY,
          support: node.support,
          isVertical: true,
        });

        // Draw horizontal connector lines from this node X to each child X
        childPositions.forEach((cp) => {
          linesToDraw.push({
            x1: x,
            y1: cp.y,
            x2: cp.x,
            y2: cp.y,
            support: node.support,
            isVertical: false,
          });
        });
      }

      return { x, y };
    };

    layoutNode(root, 0);

    return (
      <div className="flex flex-col items-center bg-ink-950 p-4 rounded-md border border-ink-800">
        <svg viewBox={`0 0 ${width} ${height}`} className="w-full h-auto font-mono">
          {/* Background Grid Lines */}
          <line
            x1={marginLeft}
            y1={marginTop - 10}
            x2={marginLeft + drawWidth}
            y2={marginTop - 10}
            stroke="#1F2937"
            strokeDasharray="4,4"
          />

          {/* Lines */}
          {linesToDraw.map((line, idx) => {
            const isWeak = line.support !== undefined && line.support < 0.7;
            return (
              <line
                key={idx}
                x1={line.x1}
                y1={line.y1}
                x2={line.x2}
                y2={line.y2}
                stroke={isWeak ? '#475569' : '#22D3EE'}
                strokeWidth={isWeak ? 1.2 : 2}
                strokeDasharray={isWeak ? '3,3' : undefined}
                opacity={isWeak ? 0.65 : 1.0}
              />
            );
          })}

          {/* Node Points, Support Labels & Leaf Labels */}
          {posNodes.map((pn, idx) => {
            const isWeakSupport = pn.support !== undefined && pn.support < 0.7;

            return (
              <g key={idx}>
                {pn.isLeaf ? (
                  <>
                    <circle cx={pn.x} cy={pn.y} r={3} fill="#2DD4BF" />
                    {/* Dotted horizontal alignment line to label */}
                    <line
                      x1={pn.x + 5}
                      y1={pn.y}
                      x2={width - marginRight + 15}
                      y2={pn.y}
                      stroke="#1E293B"
                      strokeDasharray="2,2"
                    />
                    {/* Monospace Right Aligned Leaf Label */}
                    <text
                      x={width - marginRight + 20}
                      y={pn.y + 4}
                      fill="#E2E8F0"
                      fontSize="11"
                      fontFamily="JetBrains Mono, ui-monospace, monospace"
                      fontWeight="500"
                    >
                      {pn.node.name}
                    </text>
                  </>
                ) : (
                  <>
                    <circle cx={pn.x} cy={pn.y} r={3} fill={isWeakSupport ? '#64748B' : '#06B6D4'} />
                    {pn.support !== undefined && (
                      <text
                        x={pn.x - 12}
                        y={pn.y - 6}
                        fill={isWeakSupport ? '#94A3B8' : '#22D3EE'}
                        fontSize="9"
                        fontFamily="JetBrains Mono, ui-monospace, monospace"
                        fontWeight={isWeakSupport ? 'normal' : 'bold'}
                      >
                        {Math.round(pn.support * 100)}%
                      </text>
                    )}
                  </>
                )}
              </g>
            );
          })}

          {/* Scale Bar */}
          <g transform={`translate(${marginLeft}, ${height - 20})`}>
            <line x1={0} y1={0} x2={drawWidth / 4} y2={0} stroke="#94A3B8" strokeWidth={2} />
            <line x1={0} y1={-4} x2={0} y2={4} stroke="#94A3B8" strokeWidth={2} />
            <line x1={drawWidth / 4} y1={-4} x2={drawWidth / 4} y2={4} stroke="#94A3B8" strokeWidth={2} />
            <text x={drawWidth / 8} y={14} fill="#94A3B8" fontSize="10" textAnchor="middle" fontFamily="monospace">
              {(maxDistToRoot / 4).toFixed(3)} substitutions/site
            </text>
          </g>
        </svg>

        <div className="flex items-center gap-6 text-[11px] font-mono text-ink-400 mt-2">
          <span className="flex items-center gap-1.5">
            <span className="w-3 h-0.5 bg-algae-400"></span> Strong Support (≥70%)
          </span>
          <span className="flex items-center gap-1.5 text-ink-500">
            <span className="w-3 h-0.5 bg-ink-500 border-t border-dashed"></span> Weak Support (&lt;70%) [De-emphasized]
          </span>
        </div>
      </div>
    );
  };

  return (
    <div className="flex flex-col gap-5">
      <Panel
        title="Phylogeny"
        subtitle="Align the sequences, correct the distances for unseen substitutions, then join neighbours."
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
              Sequences (FASTA, three or more)
            </label>
            <textarea
              value={fastaText}
              onChange={(e) => setFastaText(e.target.value)}
              rows={6}
              className="w-full font-mono text-xs p-3 bg-ink-950 text-ink-200 border border-ink-800 rounded-md focus:outline-none focus:border-algae-500 uppercase leading-relaxed"
            />
          </div>

          {/* Controls */}
          <div className="grid grid-cols-1 sm:grid-cols-3 gap-4 pt-3 border-t border-ink-800/80">
            {/* Method */}
            <div className="flex flex-col gap-1.5">
              <label className="text-xs font-mono text-ink-400">Method</label>
              <select
                value={method}
                onChange={(e) => setMethod(e.target.value as any)}
                className="bg-ink-950 text-ink-200 border border-ink-800 rounded-md p-2 font-mono text-xs focus:outline-none focus:border-algae-500"
              >
                <option value="nj">Neighbor-Joining (NJ)</option>
                <option value="upgma">UPGMA (Ultrametric)</option>
              </select>
            </div>

            {/* Distance Model */}
            <div className="flex flex-col gap-1.5">
              <label className="text-xs font-mono text-ink-400">Distance model</label>
              <select
                value={model}
                onChange={(e) => setModel(e.target.value as any)}
                className="bg-ink-950 text-ink-200 border border-ink-800 rounded-md p-2 font-mono text-xs focus:outline-none focus:border-algae-500"
              >
                <option value="jc">Jukes-Cantor (JC69)</option>
                <option value="k2p">Kimura 2-Parameter (K80)</option>
                <option value="identity">Uncorrected p-distance</option>
              </select>
            </div>

            {/* Bootstraps */}
            <div className="flex flex-col gap-1.5">
              <label className="text-xs font-mono text-ink-400">Bootstrap replicates</label>
              <input
                type="number"
                min={0}
                max={500}
                value={bootstraps}
                onChange={(e) => setBootstraps(Number(e.target.value))}
                className="bg-ink-950 text-ink-200 border border-ink-800 rounded-md p-2 font-mono text-xs focus:outline-none focus:border-algae-500"
              />
            </div>
          </div>

          <div className="flex justify-end mt-2">
            <button
              type="button"
              disabled={loading || !fastaText.trim()}
              onClick={handleRun}
              className="px-5 py-2.5 rounded-md font-mono text-xs font-semibold bg-algae-500 hover:bg-algae-400 text-ink-950 transition-colors disabled:opacity-50 shadow-sm"
            >
              {loading ? 'Constructing Tree...' : 'Build tree'}
            </button>
          </div>
        </div>
      </Panel>

      {loading && <LoadingProgress statusText="Calculating evolutionary substitution distance & bootstrap supports..." />}
      {error && <ErrorPanel error={error} onRetry={handleRun} />}

      {result && (
        <Panel
          title="Phylogenetic Rectangular Cladogram"
          subtitle={`Tree built in ${result.elapsedMs} ms. Method: ${method.toUpperCase()} | Model: ${model.toUpperCase()}`}
          actions={<CopyButton text={result.newick} label="Copy Newick String" />}
        >
          {/* Stat Row */}
          <StatRow
            stats={[
              { label: 'Tree Fit R²', value: result.fit_r_squared, highlight: true },
              { label: 'Replicates', value: bootstraps, unit: 'reps' },
              { label: 'Algorithm', value: method.toUpperCase() },
              { label: 'Distance', value: model.toUpperCase() },
            ]}
          />

          {/* Rectangular SVG Cladogram */}
          <div className="mt-4">{renderRectangularCladogram(result.tree)}</div>

          {/* Newick String */}
          <div className="mt-4 p-3 rounded bg-ink-950 border border-ink-800 flex flex-col gap-1 text-xs font-mono">
            <span className="text-ink-400 text-[11px]">Newick Format Tree String:</span>
            <div className="text-algae-300 font-mono break-all p-2 rounded bg-[#05070E] border border-ink-800/80">
              {result.newick}
            </div>
          </div>

          {/* Distance Matrix */}
          <div className="mt-4 flex flex-col gap-2">
            <h5 className="text-xs font-mono text-ink-300 font-semibold uppercase">
              Pairwise Evolutionary Distance Matrix
            </h5>
            <div className="overflow-x-auto rounded border border-ink-800 bg-ink-950 p-2">
              <table className="w-full text-xs font-mono border-collapse">
                <thead>
                  <tr>
                    <th className="p-2 text-left text-ink-500"></th>
                    {result.distanceMatrix.labels.map((l, idx) => (
                      <th key={idx} className="p-2 text-right text-ink-400 truncate max-w-[120px]">
                        {l}
                      </th>
                    ))}
                  </tr>
                </thead>
                <tbody>
                  {result.distanceMatrix.matrix.map((row, rIdx) => (
                    <tr key={rIdx} className="hover:bg-algae-700/20">
                      <td className="p-2 text-left font-semibold text-ink-300 truncate max-w-[120px]">
                        {result.distanceMatrix.labels[rIdx]}
                      </td>
                      {row.map((val, cIdx) => (
                        <td
                          key={cIdx}
                          className={`p-2 text-right tabular-nums ${
                            rIdx === cIdx ? 'text-ink-600' : 'text-ink-200 font-bold'
                          }`}
                        >
                          {val.toFixed(4)}
                        </td>
                      ))}
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </div>
        </Panel>
      )}
    </div>
  );
};
