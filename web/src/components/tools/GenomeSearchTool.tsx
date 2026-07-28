import React, { useEffect, useState } from 'react';
import { api, formatBases, formatEValue } from '../../lib/api';
import { GenomeManifestItem, SearchHit, SearchResponse } from '../../lib/types';
import { DataTable } from '../common/DataTable';
import { ErrorPanel } from '../common/ErrorPanel';
import { LoadingProgress } from '../common/LoadingProgress';
import { Panel } from '../common/Panel';
import { SequenceInput } from '../common/SequenceInput';

const SAMPLE_QUERY = `>psbA_gene_fragment Query
ATGACCGCAACTATCATTACTAGAGGTAAAGCCACCGGTCGCAACGTCGAAGTTACCCAG
ATTTCCCCGGGTGCTACCCGTCTGTTCACCCACCTGTGGACCCCGAACACCAACGGTACT`;

export const GenomeSearchTool: React.FC = () => {
  const [query, setQuery] = useState(SAMPLE_QUERY);
  const [genomes, setGenomes] = useState<GenomeManifestItem[]>([]);
  const [selectedGenome, setSelectedGenome] = useState<string>('NC_000911.1');
  const [kmer, setKmer] = useState(11);
  const [minIdentity, setMinIdentity] = useState(70);
  const [eValueCutoff, setEValueCutoff] = useState(10);
  const [bothStrands, setBothStrands] = useState(true);

  const [loading, setLoading] = useState(false);
  const [result, setResult] = useState<SearchResponse | null>(null);
  const [error, setError] = useState<Error | null>(null);

  useEffect(() => {
    api
      .listGenomes()
      .then((res) => setGenomes(res))
      .catch(() => {});
  }, []);

  const handleRun = async () => {
    setLoading(true);
    setError(null);
    try {
      const res = await api.search({
        query,
        genomeAccession: selectedGenome,
        kmer,
        minIdentity,
        eValueCutoff,
        bothStrands,
      });
      setResult(res);
    } catch (err: unknown) {
      setError(err instanceof Error ? err : new Error(String(err)));
    } finally {
      setLoading(false);
    }
  };

  const renderVisualTrack = (res: SearchResponse) => {
    const totalLen = res.targetLength || 1;

    return (
      <div className="flex flex-col gap-2 p-4 rounded-md bg-ink-950 border border-ink-800">
        <div className="flex items-center justify-between text-xs font-mono text-ink-400">
          <span>
            Target Genome Track: <span className="text-algae-300 font-bold">{res.genomeName}</span>
          </span>
          <span>{formatBases(totalLen)}</span>
        </div>

        {/* Track Canvas */}
        <div className="relative w-full h-20 bg-[#0C101D] border border-ink-800 rounded my-2 overflow-hidden flex flex-col justify-center">
          {/* Plus Strand Region */}
          <div className="absolute top-2 left-0 right-0 h-5 border-b border-dashed border-ink-800/80">
            <span className="absolute left-2 top-0 text-[9px] font-mono text-algae-400/70">+ Strand</span>
          </div>

          {/* Center Genome Baseline */}
          <div className="w-full h-0.5 bg-ink-700 relative z-10"></div>

          {/* Minus Strand Region */}
          <div className="absolute bottom-2 left-0 right-0 h-5 border-t border-dashed border-ink-800/80">
            <span className="absolute left-2 bottom-0 text-[9px] font-mono text-algae-400/70">- Strand</span>
          </div>

          {/* Render Hit Markers */}
          {res.hits.map((hit) => {
            const leftPct = (hit.start / totalLen) * 100;
            const widthPct = Math.max(0.5, ((hit.end - hit.start) / totalLen) * 100);
            const isPlus = hit.strand === '+';

            return (
              <div
                key={hit.id}
                style={{
                  left: `${leftPct}%`,
                  width: `${widthPct}%`,
                }}
                title={`Hit ${hit.id} [${hit.strand}]: ${hit.start.toLocaleString()} - ${hit.end.toLocaleString()} bp | Identity: ${hit.identity}% | E-value: ${formatEValue(hit.eValue)}`}
                className={`absolute h-3 rounded-xs transition-all hover:scale-y-125 z-20 cursor-pointer ${
                  isPlus
                    ? 'top-3 bg-algae-400 hover:bg-algae-300'
                    : 'bottom-3 bg-algae-400 hover:bg-algae-300'
                }`}
              ></div>
            );
          })}
        </div>

        <div className="flex items-center justify-between text-[10px] font-mono text-ink-500">
          <span>0 bp</span>
          <span>{formatBases(Math.floor(totalLen / 2))}</span>
          <span>{formatBases(totalLen)}</span>
        </div>
      </div>
    );
  };

  return (
    <div className="flex flex-col gap-5">
      <Panel
        title="Genome Search"
        subtitle="Seed the query's k-mers, cluster the hits by diagonal, then align exactly around each candidate locus."
      >
        <div className="flex flex-col gap-4">
          <SequenceInput
            label="Query Sequence"
            value={query}
            onChange={setQuery}
            rows={4}
          />

          <div className="grid grid-cols-1 sm:grid-cols-2 md:grid-cols-5 gap-4 pt-3 border-t border-ink-800/80">
            {/* Genome Selector */}
            <div className="flex flex-col gap-1.5 md:col-span-2">
              <label className="text-xs font-mono text-ink-400">Target genome</label>
              <select
                value={selectedGenome}
                onChange={(e) => setSelectedGenome(e.target.value)}
                className="bg-ink-950 text-ink-200 border border-ink-800 rounded-md p-2 font-mono text-xs focus:outline-none focus:border-algae-500"
              >
                {genomes.map((g) => (
                  <option key={g.accession} value={g.accession} disabled={!g.available}>
                    {g.name} ({g.accession}) {!g.available ? '[Unavailable]' : ''}
                  </option>
                ))}
              </select>
            </div>

            {/* Seed Length Slider */}
            <div className="flex flex-col gap-1.5">
              <label className="text-xs font-mono text-ink-400 flex justify-between">
                <span>Seed length k</span>
                <span className="text-algae-400">{kmer} bp</span>
              </label>
              <input
                type="range"
                min={6}
                max={24}
                value={kmer}
                onChange={(e) => setKmer(Number(e.target.value))}
                className="accent-algae-400 cursor-pointer my-1"
              />
            </div>

            {/* Min Identity Slider */}
            <div className="flex flex-col gap-1.5">
              <label className="text-xs font-mono text-ink-400 flex justify-between">
                <span>Min Identity</span>
                <span className="text-algae-400">{minIdentity}%</span>
              </label>
              <input
                type="range"
                min={50}
                max={100}
                value={minIdentity}
                onChange={(e) => setMinIdentity(Number(e.target.value))}
                className="accent-algae-400 cursor-pointer my-1"
              />
            </div>

            {/* Both Strands Toggle */}
            <div className="flex flex-col gap-1.5 justify-center">
              <label className="text-xs font-mono text-ink-400">Strands</label>
              <button
                type="button"
                onClick={() => setBothStrands(!bothStrands)}
                className={`py-2 px-3 rounded text-xs font-mono border transition-colors ${
                  bothStrands
                    ? 'bg-algae-700 text-algae-300 border-algae-600/80 font-medium'
                    : 'bg-ink-900 text-ink-400 border-ink-800'
                }`}
              >
                {bothStrands ? 'Both strands' : 'Plus Strand Only (+)'}
              </button>
            </div>
          </div>

          <div className="flex justify-end mt-2">
            <button
              type="button"
              disabled={loading || !query.trim()}
              onClick={handleRun}
              className="px-5 py-2.5 rounded-md font-mono text-xs font-semibold bg-algae-500 hover:bg-algae-400 text-ink-950 transition-colors disabled:opacity-50 shadow-sm"
            >
              {loading ? 'Searching Genome...' : 'Search'}
            </button>
          </div>
        </div>
      </Panel>

      {loading && <LoadingProgress statusText="Indexing genome k-mers and extending seed hits..." />}
      {error && <ErrorPanel error={error} onRetry={handleRun} />}

      {result && (
        <Panel
          title={`Genome Search Hits (${result.hits.length})`}
          subtitle={`Found in ${result.genomeName} in ${result.elapsedMs} ms.`}
        >
          {result.hits.length === 0 ? (
            <div className="p-8 text-center text-xs font-mono text-ink-400 border border-dashed border-ink-800 rounded-md">
              No significant hits found matching criteria. Try lowering the minimum identity or decreasing the k-mer seed length.
            </div>
          ) : (
            <div className="flex flex-col gap-4">
              {/* Visual Genome Track */}
              {renderVisualTrack(result)}

              {/* Sortable Hits Table */}
              <DataTable<SearchHit>
                columns={[
                  {
                    header: 'Strand',
                    accessor: (h) => (
                      <span
                        className={`font-mono px-1.5 py-0.5 rounded text-[11px] font-bold ${
                          h.strand === '+'
                            ? 'bg-algae-700 text-algae-300 border border-algae-600/50'
                            : 'bg-algae-700 text-algae-300 border border-algae-600/50'
                        }`}
                      >
                        {h.strand}
                      </span>
                    ),
                    align: 'center',
                    width: '60px',
                  },
                  {
                    header: 'Start (bp)',
                    accessor: (h) => h.start.toLocaleString(),
                    sortable: true,
                    sortKey: 'start',
                    align: 'right',
                  },
                  {
                    header: 'End (bp)',
                    accessor: (h) => h.end.toLocaleString(),
                    sortable: true,
                    sortKey: 'end',
                    align: 'right',
                  },
                  {
                    header: 'Length',
                    accessor: (h) => `${h.length} bp`,
                    sortable: true,
                    sortKey: 'length',
                    align: 'right',
                  },
                  {
                    header: 'Identity',
                    accessor: (h) => `${h.identity}%`,
                    sortable: true,
                    sortKey: 'identity',
                    align: 'right',
                  },
                  {
                    header: 'Bit Score',
                    accessor: (h) => h.bitScore,
                    sortable: true,
                    sortKey: 'bitScore',
                    align: 'right',
                  },
                  {
                    header: 'E-value',
                    accessor: (h) => formatEValue(h.eValue),
                    sortable: true,
                    sortKey: 'eValue',
                    align: 'right',
                  },
                  {
                    header: 'Seeds',
                    accessor: 'seedCount',
                    sortable: true,
                    align: 'right',
                  },
                ]}
                data={result.hits}
                keyExtractor={(h) => h.id}
                renderExpandedRow={(hit) => (
                  <div className="p-3 bg-[#05070E] rounded border border-ink-800 flex flex-col gap-2 font-mono text-xs">
                    <div className="flex items-center justify-between text-ink-400 text-[11px] border-b border-ink-800 pb-1">
                      <span>Expanded Alignment Detail: Hit {hit.id}</span>
                      <span>Coordinates: {hit.start} - {hit.end} bp</span>
                    </div>
                    <div className="overflow-x-auto text-ink-200 leading-tight">
                      <div>Query:  {hit.alignedQuery}</div>
                      <div className="text-algae-400">Match:  {hit.matchLine}</div>
                      <div>Target: {hit.alignedTarget}</div>
                    </div>
                  </div>
                )}
              />
            </div>
          )}
        </Panel>
      )}
    </div>
  );
};
