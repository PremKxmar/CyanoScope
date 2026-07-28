import React, { useEffect, useState } from 'react';
import { api } from '../../lib/api';
import { AniMatrixResponse, DatasetItem } from '../../lib/types';
import { ErrorPanel } from '../common/ErrorPanel';
import { Heatmap } from '../common/Heatmap';
import { LoadingProgress } from '../common/LoadingProgress';
import { Panel } from '../common/Panel';

export const CompareGenomesTool: React.FC = () => {
  const [datasets, setDatasets] = useState<DatasetItem[]>([]);
  const [selectedDsKey, setSelectedDsKey] = useState<string>('16s_rrna');
  const [fastaText, setFastaText] = useState<string>('');
  const [loading, setLoading] = useState(false);
  const [result, setResult] = useState<AniMatrixResponse | null>(null);
  const [error, setError] = useState<Error | null>(null);

  useEffect(() => {
    api
      .listDatasets()
      .then((ds) => {
        setDatasets(ds);
        if (ds.length > 0) {
          loadDatasetFasta(ds[0].key);
        }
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
    const parsed = parseInputSeqs(fastaText);
    if (parsed.length < 2) {
      setError(new Error('Please input at least 2 FASTA sequences to compare ANI min-hash similarity.'));
      return;
    }

    setLoading(true);
    setError(null);
    try {
      const res = await api.sketch(parsed);
      setResult(res);
    } catch (err: unknown) {
      setError(err instanceof Error ? err : new Error(String(err)));
    } finally {
      setLoading(false);
    }
  };

  return (
    <div className="flex flex-col gap-5">
      <Panel
        title="Comparative Genome Sketching & ANI Matrix"
        subtitle="Compute MinHash Jaccard similarity and Average Nucleotide Identity (ANI) across cyanobacterial genome sets."
      >
        <div className="flex flex-col gap-4">
          <div className="flex flex-wrap items-center justify-between gap-2 border-b border-ink-800/80 pb-3">
            <span className="text-xs font-mono text-ink-300">Preset Comparative Datasets:</span>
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
              Multi-sequence FASTA Input (2+ sequences required)
            </label>
            <textarea
              value={fastaText}
              onChange={(e) => setFastaText(e.target.value)}
              rows={8}
              placeholder="Paste multi-record FASTA sequence file..."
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
              {loading ? 'Sketching Genomes...' : 'Compute ANI Heatmap'}
            </button>
          </div>
        </div>
      </Panel>

      {loading && <LoadingProgress statusText="Extracting k-mer sketches and computing MinHash Jaccard matrix..." />}
      {error && <ErrorPanel error={error} onRetry={handleRun} />}

      {result && (
        <Panel
          title="Average Nucleotide Identity (ANI) Matrix"
          subtitle={`Calculated in ${result.elapsedMs} ms across ${result.labels.length} sequences.`}
        >
          <Heatmap labels={result.labels} matrix={result.matrix} />
        </Panel>
      )}
    </div>
  );
};
