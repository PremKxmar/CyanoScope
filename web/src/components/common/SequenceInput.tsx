import React, { useRef } from 'react';
import { parseFasta } from '../../lib/api';

interface SequenceInputProps {
  label: string;
  value: string;
  onChange: (val: string) => void;
  placeholder?: string;
  onLoadExample?: () => void;
  exampleLabel?: string;
  rows?: number;
  className?: string;
}

export const SequenceInput: React.FC<SequenceInputProps> = ({
  label,
  value,
  onChange,
  placeholder = 'Paste FASTA format or raw nucleotide/amino acid sequence...',
  onLoadExample,
  exampleLabel = 'Load Example',
  rows = 5,
  className = '',
}) => {
  const fileInputRef = useRef<HTMLInputElement>(null);

  const parsed = parseFasta(value);
  const totalBases = parsed.length > 0
    ? parsed.reduce((acc, r) => acc + r.sequence.length, 0)
    : value.replace(/[^A-Z]/gi, '').length;

  const handleFileUpload = (e: React.ChangeEvent<HTMLInputElement>) => {
    const file = e.target.files?.[0];
    if (!file) return;
    const reader = new FileReader();
    reader.onload = (event) => {
      const content = event.target?.result as string;
      if (content) onChange(content);
    };
    reader.readAsText(file);
  };

  return (
    <div className={`flex flex-col gap-1.5 ${className}`}>
      <div className="flex items-center justify-between text-xs">
        <label className="font-medium text-ink-300 font-mono tracking-tight flex items-center gap-1.5">
          {label}
          <span className="text-[10px] px-1.5 py-0.2 font-mono rounded bg-ink-800 text-ink-400">
            {totalBases > 0 ? `${totalBases.toLocaleString()} bp` : 'Empty'}
          </span>
        </label>
        <div className="flex items-center gap-2">
          {onLoadExample && (
            <button
              type="button"
              onClick={onLoadExample}
              className="text-[11px] font-mono text-algae-400 hover:text-algae-300 hover:underline transition-colors"
            >
              {exampleLabel}
            </button>
          )}
          <button
            type="button"
            onClick={() => fileInputRef.current?.click()}
            className="text-[11px] font-mono text-ink-400 hover:text-ink-200 transition-colors"
          >
            Upload
          </button>
          <input
            ref={fileInputRef}
            type="file"
            accept=".fa,.fasta,.txt"
            onChange={handleFileUpload}
            className="hidden"
          />
        </div>
      </div>
      <textarea
        value={value}
        onChange={(e) => onChange(e.target.value)}
        rows={rows}
        placeholder={placeholder}
        className="w-full font-mono text-xs p-3 bg-ink-950 text-ink-200 border border-ink-800 rounded-md focus:outline-none focus:border-algae-500/80 focus:ring-1 focus:ring-algae-500/50 resize-y placeholder:text-ink-600 leading-relaxed tracking-wider uppercase"
      />
    </div>
  );
};
