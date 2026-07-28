import React, { useState } from 'react';

interface CopyButtonProps {
  text: string;
  label?: string;
  className?: string;
}

export const CopyButton: React.FC<CopyButtonProps> = ({
  text,
  label = 'Copy',
  className = '',
}) => {
  const [copied, setCopied] = useState(false);

  const handleCopy = async () => {
    try {
      await navigator.clipboard.writeText(text);
      setCopied(true);
      setTimeout(() => setCopied(false), 2000);
    } catch {
      // fallback
    }
  };

  return (
    <button
      type="button"
      onClick={handleCopy}
      className={`px-2.5 py-1 rounded text-[11px] font-mono font-medium transition-all ${
        copied
          ? 'bg-algae-700/80 text-algae-300 border border-algae-600/60'
          : 'bg-ink-800/80 text-ink-300 hover:text-white hover:bg-ink-700/80 border border-ink-700/50'
      } ${className}`}
    >
      {copied ? '✓ Copied' : label}
    </button>
  );
};
