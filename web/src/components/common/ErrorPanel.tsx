import React from 'react';
import { ApiError } from '../../lib/types';

interface ErrorPanelProps {
  error: Error | ApiError | string | null;
  onRetry?: () => void;
  className?: string;
}

export const ErrorPanel: React.FC<ErrorPanelProps> = ({ error, onRetry, className = '' }) => {
  if (!error) return null;

  const isApiError = error instanceof ApiError;
  const isTooLarge = isApiError ? error.isTooLarge : false;
  const message = typeof error === 'string' ? error : error.message;

  return (
    <div
      className={`p-4 rounded-md border border-red-900/60 bg-red-950/20 text-red-200 text-xs flex flex-col gap-2 ${className}`}
    >
      <div className="flex items-start justify-between gap-2">
        <div className="flex items-center gap-2 font-mono font-semibold text-bad">
          <span className="w-2 h-2 rounded-full bg-bad animate-pulse"></span>
          {isTooLarge ? 'Payload Size Limit Exceeded (413)' : 'Analysis Request Error'}
        </div>
        {onRetry && (
          <button
            type="button"
            onClick={onRetry}
            className="px-2 py-1 rounded bg-red-900/40 hover:bg-red-800/60 text-red-200 text-[11px] font-mono transition-colors border border-red-700/50"
          >
            Retry Analysis
          </button>
        )}
      </div>

      <p className="font-mono leading-relaxed text-ink-300">{message}</p>

      {isTooLarge && (
        <div className="p-2.5 rounded bg-red-950/50 border border-red-800/60 text-ink-300 text-xs font-sans mt-1">
          <strong className="font-mono text-red-300">Suggested Solution:</strong> The input sequence exceeds the maximum payload limit for this web workbench tier. Please reduce the length of the query sequence, select a smaller window, or run using the local CyanoScope CLI client.
        </div>
      )}
    </div>
  );
};
