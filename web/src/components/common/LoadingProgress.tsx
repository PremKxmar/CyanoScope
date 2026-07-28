import React from 'react';

interface LoadingProgressProps {
  statusText: string;
  progressPercent?: number;
  className?: string;
}

export const LoadingProgress: React.FC<LoadingProgressProps> = ({
  statusText,
  progressPercent = 65,
  className = '',
}) => {
  return (
    <div
      className={`p-4 rounded-md border border-algae-700/50 bg-[#0B101E] text-ink-200 text-xs flex flex-col gap-2.5 ${className}`}
    >
      <div className="flex items-center justify-between font-mono text-algae-300">
        <span className="flex items-center gap-2 font-medium">
          <span className="inline-block w-2 h-2 rounded-full bg-algae-400 animate-ping"></span>
          {statusText}
        </span>
        <span className="text-[11px] font-mono text-algae-400/80">Processing...</span>
      </div>

      <div className="w-full bg-ink-900 h-1.5 rounded-full overflow-hidden border border-ink-800">
        <div
          className="bg-gradient-to-r from-algae-500 to-algae-400 h-full transition-all duration-300 ease-out"
          style={{ width: `${progressPercent}%` }}
        ></div>
      </div>
    </div>
  );
};
