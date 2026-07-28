import React from 'react';

export interface StatItem {
  label: string;
  value: string | number;
  unit?: string;
  highlight?: boolean;
  color?: string;
  tooltip?: string;
}

interface StatRowProps {
  stats: StatItem[];
  className?: string;
}

export const StatRow: React.FC<StatRowProps> = ({ stats, className = '' }) => {
  return (
    <div
      className={`grid grid-cols-2 sm:grid-cols-3 md:grid-cols-4 lg:grid-cols-7 gap-2 md:gap-3 ${className}`}
    >
      {stats.map((stat, idx) => (
        <div
          key={idx}
          title={stat.tooltip}
          className={`p-2.5 rounded-md border text-right transition-colors ${
            stat.highlight
              ? 'bg-algae-700/20 border-algae-600/50'
              : 'bg-[#0E1322] border-ink-800/80'
          }`}
        >
          <div className="text-[10px] uppercase font-mono tracking-wider text-ink-400 truncate">
            {stat.label}
          </div>
          <div
            className={`text-sm md:text-base font-mono font-bold tracking-tight tabular-nums mt-0.5 truncate ${
              stat.color ? stat.color : stat.highlight ? 'text-algae-300' : 'text-ink-100'
            }`}
          >
            {stat.value}
            {stat.unit && <span className="text-xs font-normal text-ink-400 ml-1">{stat.unit}</span>}
          </div>
        </div>
      ))}
    </div>
  );
};
