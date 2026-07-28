import React from 'react';

interface PanelProps {
  title?: React.ReactNode;
  subtitle?: string;
  badge?: string;
  actions?: React.ReactNode;
  children: React.ReactNode;
  className?: string;
}

export const Panel: React.FC<PanelProps> = ({
  title,
  subtitle,
  badge,
  actions,
  children,
  className = '',
}) => {
  return (
    <div
      className={`bg-[#121828] border border-ink-800/80 rounded-lg p-4 md:p-5 text-ink-200 shadow-sm transition-all duration-150 ${className}`}
    >
      {(title || subtitle || actions) && (
        <div className="flex flex-col sm:flex-row sm:items-center justify-between gap-2 pb-3 mb-4 border-b border-ink-800/80">
          <div>
            {title && (
              <div className="flex items-center gap-2">
                <h3 className="text-sm font-semibold tracking-wide text-ink-100 flex items-center gap-2">
                  {title}
                </h3>
                {badge && (
                  <span className="text-[10px] uppercase font-mono font-medium tracking-wider px-2 py-0.5 rounded bg-algae-700/60 text-algae-400 border border-algae-600/50">
                    {badge}
                  </span>
                )}
              </div>
            )}
            {subtitle && (
              <p className="text-xs text-ink-400 mt-0.5 leading-relaxed">{subtitle}</p>
            )}
          </div>
          {actions && <div className="flex items-center gap-2 shrink-0">{actions}</div>}
        </div>
      )}
      {children}
    </div>
  );
};
