import React from 'react';

export type ToolId =
  | 'pairwise'
  | 'search'
  | 'sketch'
  | 'phylogeny'
  | 'msa'
  | 'motifs'
  | 'genome'
  | 'hmm';

interface ToolItem {
  id: ToolId;
  name: string;
  group: string;
  description: string;
}

const TOOLS: ToolItem[] = [
  { id: 'pairwise', name: 'Pairwise Alignment', group: 'Align', description: 'Exact Gotoh DP, four modes' },
  { id: 'search', name: 'Genome Search', group: 'Align', description: 'Locate a gene inside a genome' },
  { id: 'msa', name: 'Multiple Alignment', group: 'Align', description: 'Progressive profile alignment' },
  { id: 'sketch', name: 'Compare Genomes', group: 'Compare', description: 'MinHash sketching and ANI' },
  { id: 'phylogeny', name: 'Phylogeny', group: 'Compare', description: 'Neighbour joining with bootstrap' },
  { id: 'motifs', name: 'Motifs', group: 'Analyse', description: 'PSSMs, sequence logos, scanning' },
  { id: 'hmm', name: 'Profile HMM', group: 'Analyse', description: 'Viterbi and forward scoring' },
  { id: 'genome', name: 'Genome Analysis', group: 'Analyse', description: 'Composition, GC skew, ORFs' },
];

/** Section order in the sidebar. */
const GROUPS = ['Align', 'Compare', 'Analyse'] as const;

interface SidebarProps {
  activeTool: ToolId;
  onSelectTool: (id: ToolId) => void;
  isOpen: boolean;
  onCloseMobile?: () => void;
}

export const Sidebar: React.FC<SidebarProps> = ({
  activeTool,
  onSelectTool,
  isOpen,
  onCloseMobile,
}) => {
  return (
    <>
      {/* Mobile Backdrop */}
      {isOpen && (
        <div
          onClick={onCloseMobile}
          className="lg:hidden fixed inset-0 bg-ink-950/70 z-40 transition-opacity"
        ></div>
      )}

      <aside
        className={`fixed lg:static top-14 bottom-0 left-0 w-64 bg-ink-950 border-r border-ink-800 z-50 flex flex-col transition-transform duration-200 ease-in-out ${
          isOpen ? 'translate-x-0' : '-translate-x-full lg:translate-x-0'
        }`}
      >
        <nav className="flex-1 overflow-y-auto py-3" aria-label="Tools">
          {GROUPS.map((group) => (
            <div key={group} className="mb-1">
              <div className="px-4 pt-3 pb-1.5 text-[10px] font-mono uppercase tracking-[0.12em] text-ink-500">
                {group}
              </div>
              {TOOLS.filter((t) => t.group === group).map((tool) => {
                const isActive = activeTool === tool.id;
                return (
                  <button
                    key={tool.id}
                    type="button"
                    aria-current={isActive ? 'page' : undefined}
                    onClick={() => {
                      onSelectTool(tool.id);
                      if (onCloseMobile) onCloseMobile();
                    }}
                    className={`w-full text-left px-4 py-2 border-l-2 transition-colors ${
                      isActive
                        ? 'border-algae-400 bg-ink-900 text-ink-100'
                        : 'border-transparent text-ink-300 hover:bg-ink-900/60 hover:text-ink-100'
                    }`}
                  >
                    <div className="text-[13px] font-medium leading-tight">{tool.name}</div>
                    <div className="text-[11px] text-ink-500 leading-snug mt-0.5">
                      {tool.description}
                    </div>
                  </button>
                );
              })}
            </div>
          ))}
        </nav>

        <div className="px-4 py-3 border-t border-ink-800 text-[11px] text-ink-500 leading-relaxed">
          Five complete cyanobacterial genomes, 2.4–6.4 Mb.
          <br />
          <span className="text-ink-600">
            Synechocystis 6803 · Nostoc 7120 · Prochlorococcus MIT9313 · Synechococcus 6301 ·
            Cyanobacterium IPPAS
          </span>
        </div>
      </aside>
    </>
  );
};
