import { ReactElement, useCallback, useEffect, useState } from 'react';

import { Sidebar, ToolId } from './components/layout/Sidebar';
import { TopBar } from './components/layout/TopBar';
import { CompareGenomesTool } from './components/tools/CompareGenomesTool';
import { GenomeAnalysisTool } from './components/tools/GenomeAnalysisTool';
import { GenomeSearchTool } from './components/tools/GenomeSearchTool';
import { MotifsTool } from './components/tools/MotifsTool';
import { MultipleAlignmentTool } from './components/tools/MultipleAlignmentTool';
import { PairwiseAlignmentTool } from './components/tools/PairwiseAlignmentTool';
import { PhylogenyTool } from './components/tools/PhylogenyTool';
import { ProfileHMMTool } from './components/tools/ProfileHMMTool';

const TOOL_VIEWS: Record<ToolId, () => ReactElement> = {
  pairwise: () => <PairwiseAlignmentTool />,
  search: () => <GenomeSearchTool />,
  msa: () => <MultipleAlignmentTool />,
  sketch: () => <CompareGenomesTool />,
  phylogeny: () => <PhylogenyTool />,
  motifs: () => <MotifsTool />,
  hmm: () => <ProfileHMMTool />,
  genome: () => <GenomeAnalysisTool />,
};

const isToolId = (value: string): value is ToolId => value in TOOL_VIEWS;

/** Read the tool from the URL hash so a view can be linked to and reloaded into. */
function toolFromHash(): ToolId {
  const hash = window.location.hash.replace(/^#\/?/, '');
  return isToolId(hash) ? hash : 'pairwise';
}

export default function App() {
  const [activeTool, setActiveTool] = useState<ToolId>(toolFromHash);
  const [isSidebarOpen, setIsSidebarOpen] = useState(false);

  // Keep the hash and the state in step in both directions, so the browser's
  // back button moves between tools rather than leaving the app.
  useEffect(() => {
    const onHashChange = () => setActiveTool(toolFromHash());
    window.addEventListener('hashchange', onHashChange);
    return () => window.removeEventListener('hashchange', onHashChange);
  }, []);

  const selectTool = useCallback((id: ToolId) => {
    window.location.hash = `#/${id}`;
    setActiveTool(id);
    setIsSidebarOpen(false);
  }, []);

  return (
    <div className="h-screen bg-ink-950 text-ink-200 flex flex-col overflow-hidden">
      <TopBar onToggleSidebar={() => setIsSidebarOpen((open) => !open)} />

      <div className="flex-1 flex min-h-0">
        <Sidebar
          activeTool={activeTool}
          onSelectTool={selectTool}
          isOpen={isSidebarOpen}
          onCloseMobile={() => setIsSidebarOpen(false)}
        />

        <main className="flex-1 overflow-y-auto">
          <div className="max-w-6xl mx-auto w-full p-4 md:p-6 lg:p-8">
            {TOOL_VIEWS[activeTool]()}
          </div>
        </main>
      </div>
    </div>
  );
}
