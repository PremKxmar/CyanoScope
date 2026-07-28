import React, { useEffect, useState } from 'react';
import { api } from '../../lib/api';

interface TopBarProps {
  onToggleSidebar?: () => void;
}

export const TopBar: React.FC<TopBarProps> = ({ onToggleSidebar }) => {
  const [apiStatus, setApiStatus] = useState<'loading' | 'online' | 'offline'>('loading');
  const [errorMsg, setErrorMsg] = useState<string>('');

  const checkHealth = async () => {
    setApiStatus('loading');
    try {
      await api.health();
      setApiStatus('online');
      setErrorMsg('');
    } catch (err: unknown) {
      setApiStatus('offline');
      setErrorMsg(err instanceof Error ? err.message : String(err));
    }
  };

  useEffect(() => {
    checkHealth();
    const interval = setInterval(checkHealth, 30000);
    return () => clearInterval(interval);
  }, []);

  return (
    <header className="h-13 bg-ink-950 border-b border-ink-800 px-4 md:px-6 flex items-center justify-between sticky top-0 z-40 text-ink-200">
      <div className="flex items-center gap-3">
        {/* Mobile Toggle Button */}
        <button
          type="button"
          onClick={onToggleSidebar}
          className="lg:hidden p-1.5 rounded hover:bg-ink-800 text-ink-400 hover:text-ink-200 transition-colors"
          title="Toggle Navigation Menu"
        >
          <svg className="w-5 h-5" fill="none" stroke="currentColor" viewBox="0 0 24 24">
            <path strokeLinecap="round" strokeLinejoin="round" strokeWidth={2} d="M4 6h16M4 12h16M4 18h16" />
          </svg>
        </button>

        {/* Brand Name */}
        <div className="flex items-center gap-2.5">
          <span className="text-[15px] font-semibold tracking-tight text-ink-100">CyanoScope</span>
        </div>
      </div>

      {/* Subtitle / Status */}
      <div className="flex items-center gap-4">
        <span className="hidden md:inline-block text-xs text-ink-500">
          Comparative genomics for cyanobacteria
        </span>

        {/* Live API Health Status Indicator */}
        <div
          title={
            apiStatus === 'online'
              ? 'API Service Healthy (/api/health OK)'
              : apiStatus === 'loading'
              ? 'Checking API Connection...'
              : `API Error: ${errorMsg}`
          }
          className="flex items-center gap-2 px-2.5 py-1 rounded text-xs font-mono cursor-help"
        >
          <span
            className={`w-2 h-2 rounded-full transition-all ${
              apiStatus === 'online'
                ? 'bg-algae-400'
                : apiStatus === 'loading'
                ? 'bg-warn animate-pulse'
                : 'bg-bad'
            }`}
          ></span>
          <span className="text-[11px] text-ink-400">
            {apiStatus === 'online' ? 'API online' : apiStatus === 'loading' ? 'connecting' : 'API offline'}
          </span>
        </div>
      </div>
    </header>
  );
};
