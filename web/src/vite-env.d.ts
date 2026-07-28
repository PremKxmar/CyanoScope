/// <reference types="vite/client" />

interface ImportMetaEnv {
  /** Base URL of the CyanoScope API. Empty in dev; Vite proxies /api instead. */
  readonly VITE_API_URL?: string;
}

interface ImportMeta {
  readonly env: ImportMetaEnv;
}
