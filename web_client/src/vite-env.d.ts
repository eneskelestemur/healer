/// <reference types="vite/client" />

interface ImportMetaEnv {
  readonly VITE_MAX_DISPLAY_ROWS?: string;
}

interface ImportMeta {
  readonly env: ImportMetaEnv;
}
