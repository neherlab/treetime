/// <reference types="vite/client" />
/// <reference types="@neherlab/app-ui/icons" />

interface ImportMetaEnv {
  readonly VITE_TREETIME_DOCS_URL?: string;
}

interface ImportMeta {
  readonly env: ImportMetaEnv;
}

declare module "*.css" {}
