import { readFileSync } from "node:fs";
import { join } from "node:path";

import { projectConfig } from "./dev/lints/oxlint/config.ts";
import { contractEnums } from "./dev/lints/oxlint/rules/no-contract-enum-copy.ts";

const WEB_SCOPES = [
  "packages/app-docs/src/**",
  "packages/app-ui/src/**",
  "packages/app-web/src/**",
  "packages/design/src/**",
];

const APP_SCOPE = ["sharedComponents", "sharedComponentsAria", "sharedTheme"] as const;

export default projectConfig({
  root: import.meta.dirname,

  ignorePatterns: [
    "dist",
    ".build",
    "coverage",
    "packages/app-contracts/src/generated",
    "packages/app-ui/src/i18n/generated",
    "packages/app-docs/.astro",
    "packages/app-wasm/pkg",
  ],

  tailwind: { cwd: "packages/app-web", entryPoint: "src/index.css" },

  tailwindScopes: [
    {
      files: ["packages/app-docs/src/**"],
      cwd: "packages/app-docs",
      entryPoint: "src/styles/docs.css",
      knownClasses: ["not-prose"],
    },
  ],

  webScopes: WEB_SCOPES,

  restrictions: {
    zod: {
      path: {
        name: "zod",
        allowTypeImports: true,
        message:
          "Validate back-end data with the zod schemas generated into @neherlab/app-contracts. Write a zod schema only for data that never reaches Rust, in an allowed module.",
      },
    },
    sharedComponents: {
      path: {
        name: "@base-ui/react",
        message: "Use the components of @neherlab/design, so the docs and the apps share one implementation.",
      },
    },
    sharedComponentsAria: {
      path: {
        name: "react-aria-components",
        message: "Use the components of @neherlab/design, so the docs and the apps share one implementation.",
      },
    },
    sharedTheme: {
      path: {
        name: "next-themes",
        message: "Use the components of @neherlab/design, so the docs and the apps share one implementation.",
      },
    },
    jsonParse: {
      property: {
        object: "JSON",
        property: "parse",
        message:
          "Parsed JSON is untyped. Receive typed data from the WebAssembly module through its worker calls, or parse in an allowed boundary module.",
      },
    },
  },

  restrictedScopes: [
    { files: ["packages/app-docs/src/**"], dir: "app-docs", web: true, allow: [] },
    { files: ["packages/app-ui/src/**"], dir: "app-ui", web: true, allow: APP_SCOPE },
    { files: ["packages/app-web/src/**"], dir: "app-web", web: true, allow: APP_SCOPE },
    { files: ["packages/design/src/**"], dir: "design", web: true, allow: APP_SCOPE },
  ],

  restrictionAllowances: [
    {
      files: [
        "packages/app-docs/src/content.config.ts",
        "packages/app-docs/src/lib/pagefind.ts",
        "packages/app-docs/src/lib/versions.ts",
      ],
      dir: "app-docs",
      web: true,
      allow: ["zod"],
    },
    {
      files: ["packages/app-docs/src/translations/translation-status.ts"],
      dir: "app-docs",
      web: true,
      allow: ["zod", "jsonParse"],
    },
    {
      files: [
        "packages/app-web/src/preferences/schema.ts",
        "packages/app-web/src/runs/RootToTipPlot.tsx",
        "packages/app-web/src/settings/inputs.ts",
        "packages/app-web/src/workers/rpc.ts",
        "packages/app-web/src/workers/query/protocol.ts",
        "packages/app-web/src/workers/run/protocol.ts",
        "packages/app-web/src/workers/zip/protocol.ts",
      ],
      dir: "app-web",
      web: true,
      allow: [...APP_SCOPE, "zod"],
    },
    {
      files: ["packages/app-web/src/preferences/storage.ts"],
      dir: "app-web",
      web: true,
      allow: [...APP_SCOPE, "zod", "jsonParse"],
    },
  ],

  contracts: {
    package: "@neherlab/app-contracts",
    enums: contractEnums(readFileSync(join(import.meta.dirname, "packages/app-contracts/contracts.json"), "utf8")),
    files: ["packages/app-ui/src/**", "packages/app-web/src/**"],
  },

  overrides: [
    {
      files: [
        "packages/app-web/src/runs/ShiftPlot.tsx",
        "packages/app-web/src/preferences/storage.ts",
        "packages/app-web/src/workers/rpc.ts",
        "packages/app-web/src/workers/run/worker.ts",
      ],
      rules: {
        "custom/no-contract-parse": "off",
      },
    },
    {
      files: [
        "packages/app-docs/src/integrations/**",
        "packages/app-docs/src/markdown/**",
        "packages/app-docs/src/preview/**",
        "packages/app-docs/src/translations/**",
      ],
      rules: {
        "import/no-nodejs-modules": "off",
      },
    },
    {
      files: [
        "packages/app-docs/src/**/__tests__/*.test.tsx",
        "packages/app-docs/src/layouts/DocsLayout.astro",
        "packages/app-web/src/App.tsx",
        "packages/app-web/src/main.tsx",
        "packages/design/src/fonts.ts",
      ],
      rules: {
        "import/no-unassigned-import": "off",
      },
    },
    {
      files: [
        "packages/app-docs/src/**",
        "packages/app-ui/src/**",
        "packages/app-web/src/**",
        "packages/design/src/**",
      ],
      rules: {
        "react-perf/jsx-no-jsx-as-prop": "off",
        "react-perf/jsx-no-new-object-as-prop": "off",
      },
    },
  ],
});
