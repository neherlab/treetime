import { readdirSync, readFileSync, statSync } from "node:fs";
import { join, posix } from "node:path";
import { fileURLToPath } from "node:url";

import { convertPathToPattern } from "tinyglobby";
import type { Plugin } from "vite";
import { viteStaticCopy } from "vite-plugin-static-copy";

export const BASEMAP_DIR = fileURLToPath(new URL("../basemap", import.meta.url));

const BASEMAP_FOLDER = "basemap";

export function basemap(): Plugin[] {
  const files = readdirSync(BASEMAP_DIR, { recursive: true, encoding: "utf8" })
    .map((path) => path.replaceAll("\\", "/"))
    .filter((path) => statSync(join(BASEMAP_DIR, path)).isFile());

  return [
    ...viteStaticCopy({ targets: files.map(copyTarget) }).filter((plugin) => plugin.apply === "serve"),
    {
      name: "treetime-basemap",
      apply: "build",
      generateBundle() {
        for (const path of files) {
          this.emitFile({
            type: "asset",
            fileName: posix.join(BASEMAP_FOLDER, path),
            source: readFileSync(join(BASEMAP_DIR, path)),
          });
        }
      },
    },
  ];
}

function copyTarget(path: string) {
  return {
    src: convertPathToPattern(join(BASEMAP_DIR, path)),
    dest: posix.join(BASEMAP_FOLDER, posix.dirname(path)),
    rename: { stripBase: true } as const,
  };
}
