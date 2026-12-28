# Install documentation and system requirements missing

## Summary

The root `README.md` of the `rust` branch only links to the developer guide, and no user-facing page says how to install TreeTime v1 or which systems it runs on. Users learn the CPU and operating system floors only when a binary refuses to start, and the home page of the docs links to the web app without saying that it needs no installation.

## Evidence

- `README.md` is one line, a link to `docs/en/development/index.md`. The guide pages of the docs site ([docs/en/guide/meta.json](../../docs/en/guide/meta.json)) and the generated command-line reference (`packages/app-docs/src/generated/en/reference/cli.md`) do not cover installation.
- The floors exist only in the developer guide: [docs/en/development/releases.md#L20-L23](../../docs/en/development/releases.md#L20-L23) lists the CPU baselines of the release binaries (x86-64-v2, Armv8.0 on Linux aarch64, Armv8.1 LSE on Windows aarch64, Apple M1).

## Impact

- A user on an unsupported system downloads a binary and gets an error message or a failed start instead of a statement before the download.
- Users who only want to try TreeTime can miss that the web app runs in the browser without installation.

## Potential solutions

- A root `README.md` and an installation page with, for each channel (web app, CLI download, Docker images, later package managers), the steps and the system requirements: CPU baselines and oldest operating systems (glibc 2.17, Windows 10, macOS 10.12 x86_64 and 11.0 arm64).
- Point first-time users to the web app and name its limits (4 GiB of WebAssembly memory, one browser tab).

## Proposed implementation plan

1. **Installation page.** Add the page `install` to `docs/en/guide/` and list it first in `docs/en/guide/meta.json`. One section per channel: web app (first, no installation, its limits: 4 GiB of WebAssembly memory, one browser tab), CLI download (asset per platform, checksum check, `PATH`), Docker images. Take the CPU baselines from `docs/en/development/releases.md` (lines 20-23) and the oldest operating systems from the same page (lines 10-14: glibc 2.17, Windows 10, Windows 7 for the CLI only, macOS 10.12 x86_64 and 11.0 arm64), which `dev/cross/check` enforces; link to the developer guide as the source instead of copying the reasoning
2. **Root README.** Extend `README.md` with one paragraph about TreeTime v1, links to the web app, the installation page, and the docs site, and the license
3. **German page.** Run the translation workflow for the German installation page (`just docs-i18n-status` shows the missing page)
4. **Validate.** `just build-docs` (search index, page manifest, content security policy check) and `deslop` on the new pages. Oracle for each stated floor: the cited source file or upstream page
