# The web app names a run with the UTC time

In the web app, the default name of a run shows the UTC time, while the run header and the sidebar date show the local time. On a device in UTC+1, a run started at 12:37 local time is named "Run 2026-12-11 11:37", and its header says "11 Dec 2026, 12:37". Seen on four runs of the production build (`just serve-web2`) in Brave on Linux.

The backend names the run in `fn default_title()` of `packages/app-backend/src/runs/store.rs`, with `created_at.with_timezone(&Local)` at its caller in the same file.

> [!IMPORTANT]
> **Investigation required.** The probable cause is that `chrono::Local` in the WebAssembly back end (Emscripten, in a web worker) resolves to UTC, because the module gets no time zone from the browser. Confirm it by reading the offset that `Local` reports in the module, and check whether the desktop app (N-API addon) names runs in local time.

## Fix direction

Let the backend name runs in the time zone of the person who starts them: the web app passes the browser's time zone (or the formatted local time) with the run request, or the frontend formats the default name from `created_at` as it formats the header.
