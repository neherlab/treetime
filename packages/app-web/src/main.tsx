import { ThemeProvider } from "@neherlab/app-ui/theme";
import { StrictMode } from "react";
import { createRoot } from "react-dom/client";

import { App } from "./App";
import { ErrorBoundary } from "./ErrorBoundary";
import { PreferencesProvider, restorePreferences } from "./preferences/PreferencesProvider";
import { PreferencesStorage } from "./preferences/storage";
import { QueryProvider } from "./QueryProvider";
import { browserWorkers } from "./workers/browser";
import { WorkersProvider } from "./workers/context";
import { parseJobs } from "./workers/threads";

import "./index.css";

const { jobs, warning } = parseJobs(globalThis.location.search);

if (warning !== undefined) {
  console.warn(`[TreeTime] ${warning}`);
}

const workers = browserWorkers(jobs);

const preferences = new PreferencesStorage(globalThis.localStorage, globalThis.sessionStorage);

const dropped = restorePreferences(preferences);

const root = document.getElementById("root");

if (root) {
  createRoot(root).render(
    <StrictMode>
      <ThemeProvider>
        <ErrorBoundary>
          <QueryProvider>
            <WorkersProvider workers={workers}>
              <PreferencesProvider storage={preferences} dropped={dropped}>
                <App />
              </PreferencesProvider>
            </WorkersProvider>
          </QueryProvider>
        </ErrorBoundary>
      </ThemeProvider>
    </StrictMode>,
  );
}
