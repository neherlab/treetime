import { createApiClient } from "@neherlab/app-contracts/client";
import { ThemeProvider } from "@neherlab/app-ui/theme";
import { StrictMode } from "react";
import { createRoot } from "react-dom/client";

import { ApiProvider } from "./api/ApiProvider";
import { App } from "./App";
import { browserWorkerHost } from "./backend/browser-host";
import { WorkerConnection } from "./backend/connection";
import { parseJobs } from "./backend/threads";
import { ErrorBoundary } from "./ErrorBoundary";
import { createPortFetch } from "./port-fetch";
import { PreferencesProvider } from "./preferences/PreferencesProvider";
import { browserPreferencesStorage } from "./preferences/storage";
import { QueryProvider } from "./QueryProvider";

import "./index.css";

const { jobs, warning } = parseJobs(globalThis.location.search);

if (warning !== undefined) {
  console.warn(`[TreeTime] ${warning}`);
}

const connection = new WorkerConnection(browserWorkerHost(jobs));

const client = createApiClient({
  baseUrl: globalThis.location.origin,
  fetch: createPortFetch(connection, { transferBodies: true }),
});

const preferences = browserPreferencesStorage(globalThis.localStorage, globalThis.sessionStorage);

const root = document.getElementById("root");

if (root) {
  createRoot(root).render(
    <StrictMode>
      <ThemeProvider>
        <ErrorBoundary>
          <QueryProvider>
            <ApiProvider client={client}>
              <PreferencesProvider storage={preferences}>
                <App />
              </PreferencesProvider>
            </ApiProvider>
          </QueryProvider>
        </ErrorBoundary>
      </ThemeProvider>
    </StrictMode>,
  );
}
