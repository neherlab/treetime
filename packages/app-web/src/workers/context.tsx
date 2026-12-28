import { createContext, useContext } from "react";

import type { Workers } from "./browser";

const WorkersContext = createContext<Workers | undefined>(undefined);

export function WorkersProvider({ workers, children }: { workers: Workers; children: React.ReactNode }) {
  return <WorkersContext.Provider value={workers}>{children}</WorkersContext.Provider>;
}

export function useWorkers(): Workers {
  const workers = useContext(WorkersContext);

  if (workers === undefined) {
    throw new Error("useWorkers must be used within a WorkersProvider");
  }

  return workers;
}
