import { ApiError } from "@neherlab/app-contracts/client";

const MAX_RETRIES = 1;

const TRANSIENT_CLIENT_STATUSES: ReadonlySet<number> = new Set([408, 429]);

export function shouldRetry(failureCount: number, error: Error): boolean {
  return failureCount < MAX_RETRIES && !isRejectedRequest(error);
}

function isRejectedRequest(error: Error): boolean {
  return (
    error instanceof ApiError &&
    error.status >= 400 &&
    error.status < 500 &&
    !TRANSIENT_CLIENT_STATUSES.has(error.status)
  );
}
