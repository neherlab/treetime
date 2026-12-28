import { useDraftStore } from "../store/draft";

export function claimInputs(keys: readonly string[]): InputClaim {
  const selection = Symbol("input claim");
  useDraftStore.getState().claimSelections(keys, selection);

  return () => {
    const { selections } = useDraftStore.getState();

    return keys.every((key) => selections[key] === selection);
  };
}

export type InputClaim = () => boolean;
