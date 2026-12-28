import { create } from "zustand";

import type { Preferences } from "../preferences/schema";

interface PreferencesState {
  preferences: Preferences;
}

interface PreferencesActions {
  load: (preferences: Preferences) => void;
  setSidebarWidth: (width: number) => void;
  setBuildMemoryWarning: (show: boolean) => void;
}

export const usePreferencesStore = create<PreferencesState & PreferencesActions>()((set) => ({
  preferences: {},
  load: (preferences) => {
    set({ preferences });
  },
  setSidebarWidth: (width) => {
    set(({ preferences }) => ({ preferences: { ...preferences, sidebar_width: width } }));
  },
  setBuildMemoryWarning: (show) => {
    set(({ preferences }) => ({ preferences: { ...preferences, show_web_build_memory_warning: show } }));
  },
}));
