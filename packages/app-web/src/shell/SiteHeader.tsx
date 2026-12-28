import { version as getVersion } from "@neherlab/app-contracts/client";
import { HeaderBar } from "@neherlab/app-ui/chrome/HeaderBar";
import { ProductIdentity } from "@neherlab/app-ui/chrome/ProductIdentity";
import { SearchTrigger } from "@neherlab/app-ui/chrome/SearchTrigger";
import { ThemeCycleButton } from "@neherlab/app-ui/chrome/ThemeCycleButton";
import { PALETTE_HOTKEY } from "@neherlab/app-ui/hotkeys";
import { m, useLocale } from "@neherlab/app-ui/i18n";
import { Button } from "@neherlab/design/ui/button";
import { Separator } from "@neherlab/design/ui/separator";
import { SidebarTrigger } from "@neherlab/design/ui/sidebar";
import { Tooltip, TooltipContent, TooltipTrigger } from "@neherlab/design/ui/tooltip";
import { useCallback } from "react";
import BookOpen from "~icons/lucide/book-open";

import { useApi } from "../api/hooks";
import { usePreferencesStore } from "../store/preferences";
import { useShellStore } from "../store/shell";

const DOCS_URL = import.meta.env.VITE_TREETIME_DOCS_URL ?? "https://docs.treetime.neherlab.org";

export function SiteHeader() {
  const locale = useLocale();
  const { data: version } = useApi((context) => getVersion(context), { staleTime: Infinity });
  const setPaletteOpen = useShellStore((state) => state.setPaletteOpen);
  const storeTheme = usePreferencesStore((state) => state.setTheme);
  const openPalette = useCallback(() => setPaletteOpen(true), [setPaletteOpen]);

  return (
    <HeaderBar>
      <SidebarTrigger />
      <Separator orientation="vertical" className="data-vertical:h-4 data-vertical:self-auto" />
      <ProductIdentity logoSrc={`${import.meta.env.BASE_URL}logo-small.svg`} version={version?.version} />
      <SearchTrigger label={m.chrome_search_app({}, { locale })} hotkey={PALETTE_HOTKEY} onClick={openPalette} />
      <DocumentationButton />
      <ThemeCycleButton onChosen={storeTheme} />
    </HeaderBar>
  );
}

function DocumentationButton() {
  const locale = useLocale();
  const label = m.chrome_documentation({}, { locale });

  return (
    <Tooltip>
      <TooltipTrigger
        render={
          <Button
            variant="ghost"
            size="icon"
            nativeButton={false}
            render={<a href={DOCS_URL} target="_blank" rel="noreferrer" aria-label={label} />}
          >
            <BookOpen aria-hidden />
          </Button>
        }
      />
      <TooltipContent>{label}</TooltipContent>
    </Tooltip>
  );
}
