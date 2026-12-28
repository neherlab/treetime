import { Toaster } from "@neherlab/design/ui/toast";
import "@neherlab/design/fonts";
import { RouterProvider } from "@tanstack/react-router";

import { LocaleProvider } from "./i18n/locale";
import { router } from "./router";

export function App() {
  return (
    <LocaleProvider locale="en">
      <Toaster>
        <RouterProvider router={router} />
      </Toaster>
    </LocaleProvider>
  );
}
