import { LocaleProvider } from "@neherlab/app-ui/i18n";
import "@neherlab/design/fonts";
import { Toaster } from "@neherlab/design/ui/toast";
import { RouterProvider } from "@tanstack/react-router";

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
