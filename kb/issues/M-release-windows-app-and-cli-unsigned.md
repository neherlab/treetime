# Windows app and CLI unsigned

## Summary

The Windows desktop app and the Windows CLI carry no Authenticode signature, so SmartScreen warns users about an unknown publisher. The missing installer of the desktop app is a separate problem: [N-desktop-windows-package-is-zip-without-installer.md](N-desktop-windows-package-is-zip-without-installer.md).

## Evidence

- No signing configuration in the desktop packaging (`dev/desktop/package`, [packages/app-desktop/electron-builder.config.ts#L31-L33](../../packages/app-desktop/electron-builder.config.ts#L31-L33)), and no workflow builds or publishes the desktop app.
- `.github/workflows/cli-build.yml` and `.github/workflows/nightly.yml` publish the CLI `.exe` files without a signing step.

> [!IMPORTANT]
> **Decision required.** Code signing needs a certificate: an OV or EV certificate, or Azure Trusted Signing (monthly fee). Options: sign the desktop app and the CLI; or keep them unsigned and document the SmartScreen steps.

## Proposed implementation plan

Each option belongs to the open decision above. Signing the desktop app also needs a workflow that builds it, which does not exist.

- **Option A, sign.** With Azure Trusted Signing: set `win.azureSignOptions` in the config and the Azure credentials as CI secrets; sign the CLI `.exe` assets with the same account (`signtool` with the Trusted Signing dlib). With an OV or EV certificate: `win.signtoolOptions` with the certificate from a CI secret or a cloud HSM. Validate with `Get-AuthenticodeSignature` in CI (status `Valid`)
- **Option B, stay unsigned.** Document the SmartScreen steps (More info, Run anyway) on the installation page
