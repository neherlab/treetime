# Windows CLI unsigned

## Summary

The Windows CLI carries no Authenticode signature, so SmartScreen warns users about an unknown publisher.

## Evidence

- `.github/workflows/cli-build.yml` and `.github/workflows/nightly.yml` publish the CLI `.exe` files without a signing step.

> [!IMPORTANT]
> **Decision required.** Code signing needs a certificate: an OV or EV certificate, or Azure Trusted Signing (monthly fee). Options: sign the CLI; or keep it unsigned and document the SmartScreen steps.

## Proposed implementation plan

Each option belongs to the open decision above.

- **Option A, sign.** With Azure Trusted Signing: store the Azure credentials as CI secrets and sign the CLI `.exe` assets with `signtool` and the Trusted Signing dlib. With an OV or EV certificate: `signtool` with the certificate from a CI secret or a cloud HSM. Validate with `Get-AuthenticodeSignature` in CI (status `Valid`)
- **Option B, stay unsigned.** Document the SmartScreen steps (More info, Run anyway) on the installation page
