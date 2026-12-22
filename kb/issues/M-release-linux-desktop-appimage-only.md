# Linux desktop app ships as AppImage only

## Summary

The only Linux package of the desktop app is an AppImage. On Ubuntu 24.04 and later, AppArmor restricts the unprivileged user namespaces that the Chromium sandbox needs, and an AppImage cannot install an AppArmor profile, so the app runs there without the Chromium sandbox.

## Evidence

- [packages/app-desktop/electron-builder.config.ts#L23-L27](../../packages/app-desktop/electron-builder.config.ts#L23-L27): AppImage toolset 1.0.3, `target: "AppImage"`.
- The toolset 1.0.3 of electron-builder uses a static AppImage runtime without FUSE 2, and its start script passes `--no-sandbox` only when unprivileged user namespaces are unavailable ([electron-builder 26.16.1, appimage.md](https://github.com/electron-userland/electron-builder/blob/electron-builder@26.16.1/website/docs/appimage.md)); [docs/en/development/desktop-app.md](../../docs/en/development/desktop-app.md) describes the same behavior
- No workflow builds the desktop app; `just package-desktop` packages it locally

> [!IMPORTANT]
> **Investigation required.** No recorded run shows this behavior on a fresh system. Start the AppImage of `just package-desktop` on a fresh Ubuntu 24.04 desktop and on a fresh Fedora desktop, both without `libfuse2`, and record whether it starts and whether the Chromium sandbox is on.

> [!IMPORTANT]
> **Decision required.** The Linux package formats: Flatpak on Flathub (sandbox, updates, discovery), `.deb` and `.rpm` from electron-builder, or both, next to or instead of the AppImage.
