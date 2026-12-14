# Nightly Docker instructions depend on binaries instead of image publication

`dev/publish-nightly` lists a Docker pull command only with all four Linux binaries. `dev/docker/prod-images` can publish fewer platforms, and `.github/workflows/nightly.yml` runs the image and release jobs independently. A partial image can be missing from the notes, or the notes can name an image whose upload failed.

## Resolution and verification

Derive availability from successful image uploads. Verify a partial platform set, a failed push and a complete release without delaying binary publication.
