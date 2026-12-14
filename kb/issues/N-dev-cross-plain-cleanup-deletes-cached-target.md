# A plain cross build can delete the cached target

`dev/cross/build` puts the cached target in `.build/cross/<target>/kache` and the plain target in its parent. Each checks its own `.image`. After a cached-only build the parent exists without a marker. The first plain build deletes the whole parent, including the cached output. The compiler store is separate.

## Resolution and verification

Give each mode a sibling directory. Build cached, plain, then cached again for one target. Verify that changing one image marker invalidates only the corresponding output.
