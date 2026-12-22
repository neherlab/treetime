# A partially usable cache override can stop unrelated tasks

`dev/cache-env` tests `KACHE_STORE` with `mkdir -p` on the root. An existing root can pass even if its `container` child is a regular file. The later call to `tool_dir` then returns an error that stops `dev/docker/run` before it starts the requested command. This differs from the documented fallback for a bad override.

With `DEV_KACHE=1` and a temporary root containing a file named `container`, `./dev/docker/run just --evaluate CARGO_TARGET_DIR` exited 1 with `Not a directory`. With a relative override the same command warned, selected the plain target and exited 0.

## Resolution and verification

Check the complete store path as part of the optional override. Exercise a valid folder, an invalid root and a blocked child. Only compiler caching should depend on the override.
