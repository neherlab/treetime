# The v1 setup command clones TreeTime 0.x

`docs/en/development/setup.md` uses `git clone https://github.com/neherlab/treetime` before `./dev/docker/run just setup`. The remote HEAD points to `master` at `ae8f2977b`. That tree contains neither `dev/docker/run` nor `justfile`.

## Resolution and verification

Select `--branch rust` in the v1 clone command. Follow the guide in an empty directory and verify that the first recipe lists the expected v1 tools.
