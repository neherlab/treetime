# `dev/docker/run` sets no memory limit on the project container

`dev/docker/run` limits the CPUs of each project container (`TREETIME_DOCKER_CPUS`, default 8, [dev/docker/run#L29-L32](../../dev/docker/run#L29-L32)), but it passes no memory limit to `docker run` ([dev/docker/run#L165-L196](../../dev/docker/run#L165-L196)). A container can therefore use all the memory of the host. A worker that plans a memory share on a shared build host has no way to make the project container keep it: a build, a test suite, or a link step such as the one in [M-dev-wasm-bindgen-of-debug-threaded-module-needs-over-14-gb.md](M-dev-wasm-bindgen-of-debug-threaded-module-needs-over-14-gb.md) takes the memory of the other jobs on the host, and the kernel then stops a process of any job. `dev/smoke` has its own `--memory-budget` for its cases, which bounds only the treetime processes of the cases, not the builds.

Workers on Mon 28 Dec 2026 enforced their shares by running `docker update --memory` on their own containers after the start, which leaves the first seconds of each container without the limit.

## Fix direction

Add a memory variable beside `TREETIME_DOCKER_CPUS`, for example `TREETIME_DOCKER_MEMORY`, that `dev/docker/run` passes as `--memory` and `--memory-swap`, and that scripts which start containers in parallel divide between them as they divide the CPU budget.

> [!IMPORTANT]
> **Decision required.** The default when the variable is unset: no limit, as now, or a fraction of the memory of the host. A default limit protects a shared host, and it can fail builds on a host with little memory.

## Validation

A container started with the variable shows the limit in `docker inspect -f '{{.HostConfig.Memory}}'`, and a process in it that allocates more than the limit stops with an out-of-memory error inside the container.
