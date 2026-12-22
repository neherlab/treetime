# Prune can collapse an internal edge that carries only indels

The [help for `--collapse-empty`](../../packages/app-commands/src/commands/prune/args.rs#L241-L247) says the edge must have no mutation or other state transition. [Edge selection](../../packages/treetime/src/prune/prune.rs#L53-L66) checks whether [the Fitch substitution count](../../packages/treetime/src/prune/prune.rs#L81-L96) is zero across partitions. An insertion or deletion does not contribute to that count. An internal edge can therefore disappear even when it separates two distinct sequences.

> [!IMPORTANT]
> **Decision required.** Should an indel keep an edge, as the help implies, or should the option collapse all edges without substitutions? In the first case, include indels in the shared emptiness check. In the second case, specify the narrower meaning in the help and [kb/decisions/command-prune-standalone.md](../decisions/command-prune-standalone.md).

## Validation

Check a tree with an internal edge carrying a deletion only, an insertion only, a substitution only, or no change. Use `--collapse-empty` alone and compare the surviving nodes. Repeat with two partitions where only the second carries a change. The source establishes the selection rule; the output cases still need a run.
