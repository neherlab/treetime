# Timetree can report a zero clock branch length after storing a positive length

When the child date precedes the parent date, [the warning](../../packages/treetime/src/timetree/inference/runner.rs#L382-L389) says that the clock branch length was committed as zero. Only the fresh length is necessarily zero. [The blend](../../packages/treetime/src/timetree/inference/runner.rs#L356-L363) retains part of the previous length.

For example, the [refinement update](../../packages/treetime/src/timetree/round.rs#L233-L244) uses [a damping weight of 0.5](../../packages/treetime/src/timetree/inference/runner.rs#L340-L342). With a previous length of 0.02 and a negative duration, the stored length is 0.01. With an undamped update or no previous length it is zero.

## Fix and validation

Describe the zero duration used for the fresh length. Check the message against the stored lengths in a damped and an undamped round, including a mix of old and new edges. This concerns the diagnostic only. The point-estimate rule is a separate question in [M-timetree-marginal-node-times-can-violate-topology.md](M-timetree-marginal-node-times-can-violate-topology.md).
