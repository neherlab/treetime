# Share indexed Fitch composition across sparse inference

[PartitionFitch::into_marginal_sparse](../../packages/treetime/src/partition/fitch/partition.rs) receives the completed representation from both the native sample route and ordinary Fitch. Backward, forward and SPR currently create independent PathStates readers. Follow the [snapshot proposal](../proposals/sparse-composition-index.md#where-the-index-enters) to build once from full-coordinate sparse observations. Keep transient compressed partitions and the native Mat free of this cost.

> [!IMPORTANT]
> **Decision required.** Partition fields are public. An owned index behind controlled edits can be reused across fits. A separately scoped immutable view avoids changing public construction but may require repeated builds. Audit the writers, public constructors and actual setup cost before choosing ownership.

Use the [prototype](N-sparse-composition-checkpoints.md) for States, Reference and Ancestral. Check root fallback eligibility and descendant-source precedence against the current reader. Invalidate before edits and rebuild before publication. Test both construction paths, partition inheritance, dense placement and all candidate scores. Account for the [existing composition fixtures](N-sparse-composition-cache-has-no-consistency-check.md) before asserting equality with whole-node composition.
