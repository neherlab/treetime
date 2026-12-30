# Measure and merge equivalent outputs of sparse products

[combine_messages](../../packages/treetime/src/partition/marginal/sparse/message.rs) charges each group's normalization before emitting its retained rows. The [simplification proposal](../proposals/sparse-profile-simplification.md#simplification-at-construction) extends sharing between different input combinations that give the same output.

> [!IMPORTANT]
> **Investigation required.** Measure additional bit-identical profiles, removable endpoints and downstream uses after the existing folds. Compare the cost of identifying them during construction and in a separate pass. Include small ordinary products and wide SPR products.

Keep all current alignment boundaries until [indexed consumers](N-sparse-profile-intersections.md) are verified. Share the row storage independently of the counts. Check all row keys, including zero-count rows. Charge each original normalizer once, merge adjacent eligible spans and compare explicit exceptions with the final underlying profile. Test unequal original normalizers giving identical normalized outputs, alignment holes and unavailable reference labels. Preserve the existing division guards.
