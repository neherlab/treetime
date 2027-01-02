# Simplify propagated profiles without losing scale

[propagate_raw](../../packages/treetime/src/partition/marginal/sparse/message.rs) leaves the scale in each output row. A merger based on normalized shape alone can change the likelihood. See the [propagation accounting rule](../proposals/sparse-profile-simplification.md#raw-propagation-needs-a-different-rule).

> [!IMPORTANT]
> **Investigation required.** Count identical raw rows, distinct magnitudes with matching normalized shapes and near matches separately. Measure how often the same boundaries disappear over consecutive branches without new evidence.

Use the existing bit-identical raw merger as the control. For proportional replacements test the count-weighted difference of log scales against the original raw product. Use the source keys and actual active domain, including explicit exclusions. Keep restricted views on raw equality until the scale owner is clear. Verify nonuniform stationary frequencies, missing and inherited rows, impossible states, explicit exceptions, propagated divisors and direct leave-one-out products.

> [!IMPORTANT]
> **Decision required.** Transferring only the scale difference for replaced rows preserves other raw rows. Normalizing all propagated rows simplifies comparisons but requires counts for the whole domain. Compare both on identical inputs, including normalization cost and objective agreement.
