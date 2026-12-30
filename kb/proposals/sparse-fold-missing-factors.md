# Fold the missing-data factors of group specs

## Scope after the SPR changes, 2026-12-30

The target is repeated evaluation of missing patterns in [the SPR walk](../../packages/treetime/src/partition/marginal/sparse/placement.rs). The [downward table proposal](sparse-downward-tables.md) reduces retained output. It still visits each input pattern. Count these costs separately.

[Earlier profiles](../reports/2026-12-30-spr-review-fixes.md#where-the-time-goes-now) attributed 11–14% of whole-run samples to `group_specs` and 38–57% to `combine_messages` on SARS-CoV-2 and mpox. These are inclusive shares, include passes and mix tolerance variants. They do not measure the fraction saved by avoiding missing-only splits.

Measure one-thread searches under `75e9a6d83` with the existing full-product folds. Separate passes, full products on the walk, target divisions and other products. Per round count visited nodes, emitted specs, missing-only changes, ranged-factor changes and mixed changes. Record which fold, how many ranges and sites they cover, and time spent enumerating, counting and normalizing. Stratify by degree. A spec involving a ranged factor may itself arise from missingness upstream. Report this classification as immediate inputs only.

## Historical pass measurement

At a site where some children have no data, the combined message of a node multiplies only the messages of the children with data. The site has no evidence of variation, but the profile of its state, and its log-likelihood term, depend on which children have data there. The backward and forward passes therefore split the sites of each state into group specs, one per pattern of children without data or with their own partial group (`fn group_specs()` in [`packages/treetime/src/partition/marginal/sparse/message.rs`](../../packages/treetime/src/partition/marginal/sparse/message.rs)). Ordinary groups fold according to the [profile rule](../decisions/sparse-fold-relative-tolerance.md). A forced missing layout in the forward pass retains coverage. Every spec contributes its own normalization.

The number of specs grows with the number of children and with the number of distinct missing ranges among them. On the tree built from `mpox/clade-ii/2000` (`--build-tree --tree-builder native-parsimony --seed 1`) the root is a polytomy of 292 children:

| Quantity at the root, one backward pass | Value |
| --------------------------------------- | ----- |
| Elementary intervals between range bounds | 22,883 |
| Specs                                   | 10,359 |
| Specs whose children only lack data     | 878 |
| Specs that keep a group                 | 0 |
| Sites in specs                          | 160,601 |
| Log-likelihood of the specs against the shared profiles | 20.4 |
| `fn group_specs()`                      | 0.14 s (3 s before the factors were listed sparsely) |
| `fn combine_messages()`                 | 0.37 s |

So every spec at the root exists only for its log-likelihood term; none changes a stored profile. Internal nodes with 20 to 60 children have 1,000 to 2,300 specs, of which 5 to 22 keep a group.

## Options

**A. Additive correction per child.** For a spec that keeps no group, replace its log-likelihood term by the shared term plus, for each child without data in the spec, the change of the shared log normalisation when that one child's factor is removed. The log-likelihood of all such sites becomes a sum over children of (sites of each state in the child's missing ranges) × (its correction for that state), linear in the children and without enumerating patterns. The open problem is identifying the exceptions cheaply. An [exact fallback that retains shared rows and counts](sparse-likelihood-primitives.md#ranges-must-stay-sparse) for uncertain ranges is useful only if the eligibility test itself avoids enumerating most patterns. Include divisions by potential targets in that test. A full product can hide evidence recovered after division.

**Why the error needs a separate bound.** The probability rule limits differences between normalized rows. Identical rows (0.6, 0.4) pass despite an off-state ratio of 2/3. Even very concentrated rows can have first-order interaction in the normalization. Consider a two-state product with off-state odds r. Removing either of two identical factors doubles those odds, and removing both gives 4r. The multiplicative scale of the reference component cancels from the error. The joint log normalization minus the additive estimate is

$$
\log(1+4r)+\log(1+r)-2\log(1+2r) = r + O(r^2).
$$

At r = 1e−9 all four normalized probability rows agree within 1e−8, yet the correction error is of order 1e−9. The current log-space check has an extra relative constraint. This example concerns the probability rule. Measure cumulative normalization and placement-gain errors independently.

**B. Drop small corrections.** Reject as a general shortcut. The omitted bias can accumulate across missing sites and differ between placements.

**C. Merge similar output tables.** Useful for storage once the original normalizations are accounted for. It still enumerates the patterns. Substituting a single normalization for the merged class would require a separate error argument.

## Decision and checks

Keep exact enumeration while [the investigation](../issues/N-sparse-missing-patterns-enumerated-before-profile-folding.md) is open. Require a cheaper way to identify safe cases, an independent error bound and evidence of reduced search work. Compare against exact per-spec normalizations, dense fixtures, direct scoring of candidates including ties, and fresh likelihoods after moves. Report the number of patterns bypassed and end-to-end search time on matched inputs. The historical root example alone cannot establish a benefit in SPR.
