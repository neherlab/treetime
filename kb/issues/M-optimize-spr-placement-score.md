# Verify sparse SPR placement scores against rebuilt trees

First stage of the [SPR proposal](../proposals/likelihood-spr-refinement.md#a-common-likelihood-budget). Establish a fixed-model reference on small trees before implementing a search. Compare each three-way join and the original placement against the same detached forest. Include the sequence likelihood changes from suppression, component priors and newly covered sites. SPR ranking uses sequence likelihood alone. Check absolute log scales independently.

Require zero gain for exact reinsertion, agreement with explicit site counts and rebuilt scores for every target, and invariance under equivalent rescaling of the input rows. Compare split and whole alignments.

## Progress on 2026-12-27

The [test-only scorer](../../packages/treetime/src/partition/marginal/sparse/placement.rs) accepts a resolved junction gap mask. Both target messages already use the child's Fitch reference. Making net differences to the detached root explicit lets the joint layout borrow the child's counts. Ordinary count indexes split at non-character run boundaries. SPR preparation adds any interior gap endpoints and projected alignment event boundaries through extra cuts. Separately fitted fixtures add external mask boundaries when building the index. All count queries reject unaligned ranges.

The fixtures rebuild all four targets at three sets of lengths with nonuniform equilibrium frequencies. They cover missing evidence in the detached clade alone, overlapping unknown runs, new evidence at a missing tip or clade, and a deletion below a covered junction. All 60 comparisons check the forest budget and gain over the original split to within `1e-9` log-likelihood units and per-site expansion to within `1e-10`. Only the fixtures expand the endpoint sequences to supply net substitutions. The walk obtains them from edge histories.

For newly covered sites the prototype follows unknown runs to the nearest informative ancestor in the remaining tree. Its posterior already excludes the uninformative branch. Join it to the detached root across the intervening lengths, upper split and pendant. The lower edge integrates to one. If a gap above the junction or an uninformative root ends the search, the independent prior cancels. The fixture supplies reference changes from the informative ancestor at those sites. The [walk](M-optimize-spr-pruned-walk.md#coverage-after-a-virtual-cut) carries this information when descending into unknown ranges.

At a gapped junction the detached subtree stays independent, so its prior cancels. The old edge splits into two components. For outside row $a$ and child row $b$ the numerator becomes $(\sum_i a_i)(\pi^T b)$ because the outside already includes its prior. A missing child contributes one. At an existing insertion origin the outside row is $\pi$, so a covered junction can connect two insertions under a single prior. The caller must supply the proposed gap mask and keep the endpoint histories fixed.

The optional verification mode replays substitutions at every jointly informative, connected position against the detached Fitch sequence. It checks the child reference on inherited sites and the informative ancestor on recovered sites. Matching sets of residues alone would miss swapped labels. Keep this exhaustive check for small fixtures and walk verification. Junction gaps split partial groups independently of message factors. Changes to the detached label inside a gap have no effect.

The [read-only walk](M-optimize-spr-pruned-walk.md#deletions-and-split-histories) now derives junction masks from whole alignment histories and scores deletion boundaries, reconnected components and zero-length endpoint splits. The fixed-history tests exercise whole and codon-split representations.

Independent absolute normalization remains a separate diagnostic. When installation is implemented, replay the winning incident histories and compare the realized sequence gain with the predicted budget difference. Continue to reject count queries with unindexed boundaries rather than expanding fragments during placement.
