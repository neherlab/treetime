# Verify sparse SPR placement scores against rebuilt trees

First stage of the [SPR proposal](../proposals/likelihood-spr-refinement.md#a-common-likelihood-budget). Establish a fixed-model reference on small trees before implementing a search. Compare each three-way join and the original placement against the same detached forest. Include the cost of suppressing the former parent, component priors, newly covered sites and the optimizer's optional Poisson term. Check absolute log scales independently.

Require zero gain for exact reinsertion, agreement with explicit site counts and rebuilt scores for every target, and invariance under equivalent rescaling of the input rows. Compare split and whole alignments. Report the change in winning moves between sequence-only and joint acceptance before choosing a default.

## Progress on 2026-12-27

The [test-only scorer](../../packages/treetime/src/partition/marginal/sparse/placement.rs) accepts a resolved junction gap mask. Both target messages already use the child's Fitch reference. Making net differences to the detached root explicit lets the joint layout borrow the child's counts. A new run boundary reads only the split interval fragment from the Fitch path. Ordinary count queries still reject unaligned ranges.

The fixtures rebuild all four targets at three sets of lengths with nonuniform equilibrium frequencies. They cover missing evidence in the detached clade alone, overlapping unknown runs, new evidence at a missing tip or clade, and a deletion below a covered junction. All 60 comparisons check the forest budget and gain over the original split to within `1e-9` log-likelihood units and per-site expansion to within `1e-10`. Only the fixtures expand the endpoint sequences to supply net substitutions. The walk must eventually supply them from edge histories.

For newly covered sites the prototype follows unknown runs to the nearest informative ancestor in the remaining tree. Its posterior already excludes the uninformative branch. Join it to the detached root across the intervening lengths, upper split and pendant. The lower edge integrates to one. If a gap above the junction or an uninformative root ends the search, the independent prior cancels. The fixture supplies reference changes from the informative ancestor at those sites. A future walk must use the pruned tree's masks, lengths and posteriors.

At a gapped junction the detached subtree stays independent, so its prior cancels. The old edge splits into two components. For outside row $a$ and child row $b$ the numerator becomes $(\sum_i a_i)(\pi^T b)$ because the outside already includes its prior. A missing child contributes one. At an existing insertion origin the outside row is $\pi$, so a covered junction can connect two insertions under a single prior. The caller must supply the proposed gap mask and keep the endpoint histories fixed.

The optional verification mode replays substitutions at every jointly informative, connected position against the detached Fitch sequence. It checks the child reference on inherited sites and the informative ancestor on recovered sites. Matching sets of residues alone would miss swapped labels. Keep this exhaustive check for small fixtures and walk verification. Junction gaps split partial groups independently of message factors. Changes to the detached label inside a gap have no effect.

Still open are the following scoring tasks.

- Derive and validate the junction mask against composed indel histories.
- Extend [binary suppression on covered paths](M-optimize-spr-pruned-walk.md#read-only-reference-walk) to indel histories. The covered binary case already reproduces the unsuppressed tree's score. Repeat that check where suppression disconnects or reconnects residue components.
- Check direct vertex joins, independent absolute normalization, split alignments and Poisson terms.

Measure the cost of fragment reads before choosing a cache. A fragment can span much of the alignment.
