# Substitution likelihood through alignment gaps

**Proposed, December 28, 2026.** Before integrating [likelihood SPR](likelihood-spr-refinement.md), evaluate making column homology the default for substitution likelihood throughout TreeTime. Preserve explicit gap histories for reconstruction and indel scoring. The [experiment](../reports/2026-12-28-spr-search.md#column-homology-experiment) runs in the test driver. Production still uses independent insertion origins.

[Concise implementation plan](sparse-directional-edge-messages.md#implementation-plan)

## Why the choice matters

Consider two clades carrying sequence in the same alignment columns, separated by ancestors reconstructed as gapped. Independent insertions can have unrelated origins. Repeated deletions can also leave two surviving copies of one ancestral sequence. An alignment and a parsimonious gap history alone may be insufficient to distinguish them.

Today the reconstructed gap history partitions a column into connected residue components. Each component receives an equilibrium prior. An SPR move can change how many times we draw a residue independently. Under JC69, connecting two matching, well determined residues across a short path can gain nearly $\log 4$ per site. Disconnecting incompatible residues can also improve the score. The effect scales with the length of the interval even though the SPR score contains no explicit indel term.

For the 56-tip mpox clade NODE_0001042, the fitted winner gained 138.14 log-likelihood units over the refitted stay. Newly connected sites contributed +245.37, lost connections −23.57 and sites connected under both placements −83.66. Treating gaps as missing gave **−83.67** for that same target. The [component accounting](../reports/2026-12-28-spr-search.md#separating-sequence-connectivity-from-the-target-edge) explains the difference.

Both models make a biological assumption. Column homology takes the alignment as given and can force spurious relationships between independent insertions. Independent origins are appropriate when those origins are supported, but tying them to one inferred gap history makes that inference part of the topology objective. A joint evolutionary model would also need to describe the probability of the histories, event lengths and inserted sequence. The [indel model review](../reports/indel-models/2-gap-treatment.md) discusses what a separate event term captures.

## Proposed likelihood

Give each aligned column one latent substitution process on the tree. For a tip with a gap or an unknown call use an all-ones conditional likelihood vector. Use the existing observation profile for residues and ambiguity codes. For a column in partition $p$, write $P_p(t)$ for its transition matrix including the partition rate. With parental states in rows in this notation,

$$
L_v(i)=\prod_{c\in\mathrm{children}(v)}\sum_j P_p(t_{vc})_{ij} L_c(j),
\qquad
\ell=\sum_{\mathrm{columns}}\log\left(\sum_i\pi_{p,i} L_{\mathrm{root}}(i)\right).
$$

Apply the existing transition floor per edge. A subtree with no observations contributes one. An entirely unobserved column contributes zero log likelihood. A reconstructed internal gap does not interrupt propagation between informative descendants. The latent state at a gap is a computational variable and need not imply that a residue existed there.

Keep the full sequence score for model fitting and topology comparisons. Subtracting a length reward from the current SPR score would leave different transition paths and priors in the two fits. Even a correction based on state counts and $-\log\pi_i$ would only describe the limiting contribution of well resolved matching states.

## Representation and consumers

The [directional edge message proposal](sparse-directional-edge-messages.md) describes how to propagate outside evidence through unobserved subtrees using shared profiles and inherited exact counts. It also specifies how to translate references and apply the equilibrium prior once.

- **Sparse references.** Build a latent root reference and edge substitutions from the masked observations. Keep explicit indel histories, payloads and original calls separately. A substitution reference may cross a biological gap. Never emit its latent changes as observed mutations. Specify how payload letters are recovered when a later edit reconnects sequence, and verify round trips against the original calls.
- **Coverage and counts.** Track missing substitution evidence separately from reconstructed gaps. Use indexed range counts, subtract explicit variable sites and propagate shared profiles from the nearest informative direction through unknown runs. Avoid site-by-site ancestor queries. Preserve original alignment coordinates across split partitions. Measure whether reference edits and count indexes can share storage with the [reconstruction representation](sparse-reconstruction-output.md).
- **Reconstruction and output.** Fit profiles before applying reconstructed gap masks to emitted ancestral sequences. Keep the distinction between observed gaps, unknown calls and inferred residues. Test ancestral sequences, mutation lists, insertion payloads and deletion spans together, including rerooting and topology edits.
- **Optimization and timetrees.** Use the same substitution messages for model estimation, branch objectives, rate fitting and time-dependent branch likelihoods. Audit effective lengths, zero-length decisions, collapse, clock estimates and caches for assumptions about missing intervals. Keep optional indel evidence separate so branches supported only by indels can retain that support. Record which objective each consumer uses.
- **SPR.** Fit the original tree, detached forest, stay and candidates under the same model. Keep endpoint geometry, reversible substitution histories and recovery across uninformative ranges. Under column homology each site observed in both halves connects them at every placement. Check this invariant and remove gap-dependent component handling from this scoring path once verified. Maintain biological histories on acceptance. Rebuild before comparing predicted and realized gain.

## Decision and migration

1. Keep both modes available for paired comparisons. The sparse missing-data experiment agrees with IQ-TREE on three fixed JC69 trees to the printed precision and with dense nonuniform GTR rebuilds on small trees. Extend coverage to GTR fits, ambiguities, all-gap columns, split partitions, root changes, and cases with known independent insertions or recurrent deletions. Check that resolving internal gaps differently leaves the substitution score invariant at fixed lengths and references representing the same observations.
2. Prototype separate latent references and output masks. Compare elapsed time, allocations and peak RSS for fitting, optimization, output and SPR. Track reference edits, profile rows, interval boundaries, count storage and indel payload bytes. Vary alignment length, gap length, missingness and sample density separately. Include the large-tree seeds and compare with the existing sparse representation.
3. Repeat the paired searches from parsimony-built trees. The current sample has very little gain under column homology. Refit equivalent branches on the unchanged topology as a control. Recalibrate filtering, traversal stops and acceptance tolerances before choosing defaults.
4. Decide on the default after checking numerical agreement, output compatibility, scaling and biological failure cases. If adopted, migrate reconstruction and downstream likelihood consumers together, document changed scores and branch lengths, and make the model explicit in reproducible runs. Preserve the current implementation as a comparison until then.
