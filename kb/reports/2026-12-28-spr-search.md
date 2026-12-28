# SPR search calibration, December 28

The [driver](../../packages/treetime/src/partition/marginal/sparse/placement/walk/measure.rs)
uses the [locality experiment](2026-12-27-spr-locality.md) sample of 32
cuts per tree, seed zero, one thread, JC69 and supplied tree lengths.
All gains below sum independent trials on the same unchanged fit. Cuts
overlap and the sample stratifies by clade size. These sums cannot
predict the gain of a sweep.

## Correcting the reference

Only the original split at its original lengths defines the exact stay.
On suppressing a binary fork, either endpoint of the merged edge may
also be a candidate at distance zero. The previous driver included those
alternatives in the baseline. The revised driver reports their gain
separately and takes the nearest distance within 1e-9 of the maximum,
including the stay. This tolerance breaks numerical ties for reporting.
Acceptance will need independent calibration.

The table gives the additional fixed-length gain from each shell over
the best score at the preceding radius, summed over cuts. At radius one
the preceding radius already includes the merged endpoints. No walks
were refused in these runs.

| Tree | Cuts with improving endpoint | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ebola/362 | 4 | 4.912 | 27.722 | 79.019 | 0 | ~0.000001 | 0 |
| mpox/clade-ii/2000 | 13 | 73.486 | 194.080 | 36.246 | ~0.000010 | <1e-9 | 125.637 |

Two mpox cuts account for the gain at six. A rule that stops visiting
targets after two unproductive shells could miss both. Reusing converged
messages is a separate question. The stage four row census cannot
certify a stop because a shared row can span several different groups
in the other message. Continue composing histories and visiting targets
even when a direction can reuse its fitted messages.

## Filter and lengths

The [calibration oracle](../../packages/treetime/src/partition/marginal/sparse/placement/walk/search.rs)
enumerates all interior and endpoint placements and replays the walk at
shared physical lengths. It scores each geometry before applying the
filter retrospectively. This isolates lost gain and gives no timing
estimate for a filtered implementation.

The screen counts extra substitutions on sites covered by the child and
detached root with a residue at the junction. On a target substitution,
matching either endpoint costs nothing for an interior placement.
At a vertex the detached residue must match that vertex to avoid a
change. The screen omits recovered ranges, indel costs and ambiguous
history penalties. The likelihood includes recovered evidence and
inserted residues. Merged endpoints and candidates with no comparable
sites pass automatically and do not set the minimum.

Seed the upper fraction by the share of informative target changes
matching the detached root, and the pendant by added changes per
comparable site. Keep the better of the seed and original trial. For
each of four rounds try both signs along each free length, using steps
of 1, 1/2, 1/4 and 1/8 times the larger of that length and one mutation.
Keep endpoint zeros fixed and preserve the unsplit denominator. Fit the
stay with the same rounds, varying only the pendant at retained forks.
The fitted column compares against that refitted stay. This finite
search supplies a common reference without certifying convergence.

| Tree and radius | Alternatives | Fixed gain | Seed gain | Fitted gain | Slack 0 loss | Slack 1 kept | Slack 1 loss | Slack 1 then top 4 loss |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ebola/362, 3 | 929 | 111.652 | 115.178 | 117.068 | 8.103 | 568 | 0 | 0.897 |
| rsv/a/1000, 3 | 861 | 0.156 | 8.111 | 8.110 | 8.091 | 227 | 0 | 0 |
| mpox/clade-ii/2000, 3 | 837 | 304.825 | 306.589 | 304.648 | 0 | 613 | 0 | 0.000081 |
| mpox/clade-ii/2000, 6 | 2,922 | 430.462 | 444.926 | 442.903 | 138.142 | 1,516 | 138.142 | 138.159 |

At radius three, slack zero missed two fitted winners on Ebola and one
on RSV. Slack one missed none across the three samples. The seeded top
four alone missed one each on Ebola and mpox and none on RSV, with the
same losses as the final column. A miss means a loss above 1e-9.

At radius six, all three slacks discarded the winner for the 56-tip
mpox clade NODE_0001042 (key 2041). Even slack two kept 25 of its 42
alternatives and lost the entire 138.142 gain. The original fixed
gain was 125.541. Taking the top four by seeded likelihood across all
placements retained this winner and lost only 0.01641 on one other cut.
Keep this clade as a regression case. Avoid a hard substitution cutoff
until the mismatch between the proxy and the likelihood is understood.
Measure an adaptive likelihood shortlist against this oracle next.

The seven deletion and reconnection fixtures compare every fitted
score and its three physical lengths between whole and interleaved
codon representations to 1e-9. This checks shared lengths on small
fixtures. The real tree runs used one partition.

## Reproduction

Run from the project root. Substitute the dataset and radii above.
For the radius table omit TREETIME_SPR_SEARCH and use radii 1,2,3,4,5,6.

```sh
RAYON_NUM_THREADS=1 TREETIME_SPR_DATA=data/mpox/clade-ii/2000 \
TREETIME_SPR_PRUNES=32 TREETIME_SPR_RADII=6 TREETIME_SPR_METHOD=fresh \
TREETIME_SPR_SEARCH=1 TREETIME_SPR_OUT=/tmp/locality.jsonl \
cargo test --release -p treetime --lib -- --ignored --nocapture spr_locality
```

Each SPR5 line gives node key, radius, slack (maximum usize means
unfiltered), alternatives, retained count, fixed gain, seeded gain,
fitted gain, loss to filtering and total loss after keeping the top four.
Sum each column within a radius and slack. The JSON lines contain the
fixed-length measurements including endpoint and incremental gains.

## Path barriers and online slack

For the follow-up run set TREETIME_SPR_RADII=3,6 and capture the test
output to a log per dataset. Run the following command for each log.

```sh
python3 test_scripts/spr_slack.py /tmp/mpox.log /tmp/mpox-winners.csv
```

The SPRPATH records preserve the depth-first order and group each
edge with its vertex alternative. The CSV reports the nearest fitted
winner within 1e-9, its cost above the final minimum, and the interior
costs on the strict ancestor path. Its barrier is the largest positive
excess on that path over the original pendant substitution count.
The winning edge itself cannot block access to itself. A blank winner
slack means the stay won or the alternative passed automatically.

The fixed threshold uses the original Fitch substitutions on the
detached stem. This is a local proxy. It omits substitutions cancelled
during suppression and can cover different sites from a target. The
running threshold starts there and decreases with the lowest comparable
cost actually encountered, including earlier siblings. This differs from
the retrospective minimum in the preceding table.

The filter skips expensive placements and keeps walking. The stop
scores every reached edge and its canonical endpoint, then skips its
descendants if the interior cost exceeds the threshold plus slack.
The two experiments are independent. No skipped edge updates a running
threshold. Both policies retain merged endpoints and unscored ranges
cannot trigger a stop. Counts are work estimates from replay.

The replay also reports an alternatives-only running minimum, initialized
by the first comparable alternative instead of the stem. This matters
when the original stem has zero changes. All 192 radius and cut pairs
completed. Unlimited slack reproduced every exhaustive gain under all
three baselines and both policies.

At radius six a step away from the stay decreased the interior cost from the
preceding positive-depth edge in 10/32 Ebola walks, 24/32 RSV walks and
7/32 mpox walks. This describes the proxy with changing comparable sites.
It does not establish that reversions caused those decreases.

| Tree | Maximum winner excess over final alternative minimum | Maximum excess over stem | Maximum path barrier above stem | Alternatives scored at stem slack 8 | Edges visited at stem stop slack 8 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Ebola | 1 | 2 | 2 | 2637/2879 | 1668/1730 |
| RSV | 1 | 8 | 7 | 518/2508 | 552/1508 |
| mpox | 8 | 8 | 7 | 2800/2922 | 1676/1710 |

Maxima use improving scored winners. In the mpox failure (key 2041),
the stem and minimum both cost zero. The path costs were 0, 0, 1, 5,
7 and the winning child endpoint cost 8. The interior of that same
edge also cost 8, yet scored −714.40 versus +138.14 at the endpoint.
The two masks gave 195,731 and 196,363 comparable sites respectively.
Check this endpoint against an independent rebuild before treating the
predicted gain as realizable. A proxy can rise monotonically all the
way to a likelihood winner.

On RSV key 416 the stem cost zero, the first edge cost 7 and the
winner cost 8. Slack one relative to the best alternative retained
the 8.091 gain. Including the stem in the running minimum lost it
through slack four. On Ebola key 411 the stem cost 1, the intervening
edge cost 2 and the winner returned to 1. A zero-slack stem stop missed
a gain of 0.0000164 that the candidate filter retained.

### Radius six retained fitted gain by slack

Each cell sums gains across 32 cuts. The first two policies use the
stem, the next two the running minimum including the stem, and the
last two the running minimum of alternatives alone.

| Tree | Slack | Filter | Stop | Running filter | Running stop | Alternatives filter | Alternatives stop |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Ebola | 0 | 107.637208 | 117.067753 | 107.637192 | 117.067753 | 108.964720 | 117.067753 |
| Ebola | 1 | 115.740241 | 117.067769 | 115.740241 | 117.067753 | 117.067770 | 117.067753 |
| Ebola | 2 | 117.067770 | 117.067770 | 117.067770 | 117.067770 | 117.067770 | 117.067770 |
| Ebola | 4 | 117.067770 | 117.067770 | 117.067770 | 117.067770 | 117.067770 | 117.067770 |
| Ebola | 8 | 117.067770 | 117.067770 | 117.067770 | 117.067770 | 117.067770 | 117.067770 |
| Ebola | 16 | 117.067770 | 117.067770 | 117.067770 | 117.067770 | 117.067770 | 117.067770 |
| Ebola | 32 | 117.067770 | 117.067770 | 117.067770 | 117.067770 | 117.067770 | 117.067770 |
| RSV | 0 | 0.019271 | 0.019271 | 0.019271 | 0.019271 | 0.019271 | 8.109875 |
| RSV | 1 | 0.019271 | 0.019271 | 0.019271 | 0.019271 | 8.109875 | 8.109875 |
| RSV | 2 | 0.019271 | 0.019271 | 0.019271 | 0.019271 | 8.109875 | 8.109875 |
| RSV | 4 | 0.019271 | 0.019271 | 0.019271 | 0.019271 | 8.109875 | 8.109875 |
| RSV | 8 | 8.109875 | 8.109875 | 8.109875 | 8.109875 | 8.109875 | 8.109875 |
| RSV | 16 | 8.109875 | 8.109875 | 8.109875 | 8.109875 | 8.109875 | 8.109875 |
| RSV | 32 | 8.109875 | 8.109875 | 8.109875 | 8.109875 | 8.109875 | 8.109875 |
| mpox | 0 | 304.760211 | 304.760211 | 304.760211 | 304.760211 | 304.760211 | 304.760211 |
| mpox | 1 | 304.760211 | 304.760211 | 304.760211 | 304.760211 | 304.760211 | 304.760211 |
| mpox | 2 | 304.760211 | 304.760211 | 304.760211 | 304.760211 | 304.760211 | 304.760211 |
| mpox | 4 | 304.760211 | 304.760211 | 304.760211 | 304.760211 | 304.760211 | 304.760211 |
| mpox | 8 | 442.902577 | 442.902577 | 442.902577 | 442.902577 | 442.902577 | 442.902577 |
| mpox | 16 | 442.902577 | 442.902577 | 442.902577 | 442.902577 | 442.902577 | 442.902577 |
| mpox | 32 | 442.902577 | 442.902577 | 442.902577 | 442.902577 | 442.902577 | 442.902577 |

Eight was the smallest tested common slack preserving all measured gains
at both radii. It saved few edge visits on Ebola or mpox. Keep exhaustive
traversal as the reference and test likelihood prioritization before
introducing a universal stopping threshold.

## Separating sequence connectivity from the target edge

The [diagnostic](../../packages/treetime/src/partition/marginal/sparse/placement/walk/breakdown.rs)
compares the fitted winner with the fitted stay for each improving cut.
When a vertex wins on a different edge it also compares that endpoint
with the fitted interior of the same edge. Both comparisons use each
placement's own fitted lengths throughout. The diagnostic never refits
after hiding evidence.

For geometry $q$, let $B_q(A)$ be its forest budget with detached
evidence visible only on intervals $A$. Write $C_q$ for sites where
the detached root has sequence, the junction has a residue, and the
remaining component supplies evidence. This includes recovery through
unknowns up to an informative ancestor. It excludes information behind
a gap. The diagnostic follows intervals in the pruned coverage view
and uses the ordinary sparse scorer and count index.

Set $T_q=B_q(\varnothing)$ and $J_q(A)=B_q(A)-T_q$. For a move from
$o$ to $q$, let $H=C_o\cap C_q$. The gain is the sum of four terms.

| Term | Contribution |
| --- | --- |
| Connected under both | $J_q(H)-J_o(H)$ |
| Newly connected | $J_q(C_q\setminus C_o)$ |
| Disconnected | $-J_o(C_o\setminus C_q)$ |
| Target edge alone | $T_q-T_o$ |

The target term includes changing the sum of segment lengths, transition
floors and any change to the connection between the original target
sides. The first term includes attachment changes between two informative
components even if their identities differ. A positive disconnection term
means the old connection was unfavorable in aggregate. A negative one
means disconnecting removed support. The implementation checks both
budgets and their difference to absolute tolerance 1e-7.

For JC69, an independent residue has prior probability 1/4. Connecting
two perfectly resolved matching residues at zero distance can therefore
contribute up to log(4). For $g$ gains and $l$ losses of connectivity,
$(g-l)\log(4)$ is a useful length reference. The difference from that
reference includes uncertainty, branch lengths and mismatches. It is
not a pure mismatch count or an explicit indel model.

The same calibration command emits SPRDELTA lines with the cut key,
radius, target child, baseline (stay or interior), site counts for common,
gained and lost connections, the four signed terms in table order and
their total. Only improving winners emit these lines.

### Radius six results

All 96 cuts completed. The terms below sum over the improving winners
against their respective refitted stays. Counts are site occurrences
across cuts. All replay checks passed.

| Tree | Winners | Gained / lost sites | Connected under both | Newly connected | Disconnected | Target edge | Total |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Ebola | 16 | 90 / 0 | −8.396 | +124.758 | 0 | +0.705 | +117.068 |
| RSV | 4 | 43 / 2 | −48.648 | +59.498 | −2.764 | +0.023 | +8.110 |
| mpox | 16 | 396 / 17 | −83.642 | +548.965 | −23.567 | +1.147 | +442.903 |

For mpox key 2041, comparing the winning child endpoint against the
interior of edge 2098 gives 195,731 shared connections, 632 gained and
17 lost. The screen missed the 17 recovered sites at the interior.
The net change is 615 connections. Its length reference of 852.571
almost fully explains the observed 852.546. New connections contribute
876.112 and lost connections cost 23.566. The shared term is −0.000042
and the target term is negligible.

Against the refitted stay the same move gains 177 connections and loses
17. The corresponding contributions are +245.367 and −23.567. Shared
sites lose 83.658 and the target edge adds 0.00056, giving +138.142.
Thus the winner overcomes substantially worse fit on common sites by
connecting more residues. No improving winner here had a net positive
disconnection term. Individual incompatible sites could still benefit
from disconnection. These are internal decompositions of the sparse
score and do not independently validate the installed histories.

## Column homology experiment

Set `TREETIME_SPR_GAPS=missing` in the reproduction command for a second
substitution fit. The default `independent` keeps the original Fitch
gap history. The experimental mode replaces gaps with unknown symbols
on a copy of the leaf records **before** Fitch reconstruction. Thus
substitution references, coverage, profiles, counts, length fitting and
SPR scoring all use one process across each alignment column. The
original alignment remains available for separate indel reconstruction.
This switch is confined to the measurement driver. Integration with
ancestral sequence output would require keeping the original masks for
display.

### Validation

The binary cut test compares the sparse nonuniform GTR fit with dense
pruning on independently recoded observations. It checks the original
tree, ten alternative midpoints and five vertex placements relative to
the corresponding dense forest, to 1e-9. The new fixture includes
separated observations in the same gapped columns.

I also evaluated the original gapped alignments using IQ-TREE 3.1.4.
For each dataset decompress the FASTA and floor each supplied Newick
branch length at 0.001 divided by the alignment length, preserving
precision. Keep identical sequences and supply this tree as follows.

```sh
iqtree3 -s alignment.fa -te floored.nwk -m JC -blfix -blmin 1e-10 -keep-ident -nt 1 -seed 1
```

| Tree | Sparse, gaps missing | IQ-TREE, original alignment |
| --- | ---: | ---: |
| Ebola | −37045.391 | −37045.3912 |
| RSV | −248848.868 | −248848.8682 |
| mpox | −338812.653 | −338812.6530 |

All three agree to the precision printed by the sparse driver. This
external comparison covers the starting trees. The sparse search still
uses the same finite length search and folding settings as before.

### Paired radius six results

The same 32 cuts per tree produced the same number of alternatives
under each model. All 96 walks completed. Values are sums of gains
over each model's own refitted stay.

| Tree | Independent origins | Gaps missing | Common sites term with gaps missing | Target term with gaps missing |
| --- | ---: | ---: | ---: | ---: |
| Ebola | 117.067770 | 0.003626 | 0.005613 | −0.001987 |
| RSV | 8.109875 | 0.033153 | 0.001988 | 0.031165 |
| mpox | 442.902577 | 1.517488 | −0.107902 | 1.625390 |

Every improving missing-data placement had zero gained and lost sites.
For mpox cut 2041 the interior and child endpoint of edge 2098 both
scored −83.673722 against the fitted stay. The new winner was the
merged parent endpoint at +0.000548. The former RSV winner for cut
416 scored −48.327042 at the interior of edge 426.

In the missing-data replay, zero slack relative to the best alternative
encountered retained all measured gain for both filtering and stopping.
With the original stem as threshold, zero slack lost 0.016536 on one
mpox cut. The sample contains little gain and cannot establish a safe
threshold. Repeat on less optimized starting trees. In particular,
the target term accounts for more than the net gain on mpox. Comparing
with a control that refits the same affected branches on the unchanged
topology would help isolate the benefit of the topology itself.
