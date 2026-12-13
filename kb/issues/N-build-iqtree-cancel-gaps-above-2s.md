# IQ-TREE checks for a cancel less often than every 2 s in some phases

The `iqtree` method stops within 2 s of a cancel in most phases, but some phases of the IQ-TREE archives of `binarylandia/build_phylo` check for a cancel less often. A cancel there returns late, so a run in the apps or the CLI can take longer than 2 s to stop after the user cancels it.

Measured on a build host with the OpenMP archives, 4 threads, and 2,000 RSV-A genomes (`data/rsv/a/2000`):

| Phase                                             | Longest gap between two cancel checks |
| ------------------------------------------------- | ------------------------------------- |
| After the RapidNJ start tree, quiet host          | 1.3 to 2.3 s                          |
| After the RapidNJ start tree, oversubscribed host | up to 4.5 s                           |
| Search of the `full` preset                       | up to 2.99 s                          |

Inside parallel regions, IQ-TREE checks for a cancel only in the distance matrix. The parallel regions of the start trees, the NNI search, and the likelihood of model estimation have no check, so a cancel waits for the end of the region. CMAPLE's longest gap is 1.01 s. Cancel behavior and unmeasured bounds of the RAxML-NG, RAxML 8, and VeryFastTree archives (including VeryFastTree's 3.6 to 5.7 s 4-thread gap under load and RAxML-NG's coarser model-optimization polls) are tracked in [N-build-raxml-veryfasttree-archive-checks-deferred.md](N-build-raxml-veryfasttree-archive-checks-deferred.md).

The `build_phylo` README lists these gaps as a known limit of the archives.

## Fix direction

Add cancel checks to the IQ-TREE patches of `build_phylo` in the phases above (the code after the RapidNJ tree, and the parallel regions of start trees, NNI, and model estimation, checked from thread 0 as in the distance matrix), then measure the gaps again with the cancel probe of `build_phylo`.

## Scaling

The gaps above come from 2,000 RSV genomes only. A gap lasts one likelihood evaluation or one parallel region, whose cost grows with the number of samples times the number of site patterns, so larger alignments have longer gaps. The single library worker runs a cancelled build until its next check, and builds queued behind it wait as long ([N-build-library-builds-share-one-worker.md](N-build-library-builds-share-one-worker.md)). The steps before the library call (joining the files, copying the sequences for the request and in the shim) have no cancel check, so a cancel waits for them in proportion to the size of the alignment.
