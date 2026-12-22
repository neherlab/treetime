# Sparse missing data: one carry of the outside posterior

The [forward pass](../../packages/treetime/src/partition/marginal/sparse/forward.rs) and [regraft walk](../../packages/treetime/src/partition/marginal/sparse/attach.rs) share `outside_at_missing`. A site without data below a child contributes no backward evidence. The parent supplies the outside profile. The inherited Fitch state keys the shared profile, but the composition must exclude sites without data.

The remaining question concerns internal Fitch gaps with residue evidence below them. The [backward pass](../../packages/treetime/src/partition/marginal/sparse/backward.rs) computes no-data ranges from the children on each update because a topology move can change the ranges on both paths. The internal `non_char` mask also includes resolved gaps. Could the passes use only the no-data ranges and leave resolved gaps to output?

[kb/issues/N-sparse-internal-gaps-and-missing-sites-share-non-char.md](../issues/N-sparse-internal-gaps-and-missing-sites-share-non-char.md)
