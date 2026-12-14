use crate::cancel::Cancel;
use crate::gtr::gtr::GTR;
use crate::gtr::infer_gtr::common::MutationCounts;
use crate::gtr::refinement::RateRangeEdge;
use crate::partition::assembly::{AlignmentGroup, alignment_groups};
use crate::partition::create::{PartitionInput, Representation, build_marginal_partitions};
use crate::partition::marginal::reconstruction::{
  DenseReconstruction, MarginalReconstruction, ReconstructionRef, SparseReconstruction,
};
use crate::partition::marginal::sparse::alignment_indels::merge_sparse_edges;
use crate::partition::marginal::sparse::reroot::reroot_sparse;
use crate::partition::rate_rule::RateRule;
use crate::partition::resolve::PartitionLayout;
use crate::partition::share::ShareGroup;
use crate::partition::split::{PartitionData, SplitPartition};
use crate::progress::LogSink;
use eyre::Report;
use itertools::{Either, Itertools, izip};
use std::borrow::Cow;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;
use treetime_graph::reroot::{EdgeMergeInfo, RerootResult};
use treetime_graph::scope::Inheritance;
use treetime_primitives::LogLh;
use treetime_utils::{make_internal_error, make_internal_report};

pub(crate) fn build_partition_set(
  representation: Representation,
  graph: &Graph,
  partitions: Vec<SplitPartition>,
  share_groups: &[ShareGroup],
  branch_lengths: &EdgeMap<f64>,
  cancel: &dyn Cancel,
  log: &dyn LogSink,
) -> Result<PartitionSet, Report> {
  let inheritances = vec![Inheritance::ALL; partitions.len()];
  build_inherited_partition_set(
    representation,
    graph,
    partitions,
    inheritances,
    share_groups,
    branch_lengths,
    cancel,
    log,
  )
}

#[expect(
  clippy::too_many_arguments,
  reason = "the partitions, their inheritance and the data come from the caller, and the cancellation and log sinks are run services of the caller; no type holds both groups"
)]
pub(crate) fn build_inherited_partition_set(
  representation: Representation,
  graph: &Graph,
  partitions: Vec<SplitPartition>,
  inheritances: Vec<Inheritance>,
  share_groups: &[ShareGroup],
  branch_lengths: &EdgeMap<f64>,
  cancel: &dyn Cancel,
  log: &dyn LogSink,
) -> Result<PartitionSet, Report> {
  let rate = RateRule::for_partition_count(partitions.len());
  let (heads, inputs): (Vec<_>, Vec<_>) = izip!(partitions, inheritances)
    .map(|(SplitPartition { data, model }, inheritance)| {
      let PartitionData {
        layout,
        alphabet,
        nodes,
        samples,
      } = data;
      ((layout, model), (inheritance, alphabet, nodes, samples))
    })
    .unzip();
  let inputs = izip!(&heads, inputs)
    .map(|((_, model), (inheritance, alphabet, nodes, samples))| PartitionInput {
      model,
      rate,
      inheritance,
      alphabet,
      nodes,
      samples,
    })
    .collect_vec();
  let reconstructions =
    build_marginal_partitions(representation, inputs, share_groups, graph, branch_lengths, cancel, log)?;
  let reconstructions = izip!(heads, reconstructions)
    .map(|((layout, _), reconstruction)| reconstruction.with_layout(layout))
    .collect_vec();
  let set = PartitionSet::from_reconstructions(reconstructions)?;
  let total_length = set.total_length();
  Ok(set.with_total_length(total_length))
}

#[derive(Clone, Debug)]
pub enum PartitionSet {
  Dense(Vec<DenseReconstruction>),
  Sparse(Vec<SparseReconstruction>),
}

impl PartitionSet {
  pub(crate) fn from_reconstructions(reconstructions: Vec<MarginalReconstruction>) -> Result<Self, Report> {
    let (dense, sparse): (Vec<_>, Vec<_>) =
      reconstructions
        .into_iter()
        .partition_map(|reconstruction| match reconstruction {
          MarginalReconstruction::Dense(dense) => Either::Left(dense),
          MarginalReconstruction::Sparse(sparse) => Either::Right(sparse),
        });
    match (dense.is_empty(), sparse.is_empty()) {
      (_, true) => Ok(Self::Dense(dense)),
      (true, false) => Ok(Self::Sparse(sparse)),
      (false, false) => Err(make_internal_report!(
        "A partition set mixes dense and sparse partitions; every partition of a run uses one representation"
      )),
    }
  }

  pub(crate) fn len(&self) -> usize {
    match self {
      Self::Dense(partitions) => partitions.len(),
      Self::Sparse(partitions) => partitions.len(),
    }
  }

  pub(crate) fn iter(&self) -> impl Iterator<Item = ReconstructionRef<'_>> {
    match self {
      Self::Dense(partitions) => Either::Left(partitions.iter().map(ReconstructionRef::Dense)),
      Self::Sparse(partitions) => Either::Right(partitions.iter().map(ReconstructionRef::Sparse)),
    }
  }

  pub(crate) fn total_length(&self) -> usize {
    self.iter().map(ReconstructionRef::length).sum()
  }

  pub(crate) fn layouts(&self) -> Vec<Cow<'_, PartitionLayout>> {
    layouts_or_whole(self.iter().map(|partition| (partition.layout(), partition.length())))
  }

  pub(crate) fn alignment_groups(&self) -> Result<Vec<AlignmentGroup>, Report> {
    alignment_groups(self.iter().map(|partition| (partition.layout(), partition.length())))
  }

  pub(crate) fn graph_log_lh(&self, graph: &Graph) -> Result<LogLh, Report> {
    self.iter().map(|partition| partition.graph_log_lh(graph)).sum()
  }

  pub(crate) fn edge_sub_count(&self, graph: &Graph, edge_key: GraphEdgeKey) -> Result<Option<usize>, Report> {
    self
      .iter()
      .map(|partition| partition.edge_sub_count(graph, edge_key))
      .sum()
  }

  pub(crate) fn marginal_update(
    self,
    graph: &Graph,
    branch_lengths: &EdgeMap<f64>,
    cancel: &dyn Cancel,
  ) -> Result<(Self, LogLh), Report> {
    Ok(match self {
      Self::Dense(partitions) => {
        let (partitions, log_lh) = update_each(partitions, |partition| {
          partition.marginal_update(graph, branch_lengths, cancel)
        })?;
        (Self::Dense(partitions), log_lh)
      },
      Self::Sparse(partitions) => {
        let (partitions, log_lh) = update_each(partitions, |partition| {
          partition.marginal_update(graph, branch_lengths, cancel)
        })?;
        (Self::Sparse(partitions), log_lh)
      },
    })
  }

  pub(crate) fn apply_reroot(self, graph: &Graph, changes: &RerootResult) -> Result<Self, Report> {
    Ok(match self {
      Self::Dense(partitions) => Self::Dense(partitions.into_iter().map(DenseReconstruction::reseeded).collect()),
      Self::Sparse(partitions) => Self::Sparse(reroot_sparse(partitions, graph, changes)?),
    })
  }

  pub(crate) fn reconcile_topology(self, graph: &Graph, merges: &[EdgeMergeInfo]) -> Result<Self, Report> {
    Ok(match self {
      Self::Dense(partitions) => Self::Dense(partitions.into_iter().map(DenseReconstruction::reseeded).collect()),
      Self::Sparse(mut partitions) => {
        merge_sparse_edges(&mut partitions, merges)?;
        Self::Sparse(
          partitions
            .into_iter()
            .map(|partition| partition.reconcile_topology(graph, merges))
            .try_collect()?,
        )
      },
    })
  }

  #[must_use]
  pub(crate) fn reconcile_node_states(self, graph: &Graph) -> Self {
    match self {
      Self::Dense(partitions) => Self::Dense(partitions.into_iter().map(DenseReconstruction::reseeded).collect()),
      Self::Sparse(partitions) => Self::Sparse(
        partitions
          .into_iter()
          .map(|partition| partition.reconcile_node_states(graph))
          .collect(),
      ),
    }
  }

  pub(crate) fn estimate_rates(
    self,
    graph: &Graph,
    branch_lengths: &EdgeMap<f64>,
    range_edge: RateRangeEdge,
    cancel: &dyn Cancel,
    log: &dyn LogSink,
  ) -> Result<Self, Report> {
    Ok(match self {
      Self::Dense(partitions) => Self::Dense(
        partitions
          .into_iter()
          .map(|partition| {
            Ok(
              partition
                .with_estimated_rate(graph, branch_lengths, range_edge, cancel, log)?
                .0,
            )
          })
          .collect::<Result<_, Report>>()?,
      ),
      Self::Sparse(partitions) => Self::Sparse(
        partitions
          .into_iter()
          .map(|partition| {
            Ok(
              partition
                .with_estimated_rate(graph, branch_lengths, range_edge, cancel, log)?
                .0,
            )
          })
          .collect::<Result<_, Report>>()?,
      ),
    })
  }

  pub(crate) fn transition_counts(
    &self,
    indices: &[usize],
    graph: &Graph,
    branch_lengths: &EdgeMap<f64>,
  ) -> Result<Vec<MutationCounts>, Report> {
    let partitions = self.iter().collect_vec();
    indices
      .iter()
      .map(|&index| partitions[index].transition_counts(graph, branch_lengths))
      .collect()
  }

  pub(crate) fn set_gtrs(&mut self, gtrs: Vec<(usize, GTR)>) -> Result<(), Report> {
    let mut models = self.lengths_and_gtrs_mut();
    for (index, gtr) in gtrs {
      let Some((_, model_gtr)) = models.get_mut(index) else {
        return make_internal_error!(
          "Cannot set the model of partition {index} of a set with {} partitions",
          models.len()
        );
      };
      **model_gtr = gtr;
    }
    Ok(())
  }

  pub(crate) fn rates(&self) -> Vec<f64> {
    self.iter().map(|partition| partition.gtr().mu()).collect()
  }

  pub(crate) fn set_rates(&mut self, rates: &[f64]) -> Result<(), Report> {
    let mut gtrs = self.lengths_and_gtrs_mut();
    if gtrs.len() != rates.len() {
      return make_internal_error!(
        "Cannot set {} relative rates on a partition set with {} partitions",
        rates.len(),
        gtrs.len()
      );
    }
    izip!(&mut gtrs, rates).try_for_each(|((_, gtr), &rate)| gtr.set_mu(rate))
  }

  pub(crate) fn sparse_mut(&mut self) -> &mut [SparseReconstruction] {
    match self {
      Self::Dense(_) => &mut [],
      Self::Sparse(partitions) => partitions,
    }
  }

  pub(crate) fn lengths_and_gtrs_mut(&mut self) -> Vec<(usize, &mut GTR)> {
    match self {
      Self::Dense(partitions) => partitions
        .iter_mut()
        .map(|partition| (partition.partition.length, &mut partition.gtr))
        .collect(),
      Self::Sparse(partitions) => partitions
        .iter_mut()
        .map(|partition| (partition.partition.length, &mut partition.gtr))
        .collect(),
    }
  }

  #[must_use]
  fn with_total_length(self, total_length: usize) -> Self {
    match self {
      Self::Dense(partitions) => Self::Dense(
        partitions
          .into_iter()
          .map(|partition| partition.with_total_length(total_length))
          .collect(),
      ),
      Self::Sparse(partitions) => Self::Sparse(
        partitions
          .into_iter()
          .map(|partition| partition.with_total_length(total_length))
          .collect(),
      ),
    }
  }
}

pub(crate) fn layouts_or_whole<'a>(
  partitions: impl IntoIterator<Item = (Option<&'a PartitionLayout>, usize)>,
) -> Vec<Cow<'a, PartitionLayout>> {
  partitions
    .into_iter()
    .zip(1..)
    .map(|((layout, length), number)| {
      layout.map_or_else(|| Cow::Owned(PartitionLayout::whole(number, length)), Cow::Borrowed)
    })
    .collect()
}

fn update_each<R>(
  partitions: Vec<R>,
  update: impl Fn(R) -> Result<(R, LogLh), Report>,
) -> Result<(Vec<R>, LogLh), Report> {
  let updated: Vec<(R, LogLh)> = partitions.into_iter().map(update).try_collect()?;
  let log_lh = updated.iter().map(|(_, log_lh)| *log_lh).sum();
  Ok((updated.into_iter().map(|(partition, _)| partition).collect(), log_lh))
}
