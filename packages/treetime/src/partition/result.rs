use crate::alphabet::alphabet::Alphabet;
use crate::gtr::get_gtr::GtrModelName;
use crate::gtr::gtr::GTR;
use crate::partition::resolve::PartitionLayout;
use crate::partition::sites::{SiteRange, site_ranges_from_columns};
use crate::partition::split::AlignmentInfo;
use crate::seq::mutation::{Mutation, MutationEvent, SequenceMutations, Sub, edge_state_change_counts};
use crate::seq::sink::AmbiguousSites;
use eyre::Report;
use itertools::Itertools;
use std::collections::{BTreeMap, BTreeSet};
use std::path::PathBuf;
use treetime_graph::edge::GraphEdgeKey;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_primitives::{LogLh, Seq};
use treetime_utils::interval::range::range_contains;
use treetime_utils::make_internal_error;

#[derive(Clone, Debug)]
pub struct PartitionResult {
  pub number: usize,
  pub name: Option<String>,
  pub alignment: usize,
  pub sites: usize,
  pub site_ranges: Vec<SiteRange>,
  pub model_name: GtrModelName,
  pub model: Option<GTR>,
  pub log_lh: Option<LogLh>,
}

impl PartitionResult {
  pub(crate) fn new(
    layout: &PartitionLayout,
    model_name: GtrModelName,
    model: Option<GTR>,
    log_lh: Option<LogLh>,
  ) -> Self {
    Self {
      number: layout.number,
      name: layout.name.clone(),
      alignment: layout.alignment,
      sites: layout.columns.len(),
      site_ranges: site_ranges_from_columns(&layout.columns.iter().copied().collect::<BTreeSet<_>>()),
      model_name,
      model,
      log_lh,
    }
  }
}

pub(crate) fn alignment_results(
  alignments: Vec<AlignmentInfo>,
  outcomes: Vec<AlignmentOutcome>,
) -> Result<Vec<AlignmentResult>, Report> {
  let mut by_alignment = BTreeMap::new();
  for outcome in outcomes {
    let alignment = outcome.alignment;
    if by_alignment.insert(alignment, outcome).is_some() {
      return make_internal_error!("Alignment {alignment} has two results");
    }
  }
  alignments
    .into_iter()
    .map(|info| {
      let Some(AlignmentOutcome {
        indel_rate, sequences, ..
      }) = by_alignment.remove(&info.number)
      else {
        return make_internal_error!("Alignment {} has no result", info.number);
      };
      let AlignmentInfo {
        number,
        path,
        alphabet,
        length,
        mask,
      } = info;
      Ok(AlignmentResult {
        number,
        path,
        alphabet,
        length,
        mask,
        indel_rate,
        sequences,
      })
    })
    .collect()
}

#[derive(Clone, Debug)]
pub struct AlignmentResult {
  pub number: usize,
  pub path: PathBuf,
  pub alphabet: Alphabet,
  pub length: usize,
  pub mask: Vec<bool>,
  pub indel_rate: Option<f64>,
  pub sequences: Option<AlignmentSequences>,
}

pub(crate) struct AlignmentOutcome {
  pub(crate) alignment: usize,
  pub(crate) indel_rate: Option<f64>,
  pub(crate) sequences: Option<AlignmentSequences>,
}

#[derive(Clone, Debug)]
pub struct AlignmentSequences {
  pub root_sequence: Seq,
  pub edge_mutations: EdgeMap<Vec<Mutation>>,
  pub edge_mutation_counts: EdgeMap<usize>,
  /// Present for deterministic sparse histories. Tips with no overlays are omitted.
  pub tip_observations: Option<NodeMap<TipObservations>>,
}

/// Zero-based alignment coordinates. Ranges are half-open.
#[derive(Clone, Debug, Default)]
pub struct TipObservations {
  pub unknown: Vec<(usize, usize)>,
  pub gaps: Vec<(usize, usize)>,
  pub ambiguous: AmbiguousSites,
  /// Inferred changes replaced by an observed symbol in the reported calls.
  pub masked_substitutions: Vec<Sub>,
}

impl AlignmentSequences {
  /// Recover the deterministic history independently of the reporting flags.
  /// Dense and sampled results do not provide a separate inferred history.
  pub fn inferred_substitutions(
    &self,
    graph: &Graph,
    edge: GraphEdgeKey,
  ) -> Result<impl Iterator<Item = &Sub> + '_, Report> {
    let Some(tips) = &self.tip_observations else {
      return make_internal_error!("This output has no separate sparse history");
    };
    let tip = tips.get(graph.edge_endpoints(edge)?.1);
    let Some(calls) = self.edge_mutations.get(edge) else {
      return make_internal_error!("No output for edge {edge}");
    };
    let inferred = calls.iter().filter_map(move |m| {
      let MutationEvent::Substitution(sub) = &m.event else {
        return None;
      };
      if let Some(obs) = tip
        && (range_contains(&obs.unknown, sub.pos()) || obs.ambiguous.get(&sub.pos()) == Some(&sub.qry()))
      {
        return None;
      }
      Some(sub)
    });
    Ok(
      inferred.merge_by(tip.into_iter().flat_map(|obs| &obs.masked_substitutions), |a, b| {
        a.pos() < b.pos()
      }),
    )
  }

  pub(crate) fn new(mutations: SequenceMutations, alphabet: &Alphabet) -> Result<Self, Report> {
    let SequenceMutations {
      root_sequence,
      edge_mutations,
    } = mutations;
    let edge_mutation_counts = edge_state_change_counts(&edge_mutations, alphabet)?;
    Ok(Self {
      root_sequence,
      edge_mutations,
      edge_mutation_counts,
      tip_observations: None,
    })
  }
}
