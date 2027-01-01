use crate::commands::shared::alignment::{PairedAlignment, pair_alignment};
use crate::commands::shared::argument_error::argument_error;
use crate::commands::shared::built_tree::{BuiltInputTree, build_input_tree};
use crate::commands::shared::partition::{PartitionItem, log_partitions, resolve_items};
use crate::commands::shared::share_groups::share_argument_error;
use crate::commands::shared::site_model::SiteModel;
use crate::commands::shared::tree_input::{TreeInput, read_input_tree};
use deser::{Deserialize, Serialize};
use eyre::{Report, WrapErr};
use itertools::{Itertools, izip};
use schemars::JsonSchema;
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use treetime::alphabet::alphabet::{Alphabet, AlphabetName};
use treetime::ancestral::attach::{MissingLeafLimit, complete_alignment_for_leaves};
use treetime::build::build_tree::TreeBuildProvenance;
use treetime::build::samples::Samples;
use treetime::cancel::Cancel;
use treetime::gtr::get_gtr::GtrModel;
use treetime::gtr::model_document::{DocumentModels, DocumentPlans};
use treetime::partition::resolve::{PartitionPlan, RunDefaults};
use treetime::partition::share::{ShareGroup, share_groups};
use treetime::partition::split::SequenceInput;
use treetime::progress::{LogSink, StageSink};
use treetime::progress_info;
use treetime::seq::alignment::{AncestralInput, EdgeSeqInput, LeafSequences, SequenceSource};
use treetime::seq::gap_fill::{GapFill, apply_gap_fill};
use treetime_graph::graph::Graph;
use treetime_graph::key_map::{EdgeMap, NodeMap};
use treetime_graph::merge_by_name::MergedGraph;
use treetime_graph::node_names::NodeNames;
use treetime_graph::scope::EdgeScopes;
use treetime_io::fasta::{FastaRecord, fasta_read_file};
use treetime_io::nwk::{NewickDialect, NwkParse};
use treetime_io::tree::segment_trees_read_files;
use treetime_schema::schema_defaults;
use treetime_utils::error::report_to_string;
use treetime_utils::fmt::string::counted;
use treetime_utils::make_internal_error;

pub(crate) fn read_tree_input_and_sources(
  source: &TreeSource<'_>,
  sequences: &SequenceInputs,
  model: &GtrModel,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<(TreeAndSources, Option<Arc<EdgeScopes>>), Report> {
  if let TreeInput::Segments(paths) = source.input {
    let (tree_and_sources, scopes) =
      read_segment_trees_and_sources(paths, source.newick_dialect, sequences, model, cancel, stages, log)?;
    return Ok((tree_and_sources, Some(scopes)));
  }
  let InputTree {
    tree,
    records,
    tree_build,
    partitions: built_partitions,
  } = read_tree_and_records(source, sequences, model, cancel, stages, log)?;
  let SequenceSources {
    alignments,
    partitions,
    share_groups,
  } = sequences.read_partitions(records, built_partitions, model, &tree.graph, &tree.names, log)?;
  Ok((
    TreeAndSources {
      tree,
      tree_build,
      sources: alignments,
      partitions,
      share_groups,
    },
    None,
  ))
}

pub(crate) fn read_tree_and_records(
  source: &TreeSource<'_>,
  sequences: &SequenceInputs,
  model: &GtrModel,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<InputTree, Report> {
  cancel.check()?;
  stages.report("Reading input", 0.0, "");
  match source.input {
    TreeInput::Tree(path) => Ok(InputTree {
      tree: read_input_tree(path, source.newick_dialect, log)?,
      records: sequences.read_records()?,
      tree_build: None,
      partitions: None,
    }),
    TreeInput::Build(build) => {
      let BuiltInputTree {
        tree,
        provenance,
        records,
        partitions,
      } = build_input_tree(build, sequences, model, source, cancel, stages, log)?;
      Ok(InputTree {
        tree,
        records,
        tree_build: Some(provenance),
        partitions,
      })
    },
    TreeInput::Segments(_) => make_internal_error!("Segment trees reached the reader of a single tree"),
  }
}

pub(crate) fn read_segment_trees_and_sources(
  trees: &[PathBuf],
  newick_dialect: NewickDialect,
  sequences: &SequenceInputs,
  model: &GtrModel,
  cancel: &dyn Cancel,
  stages: &dyn StageSink,
  log: &dyn LogSink,
) -> Result<(TreeAndSources, Arc<EdgeScopes>), Report> {
  cancel.check()?;
  stages.report("Reading input", 0.0, "");
  let MergedGraph {
    graph,
    names,
    branch_lengths,
    scopes,
    pass_through,
  } = segment_trees_read_files(trees, newick_dialect)?;
  progress_info!(
    log,
    "Merged {} segment trees into a graph of {} nodes; inserted {} nodes that a segment passes through, and left {} edges whose other segments disagree on the path and {} edges whose path holds a node the segment has elsewhere",
    trees.len(),
    graph.num_nodes(),
    pass_through.inserted_nodes,
    pass_through.ambiguous_edges,
    pass_through.conflicting_edges
  );
  let SequenceSources {
    alignments,
    partitions,
    share_groups,
  } = sequences.read_partitions(sequences.read_records()?, None, model, &graph, &names, log)?;
  let tree = NwkParse {
    graph,
    names,
    unnamed_nodes: BTreeSet::new(),
    branch_lengths,
    duplicate_names: vec![],
  };
  Ok((
    TreeAndSources {
      tree,
      tree_build: None,
      sources: alignments,
      partitions,
      share_groups,
    },
    Arc::new(scopes),
  ))
}

pub(crate) fn ancestral_input(
  graph: Graph,
  branch_lengths: EdgeMap<Option<f64>>,
  sequences: SequenceInput,
  scopes: Option<Arc<EdgeScopes>>,
) -> AncestralInput {
  let edges = branch_lengths
    .into_iter()
    .map(|(key, branch_length)| (key, EdgeSeqInput { branch_length }))
    .collect();
  AncestralInput {
    graph,
    edges,
    sequences,
    scopes,
  }
}

#[derive(Debug, Clone, Default, JsonSchema, Serialize, Deserialize)]
#[schemars(default, deny_unknown_fields)]
#[schemars(transform = schema_defaults::<Self>)]
#[deser(default, deny_unknown_fields)]
#[cfg_attr(feature = "clap", derive(clap::Args))]
pub struct MissingSequenceArgs {
  /// Treat tree tips that have no sequence in the alignment as fully ambiguous (missing data) instead of aborting.
  ///
  /// Without this flag the run aborts when more than one third of the tips lack a sequence, because the alignment may
  /// not belong to the tree. Useful for per-CDS translations, where some samples have no peptide for a given CDS.
  #[cfg_attr(feature = "clap", clap(long, hide_short_help = true, help_heading = "Input data"))]
  pub allow_missing_sequences: bool,
}

pub fn missing_leaf_limit(allow_missing_sequences: bool) -> MissingLeafLimit {
  MissingLeafLimit {
    ignored: allow_missing_sequences,
  }
}

#[derive(Debug, Clone)]
pub(crate) struct SequenceInputs {
  pub(crate) alignments: Vec<PathBuf>,
  pub(crate) items: Vec<PartitionItem>,
  pub(crate) document: Option<Arc<DocumentModels>>,
  pub(crate) alphabet: Option<AlphabetName>,
  pub(crate) gap_fill: GapFill,
  pub(crate) missing_leaves: MissingLeafLimit,
  pub(crate) site_model: SiteModel,
}

impl SequenceInputs {
  pub(crate) fn read_records(&self) -> Result<AlignmentRecords, Report> {
    let alphabet = self.sequence_alphabet()?;
    let files = self.read_files(&alphabet)?;
    Ok(AlignmentRecords {
      alphabet,
      content: AlignmentContent::Read(files),
    })
  }

  pub(crate) fn sequence_alphabet(&self) -> Result<Alphabet, Report> {
    Alphabet::new(self.alphabet.unwrap_or_default())
  }

  pub(crate) fn read_files(&self, alphabet: &Alphabet) -> Result<Vec<Vec<FastaRecord>>, Report> {
    self
      .alignments
      .iter()
      .map(|path| read_alignment_records(path, alphabet, Some(self.gap_fill)))
      .try_collect()
  }

  pub(crate) fn read(
    &self,
    records: AlignmentRecords,
    graph: &Graph,
    names: &NodeNames,
    log: &dyn LogSink,
  ) -> Result<Vec<AlignmentSource>, Report> {
    let AlignmentRecords { alphabet, content } = records;
    let files = match content {
      AlignmentContent::Read(files) => files,
      AlignmentContent::Encoded(encoded) => {
        let [path] = self.alignments.as_slice() else {
          return make_internal_error!(
            "The samples of one alignment file reached a run of {}",
            counted(self.alignments.len(), "alignment file")
          );
        };
        return Ok(vec![sampled_source(path, encoded, &alphabet, graph, names)]);
      },
    };
    let settings = SourceSettings {
      alphabet: &alphabet,
      missing_leaves: self.missing_leaves,
    };
    izip!(&self.alignments, files)
      .map(|(path, records)| read_sequence_source(path, records, &settings, graph, names, log))
      .collect()
  }

  pub(crate) fn with_document(&self, document: &Arc<DocumentModels>) -> Self {
    Self {
      document: Some(Arc::clone(document)),
      ..self.clone()
    }
  }

  pub(crate) fn has_partition_rules(&self) -> bool {
    self.items.iter().any(|item| item.rules.is_some())
  }

  pub(crate) fn read_partitions(
    &self,
    records: AlignmentRecords,
    built_partitions: Option<Vec<PartitionPlan>>,
    model: &GtrModel,
    graph: &Graph,
    names: &NodeNames,
    log: &dyn LogSink,
  ) -> Result<SequenceSources, Report> {
    let alignments = self.read(records, graph, names, log)?;
    let lengths = alignments.iter().map(|alignment| alignment.source.length).collect_vec();
    let (partitions, share_groups) = if let Some(document) = &self.document {
      let labels = self.items.iter().map(|item| item.label.clone()).collect_vec();
      let DocumentPlans { plans, share_groups } = document
        .partition_plans(&labels, &lengths, self.alphabet)
        .map_err(|report| argument_error(&["model_file", "alignment"], report_to_string(&report)))?;
      (plans, share_groups)
    } else if let Some(partitions) = built_partitions {
      let share_groups = share_groups(&self.site_model.shared_params, &partitions).map_err(share_argument_error)?;
      (partitions, share_groups)
    } else {
      let run = RunDefaults {
        model: model.clone(),
        alphabet: self.alphabet,
      };
      let partitions = resolve_items(&self.items, &lengths, &run, log)?;
      let share_groups = share_groups(&self.site_model.shared_params, &partitions).map_err(share_argument_error)?;
      (partitions, share_groups)
    };
    let sources = alignments.iter().map(|alignment| &alignment.source).collect_vec();
    log_partitions(&partitions, &share_groups, &sources, graph, log)?;
    Ok(SequenceSources {
      alignments,
      partitions,
      share_groups,
    })
  }
}

pub(crate) struct TreeAndSources {
  pub(crate) tree: NwkParse,
  pub(crate) tree_build: Option<TreeBuildProvenance>,
  pub(crate) sources: Vec<AlignmentSource>,
  pub(crate) partitions: Vec<PartitionPlan>,
  pub(crate) share_groups: Vec<ShareGroup>,
}

pub(crate) struct InputTree {
  pub(crate) tree: NwkParse,
  pub(crate) records: AlignmentRecords,
  pub(crate) tree_build: Option<TreeBuildProvenance>,
  pub(crate) partitions: Option<Vec<PartitionPlan>>,
}

pub(crate) struct TreeSource<'a> {
  pub(crate) input: &'a TreeInput,
  pub(crate) newick_dialect: NewickDialect,
  pub(crate) seed: u64,
  pub(crate) inferred_tree: Option<&'a Path>,
}

pub(crate) struct AlignmentRecords {
  pub(crate) alphabet: Alphabet,
  pub(crate) content: AlignmentContent,
}

pub(crate) enum AlignmentContent {
  Read(Vec<Vec<FastaRecord>>),
  Encoded(EncodedAlignment),
}

pub(crate) struct SequenceSources {
  pub(crate) alignments: Vec<AlignmentSource>,
  pub(crate) partitions: Vec<PartitionPlan>,
  pub(crate) share_groups: Vec<ShareGroup>,
}

fn read_sequence_source(
  path: &Path,
  records: Vec<FastaRecord>,
  settings: &SourceSettings<'_>,
  graph: &Graph,
  names: &NodeNames,
  log: &dyn LogSink,
) -> Result<AlignmentSource, Report> {
  let alphabet = settings.alphabet;
  let n_records = records.len();
  let PairedAlignment { mut sequences, descs } = pair_alignment(records, path, graph, names, log);
  let in_file = || format!("In alignment '{}'", path.display());
  let length = sequences.common_length().wrap_err_with(in_file)?;
  complete_alignment_for_leaves(
    graph,
    &mut sequences.nodes,
    length,
    alphabet,
    settings.missing_leaves,
    &format!("alignment '{}'", path.display()),
    log,
  )
  .wrap_err_with(in_file)?;
  let mask = sequences.mask(length, alphabet);
  Ok(AlignmentSource {
    source: SequenceSource {
      path: path.to_path_buf(),
      alphabet: alphabet.clone(),
      length,
      nodes: sequences.nodes,
      mask,
      samples: None,
    },
    descs,
    n_records,
  })
}

fn sampled_source(
  path: &Path,
  encoded: EncodedAlignment,
  alphabet: &Alphabet,
  graph: &Graph,
  names: &NodeNames,
) -> AlignmentSource {
  let EncodedAlignment {
    samples,
    descs,
    n_records,
  } = encoded;
  let descs = graph
    .get_leaves()
    .map(|leaf| (leaf.key(), descs.get(&names[leaf.key()]).cloned()))
    .collect();
  AlignmentSource {
    source: SequenceSource {
      path: path.to_path_buf(),
      alphabet: alphabet.clone(),
      length: samples.length(),
      nodes: LeafSequences::new(graph, names, NodeMap::new(), vec![]).nodes,
      mask: samples.mask(),
      samples: Some(Arc::new(samples)),
    },
    descs,
    n_records,
  }
}

pub(crate) struct EncodedAlignment {
  pub(crate) samples: Samples,
  pub(crate) descs: BTreeMap<String, String>,
  pub(crate) n_records: usize,
}

pub(crate) fn read_alignment_records(
  path: &Path,
  alphabet: &Alphabet,
  gap_fill: Option<GapFill>,
) -> Result<Vec<FastaRecord>, Report> {
  let mut records = fasta_read_file(path, alphabet)?;
  if let Some(gap_fill) = gap_fill {
    for record in &mut records {
      apply_gap_fill(&mut record.seq, gap_fill, alphabet.gap(), alphabet.unknown());
    }
  }
  Ok(records)
}

struct SourceSettings<'a> {
  alphabet: &'a Alphabet,
  missing_leaves: MissingLeafLimit,
}

pub(crate) struct AlignmentSource {
  pub(crate) source: SequenceSource,
  pub(crate) descs: NodeMap<Option<String>>,
  pub(crate) n_records: usize,
}
