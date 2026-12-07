use crate::commands::shared::argument_error::argument_error;
use crate::commands::shared::dependent_settings::check_applies;
use deser::{Deserialize, Serialize};
use eyre::Report;
use itertools::{Itertools, izip};
use maplit::btreeset;
use schemars::JsonSchema;
use std::cmp::Reverse;
use std::collections::BTreeSet;
use std::path::PathBuf;
use treetime::alphabet::alphabet::AlphabetName;
use treetime::gtr::get_gtr::GtrModel;
use treetime::partition::resolve::PartitionEntry;
use treetime::partition::rules::CodonPosition;
use treetime::partition::sites::site_ranges_from_columns;
use treetime::progress::{LogSink, RunWarning, RunWarningKind};
use treetime_io::gff::{GffCdsAnnotation, GffCdsFeature, GffStrand};
use treetime_utils::fmt::string::{counted, name_list};
use treetime_utils::o;

const NONCODING: &str = "noncoding";

pub fn check_scheme_arguments(args: &SchemeArguments<'_>) -> Result<(), Report> {
  let scheme = args.partition_by;
  let scheme_given = scheme.is_some();
  let annotation_given = !args.annotation.is_empty();
  match args.translations {
    None => check_applies("annotation", annotation_given, "partition_by", scheme_given, || {
      o!("applies only with --partition-by codon-positions or genes, which read the CDSs of each alignment from it")
    })?,
    Some(translations) => check_applies(
      "annotation",
      annotation_given,
      "partition_by",
      scheme_given || translations,
      || {
        o!(
          "applies only with --partition-by codon-positions or genes, which read the CDSs of each alignment from it, \
           or with --translations"
        )
      },
    )?,
  }

  let Some(scheme) = scheme else {
    return Ok(());
  };
  if args.alignments == 0 {
    return Err(argument_error(
      &["partition_by", "alignment"],
      "--partition-by needs at least one --alignment file, whose sites it puts into partitions",
    ));
  }
  if let Some(alphabet) = args.alphabet.filter(|alphabet| *alphabet != AlphabetName::Nuc) {
    return Err(argument_error(
      &["partition_by", "alphabet"],
      format!(
        "--partition-by needs the alphabet nuc, because CDS positions are nucleotide positions, but the alphabet is \
         {alphabet}"
      ),
    ));
  }
  if args.annotation.len() != args.alignments {
    return Err(argument_error(
      &["annotation", "partition_by", "alignment"],
      format!(
        "--partition-by {} needs one --annotation file per --alignment file, matched in list order, but the run has \
         {} and {}",
        scheme.value_name(),
        counted(args.alignments, "--alignment file"),
        counted(args.annotation.len(), "--annotation file")
      ),
    ));
  }
  Ok(())
}

pub struct SchemeArguments<'a> {
  pub partition_by: Option<PartitionScheme>,
  pub annotation: &'a [PathBuf],
  pub alignments: usize,
  pub alphabet: Option<AlphabetName>,
  pub translations: Option<bool>,
}

#[derive(Copy, Debug, Clone, PartialEq, Eq, JsonSchema, Serialize, Deserialize)]
#[cfg_attr(feature = "clap", derive(clap::ValueEnum))]
#[schemars(rename_all = "kebab-case")]
#[deser(rename_all = "kebab-case")]
pub enum PartitionScheme {
  /// Codon positions 1, 2 and 3 of every CDS of `--annotation` as the partitions `cp1`, `cp2` and `cp3`, and the
  /// other sites as `noncoding`
  CodonPositions,
  /// One partition per CDS of `--annotation`, named by the CDS, and the other sites as `noncoding`
  Genes,
}

impl PartitionScheme {
  pub const fn value_name(self) -> &'static str {
    match self {
      Self::CodonPositions => "codon-positions",
      Self::Genes => "genes",
    }
  }
}

pub fn codon_position_entries(
  alignments: &[AnnotatedAlignment<'_>],
  model: &GtrModel,
  log: &dyn LogSink,
) -> Result<Vec<PartitionEntry>, Report> {
  let n_alignments = alignments.len();
  let entries = alignments
    .iter()
    .zip(1..)
    .map(|(alignment, number)| {
      let owners = owned_sites(alignment, number)?;
      warn_cdses_without_sites(&owners, number, n_alignments, log);
      let groups = izip!(1.., CodonPosition::ALL)
        .map(|(position, codon_position)| {
          let columns = owners
            .sites
            .iter()
            .enumerate()
            .filter(|(_, owner)| owner.is_some_and(|owner| owner.codon_position == position))
            .map(|(column, _)| column)
            .collect::<BTreeSet<usize>>();
          (format!("cp{position}"), columns, btreeset! {codon_position})
        })
        .collect_vec();
      Ok(scheme_entries(
        groups,
        owners.has_noncoding(),
        number,
        n_alignments,
        model,
      ))
    })
    .collect::<Result<Vec<_>, Report>>()?
    .concat();
  check_scheme_entries(&entries)?;
  Ok(entries)
}

pub fn gene_entries(
  alignments: &[AnnotatedAlignment<'_>],
  model: &GtrModel,
  log: &dyn LogSink,
) -> Result<Vec<PartitionEntry>, Report> {
  let n_alignments = alignments.len();
  let entries = alignments
    .iter()
    .zip(1..)
    .map(|(alignment, number)| {
      let owners = owned_sites(alignment, number)?;
      warn_cdses_without_sites(&owners, number, n_alignments, log);
      let groups = owners
        .sites
        .iter()
        .enumerate()
        .filter_map(|(column, owner)| owner.map(|owner| (owner.cds, column)))
        .into_group_map()
        .into_iter()
        .map(|(cds, columns)| {
          (
            owners.ranked[cds].label.clone(),
            columns.into_iter().collect::<BTreeSet<usize>>(),
            whole_codons(),
          )
        })
        .sorted_by_key(|(_, columns, _)| columns.first().copied())
        .collect_vec();
      Ok(scheme_entries(
        groups,
        owners.has_noncoding(),
        number,
        n_alignments,
        model,
      ))
    })
    .collect::<Result<Vec<_>, Report>>()?
    .concat();
  check_scheme_entries(&entries)?;
  Ok(entries)
}

fn scheme_entries(
  groups: Vec<(String, BTreeSet<usize>, BTreeSet<CodonPosition>)>,
  noncoding: bool,
  alignment: usize,
  n_alignments: usize,
  model: &GtrModel,
) -> Vec<PartitionEntry> {
  let explicit =
    groups
      .into_iter()
      .filter(|(_, columns, _)| !columns.is_empty())
      .map(|(name, columns, codon_positions)| PartitionEntry {
        name: Some(entry_name(&name, alignment, n_alignments)),
        alignment: Some(alignment),
        sites: Some(site_ranges_from_columns(&columns)),
        model: model.clone(),
        codon_positions: Some(codon_positions),
      });
  let rest = noncoding.then(|| PartitionEntry {
    name: Some(entry_name(NONCODING, alignment, n_alignments)),
    alignment: Some(alignment),
    sites: None,
    model: model.clone(),
    codon_positions: Some(whole_codons()),
  });
  explicit.chain(rest).collect()
}

fn whole_codons() -> BTreeSet<CodonPosition> {
  CodonPosition::ALL.into_iter().collect()
}

fn check_scheme_entries(entries: &[PartitionEntry]) -> Result<(), Report> {
  if entries.len() >= 2 {
    return Ok(());
  }
  let names = entries
    .iter()
    .filter_map(|entry| entry.name.as_deref())
    .map(|name| format!(" ('{name}')"))
    .join("");
  Err(argument_error(
    &["partition_by"],
    format!(
      "--partition-by makes only {}{names} over all --alignment files, but a partition scheme needs at least two \
       partitions",
      counted(entries.len(), "partition")
    ),
  ))
}

fn owned_sites<'a>(alignment: &AnnotatedAlignment<'a>, number: usize) -> Result<SiteOwners<'a>, Report> {
  check_annotation(alignment, number)?;
  let ranked = alignment
    .annotation
    .features
    .iter()
    .sorted_by_key(|cds| (Reverse(cds.coding_length()), first_site(cds), cds.label.clone()))
    .collect_vec();
  let sites = ranked.iter().enumerate().fold(
    vec![None; alignment.length],
    |mut sites: Vec<Option<SiteOwner>>, (cds, feature)| {
      for segment in &feature.segments {
        for site in segment.start..=segment.end {
          let owner = &mut sites[site - 1];
          if owner.is_none() {
            *owner = Some(SiteOwner {
              cds,
              codon_position: codon_position(feature.strand, segment.start, segment.end, segment.phase.offset(), site),
            });
          }
        }
      }
      sites
    },
  );
  Ok(SiteOwners { ranked, sites })
}

pub const fn codon_position(strand: GffStrand, start: usize, end: usize, phase: usize, site: usize) -> usize {
  let from_five_prime = match strand {
    GffStrand::Forward => site - start,
    GffStrand::Reverse => end - site,
  };
  (from_five_prime + 3 - phase) % 3 + 1
}

fn first_site(cds: &GffCdsFeature) -> usize {
  cds
    .segments
    .iter()
    .map(|segment| segment.start)
    .min()
    .unwrap_or(usize::MAX)
}

#[cfg_attr(
  dylint_lib = "custom",
  expect(
    error_dropped_by_pattern,
    reason = "`exactly_one` fails only on the count of sequence IDs, which the message lists"
  )
)]
fn check_annotation(alignment: &AnnotatedAlignment<'_>, number: usize) -> Result<(), Report> {
  let settings = ["annotation", "alignment"];
  let length = alignment.length;
  let seqids = alignment
    .annotation
    .features
    .iter()
    .map(|cds| cds.seqid.as_str())
    .collect::<BTreeSet<&str>>();
  let seqid = match seqids.iter().exactly_one() {
    Ok(seqid) => *seqid,
    Err(_) => {
      return Err(argument_error(
        &settings,
        format!(
          "The annotation of alignment {number} places its CDSs on the sequences {}, but one annotation must describe \
           the positions of one alignment, so all its CDSs need the same sequence ID",
          seqids.iter().map(|seqid| format!("'{seqid}'")).join(", ")
        ),
      ));
    },
  };

  let regions = alignment
    .annotation
    .sequence_regions
    .iter()
    .filter(|region| region.seqid == seqid)
    .collect_vec();
  if regions.is_empty() {
    return Err(argument_error(
      &settings,
      format!(
        "The annotation of alignment {number} has no ##sequence-region line for the sequence '{seqid}': TreeTime \
         needs '##sequence-region {seqid} 1 {length}' to check that the annotation positions are the {length} columns \
         of the alignment"
      ),
    ));
  }
  if let Some(region) = regions.iter().find(|region| region.start != 1 || region.end != length) {
    return Err(argument_error(
      &settings,
      format!(
        "The annotation of alignment {number} gives the sequence '{seqid}' the region {}-{}, but the alignment has \
         {length} columns: annotation positions are alignment columns only for an alignment on that reference, \
         without insertion columns, so the region must run from 1 to {length}",
        region.start, region.end
      ),
    ));
  }
  if let Some((cds, end)) = alignment
    .annotation
    .features
    .iter()
    .flat_map(|cds| cds.segments.iter().map(move |segment| (cds, segment.end)))
    .find(|&(_, end)| end > length)
  {
    return Err(argument_error(
      &settings,
      format!(
        "The annotation of alignment {number} has CDS '{}' with a segment that ends at position {end}, after the \
         last column {length} of the alignment",
        cds.label
      ),
    ));
  }
  Ok(())
}

pub struct AnnotatedAlignment<'a> {
  pub length: usize,
  pub annotation: &'a GffCdsAnnotation,
}

fn warn_cdses_without_sites(owners: &SiteOwners<'_>, number: usize, n_alignments: usize, log: &dyn LogSink) {
  let with_sites = owners
    .sites
    .iter()
    .flatten()
    .map(|owner| owner.cds)
    .collect::<BTreeSet<usize>>();
  let names = owners
    .ranked
    .iter()
    .enumerate()
    .filter(|(cds, _)| !with_sites.contains(cds))
    .map(|(_, cds)| entry_name(&cds.label, number, n_alignments))
    .sorted()
    .collect_vec();
  if names.is_empty() {
    return;
  }
  log.warning(&RunWarning {
    kind: RunWarningKind::CdsWithoutPartitionSites,
    message: format!(
      "--partition-by makes no partition for CDS {}: each of their sites is also covered by a longer CDS, and the \
       longest CDS that covers a site owns it.",
      name_list(&names)
    ),
    names,
  });
}

fn entry_name(name: &str, alignment: usize, n_alignments: usize) -> String {
  if n_alignments > 1 {
    format!("{alignment}/{name}")
  } else {
    name.to_owned()
  }
}

struct SiteOwners<'a> {
  ranked: Vec<&'a GffCdsFeature>,
  sites: Vec<Option<SiteOwner>>,
}

impl SiteOwners<'_> {
  fn has_noncoding(&self) -> bool {
    self.sites.iter().any(Option::is_none)
  }
}

#[derive(Clone, Copy, Debug)]
struct SiteOwner {
  cds: usize,
  codon_position: usize,
}
