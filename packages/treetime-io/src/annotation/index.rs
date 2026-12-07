use crate::annotation::genes::GeneIndex;
use crate::annotation::model::SequenceRegion;
use crate::annotation::rows::{Row, RowKind};
use std::collections::{BTreeMap, BTreeSet};

pub(super) struct Index<'a> {
  pub(super) regions: BTreeMap<&'a str, &'a SequenceRegion>,
  pub(super) circular_without_region: BTreeSet<&'a str>,
  pub(super) features: BTreeMap<String, Vec<&'a Row>>,
  pub(super) genes: GeneIndex<'a>,
}

impl<'a> Index<'a> {
  pub(super) fn new(sequences: &'a [SequenceRegion], rows: &'a [Row]) -> Self {
    let regions: BTreeMap<&str, &SequenceRegion> =
      sequences.iter().map(|region| (region.id.as_str(), region)).collect();
    let circular_without_region = rows
      .iter()
      .filter(|row| row.is_circular_region() && !regions.contains_key(row.sequence.as_str()))
      .map(|row| row.sequence.as_str())
      .collect();
    let features = rows
      .iter()
      .filter(|row| matches!(row.kind, RowKind::Gene | RowKind::Transcript | RowKind::Cds))
      .filter_map(|row| row.attrs.id().map(|id| (id, row)))
      .fold(BTreeMap::<String, Vec<&Row>>::new(), |mut features, (id, row)| {
        features.entry(id).or_default().push(row);
        features
      });
    Self {
      regions,
      circular_without_region,
      features,
      genes: GeneIndex::new(rows),
    }
  }

  pub(super) fn region(&self, sequence: &str) -> Option<&'a SequenceRegion> {
    self.regions.get(sequence).copied()
  }

  pub(super) fn is_circular_without_region(&self, sequence: &str) -> bool {
    self.circular_without_region.contains(sequence)
  }

  pub(super) fn feature(&self, id: &str) -> &[&'a Row] {
    self.features.get(id).map_or(&[], Vec::as_slice)
  }
}
