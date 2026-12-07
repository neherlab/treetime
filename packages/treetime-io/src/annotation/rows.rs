use crate::annotation::model::{Phase, SequenceRegion, Strand};
use eyre::{Report, WrapErr};
use itertools::Itertools;
use noodles_gff::directive_buf::key::{FASTA, SEQUENCE_REGION};
use noodles_gff::directive_buf::value;
use noodles_gff::feature::record;
use noodles_gff::record::attributes::field::Value;
use noodles_gff::{Line, Record};
use std::collections::BTreeMap;
use std::str::from_utf8;
use treetime_utils::make_error;

const NAME_ATTRS: &[&str] = &[
  "Name",
  "name",
  "Alias",
  "alias",
  "standard_name",
  "old-name",
  "Gene",
  "gene",
  "gene_name",
  "locus_tag",
  "product",
  "gene_synonym",
  "gb-synonym",
  "acronym",
  "gb-acronym",
  "protein_id",
  "ID",
];

const GFF3_FIX: &str = "use the GFF3 file of the same record";

pub(super) fn read_rows(contents: &str) -> Result<Rows, Report> {
  check_not_genbank(contents)?;
  let mut rows = Rows::default();
  for (index, text) in contents.lines().enumerate() {
    let line_no = index + 1;
    if text.trim().is_empty() {
      continue;
    }
    check_not_gtf(text, line_no)?;
    let line = read_gff_line(text, line_no)?;
    if let Some(directive) = line.as_directive() {
      let key: &[u8] = directive.key();
      if key == FASTA {
        break;
      }
      if key == SEQUENCE_REGION {
        rows
          .directives
          .push(parse_sequence_region(directive.value().map(|value| &**value), line_no)?);
      }
      continue;
    }
    if let Some(gff_row) = line.as_record() {
      let gff_row = gff_row.wrap_err_with(|| format!("Invalid GFF3 line {line_no}"))?;
      if let Some(row) = parse_row(&gff_row, line_no)? {
        rows.rows.push(row);
      }
    }
  }
  Ok(rows)
}

pub(super) fn group_rows_by_id<'a>(rows: impl IntoIterator<Item = &'a Row>) -> Vec<Vec<&'a Row>> {
  let mut groups: Vec<Vec<&Row>> = vec![];
  let mut by_id = BTreeMap::<String, usize>::new();
  for row in rows {
    let Some(id) = row.attrs.id() else {
      groups.push(vec![row]);
      continue;
    };
    if let Some(&group) = by_id.get(&id) {
      groups[group].push(row);
    } else {
      by_id.insert(id, groups.len());
      groups.push(vec![row]);
    }
  }
  groups
}

#[derive(Clone, Debug, Default)]
pub(super) struct Rows {
  pub(super) directives: Vec<SequenceRegion>,
  pub(super) rows: Vec<Row>,
}

#[derive(Clone, Debug)]
pub(super) struct Row {
  pub(super) line: usize,
  pub(super) sequence: String,
  pub(super) kind: RowKind,
  pub(super) start: usize,
  pub(super) end: usize,
  pub(super) strand: Option<Strand>,
  pub(super) phase: Option<Phase>,
  pub(super) attrs: Attributes,
}

impl Row {
  pub(super) const fn length(&self) -> usize {
    self.end - self.start + 1
  }

  pub(super) fn is_circular_region(&self) -> bool {
    self.kind == RowKind::Region && self.attrs.is_true("Is_circular")
  }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum RowKind {
  Region,
  Gene,
  Transcript,
  Cds,
  Peptide,
}

#[derive(Clone, Debug, Default)]
pub(super) struct Attributes {
  values: BTreeMap<String, Vec<String>>,
}

impl Attributes {
  pub(super) fn text(&self, tag: &str) -> Option<&str> {
    self
      .values
      .get(tag)
      .and_then(|values| values.first())
      .map(String::as_str)
      .filter(|value| !value.is_empty())
  }

  pub(super) fn texts(&self, tag: &str) -> &[String] {
    self.values.get(tag).map_or(&[], Vec::as_slice)
  }

  pub(super) fn name(&self) -> Option<String> {
    NAME_ATTRS.iter().find_map(|tag| self.text(tag)).map(ToOwned::to_owned)
  }

  pub(super) fn id(&self) -> Option<String> {
    self.text("ID").map(ToOwned::to_owned)
  }

  pub(super) fn parents(&self) -> Vec<String> {
    self
      .texts("Parent")
      .iter()
      .flat_map(|text| text.split(','))
      .map(clean_text)
      .filter(|parent| !parent.is_empty())
      .map(ToOwned::to_owned)
      .unique()
      .collect()
  }

  pub(super) fn is_true(&self, tag: &str) -> bool {
    self.texts(tag).iter().any(|value| value.eq_ignore_ascii_case("true"))
  }

  pub(super) fn has(&self, tag: &str) -> bool {
    self.values.contains_key(tag)
  }
}

fn check_not_genbank(contents: &str) -> Result<(), Report> {
  let first = contents
    .lines()
    .map(str::trim_start)
    .find(|line| !line.is_empty() && !line.starts_with('#'));
  if first.is_some_and(|line| line.starts_with("LOCUS")) {
    return make_error!(
      "The annotation is a GenBank flat file (its first line starts with 'LOCUS'), and TreeTime reads annotations in \
       GFF3: {GFF3_FIX}"
    );
  }
  Ok(())
}

fn check_not_gtf(text: &str, line_no: usize) -> Result<(), Report> {
  if text.starts_with('#') {
    return Ok(());
  }
  let Some(column) = text.split('\t').nth(8) else {
    return Ok(());
  };
  let first_field = column.split(';').map(str::trim).find(|field| !field.is_empty());
  let is_gtf = first_field.is_some_and(|field| {
    !field.contains('=')
      && field
        .split_once(char::is_whitespace)
        .is_some_and(|(_, value)| value.trim_start().starts_with('"'))
  });
  if is_gtf {
    return make_error!(
      "The annotation is a GTF file (GFF3 line {line_no} has attributes in the form 'key \"value\";'), and TreeTime \
       reads annotations in GFF3: {GFF3_FIX}"
    );
  }
  Ok(())
}

fn read_gff_line(text: &str, line_no: usize) -> Result<Line, Report> {
  let mut reader = noodles_gff::io::Reader::new(text.as_bytes());
  let mut line = Line::default();
  reader
    .read_line(&mut line)
    .wrap_err_with(|| format!("Invalid GFF3 line {line_no}"))?;
  Ok(line)
}

fn parse_sequence_region(value: Option<&[u8]>, line_no: usize) -> Result<SequenceRegion, Report> {
  let value = from_utf8(value.unwrap_or_default())?;
  let region: value::SequenceRegion = value
    .parse()
    .wrap_err_with(|| format!("Invalid ##sequence-region directive '{value}' on GFF3 line {line_no}"))?;
  Ok(SequenceRegion {
    id: from_utf8(region.reference_sequence_name())?.to_owned(),
    start: usize::from(region.start()),
    end: usize::from(region.end()),
    circular: false,
  })
}

fn parse_row(gff_row: &Record<'_>, line_no: usize) -> Result<Option<Row>, Report> {
  let kind = match &**gff_row.ty() {
    b"region" => RowKind::Region,
    b"gene" => RowKind::Gene,
    b"mRNA" | b"transcript" => RowKind::Transcript,
    b"CDS" => RowKind::Cds,
    b"mature_protein_region_of_CDS" => RowKind::Peptide,
    _ => return Ok(None),
  };

  let start = usize::from(
    gff_row
      .start()
      .wrap_err_with(|| format!("Invalid start on GFF3 line {line_no}"))?,
  );
  let end = usize::from(
    gff_row
      .end()
      .wrap_err_with(|| format!("Invalid end on GFF3 line {line_no}"))?,
  );
  if end < start {
    return make_error!("Invalid coordinates on GFF3 line {line_no}: the start {start} is after the end {end}");
  }

  let strand = match gff_row
    .strand()
    .wrap_err_with(|| format!("Invalid strand on GFF3 line {line_no}"))?
  {
    record::Strand::Forward => Some(Strand::Forward),
    record::Strand::Reverse => Some(Strand::Reverse),
    record::Strand::None | record::Strand::Unknown => None,
  };

  let phase = if kind == RowKind::Cds {
    row_phase(gff_row, line_no)?
  } else {
    None
  };

  Ok(Some(Row {
    line: line_no,
    sequence: from_utf8(&gff_row.reference_sequence_name())?.to_owned(),
    kind,
    start,
    end,
    strand,
    phase,
    attrs: row_attributes(gff_row).wrap_err_with(|| format!("Invalid attributes on GFF3 line {line_no}"))?,
  }))
}

fn row_phase(gff_row: &Record<'_>, line_no: usize) -> Result<Option<Phase>, Report> {
  let phase = gff_row
    .phase()
    .transpose()
    .wrap_err_with(|| format!("Invalid phase on GFF3 line {line_no}: a CDS row needs phase 0, 1, 2 or '.'"))?;
  Ok(phase.map(|phase| match phase {
    record::Phase::Zero => Phase::Zero,
    record::Phase::One => Phase::One,
    record::Phase::Two => Phase::Two,
  }))
}

#[cfg_attr(
  dylint_lib = "trailofbits",
  expect(try_io_result, reason = "the caller names the GFF3 line of the attributes")
)]
fn row_attributes(gff_row: &Record<'_>) -> Result<Attributes, Report> {
  let pairs = gff_row
    .attributes()
    .iter()
    .map(|field| {
      let (tag, value) = field?;
      let text = match value {
        Value::String(value) => from_utf8(&value)?.to_owned(),
        Value::Array(values) => values
          .iter()
          .map(|value| Ok(from_utf8(&value)?.to_owned()))
          .collect::<Result<Vec<String>, Report>>()?
          .join(","),
      };
      Ok((clean_text(from_utf8(&tag)?).to_owned(), clean_text(&text).to_owned()))
    })
    .collect::<Result<Vec<(String, String)>, Report>>()?;
  let values = pairs.into_iter().into_group_map().into_iter().collect();
  Ok(Attributes { values })
}

fn clean_text(text: &str) -> &str {
  let text = text.trim();
  text
    .strip_prefix('"')
    .and_then(|inner| inner.strip_suffix('"'))
    .unwrap_or(text)
}
