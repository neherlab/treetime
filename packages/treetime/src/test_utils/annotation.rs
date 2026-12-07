use crate::partition::coding::{CodingView, coding_view};
use crate::partition::resolve::{AlignmentLabel, ResolvedPartition};
use indoc::indoc;
use itertools::Itertools;
use treetime_io::annotation::model::Annotation;
use treetime_io::annotation::read::annotation_parse;

pub(crate) const RULES_GFF3: &str = indoc! {"
  ##gff-version 3
  ##sequence-region s 1 40
  s  .  gene                          3   14  .  +  .  gene_name=gA
  s  .  CDS                           3   14  .  +  0  ID=cds-a;Name=A;gene_name=gA
  s  .  CDS                           9   14  .  +  0  Name=B
  s  .  CDS                           17  25  .  -  0  Name=C
  s  .  CDS                           28  30  .  +  0  ID=cds-d;Name=D
  s  .  CDS                           34  36  .  +  0  ID=cds-d;Name=D
  s  .  CDS                           37  40  .  +  0  Name=Bad
  s  .  mature_protein_region_of_CDS  3   8   .  +  .  ID=pep-1;Parent=cds-a;Name=p1
  s  .  mature_protein_region_of_CDS  9   11  .  +  .  ID=pep-2;Parent=cds-a;Name=p2
"};

pub(crate) fn gff3_annotation(text: &str) -> Annotation {
  annotation_parse(&text.lines().map(gff3_line).join("\n")).unwrap()
}

pub(crate) fn gff3_coding_view(text: &str, length: usize, alignment: &AlignmentLabel) -> CodingView {
  coding_view(&gff3_annotation(text), "annotation.gff3", length, alignment).unwrap()
}

pub(crate) fn partitions_summary(partitions: &[ResolvedPartition]) -> String {
  partitions
    .iter()
    .map(|ResolvedPartition { layout, .. }| {
      let origin = &layout.origin;
      let positions = origin
        .codon_positions
        .as_ref()
        .map_or_else(|| "-".to_owned(), |positions| positions.iter().join(""));
      let rule = origin
        .rule
        .as_ref()
        .map_or_else(|| "-".to_owned(), |rule| rule.number.to_string());
      let cds = if origin.cds.is_empty() {
        "-".to_owned()
      } else {
        origin.cds.join(",")
      };
      let sites = site_runs(&layout.columns);
      format!(
        "{} {} rule {rule} cp {positions} cds {cds} sites {sites}",
        layout.number,
        layout.name.as_deref().unwrap_or("-")
      )
    })
    .join("\n")
}

fn site_runs(columns: &[usize]) -> String {
  columns
    .iter()
    .map(|column| (column + 1, column + 1))
    .coalesce(|(first, last), (next, _)| {
      if next == last + 1 {
        Ok((first, next))
      } else {
        Err(((first, last), (next, next)))
      }
    })
    .map(|(first, last)| {
      if first == last {
        first.to_string()
      } else {
        format!("{first}-{last}")
      }
    })
    .join(",")
}

fn gff3_line(line: &str) -> String {
  if line.starts_with('#') {
    return line.to_owned();
  }
  let mut rest = line.trim_start();
  let mut columns = vec![];
  for _ in 0..8 {
    let (column, after) = rest.split_once(char::is_whitespace).unwrap_or((rest, ""));
    columns.push(column);
    rest = after.trim_start();
  }
  columns.push(rest);
  columns.join("\t")
}
