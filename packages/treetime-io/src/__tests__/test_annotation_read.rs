#[cfg(test)]
mod tests {
  use crate::annotation::read::annotation_parse;
  use helpers::read;
  use indoc::indoc;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use treetime_utils::assert_error;

  #[test]
  fn test_annotation_read_cds_with_and_without_gene_parent() {
    let actual = read(indoc! {r#"
      ##gff-version 3
      ##sequence-region M 1 1027
      M  .  gene  26   1007  .  +  .  ID=gene-M2;Name=M2
      M  .  CDS   26   51    .  +  0  ID=cds-M2;Parent=gene-M2;Name=M2
      M  .  CDS   740  1007  .  +  1  ID=cds-M2;Parent=gene-M2;Name=M2
      M  .  CDS   26   784   .  +  0  ID=cds-M1;Name=M1
    "#});
    let expected = indoc! {r#"
      sequence M 1..1027
      gene M2 id=gene-M2 + 26..1007 lines 3
      cds M2 id=cds-M2 + segments 26..51:0, 740..1007:1 gene M2 by Parent lines 4,5
      cds M1 id=cds-M1 + segments 26..784:0 lines 6"#};
    assert_eq!(expected, actual);
  }

  #[test]
  fn test_annotation_read_genes_become_cds_in_sequence_without_cds_rows() {
    let actual = read(indoc! {r#"
      ##gff-version 3
      ##sequence-region s 1 100
      ##sequence-region t 1 100
      s  .  gene  1   30  .  +  .  ID=g1;gene_name=A;gene_biotype=protein_coding
      s  .  gene  40  60  .  +  .  ID=g2;gene_name=R;gene_biotype=misc_RNA
      s  .  gene  61  90  .  -  .  gene_name=B
      t  .  gene  1   30  .  +  .  gene_name=P;pseudo=true
      t  .  gene  31  60  .  +  .  gene_name=E;exception=ribosomal slippage
      t  .  gene  61  70  .  +  .  gene_name=L
      t  .  gene  71  80  .  .  .  gene_name=U
      t  .  gene  81  83  .  +  .  ID=g9;gene_name=S
      t  .  gene  91  93  .  +  .  ID=g9;gene_name=S
    "#});
    let expected = indoc! {r#"
      sequence s 1..100
      sequence t 1..100
      gene A id=g1 + 1..30 biotype protein_coding lines 4
      gene R id=g2 + 40..60 biotype misc_RNA lines 5
      gene B - 61..90 lines 6
      gene P + 1..30 pseudo lines 7
      gene E + 31..60 lines 8
      gene L + 61..70 lines 9
      gene U . 71..80 lines 10
      gene S id=g9 + 81..93 lines 11,12
      cds A id=g1 + segments 1..30:0 assumed gene A by GeneRow from gene row lines 4
      cds B - segments 61..90:0 assumed gene B by GeneRow from gene row lines 6
      note CdsFromGene line 4 A: strand '+' and phase 0 from the gene row
      note GeneNotConverted line 5 R: the gene has biotype 'misc_RNA', not 'protein_coding'
      note CdsFromGene line 6 B: strand '-' and phase 0 from the gene row
      note GeneNotConverted line 7 P: the gene has pseudo=true
      note GeneNotConverted line 8 E: the gene has the exception 'ribosomal slippage'
      note GeneNotConverted line 9 L: the gene length 10 is not divisible by 3
      note GeneNotConverted line 10 U: the gene has strand '.', so its reading direction is unknown
      note GeneNotConverted line 11 S: the gene has 2 rows, and only CDS rows describe a spliced coding sequence"#};
    assert_eq!(expected, actual);
  }

  #[test]
  fn test_annotation_read_gene_without_cds_next_to_cds_rows() {
    let actual = read(indoc! {r#"
      ##gff-version 3
      ##sequence-region s 1 100
      s  .  gene  1  30  .  +  .  ID=g1;Name=PB1;gene_biotype=protein_coding
      s  .  CDS   1  30  .  +  0  ID=c1;Parent=g1;Name=PB1
      s  .  gene  5  40  .  +  .  ID=g2;Name=PB1-F2;gene_biotype=other
    "#});
    let expected = indoc! {r#"
      sequence s 1..100
      gene PB1 id=g1 + 1..30 biotype protein_coding lines 3
      gene PB1-F2 id=g2 + 5..40 biotype other lines 5
      cds PB1 id=c1 + segments 1..30:0 gene PB1 by Parent lines 4
      note GeneWithoutCds line 5 PB1-F2: biotype 'other'"#};
    assert_eq!(expected, actual);
  }

  #[test]
  fn test_annotation_read_phase_dot_on_first_and_later_segment() {
    let actual = read(indoc! {r#"
      ##gff-version 3
      ##sequence-region s 1 100
      s  .  CDS  1   10  .  +  .  ID=c;Name=A
      s  .  CDS  20  39  .  +  .  ID=c;Name=A
    "#});
    let expected = indoc! {r#"
      sequence s 1..100
      cds A id=c + segments 1..10:0 assumed, 20..39:2 derived lines 3,4
      note PhaseAssumed0 line 3 A: phase 0, because a CDS that is complete at its 5' end starts with its start codon
      note PhaseDerived line 4 A: phase 2 from the lengths of the segments before it"#};
    assert_eq!(expected, actual);
  }

  #[test]
  fn test_annotation_read_later_phase_against_segment_lengths() {
    let actual = read(indoc! {r#"
      ##gff-version 3
      ##sequence-region s 1 100
      s  .  CDS  1   10  .  +  0  ID=a;Name=A
      s  .  CDS  20  39  .  +  1  ID=a;Name=A
      s  .  CDS  50  62  .  -  1  ID=b;Name=B
      s  .  CDS  70  80  .  -  0  ID=b;Name=B
      s  .  CDS  81  90  .  +  1  ID=c;Name=C
      s  .  CDS  91  99  .  +  0  ID=c;Name=C
    "#});
    let expected = indoc! {r#"
      sequence s 1..100
      cds B id=b - segments 70..80:0, 50..62:1 lines 5,6
      cds C id=c + segments 81..90:1, 91..99:0 lines 7,8
      rejected A lines 3,4
      note CdsRejected line 3 A: phase 1 on line 4 contradicts phase 2 from the lengths of the segments before it; correct the phase or the coordinates"#};
    assert_eq!(expected, actual);
  }

  #[test]
  fn test_annotation_read_partial_ends_by_strand() {
    let actual = read(indoc! {r#"
      ##gff-version 3
      ##sequence-region s 1 100
      s  .  CDS  1   30  .  +  .  ID=a;Name=A;partial=true;start_range=.,1
      s  .  CDS  31  60  .  -  .  ID=b;Name=B;partial=true;end_range=60,.
      s  .  CDS  61  89  .  -  .  ID=c;Name=C;partial=true;start_range=.,61
      s  .  CDS  1   31  .  +  0  ID=d;Name=D;partial=true;end_range=31,.
      s  .  CDS  1   31  .  +  0  ID=e;Name=E
    "#});
    let expected = indoc! {r#"
      sequence s 1..100
      cds C id=c - segments 61..89:0 assumed partial-3' lines 5
      cds D id=d + segments 1..31:0 partial-3' lines 6
      rejected A lines 3
      rejected B lines 4
      rejected E lines 7
      note CdsRejected line 3 A: phase '.' on the first segment of a CDS that is partial at its 5' end, so the file leaves its reading frame open; write the phase of the first segment in column 8
      note CdsRejected line 4 B: phase '.' on the first segment of a CDS that is partial at its 5' end, so the file leaves its reading frame open; write the phase of the first segment in column 8
      note PhaseAssumed0 line 5 C: phase 0, because a CDS that is complete at its 5' end starts with its start codon
      note CdsRejected line 7 E: the coding length 31 is not divisible by 3; correct the coordinates, or mark a CDS that ends inside a codon as partial at its 3' end (partial=true, and end_range on its 3' row, start_range on the minus strand)"#};
    assert_eq!(expected, actual);
  }

  #[test]
  fn test_annotation_read_strand_dot_from_one_parent() {
    let actual = read(indoc! {r#"
      ##gff-version 3
      ##sequence-region s 1 100
      s  .  gene  1   30  .  -  .  ID=g1;Name=G
      s  .  mRNA  1   30  .  .  .  ID=t1;Parent=g1
      s  .  CDS   1   30  .  .  0  ID=c1;Parent=t1;Name=A
      s  .  CDS   31  60  .  .  0  ID=c2;Name=B
      s  .  gene  61  90  .  +  .  ID=g2;Name=H
      s  .  CDS   61  90  .  .  0  ID=c3;Parent=g1,g2;Name=C
    "#});
    let expected = indoc! {r#"
      sequence s 1..100
      gene G id=g1 - 1..30 lines 3
      gene H id=g2 + 61..90 lines 7
      cds A id=c1 -(parent) segments 1..30:0 gene G by Parent lines 5
      rejected B lines 6
      rejected C lines 8
      note StrandFromParent line 5 A: strand '-' from the parent 'g1'
      note CdsRejected line 6 B: strand '.' and no parent; write '+' or '-' in column 7
      note CdsRejected line 8 C: strand '.' and 2 parents ('g1', 'g2'), so no single parent gives the strand; write '+' or '-' in column 7"#};
    assert_eq!(expected, actual);
  }

  #[test]
  fn test_annotation_read_cds_across_origin() {
    let actual = read(indoc! {r#"
      ##gff-version 3
      ##sequence-region c 1 30
      ##sequence-region l 1 30
      c  .  region  1   30  .  +  .  ID=c;Is_circular=true
      c  .  CDS     25  36  .  +  0  ID=one;Name=ONE
      c  .  CDS     1   9   .  +  0  ID=two;Name=TWO
      c  .  CDS     28  30  .  +  0  ID=two;Name=TWO
      c  .  CDS     22  33  .  -  0  ID=three;Name=THREE
      l  .  CDS     25  36  .  +  0  ID=four;Name=FOUR
      l  .  CDS     1   9   .  +  0  ID=five;Name=FIVE
      l  .  CDS     28  30  .  +  0  ID=five;Name=FIVE
      n  .  region  1   30  .  +  .  ID=n;Is_circular=true
      n  .  CDS     25  36  .  +  0  ID=six;Name=SIX
    "#});
    let expected = indoc! {r#"
      sequence c 1..30 circular
      sequence l 1..30
      cds ONE id=one + segments 25..30:0, 1..6:0 derived lines 5
      cds TWO id=two + segments 28..30:0, 1..9:0 lines 6,7
      cds THREE id=three - segments 1..3:0, 22..30:0 derived lines 8
      cds FIVE id=five + segments 1..9:0, 28..30:0 lines 10,11
      rejected FOUR lines 9
      rejected SIX lines 13
      note CdsRejected line 9 FOUR: the row on line 9 ends at 36, past the end of sequence 'l' (length 30), which is not marked circular; correct the coordinates, or add Is_circular=true to the region row of a circular sequence
      note CdsRejected line 13 SIX: sequence 'n' is marked circular (Is_circular=true) and has no ##sequence-region line, so the length that places its origin is unknown; add the line '##sequence-region n 1 <length>'"#};
    assert_eq!(expected, actual);
  }

  #[test]
  fn test_annotation_read_gene_link_by_unique_gene_name() {
    let actual = read(indoc! {r#"
      ##gff-version 3
      ##sequence-region s 1 100
      s  .  gene  1   30  .  +  .  gene_name=A
      s  .  CDS   1   30  .  +  0  Name=A;gene_name=A
      s  .  gene  31  60  .  +  .  gene_name=B
      s  .  gene  31  90  .  +  .  gene_name=B
      s  .  CDS   31  60  .  +  0  Name=B1;gene_name=B
    "#});
    let expected = indoc! {r#"
      sequence s 1..100
      gene A + 1..30 lines 3
      gene B + 31..60 lines 5
      gene B + 31..90 lines 6
      cds A + segments 1..30:0 gene A by Name lines 4
      cds B1 + segments 31..60:0 lines 7
      note GeneWithoutCds line 5 B: no biotype
      note GeneWithoutCds line 6 B: no biotype"#};
    assert_eq!(expected, actual);
  }

  #[test]
  fn test_annotation_read_quoted_and_space_padded_attributes() {
    let actual = read(indoc! {r#"
      ##gff-version 3
      ##sequence-region s 1 100
      s  .  gene  1  30  .  +  .  gene_name="HA"
      s  .  CDS   1  30  .  +  0  Name= "HA" ; gene_name="HA"
    "#});
    let expected = indoc! {r#"
      sequence s 1..100
      gene HA + 1..30 lines 3
      cds HA + segments 1..30:0 gene HA by Name lines 4"#};
    assert_eq!(expected, actual);
  }

  #[test]
  fn test_annotation_read_nested_peptides_and_peptide_checks() {
    let actual = read(indoc! {r#"
      ##gff-version 3
      ##sequence-region s 1 200
      s  .  CDS                           1   60   .  +  0  ID=cds-p;Name=P
      s  .  mature_protein_region_of_CDS  1   30   .  +  .  ID=pep-prM;Parent=cds-p;product=prM
      s  .  mature_protein_region_of_CDS  1   15   .  +  .  ID=pep-pr;Parent=cds-p;product=pr
      s  .  mature_protein_region_of_CDS  16  30   .  +  .  ID=pep-M;Parent=cds-p;product=M
      s  .  mature_protein_region_of_CDS  17  30   .  +  .  Parent=cds-p;product=shifted
      s  .  mature_protein_region_of_CDS  31  90   .  +  .  Parent=cds-p;product=outside
      s  .  mature_protein_region_of_CDS  31  60   .  -  .  Parent=cds-p;product=reverse
      s  .  mature_protein_region_of_CDS  31  60   .  +  .  Parent=cds-x;product=orphan
    "#});
    let expected = indoc! {r#"
      sequence s 1..200
      cds P id=cds-p + segments 1..60:0 lines 3
        peptide prM id=pep-prM 1..30 by Parent lines 4
        peptide pr id=pep-pr 1..15 by Parent lines 5
        peptide M id=pep-M 16..30 by Parent lines 6
      note PeptideRejected line 7 shifted: its first base 17 is not the first base of a codon of CDS 'P'
      note PeptideRejected line 8 outside: its row on line 8 (31..90) lies outside the coding sites of CDS 'P'
      note PeptideRejected line 9 reverse: its strand '-' differs from the strand '+' of CDS 'P'
      note PeptideRejected line 10 orphan: its parent 'cds-x' is not a CDS of the file"#};
    assert_eq!(expected, actual);
  }

  #[test]
  fn test_annotation_read_peptide_without_parent_by_containment() {
    let actual = read(indoc! {r#"
      ##gff-version 3
      ##sequence-region s 1 200
      s  .  CDS                           1    60   .  +  0  ID=c1;Name=A
      s  .  CDS                           1    90   .  +  0  ID=c2;Name=AB
      s  .  CDS                           100  159  .  +  0  ID=c3;Name=C
      s  .  mature_protein_region_of_CDS  61   90   .  +  .  product=p1
      s  .  mature_protein_region_of_CDS  1    30   .  +  .  product=p2
      s  .  mature_protein_region_of_CDS  101  120  .  +  .  product=p3
      s  .  mature_protein_region_of_CDS  103  120  .  .  .  product=p4
    "#});
    let expected = indoc! {r#"
      sequence s 1..200
      cds A id=c1 + segments 1..60:0 lines 3
      cds AB id=c2 + segments 1..90:0 lines 4
        peptide p1 61..90 by Containment lines 6
      cds C id=c3 + segments 100..159:0 lines 5
      note PeptideAttached line 6 p1: attached to CDS 'AB', the only CDS that contains it in frame
      note PeptideRejected line 7 p2: it has no Parent, and 2 CDSs contain it in frame ('A', 'AB'), so the file does not tell its parent
      note PeptideRejected line 8 p3: it has no Parent, and no CDS contains it in frame
      note PeptideRejected line 9 p4: it has no Parent and strand '.' on line 9, so the file gives no strand to match a CDS; write '+' or '-' in column 7, or add a Parent that names its CDS"#};
    assert_eq!(expected, actual);
  }

  #[test]
  fn test_annotation_read_cds_length_not_divisible_by_3_beside_valid_cds() {
    let actual = read(indoc! {r#"
      ##gff-version 3
      ##sequence-region s 1 100
      s  .  CDS  1   30  .  +  0  ID=p;Name=P
      s  .  CDS  1   21  .  +  0  ID=w;Name=W;exception=RNA editing
      s  .  CDS  23  32  .  +  0  ID=w;Name=W;exception=RNA editing
    "#});
    let expected = indoc! {r#"
      sequence s 1..100
      cds P id=p + segments 1..30:0 lines 3
      rejected W lines 4,5
      note CdsRejected line 4 W: the coding length 31 is not divisible by 3; correct the coordinates, or mark a CDS that ends inside a codon as partial at its 3' end (partial=true, and end_range on its 3' row, start_range on the minus strand)"#};
    assert_eq!(expected, actual);
  }

  #[test]
  fn test_annotation_read_cds_rows_without_id() {
    let actual = read(indoc! {r#"
      ##gff-version 3
      ##sequence-region s 1 200
      s  .  CDS  1   30   .  +  0  Name=A
      s  .  CDS  31  60   .  +  0  Name=B
      s  .  CDS  61  90   .  +  0  gene=C;exception=ribosomal slippage
    "#});
    let expected = indoc! {r#"
      sequence s 1..200
      cds A + segments 1..30:0 lines 3
      cds B + segments 31..60:0 lines 4
      cds C + segments 61..90:0 exception 'ribosomal slippage' lines 5"#};
    assert_eq!(expected, actual);
  }

  #[test]
  fn test_annotation_read_cds_labels() {
    let actual = read(indoc! {r#"
      ##gff-version 3
      ##sequence-region s 1 200
      s  .  CDS  1    30   .  +  0  ID=a1;Name=A
      s  .  CDS  31   60   .  +  0  ID=a2;Name=A
      s  .  CDS  61   90   .  +  0  Name=B
      s  .  CDS  91   120  .  +  0  Name=B
      s  .  CDS  121  150  .  +  0  Note=unnamed
      s  .  CDS  151  180  .  +  0  Name=a1
      s  .  CDS  181  184  .  +  0  ID=a3;Name=A
    "#});
    let expected = indoc! {r#"
      sequence s 1..200
      cds a2 id=a2 + segments 31..60:0 lines 4
      rejected A lines 3
      rejected B lines 5
      rejected B lines 6
      rejected - lines 7
      rejected a1 lines 8
      rejected a3 lines 9
      note CdsRejected line 3 A: the label 'a1' names 2 CDSs; give the CDSs distinct names or IDs
      note CdsRejected line 5 B: the name 'B' names 2 CDSs, and this CDS has no ID; add an ID attribute that tells the CDSs apart
      note CdsRejected line 6 B: the name 'B' names 2 CDSs, and this CDS has no ID; add an ID attribute that tells the CDSs apart
      note CdsRejected line 7 -: the CDS has no name attribute and no ID; add a Name or an ID attribute
      note CdsRejected line 8 a1: the label 'a1' names 2 CDSs; give the CDSs distinct names or IDs
      note CdsRejected line 9 a3: the coding length 4 is not divisible by 3; correct the coordinates, or mark a CDS that ends inside a codon as partial at its 3' end (partial=true, and end_range on its 3' row, start_range on the minus strand)"#};
    assert_eq!(expected, actual);
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::genbank(
    "LOCUS       NC_003977               3182 bp    DNA     circular VRL 25-MAR-2021\n",
    "The annotation is a GenBank flat file (its first line starts with 'LOCUS'), and TreeTime reads annotations in GFF3: use the GFF3 file of the same record",
  )]
  #[case::gtf(
    "s\t.\tCDS\t1\t30\t.\t+\t0\tgene_id \"g1\"; transcript_id \"t1\";\n",
    "The annotation is a GTF file (GFF3 line 1 has attributes in the form 'key \"value\";'), and TreeTime reads annotations in GFF3: use the GFF3 file of the same record",
  )]
  #[trace]
  fn test_annotation_read_other_formats(#[case] input: &str, #[case] expected: &str) {
    assert_error!(annotation_parse(input), expected);
  }

  mod helpers {
    use crate::annotation::model::{Annotation, Cds, CdsOrigin, Gene, PhaseSource, StrandSource};
    use crate::annotation::read::annotation_parse;
    use itertools::Itertools;
    use std::iter::once;

    pub(super) fn read(text: &str) -> String {
      let gff = text.lines().map(gff_line).join("\n");
      summary(&annotation_parse(&gff).unwrap())
    }

    fn gff_line(line: &str) -> String {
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

    fn summary(annotation: &Annotation) -> String {
      let sequences = annotation.sequences.iter().map(|region| {
        let circular = if region.circular { " circular" } else { "" };
        format!("sequence {} {}..{}{circular}", region.id, region.start, region.end)
      });
      let genes = annotation.genes.iter().map(gene_line);
      let cds = annotation.cds.iter().flat_map(cds_lines);
      let rejected = annotation.rejected.iter().map(|rejected| {
        format!(
          "rejected {} lines {}",
          rejected.label.as_deref().unwrap_or("-"),
          rejected.lines.iter().join(",")
        )
      });
      let notes = annotation.notes.iter().map(|note| {
        format!(
          "note {:?} line {} {}: {}",
          note.kind,
          note.line,
          note.subject.as_deref().unwrap_or("-"),
          note.text
        )
      });
      sequences
        .chain(genes)
        .chain(cds)
        .chain(rejected)
        .chain(notes)
        .join("\n")
    }

    fn gene_line(gene: &Gene) -> String {
      format!(
        "gene {}{} {} {}..{}{}{} lines {}",
        gene.label.as_deref().unwrap_or("-"),
        gene.id.as_ref().map_or_else(String::new, |id| format!(" id={id}")),
        gene.strand.map_or(".", |strand| strand.symbol()),
        gene.start,
        gene.end,
        gene
          .biotype
          .as_ref()
          .map_or_else(String::new, |biotype| format!(" biotype {biotype}")),
        if gene.pseudo { " pseudo" } else { "" },
        gene.lines.iter().join(",")
      )
    }

    fn cds_lines(cds: &Cds) -> Vec<String> {
      let segments = cds
        .segments
        .iter()
        .map(|segment| {
          let source = match segment.phase_source {
            PhaseSource::File => "",
            PhaseSource::Derived => " derived",
            PhaseSource::Assumed => " assumed",
          };
          format!("{}..{}:{}{source}", segment.start, segment.end, segment.phase.offset())
        })
        .join(", ");
      let partial = [
        (cds.partial.five_prime, " partial-5'"),
        (cds.partial.three_prime, " partial-3'"),
      ]
      .into_iter()
      .filter_map(|(is_partial, text)| is_partial.then_some(text))
      .join("");
      let exceptions = cds
        .exceptions
        .iter()
        .map(|exception| format!(" {:?} '{}'", exception.kind, exception.value).to_lowercase())
        .join("");
      let line = format!(
        "cds {}{} {}{} segments {segments}{partial}{exceptions}{}{} lines {}",
        cds.label,
        cds.id.as_ref().map_or_else(String::new, |id| format!(" id={id}")),
        cds.strand.symbol(),
        if cds.strand_source == StrandSource::Parent {
          "(parent)"
        } else {
          ""
        },
        cds
          .gene
          .as_ref()
          .map_or_else(String::new, |gene| format!(" gene {} by {:?}", gene.gene, gene.kind)),
        if cds.origin == CdsOrigin::GeneRow {
          " from gene row"
        } else {
          ""
        },
        cds.lines.iter().join(",")
      );
      let peptides = cds.peptides.iter().map(|peptide| {
        format!(
          "  peptide {}{} {} by {:?} lines {}",
          peptide.label,
          peptide.id.as_ref().map_or_else(String::new, |id| format!(" id={id}")),
          peptide
            .segments
            .iter()
            .map(|span| format!("{}..{}", span.start, span.end))
            .join(","),
          peptide.link,
          peptide.lines.iter().join(",")
        )
      });
      once(line).chain(peptides).collect()
    }
  }
}
