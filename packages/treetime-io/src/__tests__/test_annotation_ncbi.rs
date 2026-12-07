#[cfg(test)]
mod tests {
  use crate::annotation::model::NoteKind;
  use crate::annotation::read::annotation_parse;
  use helpers::{cds_genes, cds_locations, later_phases_as_dot, peptide_locations, segment_phases};
  use indoc::indoc;
  use pretty_assertions::assert_eq;
  use rstest::rstest;

  const NC_045512_2: &str = include_str!("__fixtures__/annotation/NC_045512.2.gff3");
  const NC_003977_2: &str = include_str!("__fixtures__/annotation/NC_003977.2.gff3");
  const NC_001436_1: &str = include_str!("__fixtures__/annotation/NC_001436.1.gff3");
  const NC_002728_1: &str = include_str!("__fixtures__/annotation/NC_002728.1.gff3");

  const GENBANK_NC_045512_2_CDS: &str = indoc! {r#"
    YP_009724389.1 join(266..13468,13468..21555) codon_start=1
    YP_009725295.1 266..13483 codon_start=1
    YP_009724390.1 21563..25384 codon_start=1
    YP_009724391.1 25393..26220 codon_start=1
    YP_009724392.1 26245..26472 codon_start=1
    YP_009724393.1 26523..27191 codon_start=1
    YP_009724394.1 27202..27387 codon_start=1
    YP_009724395.1 27394..27759 codon_start=1
    YP_009725318.1 27756..27887 codon_start=1
    YP_009724396.1 27894..28259 codon_start=1
    YP_009724397.2 28274..29533 codon_start=1
    YP_009725255.1 29558..29674 codon_start=1"#};

  const GENBANK_NC_003977_2_CDS: &str = indoc! {r#"
    YP_009173867.1 1376..1840 codon_start=1
    YP_009173857.1 1816..2454 codon_start=1
    YP_009173868.3 1903..2454 codon_start=1
    YP_009173866.1 join(2309..3182,1..1625) codon_start=1
    YP_009173869.1 join(2850..3182,1..837) codon_start=1
    YP_009173870.1 join(3174..3182,1..837) codon_start=1
    YP_009173871.1 157..837 codon_start=1"#};

  const GENBANK_NC_001436_1_CDS: &str = indoc! {r#"
    NP_057860.1 join(450..1718,1718..2245,2245..4836) codon_start=1
    NP_057861.1 join(450..1718,1718..2404) codon_start=1
    NP_057862.1 450..1739 codon_start=1
    NP_057863.1 join(4773..4832,6950..8008) codon_start=1
    NP_057864.1 join(4829..4832,6951..8008) codon_start=1
    NP_057865.1 4829..6295 codon_start=1"#};

  const GENBANK_NC_002728_1_CDS: &str = indoc! {r#"
    NP_112021.1 113..1711 codon_start=1
    NP_112022.1 2406..4535 codon_start=1
    NP_112023.1 join(2406..3624,3624..3775) codon_start=1
    NP_112024.1 2428..2928 codon_start=1
    NP_112025.1 5108..6166 codon_start=1
    NP_112026.1 6654..8294 codon_start=1
    NP_112027.1 8943..10751 codon_start=1
    NP_112028.1 11412..18146 codon_start=1
    rejected YP_007188592.1"#};

  const GENBANK_NC_045512_2_MAT_PEPTIDES: &str = indoc! {r#"
    YP_009724389.1 leader protein 266..805
    YP_009724389.1 nsp2 806..2719
    YP_009724389.1 nsp3 2720..8554
    YP_009724389.1 nsp4 8555..10054
    YP_009724389.1 3C-like proteinase 10055..10972
    YP_009724389.1 nsp6 10973..11842
    YP_009724389.1 nsp7 11843..12091
    YP_009724389.1 nsp8 12092..12685
    YP_009724389.1 nsp9 12686..13024
    YP_009724389.1 nsp10 13025..13441
    YP_009724389.1 RNA-dependent RNA polymerase join(13442..13468,13468..16236)
    YP_009724389.1 helicase 16237..18039
    YP_009724389.1 3'-to-5' exonuclease 18040..19620
    YP_009724389.1 endoRNAse 19621..20658
    YP_009724389.1 2'-O-ribose methyltransferase 20659..21552
    YP_009725295.1 leader protein 266..805
    YP_009725295.1 nsp2 806..2719
    YP_009725295.1 nsp3 2720..8554
    YP_009725295.1 nsp4 8555..10054
    YP_009725295.1 3C-like proteinase 10055..10972
    YP_009725295.1 nsp6 10973..11842
    YP_009725295.1 nsp7 11843..12091
    YP_009725295.1 nsp8 12092..12685
    YP_009725295.1 nsp9 12686..13024
    YP_009725295.1 nsp10 13025..13441
    YP_009725295.1 nsp11 13442..13480"#};

  const GENBANK_NC_001436_1_MAT_PEPTIDES: &str = indoc! {r#"
    NP_057860.1 p15NC-p14PR-p95RT/IN join(1485..1718,1718..2245,2245..4833)
    NP_057862.1 p19 MA 453..842
    NP_057862.1 p24 CA 840..1484
    NP_057865.1 gp46 SU 4829..6292
    NP_057865.1 p21 TM 5765..6292"#};

  const GENBANK_NC_045512_2_GENES: &str = indoc! {r#"
    YP_009724389.1 ORF1ab
    YP_009725295.1 ORF1ab
    YP_009724390.1 S
    YP_009724391.1 ORF3a
    YP_009724392.1 E
    YP_009724393.1 M
    YP_009724394.1 ORF6
    YP_009724395.1 ORF7a
    YP_009725318.1 ORF7b
    YP_009724396.1 ORF8
    YP_009724397.2 N
    YP_009725255.1 ORF10"#};

  const GENBANK_NC_003977_2_GENES: &str = indoc! {r#"
    YP_009173867.1 X
    YP_009173857.1 C
    YP_009173868.3 C
    YP_009173866.1 P
    YP_009173869.1 S
    YP_009173870.1 S
    YP_009173871.1 S"#};

  #[rustfmt::skip]
  #[rstest]
  #[case::sars_cov_2(NC_045512_2, GENBANK_NC_045512_2_CDS)]
  #[case::hepatitis_b_circular(NC_003977_2, GENBANK_NC_003977_2_CDS)]
  #[case::htlv_1(NC_001436_1, GENBANK_NC_001436_1_CDS)]
  #[case::nipah_w_not_divisible_by_3(NC_002728_1, GENBANK_NC_002728_1_CDS)]
  #[trace]
  fn test_annotation_ncbi_cds_locations_match_genbank(#[case] gff: &str, #[case] expected: &str) {
    let actual = cds_locations(&annotation_parse(gff).unwrap());
    assert_eq!(expected, actual);
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::sars_cov_2(NC_045512_2, GENBANK_NC_045512_2_MAT_PEPTIDES)]
  #[case::htlv_1_nested(NC_001436_1, GENBANK_NC_001436_1_MAT_PEPTIDES)]
  #[trace]
  fn test_annotation_ncbi_peptide_locations_match_genbank(#[case] gff: &str, #[case] expected: &str) {
    let actual = peptide_locations(&annotation_parse(gff).unwrap());
    assert_eq!(expected, actual);
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::sars_cov_2(NC_045512_2, GENBANK_NC_045512_2_GENES)]
  #[case::hepatitis_b(NC_003977_2, GENBANK_NC_003977_2_GENES)]
  #[trace]
  fn test_annotation_ncbi_gene_links_match_genbank(#[case] gff: &str, #[case] expected: &str) {
    let actual = cds_genes(&annotation_parse(gff).unwrap());
    assert_eq!(expected, actual);
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::sars_cov_2(NC_045512_2)]
  #[case::hepatitis_b(NC_003977_2)]
  #[case::htlv_1(NC_001436_1)]
  #[case::nipah(NC_002728_1)]
  #[trace]
  fn test_annotation_ncbi_derived_phases_equal_given_phases(#[case] gff: &str) {
    let expected = segment_phases(&annotation_parse(gff).unwrap());
    let actual = segment_phases(&annotation_parse(&later_phases_as_dot(gff)).unwrap());
    assert_eq!(expected, actual);
  }

  #[test]
  fn test_annotation_ncbi_genes_without_cds_are_non_coding() {
    let annotation = annotation_parse(NC_001436_1).unwrap();
    let actual = annotation
      .notes
      .iter()
      .filter(|note| note.kind == NoteKind::GeneWithoutCds)
      .map(|note| note.subject.clone().unwrap())
      .collect::<Vec<_>>();
    let expected = vec!["HTLV1gp1", "HTLV1gp2", "pro", "pol"];
    assert_eq!(expected, actual);
  }

  mod helpers {
    use crate::annotation::model::{Annotation, Segment, Span, Strand};
    use itertools::Itertools;
    use std::collections::BTreeSet;

    pub(super) fn cds_locations(annotation: &Annotation) -> String {
      let cds = annotation.cds.iter().map(|cds| {
        let spans = cds
          .segments
          .iter()
          .map(|segment| (segment.start, segment.end))
          .collect_vec();
        format!(
          "{} {} codon_start={}",
          cds.label,
          genbank_location(&spans, cds.strand),
          cds.segments[0].phase.offset() + 1
        )
      });
      let rejected = annotation
        .rejected
        .iter()
        .map(|rejected| format!("rejected {}", rejected.label.as_deref().unwrap_or("-")));
      cds.chain(rejected).join("\n")
    }

    pub(super) fn peptide_locations(annotation: &Annotation) -> String {
      annotation
        .cds
        .iter()
        .flat_map(|cds| {
          cds.peptides.iter().map(|peptide| {
            let spans = peptide
              .segments
              .iter()
              .map(|Span { start, end, .. }| (*start, *end))
              .collect_vec();
            format!(
              "{} {} {}",
              cds.label,
              peptide.label,
              genbank_location(&spans, cds.strand)
            )
          })
        })
        .join("\n")
    }

    pub(super) fn cds_genes(annotation: &Annotation) -> String {
      annotation
        .cds
        .iter()
        .map(|cds| {
          format!(
            "{} {}",
            cds.label,
            cds.gene.as_ref().map_or("-", |gene| gene.gene.as_str())
          )
        })
        .join("\n")
    }

    pub(super) fn segment_phases(annotation: &Annotation) -> String {
      annotation
        .cds
        .iter()
        .map(|cds| {
          let phases = cds
            .segments
            .iter()
            .map(|Segment { start, end, phase, .. }| format!("{start}..{end}:{}", phase.offset()))
            .join(",");
          format!("{} {phases}", cds.label)
        })
        .join("\n")
    }

    pub(super) fn later_phases_as_dot(gff: &str) -> String {
      let mut seen = BTreeSet::new();
      gff
        .lines()
        .map(|line| {
          let mut columns = line.split('\t').map(ToOwned::to_owned).collect_vec();
          let id = columns
            .get(8)
            .and_then(|attrs| attrs.split(';').find(|field| field.starts_with("ID=")));
          let is_later_cds_row =
            columns.get(2).is_some_and(|ty| ty == "CDS") && id.is_some_and(|id| !seen.insert(id.to_owned()));
          if is_later_cds_row {
            columns[7] = ".".to_owned();
          }
          columns.join("\t")
        })
        .join("\n")
    }

    fn genbank_location(spans: &[(usize, usize)], strand: Strand) -> String {
      let ordered = match strand {
        Strand::Forward => spans.to_vec(),
        Strand::Reverse => spans.iter().rev().copied().collect(),
      };
      let ranges = ordered.iter().map(|(start, end)| format!("{start}..{end}")).join(",");
      let location = if ordered.len() == 1 {
        ranges
      } else {
        format!("join({ranges})")
      };
      match strand {
        Strand::Forward => location,
        Strand::Reverse => format!("complement({location})"),
      }
    }
  }
}
