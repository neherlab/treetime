#[cfg(test)]
mod tests {
  use crate::partition::coding::{coding_view, reading_frame_view};
  use crate::partition::resolve::AlignmentLabel;
  use crate::partition::resolve_error::{ResolveError, ResolveErrorKind};
  use crate::test_utils::{gff3_annotation, gff3_coding_view};
  use helpers::{SC2, label, owner, owners};
  use indoc::indoc;
  use pretty_assertions::assert_eq;
  use rstest::rstest;
  use std::num::NonZeroUsize;

  #[rustfmt::skip]
  #[rstest]
  #[case::frameshift_site_owned_by_orf1a(13468, Some(("ORF1a", None, 3)), "SARS-CoV-2 reference: ORF1a 266..13468 (13203 nt) is longer than ORF1b 13468..21555 (8088 nt) and owns 13468, at offset 13202 = 2 mod 3")]
  #[case::orf1b_after_frameshift(        13469, Some(("ORF1b", None, 2)), "SARS-CoV-2 reference: ORF1b owns the sites after ORF1a; 13469 is offset 1 from its start 13468")]
  #[case::nested_orf9b_site_owned_by_n(  28284, Some(("N",     None, 2)), "SARS-CoV-2 reference: N 28274..29533 is longer than ORF9b 28284..28577 inside it; 28284 is offset 10 from the start of N")]
  #[case::between_cds(                   21556, None,                      "SARS-CoV-2 reference: no CDS covers 21556")]
  #[trace]
  fn test_coding_view_owner_of_sc2_sites(
    #[case] site: usize,
    #[case] expected: Option<(&str, Option<&str>, u8)>,
    #[case] oracle: &str,
  ) {
    let view = gff3_coding_view(SC2, 29903, &label(1));
    assert_eq!(expected, owner(&view, site), "{oracle}");
  }

  #[test]
  fn test_coding_view_nested_cds_owns_no_site() {
    let view = gff3_coding_view(SC2, 29903, &label(1));
    let orf9b = view.cds_index("ORF9b").unwrap();
    let n = view.cds_index("N").unwrap();
    assert_eq!(
      (0, vec![n]),
      (view.cds()[orf9b].owned_sites, view.cds()[orf9b].owned_by.clone()),
      "SARS-CoV-2 reference: ORF9b lies inside the longer N, so N owns all its sites"
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::minus_strand(indoc! {"
    ##gff-version 3
    ##sequence-region s 1 2000
    s  .  CDS  835  1575  .  -  0  Name=OPG001
  "}, 2000, &[835, 836, 1573, 1574, 1575], &[3, 2, 3, 2, 1], "mpox reference: OPG001 on the minus strand reads from 1575 (position 1); 835 is offset 740 = 2 mod 3")]
  #[case::two_segments(indoc! {"
    ##gff-version 3
    ##sequence-region s 1 40
    s  .  CDS  28  31  .  +  0  ID=cds-d;Name=D
    s  .  CDS  35  39  .  +  2  ID=cds-d;Name=D
  "}, 40, &[28, 31, 35, 36, 37], &[1, 1, 2, 3, 1], "GFF3 phase: segment 35..39 follows 4 coding bases, so its phase is 2 and 35 continues the codon of 31")]
  #[case::minus_strand_two_segments(indoc! {"
    ##gff-version 3
    ##sequence-region s 1 30
    s  .  CDS  4   9   .  -  0  ID=cds-r;Name=R
    s  .  CDS  15  20  .  -  0  ID=cds-r;Name=R
  "}, 30, &[20, 18, 15, 9, 4], &[1, 3, 3, 1, 3], "GFF3 phase: a minus-strand CDS reads 20 down to 15, then 9 down to 4")]
  #[trace]
  fn test_coding_view_codon_positions(
    #[case] gff3: &str,
    #[case] length: usize,
    #[case] sites: &[usize],
    #[case] expected: &[u8],
    #[case] oracle: &str,
  ) {
    let view = gff3_coding_view(gff3, length, &label(1));
    let actual = sites
      .iter()
      .map(|&site| owner(&view, site).map_or(0, |(_, _, position)| position))
      .collect::<Vec<_>>();
    assert_eq!(expected.to_vec(), actual, "{oracle}");
  }

  #[test]
  fn test_coding_view_ties_go_to_the_lower_start_then_the_label() {
    let view = gff3_coding_view(
      indoc! {"
        ##gff-version 3
        ##sequence-region s 1 40
        s  .  CDS  10  18  .  +  0  Name=E2
        s  .  CDS  13  21  .  +  0  Name=E1
        s  .  CDS  25  30  .  +  0  Name=Fb
        s  .  CDS  25  30  .  +  0  Name=Fa
      "},
      40,
      &label(1),
    );
    let expected = vec![Some("E2"), Some("E2"), Some("E1"), Some("Fa"), Some("Fa")];
    assert_eq!(
      expected,
      owners(&view, &[13, 18, 19, 25, 30]),
      "the longest CDS owns a site, ties to the lower start, then the label: equal lengths, so E2 owns 13..18 by its lower start; Fa and Fb tie on start too, so \
       the label decides"
    );
  }

  #[test]
  fn test_coding_view_peptides_own_sites_of_their_cds_shortest_first() {
    let view = gff3_coding_view(
      indoc! {"
        ##gff-version 3
        ##sequence-region s 1 130
        s  .  CDS                           1   60   .  +  0  ID=cds-p;Name=P
        s  .  CDS                           25  120  .  +  0  Name=Q
        s  .  mature_protein_region_of_CDS  1   30   .  +  .  ID=pep-prM;Parent=cds-p;Name=prM
        s  .  mature_protein_region_of_CDS  1   15   .  +  .  ID=pep-pr;Parent=cds-p;Name=pr
        s  .  mature_protein_region_of_CDS  16  30   .  +  .  ID=pep-M;Parent=cds-p;Name=M
      "},
      130,
      &label(1),
    );
    let expected = vec![
      Some(("P", Some("pr"), 1)),
      Some(("P", Some("pr"), 3)),
      Some(("P", Some("M"), 1)),
      Some(("P", Some("M"), 3)),
      Some(("Q", None, 1)),
      Some(("Q", None, 1)),
      None,
    ];
    let actual = [1, 15, 16, 24, 25, 61, 121]
      .iter()
      .map(|&site| owner(&view, site))
      .collect::<Vec<_>>();
    assert_eq!(
      expected, actual,
      "ownership: the shortest covering peptide owns a site, only where its CDS owns it; the longer Q owns 25..60"
    );
  }

  #[test]
  fn test_reading_frame_view_codon_positions_start_at_the_frame() {
    let view = reading_frame_view(NonZeroUsize::new(2).unwrap(), 6);
    let expected = vec![None, Some(1), Some(2), Some(3), Some(1), Some(2)];
    let actual = (1..=6)
      .map(|site| owner(&view, site).map(|(_, _, position)| position))
      .collect::<Vec<_>>();
    assert_eq!(
      expected, actual,
      "reading frame f: a site s >= f has codon position ((s - f) mod 3) + 1, and sites before f are non-coding"
    );
  }

  #[rustfmt::skip]
  #[rstest]
  #[case::two_sequences(indoc! {"
    ##gff-version 3
    ##sequence-region a 1 30
    ##sequence-region b 1 30
    a  .  CDS  1  9  .  +  0  Name=X
    b  .  CDS  1  9  .  +  0  Name=Y
  "}, 30, "alignment 2 ('ha'): the CDSs of annotation.gff3 lie on the sequences 'a', 'b', but an annotation describes the columns of one alignment, so all its CDSs need the same sequence ID")]
  #[case::no_region(indoc! {"
    ##gff-version 3
    a  .  CDS  1  9  .  +  0  Name=X
  "}, 30, "alignment 2 ('ha'): annotation.gff3 has no ##sequence-region line for the sequence 'a': TreeTime needs '##sequence-region a 1 30' to check that the annotation positions are the 30 columns of the alignment")]
  #[case::region_of_another_length(indoc! {"
    ##gff-version 3
    ##sequence-region a 1 29
    a  .  CDS  1  9  .  +  0  Name=X
  "}, 30, "alignment 2 ('ha'): annotation.gff3 gives the sequence 'a' the region 1-29, but the alignment has 30 columns: annotation positions are alignment columns only for an alignment on that reference, without insertion columns, so the region must run from 1 to 30")]
  #[case::no_cds_and_no_region(indoc! {"
    ##gff-version 3
  "}, 30, "alignment 2 ('ha'): annotation.gff3 has no CDS and no ##sequence-region line, so TreeTime cannot check that its positions are the 30 columns of the alignment")]
  #[trace]
  fn test_coding_view_rejects_an_annotation_of_another_alignment(
    #[case] gff3: &str,
    #[case] length: usize,
    #[case] message: &str,
  ) {
    let alignment = AlignmentLabel { number: 2, name: Some("ha".to_owned()) };
    let expected = ResolveError::new(ResolveErrorKind::Annotation, 2, message.to_owned());
    assert_eq!(
      Err(expected),
      coding_view(&gff3_annotation(gff3), "annotation.gff3", length, &alignment),
      "an annotation describes the columns of one alignment: one sequence, a region from 1 to its length"
    );
  }

  mod helpers {
    use crate::partition::coding::CodingView;
    use crate::partition::resolve::AlignmentLabel;
    use indoc::indoc;

    pub(super) const SC2: &str = indoc! {"
      ##gff-version 3
      ##sequence-region MN908947 1 29903
      MN908947  .  CDS  266    13468  .  +  0  Name=ORF1a;gene_name=ORF1a
      MN908947  .  CDS  13468  21555  .  +  0  Name=ORF1b;gene_name=ORF1b
      MN908947  .  CDS  28274  29533  .  +  0  Name=N;gene_name=N
      MN908947  .  CDS  28284  28577  .  +  0  Name=ORF9b;gene_name=ORF9b
    "};

    pub(super) fn label(number: usize) -> AlignmentLabel {
      AlignmentLabel { number, name: None }
    }

    pub(super) fn owner(view: &CodingView, site: usize) -> Option<(&str, Option<&str>, u8)> {
      view.sites()[site - 1].map(|coding| {
        (
          view.cds_label(coding.cds),
          view.peptide_label(&coding),
          coding.codon_position.get(),
        )
      })
    }

    pub(super) fn owners<'a>(view: &'a CodingView, sites: &[usize]) -> Vec<Option<&'a str>> {
      sites
        .iter()
        .map(|&site| owner(view, site).map(|(cds, _, _)| cds))
        .collect()
    }
  }
}
