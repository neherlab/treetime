use crate::annotation::model::{SequenceRegion, Strand};
use itertools::Itertools;

pub(super) fn order_pieces(
  spans: &[RowSpan],
  strand: Strand,
  region: Option<&SequenceRegion>,
) -> Result<Vec<Piece>, Rejection> {
  let unwrapped = match region {
    Some(region) => unwrap_across_origin(spans, region)?,
    None => spans.to_vec(),
  };
  let length = region.map(|region| region.end);

  let mut pieces = unwrapped
    .iter()
    .enumerate()
    .sorted_by_key(|(_, span)| (span.start, span.end))
    .flat_map(|(row, span)| split_at_origin(row, span, length))
    .collect_vec();
  if strand == Strand::Reverse {
    pieces.reverse();
  }
  let rows_before = pieces.iter().map(|piece| piece.row).collect_vec();
  Ok(
    pieces
      .into_iter()
      .enumerate()
      .map(|(index, piece)| Piece {
        first_of_row: index == 0 || rows_before[index - 1] != piece.row,
        ..piece
      })
      .collect(),
  )
}

#[derive(Clone, Debug)]
pub(super) struct RowSpan {
  pub(super) start: usize,
  pub(super) end: usize,
  pub(super) line: usize,
}

#[derive(Clone, Debug)]
pub(super) struct Piece {
  pub(super) start: usize,
  pub(super) end: usize,
  pub(super) line: usize,
  pub(super) row: usize,
  pub(super) first_of_row: bool,
}

#[derive(Clone, Debug)]
pub(super) struct Rejection {
  pub(super) reason: String,
  pub(super) fix: String,
}

impl Rejection {
  pub(super) fn new(reason: impl Into<String>, fix: impl Into<String>) -> Self {
    Self {
      reason: reason.into(),
      fix: fix.into(),
    }
  }

  pub(super) fn text(&self) -> String {
    format!("{}; {}", self.reason, self.fix)
  }
}

fn unwrap_across_origin(spans: &[RowSpan], region: &SequenceRegion) -> Result<Vec<RowSpan>, Rejection> {
  let length = region.end;
  let id = &region.id;
  for span in spans {
    let RowSpan { start, end, line } = span;
    if *start > length {
      return Err(Rejection::new(
        format!("the row on line {line} starts at {start}, past the end of sequence '{id}' (length {length})"),
        "correct the coordinates",
      ));
    }
    if *end > length && !region.circular {
      return Err(Rejection::new(
        format!(
          "the row on line {line} ends at {end}, past the end of sequence '{id}' (length {length}), which is not \
           marked circular"
        ),
        "correct the coordinates, or add Is_circular=true to the region row of a circular sequence",
      ));
    }
    if end - start + 1 > length {
      return Err(Rejection::new(
        format!("the row on line {line} is longer than sequence '{id}' (length {length})"),
        "correct the coordinates",
      ));
    }
  }

  let crosses_in_two_rows = region.circular
    && spans.iter().all(|span| span.end <= length)
    && spans.iter().any(|span| span.end == length)
    && spans.iter().any(|span| span.start == 1);
  if !crosses_in_two_rows {
    return Ok(spans.to_vec());
  }

  let sorted = (0..spans.len())
    .sorted_by_key(|&index| (spans[index].start, spans[index].end))
    .collect_vec();
  let first_after_gap = sorted
    .iter()
    .tuple_windows()
    .enumerate()
    .max_by_key(|&(_, (&before, &after))| spans[after].start.saturating_sub(spans[before].end))
    .map_or(0, |(position, _)| position + 1);
  let past_origin = &sorted[..first_after_gap];
  Ok(
    spans
      .iter()
      .enumerate()
      .map(|(index, span)| {
        if past_origin.contains(&index) {
          RowSpan {
            start: span.start + length,
            end: span.end + length,
            line: span.line,
          }
        } else {
          span.clone()
        }
      })
      .collect(),
  )
}

fn split_at_origin(row: usize, span: &RowSpan, length: Option<usize>) -> Vec<Piece> {
  let piece = |start, end| Piece {
    start,
    end,
    line: span.line,
    row,
    first_of_row: false,
  };
  match length {
    Some(length) if span.start > length => vec![piece(span.start - length, span.end - length)],
    Some(length) if span.end > length => vec![piece(span.start, length), piece(1, span.end - length)],
    _ => vec![piece(span.start, span.end)],
  }
}
