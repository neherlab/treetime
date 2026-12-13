use gcollections::ops::Bounded;
use intervallum::IntervalSet;
use intervallum::interval_set::ToIntervalSet;
use itertools::Itertools;

pub type RangeCollection = Vec<Range>;
pub type Range = (usize, usize);

/// Whether one of `ranges` holds `pos`. The ranges must be sorted and disjoint, as the range operations of this
/// module return them.
pub fn range_contains(ranges: &[(usize, usize)], pos: usize) -> bool {
  range_position(ranges, pos, |&range| range).is_some()
}

/// Index of the entry of `items` whose range, the start and end that `bounds` reads from it, holds `pos`. The ranges
/// must be sorted by start and disjoint.
pub fn range_position<T>(items: &[T], pos: usize, bounds: impl Fn(&T) -> (usize, usize)) -> Option<usize> {
  let after = items.partition_point(|item| bounds(item).0 <= pos);
  after.checked_sub(1).filter(|&index| pos < bounds(&items[index]).1)
}

pub fn range_contains_iter<'a>(mut ranges: impl Iterator<Item = &'a (usize, usize)> + 'a, pos: usize) -> bool {
  ranges.any(|(start, end)| *start <= pos && pos < *end)
}

pub fn to_interval_sets<'a>(
  range_sets: impl Iterator<Item = &'a Vec<(usize, usize)>> + 'a,
) -> impl Iterator<Item = IntervalSet<usize>> + 'a {
  range_sets.map(to_interval_set)
}

pub fn to_interval_set(range_set: impl AsRef<[(usize, usize)]>) -> IntervalSet<usize> {
  range_set
    .as_ref()
    .iter()
    .map(|(start, end)| (*start, end.saturating_sub(1)))
    .collect_vec()
    .to_interval_set()
}

pub fn from_interval_set(interval_set: IntervalSet<usize>) -> impl Iterator<Item = (usize, usize)> {
  interval_set
    .into_iter()
    .map(|interval| (interval.lower(), interval.upper().saturating_add(1)))
    .filter(|(start, end)| end > start)
}
