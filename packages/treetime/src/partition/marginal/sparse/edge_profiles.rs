use crate::partition::storage::sparse::{FixedProfiles, SparseEdgeBackward, SparseEdgeForward};
use eyre::{OptionExt, Report};
use treetime_utils::interval::range::range_contains;
use treetime_utils::make_internal_report;

/// The forward division refines the child layout. Every reference change and
/// explicit site on either side is listed with its child label. Within each
/// remaining group the subtree uses one fixed table, including for the default.
/// In forward division, an origin has a missing parent factor. Grouping
/// merges only identical factors, so the first site classifies the whole
/// group and the default table contains only inherited sites.
pub(crate) fn visit_edge_profiles(
  backward: &SparseEdgeBackward,
  forward: &SparseEdgeForward,
  mut visit: impl FnMut(EdgeProfilePair<'_>),
) -> Result<usize, Report> {
  let outside = &forward.msg_to_child;
  let subtree = &backward.msg_to_parent;
  let mut covered = 0;
  for (&pos, site) in &outside.variable {
    if range_contains(&backward.origins, pos) {
      continue;
    }
    covered += 1;
    visit(EdgeProfilePair {
      count: 1,
      outside: site.dis,
      subtree: subtree
        .profile_at(pos, site.state)
        .ok_or_eyre("Missing subtree profile")?,
    });
  }

  let mut shared = |parent: &FixedProfiles, child: &FixedProfiles| -> Result<(), Report> {
    for fixed in parent.iter().filter(|entry| entry.count > 0) {
      let subtree = child.get(fixed.state).ok_or_else(|| {
        make_internal_report!(
          "The subtree message has no shared profile of state {}, which the outside message counts {} times",
          fixed.state,
          fixed.count
        )
      })?;
      covered += fixed.count;
      visit(EdgeProfilePair {
        count: fixed.count,
        outside: &fixed.dis,
        subtree: &subtree.dis,
      });
    }
    Ok(())
  };
  for group in outside.partial.iter() {
    let &(start, _) = group.ranges.first().ok_or_eyre("Empty edge profile group")?;
    if !range_contains(&backward.origins, start) {
      shared(&group.fixed, subtree.fixed_profiles_at(start))?;
    }
  }
  shared(&outside.fixed, &subtree.fixed)?;
  Ok(covered)
}

#[derive(Clone, Debug)]
pub(crate) struct EdgeProfilePair<'a> {
  pub(crate) count: usize,
  pub(crate) outside: &'a [f64],
  pub(crate) subtree: &'a [f64],
}
