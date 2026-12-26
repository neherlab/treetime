use crate::partition::marginal::reconstruction::SparseReconstruction;
use crate::partition::marginal::sparse::message::propagate_site;
use crate::partition::storage::sparse::{FixedProfiles, PartialGroup, SiteProfile, SparseSeqDistribution};
use crate::partition::storage::var_pos_map::VarPosMap;
use std::borrow::Cow;
use treetime_graph::node::GraphNodeKey;
use treetime_graph::schedule::GraphSchedule;
use treetime_utils::interval::range_difference::range_difference;
use treetime_utils::interval::range_intersection::range_intersection;

/// At sites without evidence below an edge, its parent-side message is just
/// the parent posterior. Stop at the first informative ancestor for each range.
/// The result is for lookup only. No likelihood or site counts are added.
pub(crate) fn complete_message<'a>(
  sparse: &SparseReconstruction,
  schedule: &GraphSchedule<'_>,
  mut key: GraphNodeKey,
  message: &'a SparseSeqDistribution,
  missing: &[(usize, usize)],
) -> Cow<'a, SparseSeqDistribution> {
  if missing.is_empty() {
    return Cow::Borrowed(message);
  }
  let mut groups = message.partial.iter().cloned().collect::<Vec<_>>();
  let mut variable = VarPosMap::default();
  let mut remaining = missing.to_vec();
  let mut distance = 0.0;
  loop {
    let no_data = &sparse.partition.obs_nodes[&key].ranges.non_char;
    let covered = range_difference(&remaining, no_data);
    if !covered.is_empty() {
      let profile = &sparse.node_states[&key].profile;
      let transition = (distance > 0.0).then(|| sparse.gtr.expQt(distance));
      let transform = |dis: &[f64]| match &transition {
        Some(matrix) => propagate_site(matrix, dis),
        None => SiteProfile::from_slice(dis),
      };
      for &(start, end) in &covered {
        for (pos, site) in profile.variable.profiles_in_range(start, end) {
          variable.insert(pos, site.state, &transform(site.dis));
        }
      }
      let mut default = covered;
      for group in profile.partial.iter() {
        let ranges = range_intersection(&[default.clone(), group.ranges.to_vec()]);
        if !ranges.is_empty() {
          default = range_difference(&default, &ranges);
          groups.push(PartialGroup {
            ranges: ranges.into(),
            fixed: group.fixed.map_dis(|dis| transform(dis)),
          });
        }
      }
      if !default.is_empty() {
        groups.push(PartialGroup {
          ranges: default.into(),
          fixed: profile.fixed.map_dis(|dis| transform(dis)),
        });
      }
    }
    remaining = range_intersection(&[remaining, no_data.clone()]);
    if remaining.is_empty() {
      break;
    }
    let Some((_, parent, edge)) = sparse.partition.inheritance.parent(schedule, key) else {
      let alphabet = &sparse.partition.alphabet;
      let mut fixed = FixedProfiles::default();
      for state in alphabet.canonical().chain([alphabet.unknown(), alphabet.gap()]) {
        fixed.insert(state, 0, sparse.gtr.pi().iter().copied().collect());
      }
      groups.push(PartialGroup {
        ranges: remaining.into(),
        fixed,
      });
      break;
    };
    distance += sparse.edges.forward[&edge].branch_length;
    key = parent;
  }
  for (&pos, site) in &message.variable {
    variable.insert(pos, site.state, site.dis);
  }
  Cow::Owned(SparseSeqDistribution {
    variable,
    fixed: message.fixed.clone(),
    partial: groups.into_iter().collect(),
    log_lh: message.log_lh,
  })
}
