//! Suppressing a deletion followed by an insertion can *add* evidence
//! to a previously unknown ancestor. Recover that domain once per prune.
use super::super::super::counts::Counts;
use super::*;

#[derive(Default)]
pub(super) struct Extension {
  pub(super) domains: BTreeMap<GraphNodeKey, (Vec<(usize, usize)>, Counts)>,
  outside: BTreeMap<GraphEdgeKey, SparseSeqDistribution>,
}

#[expect(clippy::multiple_inherent_impl, reason = "methods are split across files by concern")]
impl Walk<'_> {
  pub(super) fn missing(&self, key: GraphNodeKey) -> &[(usize, usize)] {
    self
      .extension
      .and_then(|x| x.domains.get(&key))
      .map_or_else(|| self.counts.missing(key), |row| &row.0)
  }

  pub(super) fn observed(&self, key: GraphNodeKey) -> &Counts {
    self
      .extension
      .and_then(|x| x.domains.get(&key))
      .map_or_else(|| self.counts.observed(key), |row| &row.1)
  }

  pub(super) fn outside(&self, edge: GraphEdgeKey) -> &SparseSeqDistribution {
    self
      .extension
      .and_then(|x| x.outside.get(&edge))
      .unwrap_or_else(|| &self.fit.edges.forward[&edge].msg_to_child)
  }

  // Excluding the child leaves the fitted siblings and the (possibly
  // extended) parent direction. Neither contains the cut.
  pub(super) fn excluding(&self, parent: GraphNodeKey, edge: GraphEdgeKey) -> Result<SparseSeqDistribution, Report> {
    let fresh = Walk {
      method: Method::Fresh,
      ..*self
    };
    let frame = fresh.frame(parent, edge, None, &[])?;
    Ok(fresh.outgoing(&frame, edge, true)?.0)
  }

  pub(super) fn extend(&self, prune: &Prune, coverage: &Coverage<'_>) -> Result<Extension, Report> {
    let mut extra = Extension::default();
    let Some(s) = &prune.suppressed else { return Ok(extra) };
    let mut key = s.above;
    let mut stack = Vec::new();
    loop {
      let missing = self.counts.missing(key);
      let gained = range_difference(missing, coverage.missing(key));
      if gained.is_empty() {
        break;
      }
      self.cancel.check()?;
      let mut counts = self.counts.observed(key).clone();
      for &(lo, hi) in &gained {
        self.counts.add_unlisted(key, lo, hi, std::iter::empty(), &mut counts)?;
      }
      // Keep the fitted domain where coverage was lost: the neutral
      // descendant factor there is still needed by the upward score.
      extra.domains.insert(key, (range_difference(missing, &gained), counts));
      let Some((parent, edge)) = self.schedule.parent(key) else {
        break;
      };
      stack.push((parent, edge, key));
      key = parent;
    }
    while let Some((parent, edge, child)) = stack.pop() {
      self.cancel.check()?;
      let expanded = Walk {
        extension: Some(&extra),
        ..*self
      };
      let above = expanded.excluding(parent, edge)?;
      let outside = expanded.reindex(parent, child, edge, &above)?;
      extra.outside.insert(edge, outside);
    }
    Ok(extra)
  }
}
