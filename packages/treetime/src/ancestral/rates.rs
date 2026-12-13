use crate::cancel::Cancel;
use crate::gtr::expanding_bracket::RangeEnd;
use crate::gtr::refinement::{RateCase, RateChoice, RateRangeEdge};
use crate::partition::marginal::reconstruction::MarginalReconstruction;
use crate::progress::LogSink;
use crate::{progress_info, progress_warn};
use eyre::Report;
use itertools::izip;
use treetime_graph::graph::Graph;
use treetime_graph::key_map::EdgeMap;

/// Estimates the substitution rate of every partition whose rate is `estimated`, by maximum likelihood on the given
/// branch lengths, and reports each estimate
pub(crate) fn estimate_rates(
  reconstructions: Vec<MarginalReconstruction>,
  estimated: &[bool],
  labels: &[String],
  graph: &Graph,
  branch_lengths: &EdgeMap<f64>,
  cancel: &dyn Cancel,
  log: &dyn LogSink,
) -> Result<Vec<MarginalReconstruction>, Report> {
  izip!(reconstructions, estimated, labels)
    .map(|(reconstruction, &estimated, label)| {
      if !estimated {
        return Ok(reconstruction);
      }
      let center = reconstruction.model().gtr().mu();
      let (reconstruction, choice) =
        reconstruction.with_estimated_rate(graph, branch_lengths, RateRangeEdge::Expand { center }, cancel, log)?;
      report_rate(label, choice, log);
      Ok(reconstruction)
    })
    .collect()
}

fn report_rate(label: &str, rate: RateChoice, log: &dyn LogSink) {
  match rate.case {
    RateCase::End(RangeEnd::Lower) => progress_warn!(
      log,
      "{label}: the likelihood still rises as the substitution rate falls to mu = {:.3e}, the lower end of the \
       search, so the data do not bound the rate. An alignment without changes on the tree gives this. The \
       reconstruction uses this rate",
      rate.mu
    ),
    RateCase::End(RangeEnd::Upper) => progress_warn!(
      log,
      "{label}: the likelihood still rises as the substitution rate grows to mu = {:.3e}, the upper end of the \
       search, so the data do not bound the rate. A saturated alignment, whose sequences differ at most sites, \
       gives this. The reconstruction uses this rate",
      rate.mu
    ),
    RateCase::Optimum | RateCase::Start => {},
  }
  progress_info!(
    log,
    "{label}: substitution rate mu = {:.6e} per unit of the input branch length, estimated by maximum likelihood \
     in {} likelihood evaluations",
    rate.mu,
    rate.evaluations
  );
}
