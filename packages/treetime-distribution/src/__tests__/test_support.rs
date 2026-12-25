#[cfg(test)]
pub(crate) mod tests {
  pub(crate) mod helpers {
    use crate::Distribution;
    use crate::distribution_core::function::DistributionFunction;

    pub(crate) fn function(dist: &Distribution) -> &DistributionFunction {
      match dist {
        Distribution::Function(f) => f,
        other => panic!("expected a Function distribution, got {other:?}"),
      }
    }

    pub(crate) fn into_function(dist: Distribution) -> DistributionFunction {
      match dist {
        Distribution::Function(f) => f,
        other => panic!("expected a Function distribution, got {other:?}"),
      }
    }
  }
}
