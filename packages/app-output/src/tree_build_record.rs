use deser_value::Value;
use eyre::{Report, WrapErr};
use treetime::build::build_tree::TreeBuildProvenance;

pub(crate) fn tree_build_value(provenance: Option<&TreeBuildProvenance>) -> Result<Option<Value>, Report> {
  provenance
    .map(|provenance| deser_value::to_value(provenance).wrap_err("When recording how the tree was built"))
    .transpose()
}
