use crate::output_plan::{OutputSelection, Requested};
use derive_more::{Display, Error};

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct OutputSettings {
  pub coalescent: bool,
  pub trait_probabilities: bool,
  pub sequences: SequenceOutputs,
  pub built_tree: bool,
  pub model: ModelOutputs,
}

impl OutputSettings {
  pub const fn unavailable(self, selection: OutputSelection) -> Option<UnavailableCause> {
    match (self.ruled_out(selection), selection) {
      (Some(cause), _) => Some(cause),
      (None, OutputSelection::Model) => self.model.unavailable(),
      (None, _) => None,
    }
  }

  pub(crate) const fn ruled_out(self, selection: OutputSelection) -> Option<UnavailableCause> {
    match (selection, self.sequences) {
      (OutputSelection::Sequences, SequenceOutputs::NotReconstructed(cause)) => Some(cause),
      (OutputSelection::InferredTreeNwk, _) if !self.built_tree => Some(UnavailableCause::NoTreeBuild),
      _ => None,
    }
  }

  pub(crate) const fn condition(self, selection: OutputSelection) -> Option<OutputCondition> {
    match (selection, self.sequences) {
      (OutputSelection::Sequences, SequenceOutputs::WhenBranchLengthsReestimated) => {
        Some(OutputCondition::BranchLengthsReestimated)
      },
      _ => None,
    }
  }
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum SequenceOutputs {
  #[default]
  Reconstructed,
  WhenBranchLengthsReestimated,
  NotReconstructed(UnavailableCause),
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum ModelOutputs {
  #[default]
  Fitted,
  NoAlignment,
  Parsimony,
}

impl ModelOutputs {
  const fn unavailable(self) -> Option<UnavailableCause> {
    match self {
      Self::Fitted => None,
      Self::NoAlignment => Some(UnavailableCause::NoAlignment),
      Self::Parsimony => Some(UnavailableCause::Parsimony),
    }
  }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Display, Error)]
#[display("{}, but {}", request_text(*selection, *requested), cause.reason(*selection))]
pub struct UnavailableOutput {
  pub selection: OutputSelection,
  pub requested: Requested,
  pub cause: UnavailableCause,
}

impl UnavailableOutput {
  pub fn request_setting(&self) -> String {
    match self.requested {
      Requested::Named => self.selection.setting_key(),
      Requested::All => "output_selection".to_owned(),
    }
  }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum UnavailableCause {
  InputBranchLengths,
  NoAlignment,
  NoTreeBuild,
  Parsimony,
}

impl UnavailableCause {
  pub const fn setting(self) -> &'static str {
    match self {
      Self::InputBranchLengths => "branch_length_mode",
      Self::NoAlignment => "alignment",
      Self::NoTreeBuild => "build_tree",
      Self::Parsimony => "method_anc",
    }
  }

  pub const fn reason(self, selection: OutputSelection) -> &'static str {
    match (self, selection) {
      (Self::InputBranchLengths, _) => {
        "--branch-length-mode input keeps the input branch lengths and reconstructs no sequences"
      },
      (Self::NoAlignment, OutputSelection::Model) => "a run without --alignment fits no substitution model",
      (Self::NoAlignment, _) => "a run without --alignment reconstructs no sequences",
      (Self::NoTreeBuild, _) => "a run without --build-tree builds no tree",
      (Self::Parsimony, _) => "--method-anc parsimony fits no substitution model",
    }
  }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Display, Error)]
#[display("{} was requested, but {}", selection.flag_name(), condition.unmet_reason())]
pub struct UnmetCondition {
  pub selection: OutputSelection,
  pub condition: OutputCondition,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Ord, PartialOrd)]
pub enum OutputCondition {
  BranchLengthsReestimated,
}

impl OutputCondition {
  pub const fn description(self) -> &'static str {
    match self {
      Self::BranchLengthsReestimated => "written when auto resolves to marginal",
    }
  }

  pub const fn requirement(self) -> &'static str {
    match self {
      Self::BranchLengthsReestimated => "branch_length_mode: marginal",
    }
  }

  pub(crate) const fn unmet_reason(self) -> &'static str {
    match self {
      Self::BranchLengthsReestimated => {
        "--branch-length-mode auto resolved to input, which keeps the input branch lengths and reconstructs no sequences"
      },
    }
  }
}

fn request_text(selection: OutputSelection, requested: Requested) -> String {
  match requested {
    Requested::Named => format!("{} was requested", selection.flag_name()),
    Requested::All => format!("--output-selection lists {}", selection.as_ref()),
  }
}
