use crate::web_command::WebCommand;
use app_output::output_plan::OutputSelection;

pub fn output_table(command: WebCommand) -> OutputTable {
  match command {
    WebCommand::Timetree => OutputTable {
      required: &[
        OutputSelection::Auspice,
        OutputSelection::Tracelog,
        OutputSelection::Rtt,
        OutputSelection::Model,
      ],
      optional: &[
        OutputSelection::ClockModel,
        OutputSelection::NodeData,
        OutputSelection::Coalescent,
      ],
    },
    WebCommand::Clock => OutputTable {
      required: &[OutputSelection::Auspice],
      optional: &[OutputSelection::ClockModel, OutputSelection::Rtt],
    },
    WebCommand::Optimize => OutputTable {
      required: &[OutputSelection::Auspice, OutputSelection::Model],
      optional: &[OutputSelection::NodeData],
    },
    WebCommand::Ancestral => OutputTable {
      required: &[OutputSelection::Auspice, OutputSelection::Model],
      optional: &[],
    },
    WebCommand::Prune | WebCommand::Build => OutputTable {
      required: &[OutputSelection::Auspice],
      optional: &[],
    },
  }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct OutputTable {
  pub required: &'static [OutputSelection],
  pub optional: &'static [OutputSelection],
}

impl OutputTable {
  pub fn read(&self) -> impl Iterator<Item = OutputSelection> {
    self.required.iter().chain(self.optional).copied()
  }
}
