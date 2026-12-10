#[cfg(test)]
mod tests {
  use crate::build::resolve::{Resolved, resolve_params};
  use helpers::{Args, Params, Preset};
  use pretty_assertions::assert_eq;
  use rstest::rstest;

  #[rustfmt::skip]
  #[rstest]
  #[case::library_default(     (None,                None),    (Preset::Plain, 1))]
  #[case::preset_over_default( (Some(Preset::Tuned), None),    (Preset::Tuned, 2))]
  #[case::user_over_default(   (None,                Some(3)), (Preset::Plain, 3))]
  #[case::user_over_preset(    (Some(Preset::Tuned), Some(3)), (Preset::Tuned, 3))]
  #[trace]
  fn test_resolve_params_order(
    #[case] (preset, value): (Option<Preset>, Option<u32>),
    #[case] (expected_preset, expected_value): (Preset, u32),
  ) {
    let expected = Resolved {
      preset: expected_preset,
      params: Params { value: expected_value },
    };
    assert_eq!(expected, resolve_params(&Args { preset, value }));
  }

  mod helpers {
    use crate::build::resolve::ParamArgs;
    use smart_default::SmartDefault;

    #[derive(Clone, Copy, Debug, PartialEq, Eq, SmartDefault)]
    pub(super) struct Params {
      #[default = 1]
      pub(super) value: u32,
    }

    #[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
    pub(super) enum Preset {
      #[default]
      Plain,
      Tuned,
    }

    #[derive(Clone, Copy, Debug, Default)]
    pub(super) struct Args {
      pub(super) preset: Option<Preset>,
      pub(super) value: Option<u32>,
    }

    impl ParamArgs for Args {
      type Params = Params;
      type Preset = Preset;

      fn preset(&self) -> Option<Preset> {
        self.preset
      }

      fn preset_args(preset: Preset) -> Self {
        match preset {
          Preset::Plain => Self::default(),
          Preset::Tuned => Self {
            preset: None,
            value: Some(2),
          },
        }
      }

      fn overlay(&self, params: Params) -> Params {
        Params {
          value: self.value.unwrap_or(params.value),
        }
      }
    }
  }
}
