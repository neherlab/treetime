pub fn resolve_params<A: ParamArgs>(args: &A) -> Resolved<A::Params, A::Preset> {
  let preset = args.preset().unwrap_or_default();
  let params = A::preset_args(preset).overlay(A::Params::default());
  Resolved {
    preset,
    params: args.overlay(params),
  }
}

pub trait ParamArgs {
  type Params: Default;
  type Preset: Copy + Default;

  fn preset(&self) -> Option<Self::Preset>;

  fn preset_args(preset: Self::Preset) -> Self;

  fn overlay(&self, params: Self::Params) -> Self::Params;
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Resolved<P, S> {
  pub preset: S,
  pub params: P,
}
