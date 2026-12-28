#[cfg(test)]
mod __tests__;

pub mod check_config;
pub mod check_inputs;
pub mod command;
pub mod config;
#[cfg(feature = "codegen")]
pub mod contracts;
pub mod error;
pub mod events;
pub mod json_call;
pub mod json_float;
pub mod output_table;
pub mod partition_preview;
pub mod results;
pub mod run;
pub mod run_checks;
pub mod setting_differences;
pub mod version;
pub mod web_command;
pub mod working_folder;

#[cfg(test)]
mod tests {
  use ctor::ctor;
  use treetime_utils::init::global::global_init;

  #[ctor(unsafe)]
  fn init() {
    global_init();
    rayon::ThreadPoolBuilder::new()
      .num_threads(1)
      .build_global()
      .expect("rayon global thread pool initialization failed");
  }
}
