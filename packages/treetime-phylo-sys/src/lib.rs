#[cfg(test)]
mod __tests__;
mod call;
#[cfg(target_os = "emscripten")]
mod direct;
mod ffi;
mod library;
#[cfg(not(target_os = "emscripten"))]
mod worker;

pub use library::{BuildError, BuildErrorKind, Built, Callbacks, Library, LogLevel, Request, build};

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
