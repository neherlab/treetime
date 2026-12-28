mod call;
#[cfg(target_os = "emscripten")]
mod direct;
mod ffi;
mod library;
#[cfg(not(target_os = "emscripten"))]
mod worker;

pub use library::{BuildError, BuildErrorKind, Built, Callbacks, Library, LogLevel, Request, build};
