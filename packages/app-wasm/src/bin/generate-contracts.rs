use app_wasm::contracts::contracts_document;
use ctor::ctor;
use deser::adapters::As;
use deser_serde::Serde;
use std::path::PathBuf;
use treetime_utils::init::global::global_init;
use treetime_utils::io::json::{JsonPretty, json_write_file};

#[ctor(unsafe)]
fn init() {
  global_init();
}

fn main() -> eyre::Result<()> {
  let out = std::env::args()
    .nth(1)
    .map_or_else(|| PathBuf::from("packages/app-contracts/contracts.json"), PathBuf::from);
  json_write_file(&out, &As::<_, Serde>::new(&contracts_document()?), JsonPretty(true))
}
