use std::env;

const RELEASE: &str = "1-2026-12-10_16-59-31";

const LIBRARIES: [Library; 3] = [
  Library {
    name: "CMAPLE",
    cfg: "tt_cmaple",
    windows_libs: &[],
    variants: &[
      Variant {
        module: "tt_cmaple_omp",
        openmp: true,
      },
      Variant {
        module: "tt_cmaple",
        openmp: false,
      },
    ],
  },
  Library {
    name: "IQ-TREE",
    cfg: "tt_iqtree",
    windows_libs: &["winpthread"],
    variants: &[
      Variant {
        module: "tt_iqtree_omp",
        openmp: true,
      },
      Variant {
        module: "tt_iqtree",
        openmp: false,
      },
    ],
  },
  Library {
    name: "FastTree",
    cfg: "tt_fasttree",
    windows_libs: &[],
    variants: &[
      Variant {
        module: "tt_fasttree_omp",
        openmp: true,
      },
      Variant {
        module: "tt_fasttree",
        openmp: false,
      },
    ],
  },
];

fn main() {
  for library in &LIBRARIES {
    println!("cargo::rustc-check-cfg=cfg({})", library.cfg);
    println!("cargo::rustc-check-cfg=cfg({}_omp)", library.cfg);
  }
  let missing: Vec<&str> = LIBRARIES
    .iter()
    .filter(|library| !link(library))
    .map(|library| library.name)
    .collect();
  if !missing.is_empty() {
    println!(
      "cargo::warning=pkg-config finds no archive of {} of the build_phylo release phylo-{RELEASE} for this target, so this build of TreeTime has no tree-building method of these libraries; the build container installs the archives",
      missing.join(", ")
    );
  }
}

fn link(library: &Library) -> bool {
  let linked = library.variants.iter().find(|variant| probe(variant.module));
  if let Some(variant) = linked {
    println!("cargo::rustc-cfg={}", library.cfg);
    if variant.openmp {
      println!("cargo::rustc-cfg={}_omp", library.cfg);
    }
    if env::var("CARGO_CFG_TARGET_OS").is_ok_and(|os| os == "windows") {
      for lib in library.windows_libs {
        println!("cargo::rustc-link-lib=static:-bundle={lib}");
      }
    }
  }
  linked.is_some()
}

fn probe(module: &str) -> bool {
  pkg_config::Config::new()
    .exactly_version(RELEASE)
    .statik(true)
    .probe(module)
    .inspect_err(|error| eprintln!("{error}"))
    .is_ok()
}

struct Library {
  name: &'static str,
  cfg: &'static str,
  windows_libs: &'static [&'static str],
  variants: &'static [Variant],
}

struct Variant {
  module: &'static str,
  openmp: bool,
}
