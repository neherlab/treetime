use std::env;

const RELEASE: &str = "1-2026-12-10_16-59-31";

const LIBRARIES: [Library; 6] = [
  Library {
    name: "CMAPLE",
    cfg: "tt_cmaple",
    windows_libs: &[],
    variants: &[
      Variant {
        module: "tt_cmaple_omp",
        threads: ThreadKind::Openmp,
      },
      Variant {
        module: "tt_cmaple",
        threads: ThreadKind::Single,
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
        threads: ThreadKind::Openmp,
      },
      Variant {
        module: "tt_iqtree",
        threads: ThreadKind::Single,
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
        threads: ThreadKind::Openmp,
      },
      Variant {
        module: "tt_fasttree",
        threads: ThreadKind::Single,
      },
    ],
  },
  Library {
    name: "RAxML-NG",
    cfg: "tt_raxmlng",
    windows_libs: &[],
    variants: &[
      Variant {
        module: "tt_raxmlng_pthreads",
        threads: ThreadKind::Pthreads,
      },
      Variant {
        module: "tt_raxmlng",
        threads: ThreadKind::Single,
      },
    ],
  },
  Library {
    name: "RAxML 8",
    cfg: "tt_raxml8",
    windows_libs: &[],
    variants: &[
      Variant {
        module: "tt_raxml8_pthreads",
        threads: ThreadKind::Pthreads,
      },
      Variant {
        module: "tt_raxml8",
        threads: ThreadKind::Single,
      },
    ],
  },
  Library {
    name: "VeryFastTree",
    cfg: "tt_veryfasttree",
    windows_libs: &[],
    variants: &[
      Variant {
        module: "tt_veryfasttree_omp",
        threads: ThreadKind::Openmp,
      },
      Variant {
        module: "tt_veryfasttree",
        threads: ThreadKind::Single,
      },
    ],
  },
];

fn main() {
  for library in &LIBRARIES {
    println!("cargo::rustc-check-cfg=cfg({})", library.cfg);
    for variant in library
      .variants
      .iter()
      .filter(|variant| variant.threads != ThreadKind::Single)
    {
      println!(
        "cargo::rustc-check-cfg=cfg({}{})",
        library.cfg,
        variant.threads.cfg_suffix()
      );
    }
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
    if variant.threads != ThreadKind::Single {
      println!("cargo::rustc-cfg={}{}", library.cfg, variant.threads.cfg_suffix());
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
  threads: ThreadKind,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum ThreadKind {
  Single,
  Openmp,
  Pthreads,
}

impl ThreadKind {
  const fn cfg_suffix(self) -> &'static str {
    match self {
      Self::Single => "",
      Self::Openmp => "_omp",
      Self::Pthreads => "_pthreads",
    }
  }
}
