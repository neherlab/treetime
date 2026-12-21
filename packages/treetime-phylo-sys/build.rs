const RELEASE: &str = "1-2026-12-10_16-59-31";

const LIBRARIES: [Library; 6] = [
  Library {
    name: "CMAPLE",
    cfg: "tt_cmaple",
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

#[cfg_attr(
  dylint_lib = "custom",
  expect(debug_remnants, reason = "Cargo reads build directives from stdout")
)]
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

#[cfg_attr(
  dylint_lib = "custom",
  expect(debug_remnants, reason = "Cargo reads cfg directives from stdout")
)]
fn link(library: &Library) -> bool {
  let linked = library.variants.iter().find(|variant| probe(variant.module));
  if let Some(variant) = linked {
    println!("cargo::rustc-cfg={}", library.cfg);
    if variant.threads != ThreadKind::Single {
      println!("cargo::rustc-cfg={}{}", library.cfg, variant.threads.cfg_suffix());
    }
  }
  linked.is_some()
}

#[cfg_attr(
  dylint_lib = "custom",
  expect(debug_remnants, reason = "Cargo captures pkg-config diagnostics on stderr")
)]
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
