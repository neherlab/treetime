use crate::alphabet::alphabet_config::AlphabetConfig;
use crate::alphabet::char_slots::CharSlots;
use crate::{make_report, vec_u8};
use eyre::Report;
use indexmap::{IndexMap, indexmap};
use itertools::{Itertools, izip};
use ndarray::{Array1, Array2};
use smart_default::SmartDefault;
use std::borrow::Borrow;
use std::fmt::Display;
use std::sync::Arc;
use strum_macros::Display;
use treetime_primitives::{AlphabetLike, AsciiChar, AsciiTable, BitSet128, StateSet, stateset};

pub(crate) const NON_CHAR: AsciiChar = AsciiChar::from_byte_unchecked(b'.');
pub(crate) const VARIABLE_CHAR: AsciiChar = AsciiChar::from_byte_unchecked(b'~');
pub(crate) const FILL_CHAR: AsciiChar = AsciiChar::from_byte_unchecked(b' ');

#[derive(Debug, PartialEq)]
struct AlphabetTables {
  char_to_set: AsciiTable<Option<StateSet>>,
  canonical_for_char: AsciiTable<Option<StateSet>>,
  single_char_sets: StateSet,
  nuc_set_to_char: Option<[Option<AsciiChar>; 16]>,
  set_to_char: IndexMap<StateSet, AsciiChar>,
  char_to_index: AsciiTable<Option<usize>>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Alphabet {
  name: AlphabetName,
  all: StateSet,
  canonical: StateSet,
  ambiguous_keys: StateSet,
  determined: StateSet,
  unknown: AsciiChar,
  gap: AsciiChar,
  profile_map: ProfileMap,
  tables: Arc<AlphabetTables>,
  index_to_char: Vec<AsciiChar>,
  char_slots: Arc<CharSlots>,
}

impl Default for Alphabet {
  #[expect(
    clippy::expect_used,
    reason = "the nucleotide alphabet is built from fixed tables, and the alphabet tests build it"
  )]
  fn default() -> Self {
    Self::new(AlphabetName::Nuc).expect("Failed to create default alphabet")
  }
}

impl Alphabet {
  pub fn new(name: AlphabetName) -> Result<Self, Report> {
    match name {
      AlphabetName::Nuc => Self::with_config(
        name,
        &AlphabetConfig {
          canonical: vec_u8!['A', 'C', 'G', 'T'],
          ambiguous: indexmap! {
            b'R' => vec_u8!['A', 'G'],
            b'Y' => vec_u8!['C', 'T'],
            b'S' => vec_u8!['C', 'G'],
            b'W' => vec_u8!['A', 'T'],
            b'K' => vec_u8!['G', 'T'],
            b'M' => vec_u8!['A', 'C'],
            b'D' => vec_u8!['A', 'G', 'T'],
            b'H' => vec_u8!['A', 'C', 'T'],
            b'B' => vec_u8!['C', 'G', 'T'],
            b'V' => vec_u8!['A', 'C', 'G'],
          },
          unknown: b'N',
          gap: b'-',
        },
      ),
      AlphabetName::Aa => Self::with_config(
        name,
        &AlphabetConfig {
          canonical: vec_u8![
            'A', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'K', 'L', 'M', 'N', 'P', 'Q', 'R', 'S', 'T', 'V', 'W', 'Y', '*',
          ],
          ambiguous: indexmap! {
            b'B' => vec_u8!['N', 'D'],
            b'Z' => vec_u8!['Q', 'E'],
            b'J' => vec_u8!['L', 'I'],
          },
          unknown: b'X',
          gap: b'-',
        },
      ),
      AlphabetName::AaNoStop => Self::with_config(
        name,
        &AlphabetConfig {
          canonical: vec_u8![
            'A', 'C', 'D', 'E', 'F', 'G', 'H', 'I', 'K', 'L', 'M', 'N', 'P', 'Q', 'R', 'S', 'T', 'V', 'W', 'Y',
          ],
          ambiguous: indexmap! {
            b'B' => vec_u8!['N', 'D'],
            b'Z' => vec_u8!['Q', 'E'],
            b'J' => vec_u8!['L', 'I'],
          },
          unknown: b'X',
          gap: b'-',
        },
      ),
    }
  }

  pub(crate) fn with_config(name: AlphabetName, config: &AlphabetConfig) -> Result<Self, Report> {
    let AlphabetConfig {
      canonical,
      ambiguous,
      unknown,
      gap,
    } = config;

    let gap = AsciiChar::try_new(*gap)?;
    let unknown = AsciiChar::try_new(*unknown)?;

    let canonical = StateSet::from_iter(canonical);

    let ambiguous: IndexMap<AsciiChar, Vec<AsciiChar>> = ambiguous
      .iter()
      .map(|(k, v)| -> Result<_, Report> {
        let key = AsciiChar::try_new(*k)?;
        let values = v
          .iter()
          .copied()
          .map(AsciiChar::try_new)
          .collect::<Result<Vec<_>, _>>()?;
        Ok((key, values))
      })
      .collect::<Result<_, _>>()?;
    let ambiguous_keys = ambiguous.keys().collect();

    let undetermined = stateset! {unknown, gap};
    let determined = StateSet::from_union([canonical, ambiguous_keys]);
    let all = StateSet::from_union([canonical, ambiguous_keys, undetermined]);

    let profile_map = config.create_profile_map()?;

    let mut char_to_set = AsciiTable::default();
    let mut set_to_char: SetToChar = IndexMap::new();
    for c in canonical.iter() {
      let s = StateSet::from_char(c);
      char_to_set[c] = Some(s);
      set_to_char.insert(s, c);
    }
    for (&key, chars) in &ambiguous {
      let s = StateSet::from_iter(chars);
      char_to_set[key] = Some(s);
      set_to_char.insert(s, key);
    }
    char_to_set[gap] = Some(StateSet::from_char(gap));
    set_to_char.insert(StateSet::from_char(gap), gap);
    char_to_set[unknown] = Some(StateSet::from_char(unknown));
    set_to_char.insert(StateSet::from_char(unknown), unknown);

    let mut canonical_for_char = AsciiTable::default();
    for c in all.iter() {
      canonical_for_char[c] = if c == unknown {
        Some(canonical)
      } else {
        char_to_set[c].map(|set| set.intersection(&canonical))
      };
    }

    let mut single_char_sets = StateSet::default();
    for (&set, &ch) in &set_to_char {
      if set.len() == 1 && set.get_one() == ch {
        single_char_sets = StateSet::from_union([single_char_sets, set]);
      }
    }

    let mut char_to_index = AsciiTable::default();
    let mut index_to_char = Vec::with_capacity(canonical.len());
    for (i, &b) in config.canonical.iter().enumerate() {
      let c = AsciiChar::try_new(b)?;
      char_to_index[c] = Some(i);
      index_to_char.push(c);
    }

    let nuc_set_to_char = (index_to_char.len() == 4).then(|| {
      let mut table = [None; 16];
      for (&set, &ch) in &set_to_char {
        if set.difference(&canonical).is_empty() {
          let mut mask = 0_usize;
          for (bit, &canon) in index_to_char.iter().enumerate() {
            if set.contains(canon) {
              mask |= 1 << bit;
            }
          }
          table[mask] = Some(ch);
        }
      }
      table
    });

    Ok(Self {
      name,
      all,
      canonical,
      ambiguous_keys,
      determined,
      unknown,
      gap,
      profile_map,
      tables: Arc::new(AlphabetTables {
        char_to_set,
        canonical_for_char,
        single_char_sets,
        nuc_set_to_char,
        set_to_char,
        char_to_index,
      }),
      index_to_char,
      char_slots: Arc::new(CharSlots::new(all.iter())),
    })
  }

  #[inline]
  pub(crate) fn get_profile(&self, c: AsciiChar) -> Result<&Array1<f64>, Report> {
    self.profile(c).ok_or_else(|| {
      make_report!(
        "When accessing profile map: Unknown character: '{c}'. Known characters: {}",
        self.profile_map.keys().join(", ")
      )
    })
  }

  pub(crate) fn profile(&self, c: AsciiChar) -> Option<&Array1<f64>> {
    self.profile_map.get(&c)
  }

  pub(crate) fn construct_profile<I, T>(&self, chars: I) -> Result<Array1<f64>, Report>
  where
    I: IntoIterator<Item = T>,
    T: Borrow<AsciiChar> + Display,
  {
    let mut profile = Array1::<f64>::zeros(self.n_canonical());
    for c in chars {
      let chars = self.char_to_set(*c.borrow());
      for c in chars.iter() {
        let index = self.index(c)?;
        profile[index] = 1.0;
      }
    }
    Ok(profile)
  }

  pub(crate) fn seq2prof<'a>(
    &self,
    chars: impl IntoIterator<Item = &'a AsciiChar, IntoIter: ExactSizeIterator>,
  ) -> Result<Array2<f64>, Report> {
    let chars = chars.into_iter();
    let mut prof = Array2::<f64>::zeros((chars.len(), self.n_canonical()));
    for (mut row, &c) in izip!(prof.rows_mut(), chars) {
      row.assign(self.get_profile(c)?);
    }
    Ok(prof)
  }

  #[inline]
  fn lookup_set_to_char(&self, states: StateSet) -> Option<AsciiChar> {
    if states.len() == 1 {
      let c = states.get_one();
      if self.tables.single_char_sets.contains(c) {
        return Some(c);
      }
    }
    if let Some(table) = &self.tables.nuc_set_to_char
      && states.difference(&self.canonical).is_empty()
    {
      let mut mask = 0_usize;
      if states.contains(self.index_to_char[0]) {
        mask |= 1;
      }
      if states.contains(self.index_to_char[1]) {
        mask |= 2;
      }
      if states.contains(self.index_to_char[2]) {
        mask |= 4;
      }
      if states.contains(self.index_to_char[3]) {
        mask |= 8;
      }
      return table[mask];
    }
    self.tables.set_to_char.get(&states).copied()
  }

  #[inline]
  pub(crate) fn set_to_char(&self, c: StateSet) -> AsciiChar {
    self
      .lookup_set_to_char(c)
      .unwrap_or_else(|| self.tables.set_to_char[&c])
  }

  #[inline]
  pub(crate) fn ambiguity_char(&self, states: StateSet) -> AsciiChar {
    self.lookup_set_to_char(states).unwrap_or(self.unknown)
  }

  #[inline]
  pub(crate) fn char_to_set(&self, c: impl Into<AsciiChar>) -> StateSet {
    let ch = c.into();
    self.tables.char_to_set[ch].unwrap_or_else(|| {
      #[expect(clippy::panic, reason = "preserves previous IndexMap indexing contract for invalid chars")]
      {
        panic!("Character '{ch}' is not in alphabet {}", self.name)
      }
    })
  }

  pub(crate) fn char(&self, index: usize) -> AsciiChar {
    self.index_to_char[index]
  }

  pub(crate) fn index(&self, c: AsciiChar) -> Result<usize, Report> {
    self.tables.char_to_index[c].ok_or_else(|| {
      make_report!(
        "When accessing alphabet index: Unknown character: '{c}' (code {})",
        c.inner()
      )
    })
  }

  pub(crate) fn char_slots(&self) -> &Arc<CharSlots> {
    &self.char_slots
  }

  pub(crate) fn canonical(&self) -> impl Iterator<Item = AsciiChar> + '_ {
    self.canonical.iter()
  }

  pub(crate) fn first_canonical(&self, set: StateSet) -> Option<AsciiChar> {
    self.index_to_char.iter().copied().find(|c| set.contains(*c))
  }

  pub(crate) fn is_canonical(&self, c: AsciiChar) -> bool {
    self.canonical.contains(c)
  }

  pub(crate) fn n_canonical(&self) -> usize {
    self.canonical.len()
  }

  pub fn canonical_states(&self, c: AsciiChar) -> Result<StateSet, Report> {
    self
      .canonical_states_for(c)
      .ok_or_else(|| make_report!("Character '{c}' is not in the alphabet"))
  }

  #[inline]
  pub(crate) fn canonical_states_for(&self, c: AsciiChar) -> Option<StateSet> {
    self.tables.canonical_for_char[c]
  }

  pub fn is_ambiguous(&self, c: AsciiChar) -> bool {
    self.ambiguous_keys.contains(c)
  }

  pub(crate) fn determined(&self) -> impl Iterator<Item = AsciiChar> + '_ {
    self.determined.iter()
  }

  pub(crate) fn is_determined(&self, c: AsciiChar) -> bool {
    self.determined.contains(c)
  }

  pub fn name(&self) -> AlphabetName {
    self.name
  }

  pub fn unknown(&self) -> AsciiChar {
    self.unknown
  }

  pub(crate) fn is_unknown(&self, c: impl Into<AsciiChar>) -> bool {
    c.into() == self.unknown()
  }

  pub fn gap(&self) -> AsciiChar {
    self.gap
  }

  pub fn is_gap(&self, c: impl Into<AsciiChar>) -> bool {
    c.into() == self.gap()
  }
}

impl AlphabetLike for Alphabet {
  fn contains(&self, c: AsciiChar) -> bool {
    self.all.contains(c)
  }

  fn chars(&self) -> impl Iterator<Item = AsciiChar> {
    self.all.iter()
  }
}

#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord, SmartDefault, Display)]
#[strum(serialize_all = "kebab-case")]
pub enum AlphabetName {
  #[default]
  Nuc,
  Aa,
  AaNoStop,
}

pub type ProfileMap = IndexMap<AsciiChar, Array1<f64>>;

type SetToChar = IndexMap<StateSet, AsciiChar>;
