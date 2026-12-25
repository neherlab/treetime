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
  char_to_set: AsciiTable<Option<StateSet>>,
  set_to_char: IndexMap<StateSet, AsciiChar>,
  char_to_index: AsciiTable<Option<usize>>,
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

    let mut char_to_set: CharToSet = canonical.iter().map(|c| (c, StateSet::from_char(c))).collect();
    for (key, chars) in &ambiguous {
      char_to_set.insert(*key, StateSet::from_iter(chars));
    }
    char_to_set.insert(gap, StateSet::from_char(gap));
    char_to_set.insert(unknown, StateSet::from_char(unknown));

    let set_to_char: SetToChar = char_to_set.iter().map(|(&c, &s)| (s, c)).collect();
    let char_to_set = AsciiTable::from_fn(|c| char_to_set.get(&c).copied());

    let mut char_to_index = AsciiTable::default();
    let mut index_to_char = Vec::with_capacity(canonical.len());
    for (i, &b) in config.canonical.iter().enumerate() {
      let c = AsciiChar::try_new(b)?;
      char_to_index[c] = Some(i);
      index_to_char.push(c);
    }

    Ok(Self {
      name,
      all,
      canonical,
      ambiguous_keys,
      determined,
      unknown,
      gap,
      profile_map,
      char_to_set,
      set_to_char,
      char_to_index,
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

  pub(crate) fn set_to_char(&self, c: StateSet) -> AsciiChar {
    self.set_to_char[&c]
  }

  pub(crate) fn ambiguity_char(&self, states: StateSet) -> AsciiChar {
    self.set_to_char.get(&states).copied().unwrap_or(self.unknown)
  }

  #[expect(
    clippy::panic,
    reason = "callers pass characters of the alphabet, which the sequence readers check"
  )]
  pub(crate) fn char_to_set(&self, c: impl Into<AsciiChar>) -> StateSet {
    let c = c.into();
    self.char_to_set[c].unwrap_or_else(|| panic!("Character '{c}' is not in the alphabet"))
  }

  pub(crate) fn char(&self, index: usize) -> AsciiChar {
    self.index_to_char[index]
  }

  pub(crate) fn index(&self, c: AsciiChar) -> Result<usize, Report> {
    self.char_to_index[c].ok_or_else(|| {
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
    self.index_to_char.iter().copied()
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

  pub(crate) fn canonical_states_for(&self, c: AsciiChar) -> Option<StateSet> {
    if self.is_unknown(c) {
      return Some(self.canonical);
    }
    self.char_to_set[c].map(|set| set.intersection(&self.canonical))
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

type CharToSet = IndexMap<AsciiChar, StateSet>;

type SetToChar = IndexMap<StateSet, AsciiChar>;
