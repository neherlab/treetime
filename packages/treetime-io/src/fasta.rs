use eyre::{Context, Report};
use itertools::Itertools;
use log::warn;
use std::io::{self, BufRead, Write};
use std::path::Path;
use treetime_primitives::{AlignmentRecord, AlphabetLike, AsciiChar, Seq};
use treetime_utils::fmt::string::quote_single;
use treetime_utils::io::file::{FileWriter, create_file_or_stdout, read_file_with};
use treetime_utils::make_error;

pub const FASTA_EXTENSIONS: [&str; 4] = ["fasta", "fa", "fas", "aln"];

pub fn fasta_read_file<A: AlphabetLike>(filepath: impl AsRef<Path>, alphabet: &A) -> Result<Vec<FastaRecord>, Report> {
  read_file_with(filepath, |reader| fasta_read(reader, alphabet))
}

pub fn fasta_read<A: AlphabetLike>(reader: impl BufRead, alphabet: &A) -> Result<Vec<FastaRecord>, Report> {
  fasta_records(reader, alphabet).collect()
}

pub fn fasta_records<'a, R: BufRead + 'a, A: AlphabetLike>(
  reader: R,
  alphabet: &'a A,
) -> impl Iterator<Item = Result<FastaRecord, Report>> + 'a {
  FastaRecords::new(reader, alphabet)
}

pub struct FastaWriter {
  writer: FileWriter,
}

impl FastaWriter {
  pub fn create(filepath: impl AsRef<Path>) -> Result<Self, Report> {
    Ok(Self {
      writer: create_file_or_stdout(filepath)?,
    })
  }

  pub fn write(&mut self, seq_name: &str, desc: Option<&str>, seq: &Seq) -> Result<(), Report> {
    fasta_write_record(&mut self.writer, seq_name, desc, seq)
      .wrap_err_with(|| format!("When writing FASTA record '{seq_name}'"))
      .wrap_err_with(|| format!("When writing file '{}'", self.writer.filepath().display()))
  }

  pub fn finish(self) -> Result<(), Report> {
    self.writer.finish()
  }
}

struct FastaRecords<'a, R: BufRead, A: AlphabetLike> {
  reader: R,
  alphabet: &'a A,
  upper_if_accepted: [u8; 256],
  line: Vec<u8>,
  expected_len: usize,
  n_lines: usize,
  n_chars: usize,
  n_records: usize,
  finished: bool,
}

impl<'a, R: BufRead, A: AlphabetLike> FastaRecords<'a, R, A> {
  fn new(reader: R, alphabet: &'a A) -> Self {
    Self {
      reader,
      alphabet,
      upper_if_accepted: accepted_upper_map(alphabet),
      line: Vec::new(),
      expected_len: 0,
      n_lines: 0,
      n_chars: 0,
      n_records: 0,
      finished: false,
    }
  }

  fn read_line(&mut self) -> Result<bool, Report> {
    self.line.clear();
    let n_read = self
      .reader
      .read_until(b'\n', &mut self.line)
      .wrap_err_with(|| format!("When reading line {} of FASTA input", self.n_lines + 1))?;
    if n_read > 0 {
      self.n_lines += 1;
      self.n_chars += if self.line.is_ascii() {
        self.line.trim_ascii().len()
      } else {
        std::str::from_utf8(&self.line).map_or(self.line.len(), |s| s.trim().len())
      };
    }
    Ok(n_read > 0)
  }

  fn is_header_line(&self) -> bool {
    if self.line.is_ascii() {
      self.line.trim_ascii_start().starts_with(b">")
    } else {
      std::str::from_utf8(&self.line).is_ok_and(|s| s.trim_start().starts_with('>'))
    }
  }

  fn find_header(&mut self) -> Result<bool, Report> {
    if self.is_header_line() {
      return Ok(true);
    }
    while self.read_line()? {
      if self.is_header_line() {
        return Ok(true);
      }
    }
    if self.n_records > 0 {
      return Ok(false);
    }
    if self.n_chars == 0 {
      warn!(
        "FASTA input is empty or consists entirely from whitespace: this is allowed but might not be what's intended"
      );
      return Ok(false);
    }
    make_error!(
      "FASTA input is incorrectly formatted: expected at least one FASTA record starting with character '>', but none found"
    )
  }

  #[expect(
    clippy::string_slice,
    reason = "index 1 follows the ASCII '>' marker, a char boundary"
  )]
  fn read_record(&mut self) -> Result<Option<FastaRecord>, Report> {
    if !self.find_header()? {
      return Ok(None);
    }

    let header_str = std::str::from_utf8(&self.line)
      .wrap_err_with(|| format!("When reading line {} of FASTA input", self.n_lines))?;
    let header_line = header_str.trim();
    let (name, desc) = header_line[1..]
      .split_once(' ')
      .unwrap_or_else(|| (&header_line[1..], ""));
    let mut record = FastaRecord {
      seq_name: name.to_owned(),
      desc: (!desc.is_empty()).then(|| desc.to_owned()),
      seq: Seq::with_capacity(self.expected_len),
    };
    self.n_records += 1;

    while self.read_line()? {
      if self.is_header_line() {
        break;
      }
      self.append_sequence_line(&mut record)?;
    }

    if self.expected_len == 0 {
      self.expected_len = record.seq.len();
    }
    Ok(Some(record))
  }

  fn append_sequence_line(&self, record: &mut FastaRecord) -> Result<(), Report> {
    let trimmed = self.line.trim_ascii();
    record.seq.reserve(trimmed.len());
    let start_len = record.seq.len();
    let mut all_valid = true;
    for &byte in trimmed {
      let mapped = self.upper_if_accepted[usize::from(byte)];
      if mapped != 0 {
        record.seq.push(AsciiChar::from_byte_unchecked(mapped));
      } else {
        all_valid = false;
        break;
      }
    }
    if all_valid {
      return Ok(());
    }
    record.seq.truncate(start_len);

    let line_str = std::str::from_utf8(&self.line)
      .wrap_err_with(|| format!("When reading line {} of FASTA input", self.n_lines))?;
    for c in line_str.trim().chars() {
      let uc = AsciiChar::try_from_char(c.to_ascii_uppercase())
        .wrap_err_with(|| format!("When processing sequence #{}: \"{}\"", self.n_records, record.header()))?;
      if self.alphabet.contains(uc) {
        record.seq.push(uc);
      } else {
        return make_error!(
          "FASTA input is incorrect: character \"{c}\" is not in the alphabet. Expected characters: {}",
          self.alphabet.chars().map(char::from).map(quote_single).join(", ")
        )
        .wrap_err_with(|| format!("When processing sequence #{}: \"{}\"", self.n_records, record.header()));
      }
    }
    Ok(())
  }
}

impl<R: BufRead, A: AlphabetLike> Iterator for FastaRecords<'_, R, A> {
  type Item = Result<FastaRecord, Report>;

  fn next(&mut self) -> Option<Self::Item> {
    if self.finished {
      return None;
    }
    let record = self.read_record().transpose();
    self.finished = !matches!(record, Some(Ok(_)));
    record
  }
}

#[derive(Clone, Default, Debug, Eq, PartialEq)]
pub struct FastaRecord {
  pub seq_name: String,
  pub desc: Option<String>,
  pub seq: Seq,
}

impl From<FastaRecord> for AlignmentRecord {
  fn from(record: FastaRecord) -> Self {
    Self {
      name: record.seq_name,
      seq: record.seq,
    }
  }
}

impl FastaRecord {
  fn header(&self) -> String {
    match &self.desc {
      Some(desc) => format!(">{} {}", self.seq_name, desc),
      None => format!(">{}", self.seq_name),
    }
  }
}

fn accepted_upper_map<A: AlphabetLike>(alphabet: &A) -> [u8; 256] {
  let mut table = [0_u8; 256];
  for byte in 1_u8..=127_u8 {
    let upper = byte.to_ascii_uppercase();
    if alphabet.contains(AsciiChar::from_byte_unchecked(upper)) {
      table[usize::from(byte)] = upper;
    }
  }
  table
}

pub(crate) fn fasta_write_record(
  writer: &mut impl Write,
  seq_name: &str,
  desc: Option<&str>,
  seq: &Seq,
) -> io::Result<()> {
  writer.write_all(b">")?;
  writer.write_all(seq_name.as_bytes())?;
  if let Some(desc) = desc {
    writer.write_all(b" ")?;
    writer.write_all(desc.as_bytes())?;
  }
  writer.write_all(b"\n")?;
  writer.write_all(seq.as_ref())?;
  writer.write_all(b"\n")
}
