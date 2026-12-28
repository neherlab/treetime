use crate::env::env_var_optional;
use crate::error::report_to_string;
use crate::io::fs::extension;
use crate::make_error;
use bzip2::read::MultiBzDecoder;
use bzip2::write::BzEncoder;
use color_eyre::{Help, SectionExt};
use eyre::{Report, WrapErr};
use flate2::read::MultiGzDecoder;
#[cfg(target_family = "wasm")]
use flate2::write::GzEncoder;
#[cfg(not(target_family = "wasm"))]
use gzp::deflate::Gzip;
#[cfg(not(target_family = "wasm"))]
use gzp::par::compress::ParCompress;
#[cfg(not(target_family = "wasm"))]
use gzp::{GzpError, ZWriter};
use liblzma::read::XzDecoder;
#[cfg(not(target_family = "wasm"))]
use liblzma::stream::{Check, MtStreamBuilder};
use liblzma::write::XzEncoder;
use log::{debug, error};
use num::Integer;
use std::error::Error;
use std::fmt::Display;
use std::io::{self, Read, Write};
use std::ops::RangeInclusive;
use std::path::{Path, PathBuf};
use std::str::FromStr;

const DEFAULT_COMPRESSION_LEVEL: u8 = 2;

const ZSTD_WINDOW_LOG: u32 = 27;

// TODO: keep an eye on alternative crates that don't rely on C, and replace when they are stable enough.

pub const COMPRESSION_EXTENSIONS: [&str; 4] = ["bz2", "xz", "zst", "gz"];

pub fn remove_compression_ext(filepath: impl AsRef<Path>) -> PathBuf {
  let path = filepath.as_ref();

  path
    .extension()
    .and_then(|ext| ext.to_str())
    .filter(|ext| COMPRESSION_EXTENSIONS.iter().any(|&e| e.eq_ignore_ascii_case(ext)))
    .map_or_else(|| path.to_path_buf(), |_| path.with_extension(""))
}

pub struct Decompressor<'r> {
  decompressor: Box<dyn Read + 'r>,
}

impl<'r> Decompressor<'r> {
  pub fn new<R: 'r + Read>(reader: R, compression_type: &CompressionType) -> Result<Self, Report> {
    let decompressor: Box<dyn Read> = match compression_type {
      CompressionType::Bzip2 => Box::new(MultiBzDecoder::new(reader)),
      CompressionType::Xz => Box::new(XzDecoder::new_multi_decoder(reader)),
      CompressionType::Zstandard => {
        Box::new(zstd::Decoder::new(reader).wrap_err("When creating the Zstandard decoder")?)
      },
      CompressionType::Gzip => Box::new(MultiGzDecoder::new(reader)),
      CompressionType::None => Box::new(reader),
    };

    Ok(Self { decompressor })
  }

  pub fn from_path<R: 'r + Read>(reader: R, filepath: impl AsRef<Path>) -> Result<Self, Report> {
    let (compression_type, _) = guess_compression_from_filepath(filepath);
    Self::new(reader, &compression_type)
  }
}

impl Read for Decompressor<'_> {
  fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
    self
      .decompressor
      .read(buf)
      .map_err(|error| io::Error::new(error.kind(), format!("While decompressing file: {error}")))
  }
}

impl<W: Write + Send> Encoder for BzEncoder<W> {
  fn finish_encoding(self: Box<Self>) -> io::Result<()> {
    self.finish()?.flush()
  }
}

impl<W: Write + Send> Encoder for XzEncoder<W> {
  fn finish_encoding(self: Box<Self>) -> io::Result<()> {
    self.finish()?.flush()
  }
}

impl<W: Write + Send> Encoder for zstd::Encoder<'_, W> {
  fn finish_encoding(self: Box<Self>) -> io::Result<()> {
    self.finish()?.flush()
  }
}

#[cfg(target_family = "wasm")]
impl<W: Write + Send> Encoder for GzEncoder<W> {
  fn finish_encoding(self: Box<Self>) -> io::Result<()> {
    self.finish()?.flush()
  }
}

#[cfg(not(target_family = "wasm"))]
impl<W: Write + Send + 'static> Encoder for ParCompress<'static, Gzip, W> {
  fn finish_encoding(mut self: Box<Self>) -> io::Result<()> {
    self.finish().map_err(gzp_to_io_error)?.flush()
  }
}

pub struct CompressorSettings {
  level: EncoderLevel,
  compression_type: CompressionType,
  filepath: Option<String>,
}

impl CompressorSettings {
  pub fn from_path(filepath: impl AsRef<Path>) -> Result<Self, Report> {
    let filepath = filepath.as_ref();
    let (compression_type, _) = guess_compression_from_filepath(filepath);
    Self::new(
      &compression_type,
      Some(filepath.display().to_string()),
      env_var_optional,
    )
  }

  pub(crate) fn new(
    compression_type: &CompressionType,
    filepath: Option<String>,
    env: impl Fn(&str) -> Result<Option<String>, Report>,
  ) -> Result<Self, Report> {
    let level = match compression_type {
      CompressionType::Bzip2 => EncoderLevel::Bzip2(compression_level(&env, "BZ2_COMPRESSION", 1..=9)?),
      CompressionType::Xz => EncoderLevel::Xz(compression_level(&env, "XZ_COMPRESSION", 0..=9)?),
      CompressionType::Zstandard => EncoderLevel::Zstandard(compression_level(
        &env,
        "ZST_COMPRESSION",
        zstd::compression_level_range(),
      )?),
      CompressionType::Gzip => EncoderLevel::Gzip(compression_level(&env, "GZ_COMPRESSION", 0..=9)?),
      CompressionType::None => EncoderLevel::None,
    };
    Ok(Self {
      level,
      compression_type: compression_type.clone(),
      filepath,
    })
  }

  pub fn compressor<W: Write + Send + 'static>(self, writer: W) -> Result<Compressor, Report> {
    let encoder: Box<dyn Encoder> = match self.level {
      EncoderLevel::Bzip2(level) => Box::new(BzEncoder::new(writer, bzip2::Compression::new(level))),
      EncoderLevel::Xz(level) => xz_encoder(writer, level)?,
      EncoderLevel::Zstandard(level) => zstd_encoder(writer, level).wrap_err("When creating the Zstandard encoder")?,
      EncoderLevel::Gzip(level) => gzip_encoder(writer, level)?,
      EncoderLevel::None => Box::new(Uncompressed(writer)),
    };
    Ok(Compressor {
      encoder: Some(encoder),
      compression_type: self.compression_type,
      filepath: self.filepath,
    })
  }
}

enum EncoderLevel {
  Bzip2(u32),
  Xz(u32),
  Zstandard(i32),
  Gzip(u32),
  None,
}

pub struct Compressor {
  encoder: Option<Box<dyn Encoder>>,
  compression_type: CompressionType,
  filepath: Option<String>,
}

impl Compressor {
  pub fn finish(mut self) -> Result<(), Report> {
    match self.encoder.take() {
      Some(encoder) => self.with_context(encoder.finish_encoding(), "While finishing compressed file"),
      None => Ok(()),
    }
  }

  fn encoder(&mut self) -> io::Result<&mut Box<dyn Encoder>> {
    self
      .encoder
      .as_mut()
      .ok_or_else(|| io::Error::other("Compressed file was already finished"))
  }

  fn with_context<T>(&self, result: io::Result<T>, message: &'static str) -> Result<T, Report> {
    result
      .wrap_err(message)
      .with_section(|| {
        self
          .filepath
          .clone()
          .unwrap_or_else(|| "None".to_owned())
          .header("Filename")
      })
      .with_section(|| self.compression_type.clone().header("Compressor"))
  }
}

impl Write for Compressor {
  fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
    let result = self.encoder().and_then(|encoder| encoder.write(buf));
    self
      .with_context(result, "While compressing file")
      .map_err(|report| io::Error::other(report_to_string(&report)))
  }

  fn flush(&mut self) -> io::Result<()> {
    let result = self.encoder().and_then(|encoder| encoder.flush());
    self
      .with_context(result, "While flushing compressed file")
      .map_err(|report| io::Error::other(report_to_string(&report)))
  }
}

impl Drop for Compressor {
  fn drop(&mut self) {
    if let Some(encoder) = self.encoder.take()
      && let Err(e) = self.with_context(encoder.finish_encoding(), "While finishing compressed file")
    {
      error!("Failed to finish compressed file on drop: {}", report_to_string(&e));
    }
  }
}

trait Encoder: Write + Send {
  fn finish_encoding(self: Box<Self>) -> io::Result<()>;
}

struct Uncompressed<W>(W);

impl<W: Write> Write for Uncompressed<W> {
  fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
    self.0.write(buf)
  }

  fn flush(&mut self) -> io::Result<()> {
    self.0.flush()
  }
}

impl<W: Write + Send> Encoder for Uncompressed<W> {
  fn finish_encoding(mut self: Box<Self>) -> io::Result<()> {
    self.0.flush()
  }
}

pub fn guess_compression_from_filepath(filepath: impl AsRef<Path>) -> (CompressionType, String) {
  let filepath = filepath.as_ref();

  match extension(filepath).map(|ext| ext.to_lowercase()) {
    None => (CompressionType::None, "".to_owned()),
    Some(ext) => {
      let compression_type: CompressionType = match ext.as_str() {
        "bz2" => CompressionType::Bzip2,
        "xz" => CompressionType::Xz,
        "zst" => CompressionType::Zstandard,
        "gz" => CompressionType::Gzip,
        _ => CompressionType::None,
      };

      debug!(
        "When processing '{}': detected file extension '{ext}'. \
        Will be using compression algorithm: '{compression_type}'",
        filepath.display()
      );

      (compression_type, ext)
    },
  }
}

#[derive(strum_macros::Display, Clone, Debug)]
pub enum CompressionType {
  Bzip2,
  Xz,
  Zstandard,
  Gzip,
  None,
}

#[cfg(not(target_family = "wasm"))]
fn xz_encoder<W: Write + Send + 'static>(writer: W, level: u32) -> Result<Box<dyn Encoder>, Report> {
  let stream = MtStreamBuilder::new()
    .preset(level)
    .check(Check::Crc64)
    .threads(u32::try_from(encoder_threads()).wrap_err("When choosing the number of xz encoder threads")?)
    .encoder()
    .wrap_err("When creating the xz encoder")?;
  Ok(Box::new(XzEncoder::new_stream(writer, stream)))
}

#[cfg(target_family = "wasm")]
fn xz_encoder<W: Write + Send + 'static>(writer: W, level: u32) -> Result<Box<dyn Encoder>, Report> {
  Ok(Box::new(XzEncoder::new(writer, level)))
}

fn zstd_encoder<W: Write + Send + 'static>(writer: W, level: i32) -> io::Result<Box<dyn Encoder>> {
  let mut encoder = zstd::Encoder::new(writer, level)?;
  encoder.long_distance_matching(true)?;
  encoder.window_log(ZSTD_WINDOW_LOG)?;
  #[cfg(not(target_family = "wasm"))]
  encoder.multithread(u32::try_from(encoder_threads()).map_err(io::Error::other)?)?;
  Ok(Box::new(encoder))
}

#[cfg(not(target_family = "wasm"))]
fn gzip_encoder<W: Write + Send + 'static>(writer: W, level: u32) -> Result<Box<dyn Encoder>, Report> {
  let encoder = ParCompress::<Gzip, W>::builder()
    .num_threads(encoder_threads())
    .wrap_err("When creating the gzip encoder")?
    .compression_level(flate2::Compression::new(level))
    .from_writer(writer);
  Ok(Box::new(encoder))
}

#[cfg(target_family = "wasm")]
fn gzip_encoder<W: Write + Send + 'static>(writer: W, level: u32) -> Result<Box<dyn Encoder>, Report> {
  Ok(Box::new(GzEncoder::new(writer, flate2::Compression::new(level))))
}

#[cfg(not(target_family = "wasm"))]
fn encoder_threads() -> usize {
  rayon::current_num_threads()
}

#[cfg(not(target_family = "wasm"))]
fn gzp_to_io_error(error: GzpError) -> io::Error {
  match error {
    GzpError::Io(error) => error,
    error => io::Error::other(error),
  }
}

fn compression_level<I>(
  env: impl Fn(&str) -> Result<Option<String>, Report>,
  var_name: &str,
  levels: RangeInclusive<I>,
) -> Result<I, Report>
where
  I: FromStr + Integer + From<u8> + Display,
  I::Err: Error + Send + Sync + 'static,
{
  let Some(value) = env(var_name)? else {
    return Ok(<I as From<u8>>::from(DEFAULT_COMPRESSION_LEVEL));
  };
  let level = value
    .parse::<I>()
    .wrap_err_with(|| format!("When parsing compression level '{value}' from environment variable '{var_name}'"))?;
  if !levels.contains(&level) {
    return make_error!(
      "Compression level {level} from environment variable '{var_name}' is outside the levels {} to {}",
      levels.start(),
      levels.end()
    );
  }
  Ok(level)
}
