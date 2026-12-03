// Copyright (c) 2026-present Natera, Inc.
// Licensed under the Apache License, Version 2.0 (see LICENSE).

//! The one way a bigWig is opened for reading.
//!
//! `BigWigRead::open_file` prints its own `Error when opening` line on standard
//! error beside the error it returns, a line `--quiet` cannot silence and the
//! refusal built from the error repeats. `open_bigwig` opens the file itself
//! and hands the library the open handle, so standard error carries the
//! caller's message alone.
//!
//! `BigWigFile` is a file opened that way for a caller outside the crate:
//! its methods return standard-library types, so the caller names no type of
//! the library.

use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom};
use std::path::Path;
use std::sync::{
    atomic::{AtomicBool, Ordering},
    Arc,
};

use bigtools::utils::file::reopen::Reopen;
use bigtools::{BigWigRead, BigWigReadOpenError};

use crate::PluginError;

/// Buffer size per reopened bigWig handle: absorbs small R-tree header/node
/// reads in a single `pread` syscall without inflating process RSS.
const BIGWIG_BUF_BYTES: usize = 64 << 10;

/// Buffered, independently seekable bigWig handle. On Unix, reopened handles
/// share one `Arc<File>` via stateless `pread` (`FileExt::read_at`), avoiding
/// per-thread `File::open` and `lseek` syscalls and keeping file descriptors
/// constant across worker counts. Buffering is armed only after
/// `BigWigRead::open` finishes so header parsing never prefetches data blocks
/// ahead of time.
#[cfg(unix)]
pub(crate) struct BigWigHandle {
    file: Arc<File>,
    armed: Arc<AtomicBool>,
    pos: u64,
    buf: Box<[u8]>,
    buf_start: u64,
    buf_len: usize,
}

#[cfg(unix)]
impl BigWigHandle {
    fn open(path: &Path) -> io::Result<(Self, Arc<AtomicBool>)> {
        let file = File::open(path)?;
        let armed = Arc::new(AtomicBool::new(false));
        Ok((
            Self {
                file: Arc::new(file),
                armed: Arc::clone(&armed),
                pos: 0,
                buf: Box::new([]),
                buf_start: 0,
                buf_len: 0,
            },
            armed,
        ))
    }
}

#[cfg(unix)]
impl Reopen for BigWigHandle {
    fn reopen(&self) -> io::Result<Self> {
        Ok(Self {
            file: Arc::clone(&self.file),
            armed: Arc::clone(&self.armed),
            pos: 0,
            buf: vec![0u8; BIGWIG_BUF_BYTES].into_boxed_slice(),
            buf_start: 0,
            buf_len: 0,
        })
    }
}

#[cfg(unix)]
impl Seek for BigWigHandle {
    fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
        let next = match pos {
            SeekFrom::Start(n) => Some(n),
            SeekFrom::Current(d) => self.pos.checked_add_signed(d),
            SeekFrom::End(d) => self.file.metadata()?.len().checked_add_signed(d),
        };
        match next {
            Some(n) => {
                self.pos = n;
                Ok(n)
            }
            None => Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "invalid seek to a negative or overflowing position",
            )),
        }
    }
}

#[cfg(unix)]
impl Read for BigWigHandle {
    fn read(&mut self, dst: &mut [u8]) -> io::Result<usize> {
        use std::os::unix::fs::FileExt;
        if dst.is_empty() {
            return Ok(0);
        }
        if !self.armed.load(Ordering::Acquire) {
            loop {
                match self.file.read_at(dst, self.pos) {
                    Ok(n) => {
                        self.pos += n as u64;
                        return Ok(n);
                    }
                    Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                    Err(e) => return Err(e),
                }
            }
        }
        if self.buf.is_empty() {
            self.buf = vec![0u8; BIGWIG_BUF_BYTES].into_boxed_slice();
        }
        let buf_end = self.buf_start.saturating_add(self.buf_len as u64);
        if self.pos >= self.buf_start && self.pos < buf_end {
            let off = (self.pos - self.buf_start) as usize;
            let n = (self.buf_len - off).min(dst.len());
            dst[..n].copy_from_slice(&self.buf[off..off + n]);
            self.pos += n as u64;
            return Ok(n);
        }
        if dst.len() >= self.buf.len() {
            loop {
                match self.file.read_at(dst, self.pos) {
                    Ok(n) => {
                        self.pos += n as u64;
                        return Ok(n);
                    }
                    Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                    Err(e) => return Err(e),
                }
            }
        }
        let n = loop {
            match self.file.read_at(&mut self.buf, self.pos) {
                Ok(n) => break n,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                Err(e) => return Err(e),
            }
        };
        self.buf_start = self.pos;
        self.buf_len = n;
        let copied = n.min(dst.len());
        dst[..copied].copy_from_slice(&self.buf[..copied]);
        self.pos += copied as u64;
        Ok(copied)
    }
}

#[cfg(not(unix))]
enum NonUnixReader {
    Unbuffered(File),
    Buffered(io::BufReader<File>),
}

#[cfg(not(unix))]
pub(crate) struct BigWigHandle {
    path: std::path::PathBuf,
    armed: Arc<AtomicBool>,
    reader: Option<NonUnixReader>,
}

#[cfg(not(unix))]
impl BigWigHandle {
    fn open(path: &Path) -> io::Result<(Self, Arc<AtomicBool>)> {
        let file = File::open(path)?;
        let armed = Arc::new(AtomicBool::new(false));
        Ok((
            Self {
                path: path.to_owned(),
                armed: Arc::clone(&armed),
                reader: Some(NonUnixReader::Unbuffered(file)),
            },
            armed,
        ))
    }

    fn maybe_arm(&mut self) {
        if self.armed.load(Ordering::Acquire) {
            if let Some(NonUnixReader::Unbuffered(file)) = self.reader.take() {
                self.reader = Some(NonUnixReader::Buffered(io::BufReader::with_capacity(
                    BIGWIG_BUF_BYTES,
                    file,
                )));
            }
        }
    }
}

#[cfg(not(unix))]
impl Reopen for BigWigHandle {
    fn reopen(&self) -> io::Result<Self> {
        let file = File::open(&self.path)?;
        let reader = if self.armed.load(Ordering::Acquire) {
            NonUnixReader::Buffered(io::BufReader::with_capacity(BIGWIG_BUF_BYTES, file))
        } else {
            NonUnixReader::Unbuffered(file)
        };
        Ok(Self {
            path: self.path.clone(),
            armed: Arc::clone(&self.armed),
            reader: Some(reader),
        })
    }
}

#[cfg(not(unix))]
impl Seek for BigWigHandle {
    fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
        self.maybe_arm();
        match self.reader.as_mut().expect("reader present") {
            NonUnixReader::Unbuffered(f) => f.seek(pos),
            NonUnixReader::Buffered(r) => r.seek(pos),
        }
    }
}

#[cfg(not(unix))]
impl Read for BigWigHandle {
    fn read(&mut self, dst: &mut [u8]) -> io::Result<usize> {
        self.maybe_arm();
        match self.reader.as_mut().expect("reader present") {
            NonUnixReader::Unbuffered(f) => f.read(dst),
            NonUnixReader::Buffered(r) => r.read(dst),
        }
    }
}

/// Opens the bigWig at `path`, writing nothing to standard error. The error is
/// the one `BigWigRead::open_file` returns for the same file, the open error
/// of a file that cannot be opened and the library's for one that is no
/// bigWig, so a message built from it reads the same.
pub(crate) fn open_bigwig(
    path: impl AsRef<Path>,
) -> Result<BigWigRead<BigWigHandle>, BigWigReadOpenError> {
    let (handle, armed) = BigWigHandle::open(path.as_ref())?;
    let reader = BigWigRead::open(handle)?;
    armed.store(true, Ordering::Release);
    Ok(reader)
}

/// A bigWig opened through `open_bigwig`. Each method returns what the
/// library's reader holds or yields for the same question, copied out of the
/// reader's records into standard-library types and changed in nothing.
#[doc(hidden)]
pub struct BigWigFile {
    reader: BigWigRead<BigWigHandle>,
}

impl BigWigFile {
    /// Opens the bigWig at `path`. A file that does not open is
    /// [`PluginError::Init`] holding the text of the error `open_bigwig`
    /// returns for it.
    pub fn open(path: impl AsRef<Path>) -> Result<Self, PluginError> {
        open_bigwig(path)
            .map(|reader| Self { reader })
            .map_err(|error| PluginError::Init(error.to_string()))
    }

    /// The file's chromosomes, each with its length in bases, in the reader's
    /// order.
    pub fn chromosome_lengths(&self) -> Vec<(String, u32)> {
        self.reader
            .chroms()
            .iter()
            .map(|chromosome| (chromosome.name.clone(), chromosome.length))
            .collect()
    }

    /// The values the reader yields for the 0-based, half-open span
    /// `start..end` of `chromosome`, each as `(start, end, value)`. A
    /// chromosome the file lacks and a read that fails are
    /// [`PluginError::Run`] holding the text of the reader's error.
    pub fn values(
        &mut self,
        chromosome: &str,
        start: u32,
        end: u32,
    ) -> Result<Vec<(u32, u32, f32)>, PluginError> {
        self.reader
            .get_interval(chromosome, start, end)
            .map_err(read_error)?
            .map(|value| {
                value
                    .map(|value| (value.start, value.end, value.value))
                    .map_err(read_error)
            })
            .collect()
    }

    /// The reduction level of each zoom level the file's header names, in the
    /// header's order.
    pub fn zoom_reduction_levels(&self) -> Vec<u32> {
        self.reader
            .info()
            .zoom_headers
            .iter()
            .map(|level| level.reduction_level)
            .collect()
    }

    /// The summary records the reader yields from the zoom level
    /// `reduction_level` for the 0-based, half-open span `start..end` of
    /// `chromosome`, each as `(start, end, bases covered, sum)`: the record's
    /// span, how many of its bases carry a value and the sum of those values.
    /// A level or a chromosome the file lacks and a read that fails are
    /// [`PluginError::Run`] holding the text of the reader's error.
    pub fn zoom_sums(
        &mut self,
        chromosome: &str,
        start: u32,
        end: u32,
        reduction_level: u32,
    ) -> Result<Vec<(u32, u32, u64, f64)>, PluginError> {
        self.reader
            .get_zoom_interval(chromosome, start, end, reduction_level)
            .map_err(read_error)?
            .map(|record| {
                record
                    .map(|record| {
                        (
                            record.start,
                            record.end,
                            record.summary.bases_covered,
                            record.summary.sum,
                        )
                    })
                    .map_err(read_error)
            })
            .collect()
    }
}

/// A reader's error as [`PluginError::Run`] holding the error's own text.
fn read_error(error: impl std::fmt::Display) -> PluginError {
    PluginError::Run(error.to_string())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A file that is no bigWig fails with the library's own error for the
    /// shape: the end-of-file error on a file shorter than the header.
    #[test]
    fn a_text_file_is_refused_with_the_open_error() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("scores.bw");
        std::fs::write(&path, "not a bigWig\n").unwrap();
        let error = open_bigwig(&path).err().expect("a text file is no bigWig");
        assert_eq!(error.to_string(), "failed to fill whole buffer");
    }

    #[test]
    fn a_missing_file_is_refused_with_the_io_error() {
        let dir = tempfile::tempdir().unwrap();
        let error = open_bigwig(dir.path().join("none.bw"))
            .err()
            .expect("a missing file does not open");
        assert!(
            matches!(error, BigWigReadOpenError::IoError(ref io) if io.kind() == std::io::ErrorKind::NotFound),
            "{error}"
        );
    }

    /// `tests/data/cons.bw` holds two chromosomes, values on both and one
    /// zoom level of 640 bases. Every reading of `BigWigFile` is the one the
    /// library's reader gives for the same file, an error included.
    #[test]
    fn a_bigwig_file_reads_what_the_reader_gives_for_the_same_file() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/cons.bw");
        let mut reader = open_bigwig(&path).unwrap();
        let mut file = BigWigFile::open(&path).unwrap();

        let chromosomes: Vec<(String, u32)> = reader
            .chroms()
            .iter()
            .map(|chromosome| (chromosome.name.clone(), chromosome.length))
            .collect();
        assert_eq!(file.chromosome_lengths(), chromosomes);
        let mut by_name = chromosomes.clone();
        by_name.sort();
        assert_eq!(
            by_name,
            [
                ("CM000684.2".to_string(), 50_818_468),
                ("chr21".to_string(), 46_709_983)
            ]
        );

        let levels: Vec<u32> = reader
            .info()
            .zoom_headers
            .iter()
            .map(|level| level.reduction_level)
            .collect();
        assert_eq!(levels, [640]);
        assert_eq!(file.zoom_reduction_levels(), levels);

        for (name, length) in &chromosomes {
            for (start, end) in [(0, *length), (100, 103), (0, 1)] {
                let values: Vec<(u32, u32, f32)> = reader
                    .get_interval(name, start, end)
                    .unwrap()
                    .map(|value| {
                        let value = value.unwrap();
                        (value.start, value.end, value.value)
                    })
                    .collect();
                assert_eq!(file.values(name, start, end).unwrap(), values);
                let sums: Vec<(u32, u32, u64, f64)> = reader
                    .get_zoom_interval(name, start, end, 640)
                    .unwrap()
                    .map(|record| {
                        let record = record.unwrap();
                        (
                            record.start,
                            record.end,
                            record.summary.bases_covered,
                            record.summary.sum,
                        )
                    })
                    .collect();
                assert_eq!(file.zoom_sums(name, start, end, 640).unwrap(), sums);
            }
        }
        assert_eq!(
            file.values("chr21", 0, 46_709_983).unwrap(),
            [
                (99, 100, 10.0),
                (100, 101, 20.0),
                (101, 102, 30.0),
                (102, 103, 0.0),
                (105, 106, -1.5),
                (199, 210, 7.25),
                (300, 302, 0.1)
            ]
        );
        assert!(!file
            .zoom_sums("chr21", 0, 46_709_983, 640)
            .unwrap()
            .is_empty());

        let no_chromosome = reader.get_interval("none", 0, 1).err().unwrap();
        assert_eq!(
            file.values("none", 0, 1).unwrap_err().to_string(),
            PluginError::Run(no_chromosome.to_string()).to_string()
        );
        let no_level = reader.get_zoom_interval("chr21", 0, 1, 7).err().unwrap();
        assert_eq!(
            file.zoom_sums("chr21", 0, 1, 7).unwrap_err().to_string(),
            PluginError::Run(no_level.to_string()).to_string()
        );
        let missing = path.with_file_name("none.bw");
        let no_file = open_bigwig(&missing).err().unwrap();
        assert_eq!(
            BigWigFile::open(&missing).err().unwrap().to_string(),
            PluginError::Init(no_file.to_string()).to_string()
        );
    }

    #[test]
    fn bigwig_handle_reopen_buffers_independently_across_threads() {
        let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/cons.bw");
        let base = open_bigwig(&path).unwrap();
        let expected: Vec<(u32, u32, f32)> = base
            .reopen()
            .unwrap()
            .get_interval("chr21", 0, 46_709_983)
            .unwrap()
            .map(|r| {
                let v = r.unwrap();
                (v.start, v.end, v.value)
            })
            .collect();
        let results: Vec<Vec<(u32, u32, f32)>> = (0..4)
            .map(|_| base.reopen().unwrap())
            .collect::<Vec<_>>()
            .into_iter()
            .map(|mut reader| {
                std::thread::spawn(move || {
                    reader
                        .get_interval("chr21", 0, 46_709_983)
                        .unwrap()
                        .map(|r| {
                            let v = r.unwrap();
                            (v.start, v.end, v.value)
                        })
                        .collect()
                })
            })
            .collect::<Vec<_>>()
            .into_iter()
            .map(|h| h.join().unwrap())
            .collect();
        for got in results {
            assert_eq!(got, expected);
        }
    }
}
