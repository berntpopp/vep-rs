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
use std::path::{Path, PathBuf};
use std::sync::{
    atomic::{AtomicBool, Ordering},
    Arc,
};

use bigtools::utils::file::reopen::Reopen;
use bigtools::{BigWigRead, BigWigReadOpenError};

use crate::PluginError;

/// Aligned page size (`16 KiB`) for the per-handle bigWig LRU cache: covers an
/// `8 KiB` R-tree node without 64 KiB read amplification on scattered data
/// blocks.
const PAGE_SHIFT: u32 = 14;
const PAGE_SIZE: usize = 1 << PAGE_SHIFT;

/// Per-handle LRU page slots (`16 * 16 KiB = 256 KiB`): keeps all active
/// R-tree levels pinned across alternating index and data-block seeks while
/// also caching nearby compressed data blocks.
const CACHE_SLOTS: usize = 16;

/// Sentinel page index for an empty cache slot (`pos >> PAGE_SHIFT` can never
/// equal `u64::MAX`).
const EMPTY_PAGE: u64 = u64::MAX;

#[cfg(unix)]
type HandleFile = Arc<File>;
#[cfg(not(unix))]
type HandleFile = File;

struct PageCache {
    pages: [u64; CACHE_SLOTS],
    lens: [usize; CACHE_SLOTS],
    last_used: [u64; CACHE_SLOTS],
    clock: u64,
    data: Box<[u8]>,
}

impl PageCache {
    fn new() -> Self {
        Self {
            pages: [EMPTY_PAGE; CACHE_SLOTS],
            lens: [0; CACHE_SLOTS],
            last_used: [0; CACHE_SLOTS],
            clock: 0,
            data: vec![0u8; CACHE_SLOTS * PAGE_SIZE].into_boxed_slice(),
        }
    }

    #[inline]
    fn find(&mut self, page_idx: u64) -> Option<usize> {
        for (slot, &cached) in self.pages.iter().enumerate() {
            if cached == page_idx {
                self.clock = self.clock.wrapping_add(1);
                self.last_used[slot] = self.clock;
                return Some(slot);
            }
        }
        None
    }

    #[inline]
    fn victim(&self) -> usize {
        let mut best_slot = 0;
        let mut best_age = u64::MAX;
        for slot in 0..CACHE_SLOTS {
            if self.pages[slot] == EMPTY_PAGE {
                return slot;
            }
            if self.last_used[slot] < best_age {
                best_age = self.last_used[slot];
                best_slot = slot;
            }
        }
        best_slot
    }

    #[inline]
    fn slot(&self, slot: usize) -> &[u8] {
        let start = slot * PAGE_SIZE;
        &self.data[start..start + PAGE_SIZE]
    }

    #[inline]
    fn slot_mut(&mut self, slot: usize) -> &mut [u8] {
        let start = slot * PAGE_SIZE;
        &mut self.data[start..start + PAGE_SIZE]
    }
}

#[inline]
fn read_file_at_once(file: &mut HandleFile, buf: &mut [u8], offset: u64) -> io::Result<usize> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::FileExt;
        loop {
            match file.read_at(buf, offset) {
                Ok(n) => return Ok(n),
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                Err(e) => return Err(e),
            }
        }
    }
    #[cfg(not(unix))]
    {
        file.seek(SeekFrom::Start(offset))?;
        loop {
            match file.read(buf) {
                Ok(n) => return Ok(n),
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                Err(e) => return Err(e),
            }
        }
    }
}

fn fill_page(file: &mut HandleFile, buf: &mut [u8], offset: u64) -> io::Result<usize> {
    let mut filled = 0;
    while filled < buf.len() {
        let n = read_file_at_once(file, &mut buf[filled..], offset + filled as u64)?;
        if n == 0 {
            break;
        }
        filled += n;
    }
    Ok(filled)
}

/// Independently seekable bigWig handle with a per-handle 16-slot LRU page
/// cache. Each reopened worker opens its own `File` descriptor (falling back
/// to the shared `Arc<File>` on Unix if the path was unlinked after open),
/// avoiding kernel `struct file` readahead/refcount contention across threads.
/// Caching is armed only after `BigWigRead::open` finishes so header parsing
/// never prefetches data blocks ahead of time.
pub(crate) struct BigWigHandle {
    path: PathBuf,
    file: HandleFile,
    armed: Arc<AtomicBool>,
    pos: u64,
    cache: Option<Box<PageCache>>,
}

impl BigWigHandle {
    fn open(path: &Path) -> io::Result<(Self, Arc<AtomicBool>)> {
        let file = File::open(path)?;
        #[cfg(unix)]
        let file = Arc::new(file);
        let armed = Arc::new(AtomicBool::new(false));
        Ok((
            Self {
                path: path.to_owned(),
                file,
                armed: Arc::clone(&armed),
                pos: 0,
                cache: None,
            },
            armed,
        ))
    }
}

impl Reopen for BigWigHandle {
    fn reopen(&self) -> io::Result<Self> {
        #[cfg(unix)]
        let file = File::open(&self.path)
            .map(Arc::new)
            .unwrap_or_else(|_| Arc::clone(&self.file));
        #[cfg(not(unix))]
        let file = File::open(&self.path)?;
        Ok(Self {
            path: self.path.clone(),
            file,
            armed: Arc::clone(&self.armed),
            pos: 0,
            cache: None,
        })
    }
}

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

impl Read for BigWigHandle {
    fn read(&mut self, dst: &mut [u8]) -> io::Result<usize> {
        if dst.is_empty() {
            return Ok(0);
        }
        if !self.armed.load(Ordering::Acquire) || dst.len() >= PAGE_SIZE {
            let n = read_file_at_once(&mut self.file, dst, self.pos)?;
            self.pos = self.pos.saturating_add(n as u64);
            return Ok(n);
        }
        let page_idx = self.pos >> PAGE_SHIFT;
        let off = (self.pos as usize) & (PAGE_SIZE - 1);
        let cache = self.cache.get_or_insert_with(|| Box::new(PageCache::new()));
        let slot = if let Some(slot) = cache.find(page_idx) {
            slot
        } else {
            let slot = cache.victim();
            // Invalidate before reading so a partial I/O failure never leaves
            // overwritten bytes tagged with the evicted page index.
            cache.pages[slot] = EMPTY_PAGE;
            cache.lens[slot] = 0;
            let filled = fill_page(&mut self.file, cache.slot_mut(slot), page_idx << PAGE_SHIFT)?;
            cache.pages[slot] = page_idx;
            cache.lens[slot] = filled;
            cache.clock = cache.clock.wrapping_add(1);
            cache.last_used[slot] = cache.clock;
            slot
        };
        let len = cache.lens[slot];
        if off >= len {
            return Ok(0);
        }
        let n = (len - off).min(dst.len());
        dst[..n].copy_from_slice(&cache.slot(slot)[off..off + n]);
        self.pos = self.pos.saturating_add(n as u64);
        Ok(n)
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

    #[test]
    fn bigwig_handle_page_cache_handles_arming_eviction_boundaries_and_eof() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("pages.bin");
        // Span more than CACHE_SLOTS aligned pages plus a partial final page.
        let total = (CACHE_SLOTS + 4) * PAGE_SIZE + 137;
        let payload: Vec<u8> = (0..total).map(|i| ((i * 31 + 7) % 251) as u8).collect();
        std::fs::write(&path, &payload).unwrap();

        let (mut handle, armed) = BigWigHandle::open(&path).unwrap();
        // Before arming, reads bypass the page cache.
        let mut head = [0u8; 32];
        handle.read_exact(&mut head).unwrap();
        assert_eq!(&head, &payload[..32]);
        assert!(handle.cache.is_none());

        // Arm caching and exercise boundary straddling, LRU eviction, large
        // uncached reads, SeekFrom::End, and past-EOF reads.
        armed.store(true, Ordering::Release);
        for page in 0..(CACHE_SLOTS + 4) {
            let at = (page * PAGE_SIZE + PAGE_SIZE - 11) as u64;
            handle.seek(SeekFrom::Start(at)).unwrap();
            let mut cross = [0u8; 29];
            handle.read_exact(&mut cross).unwrap();
            assert_eq!(&cross, &payload[at as usize..at as usize + 29]);
        }
        // Re-read page 0 after eviction.
        handle.seek(SeekFrom::Start(17)).unwrap();
        let mut back = [0u8; 64];
        handle.read_exact(&mut back).unwrap();
        assert_eq!(&back, &payload[17..81]);

        // Large read (>= PAGE_SIZE) bypasses the cache.
        handle.seek(SeekFrom::Start(500)).unwrap();
        let mut big = vec![0u8; PAGE_SIZE + 100];
        handle.read_exact(&mut big).unwrap();
        assert_eq!(&big, &payload[500..500 + PAGE_SIZE + 100]);

        // Tail read and EOF.
        handle.seek(SeekFrom::End(-16)).unwrap();
        let mut tail = [0u8; 16];
        handle.read_exact(&mut tail).unwrap();
        assert_eq!(&tail, &payload[total - 16..]);
        assert_eq!(handle.read(&mut tail).unwrap(), 0);
        handle.seek(SeekFrom::Start(total as u64 + 500)).unwrap();
        assert_eq!(handle.read(&mut tail).unwrap(), 0);

        // Reopen works even after the path is unlinked on Unix.
        let mut reopened = handle.reopen().unwrap();
        #[cfg(unix)]
        {
            std::fs::remove_file(&path).unwrap();
            let mut after_unlink = handle.reopen().unwrap();
            after_unlink.seek(SeekFrom::Start(4096)).unwrap();
            let mut slice = [0u8; 32];
            after_unlink.read_exact(&mut slice).unwrap();
            assert_eq!(&slice, &payload[4096..4128]);
        }
        reopened.seek(SeekFrom::Start(123)).unwrap();
        let mut slice = [0u8; 32];
        reopened.read_exact(&mut slice).unwrap();
        assert_eq!(&slice, &payload[123..155]);
    }
}
