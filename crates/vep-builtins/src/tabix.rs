// Copyright (c) 2026-present Natera, Inc.
// Licensed under the Apache License, Version 2.0 (see LICENSE).

//! Batch-oriented tabix query engine.
//!
//! [`TabixAnnotator`] wraps `noodles::tabix` to provide region-batched queries:
//! a batch's regions are sorted by start within each chromosome and merged
//! (bridging gaps of up to 1000 bp), and each merged region is read through one
//! index lookup, so the per-variant lookups that follow are in-memory range
//! lookups rather than I/O.
//!
//! Ensembl VEP source citations name modules of Ensembl/VEP_plugins release/116, or
//! of ensembl-variation release/116 (`Utils/Sequence.pm`, `BaseVepTabixPlugin.pm`).

use std::borrow::Cow;
use std::collections::{BTreeMap, HashMap};
use std::io::{BufRead, BufReader, Read, Write};
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU32, Ordering};
use std::sync::{Arc, Mutex};

use bstr::ByteSlice;
use noodles::bgzf;
use noodles::core::Position;
use noodles::csi::binning_index::index::header::format::CoordinateSystem;
use noodles::csi::binning_index::index::reference_sequence::bin::Chunk;
use noodles::csi::binning_index::BinningIndex;
use noodles::tabix;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use tracing::debug;
use vep_core::assembly::Assembly;
use vep_core::variant::InputVariant;

use crate::PluginError;

/// The longest line read from a tabix-indexed file or a plugin's catalogue,
/// 64 MiB. A line of a population VCF with every INFO key runs to a few
/// hundred kilobytes, so the cap sits far above any record; a file with no
/// line end in it is refused at the cap instead of being read whole into one
/// line buffer.
#[doc(hidden)]
pub const MAX_LINE_BYTES: usize = 64 << 20;

/// The longest index (`.tbi` or `.csi`) read, 256 MiB decompressed. A
/// whole-genome index decompresses to a few megabytes; the cap bounds what an
/// index whose counts are then checked ([`check_index_counts`]) can make the
/// reader hold.
const MAX_INDEX_BYTES: usize = 256 << 20;

/// `BufRead::read_until(b'\n', line)` with the line's length capped at
/// [`MAX_LINE_BYTES`]: the bytes appended, 0 at the end of the input, or an
/// error built with `kind` naming `path`, for a read failure or, with the
/// line's place in the file, for a line still open past the cap.
fn read_line_bounded<R: BufRead>(
    reader: &mut R,
    line: &mut Vec<u8>,
    path: &Path,
    kind: fn(String) -> PluginError,
    place: impl FnOnce() -> String,
) -> Result<usize, PluginError> {
    // The cap plus the line end: a line of exactly the cap is read whole.
    let limit = MAX_LINE_BYTES as u64 + 1;
    let read = reader
        .take(limit)
        .read_until(b'\n', line)
        .map_err(|e| kind(format!("failed to read {}: {e}", path.display())))?;
    if read as u64 == limit && line.last() != Some(&b'\n') {
        return Err(kind(format!(
            "{}: {} is longer than the {MAX_LINE_BYTES}-byte limit for one line",
            path.display(),
            place()
        )));
    }
    Ok(read)
}

/// The lines of a text file as bytes, each without its line end (`\n` or
/// `\r\n`; the `\n` alone through `Self::chomped`), read one at a time with
/// the length of a line capped at [`MAX_LINE_BYTES`]: through the iterator,
/// each line its own `Vec`, or through [`Self::next_line`], one buffer reused.
/// A line is read as Perl's `<$fh>` reads one from a handle opened without an
/// encoding layer, which is how every Ensembl VEP plugin opens its flat file:
/// a byte sequence that is not UTF-8 is a sequence of bytes like any other,
/// split and matched as such, and a caller makes text of the cells it keeps
/// with [`lossy_text`] or `String::from_utf8_lossy`. Every error is
/// [`PluginError::Init`]: a plugin reads such a file while it opens, whether
/// the file's head alone or a whole catalogue.
#[doc(hidden)]
pub struct BoundedLines<R> {
    reader: R,
    path: PathBuf,
    line_number: u64,
    /// Strip the `\n` alone, as Perl's `chomp` does, so a CRLF file's line
    /// keeps its `\r`.
    chomp: bool,
    /// The line [`Self::next_line`] hands out, reused across lines.
    line: Vec<u8>,
}

impl<R: BufRead> BoundedLines<R> {
    /// The lines of `reader`; `path` is not opened, it names the file in
    /// every error.
    pub fn new(reader: R, path: &Path) -> Self {
        Self {
            reader,
            path: path.to_path_buf(),
            line_number: 0,
            chomp: false,
            line: Vec::new(),
        }
    }

    /// The lines of `reader` as an Ensembl VEP module's `chomp` leaves them: the `\n`
    /// stripped and a `\r` before it kept, for a caller whose `split` then
    /// treats that `\r` as a blank.
    pub(crate) fn chomped(reader: R, path: &Path) -> Self {
        Self {
            chomp: true,
            ..Self::new(reader, path)
        }
    }

    /// The next line, in a buffer of this reader's that the next call
    /// overwrites: `None` at the end of the input. A loader that keeps a cell
    /// or two of every line copies them out and allocates nothing per line,
    /// where the iterator hands each line over as its own `Vec`.
    pub fn next_line(&mut self) -> Option<Result<&[u8], PluginError>> {
        self.line.clear();
        self.line_number += 1;
        let number = self.line_number;
        match read_line_bounded(
            &mut self.reader,
            &mut self.line,
            &self.path,
            PluginError::Init,
            || format!("line {number}"),
        ) {
            Ok(0) => None,
            Ok(_) => {
                strip_line_end(&mut self.line, self.chomp);
                Some(Ok(&self.line))
            }
            Err(e) => Some(Err(e)),
        }
    }
}

/// Strips the line end `BufRead::lines` strips, `\n` or `\r\n`, or under
/// `chomp` the `\n` alone.
fn strip_line_end(line: &mut Vec<u8>, chomp: bool) {
    if line.last() == Some(&b'\n') {
        line.pop();
        if !chomp && line.last() == Some(&b'\r') {
            line.pop();
        }
    }
}

impl<R: BufRead> Iterator for BoundedLines<R> {
    type Item = Result<Vec<u8>, PluginError>;

    fn next(&mut self) -> Option<Self::Item> {
        let mut line = Vec::new();
        self.line_number += 1;
        let number = self.line_number;
        match read_line_bounded(
            &mut self.reader,
            &mut line,
            &self.path,
            PluginError::Init,
            || format!("line {number}"),
        ) {
            Ok(0) => None,
            Ok(_) => {
                strip_line_end(&mut line, self.chomp);
                Some(Ok(line))
            }
            Err(e) => Some(Err(e)),
        }
    }
}

/// The text of a line, or a cell, read from a flat file: valid UTF-8 as it
/// stands, moved rather than copied, and each byte sequence that is not UTF-8
/// as one U+FFFD, the form the query path gives a record's cells. An Ensembl
/// VEP plugin prints such a byte as it stands; vep-rs writes UTF-8, so the
/// replacement character marks the byte's place in the output.
#[doc(hidden)]
pub fn lossy_text(bytes: Vec<u8>) -> String {
    match String::from_utf8(bytes) {
        Ok(text) => text,
        Err(error) => String::from_utf8_lossy(error.as_bytes()).into_owned(),
    }
}

/// A parsed record from a tabix-indexed file.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct TabixRecord {
    /// Chromosome / sequence name.
    pub chr: String,
    /// 1-based start position.
    pub start: u64,
    /// 1-based end position (same as start for SNVs in most formats).
    pub end: u64,
    /// Raw column values from the tab-separated line.
    pub columns: Vec<String>,
    /// Column names (from header), if available.
    /// Wrapped in `Arc` to avoid cloning the header for every record.
    pub header: Option<Arc<Vec<String>>>,
}

impl TabixRecord {
    /// A record, from each of its fields.
    pub fn new(
        chr: String,
        start: u64,
        end: u64,
        columns: Vec<String>,
        header: Option<Arc<Vec<String>>>,
    ) -> Self {
        Self {
            chr,
            start,
            end,
            columns,
            header,
        }
    }

    /// Get a column value by header name.
    pub fn get(&self, name: &str) -> Option<&str> {
        let header = self.header.as_ref()?;
        let idx = header.iter().position(|h| h == name)?;
        self.columns.get(idx).map(|s| s.as_str())
    }

    /// Extract multiple fields into an IndexMap.
    pub fn extract_fields(&self, names: &[&str]) -> indexmap::IndexMap<String, String> {
        let mut result = indexmap::IndexMap::new();
        for name in names {
            if let Some(val) = self.get(name) {
                if !val.is_empty() && val != "." {
                    result.insert(name.to_string(), val.to_string());
                }
            }
        }
        result
    }
}

/// The number of fields Ensembl VEP's `split /\t/` reads from `cells`, a line
/// split on tabs: the trailing empty cells are dropped and a whitespace-only
/// cell is not empty (TranscriptAnnotator.pm:245-246; :109-110 for a header),
/// so a cell past the last filled one is undefined where an empty cell before
/// a filled one is a field holding the empty string.
pub(crate) fn split_field_count(cells: &[String]) -> usize {
    cells
        .iter()
        .rposition(|cell| !cell.is_empty())
        .map_or(0, |last| last + 1)
}

/// Result of a batch tabix query, indexed for fast per-variant lookup.
///
/// One chromosome's records inside [`BatchQueryResult`], stored as parallel
/// arrays (`keys` sorted non-decreasing) so binary search scans 8 keys per
/// cache line instead of chasing `BTreeMap` nodes and per-position `Vec`s.
struct ChrRecords {
    keys: Vec<u64>,
    records: Vec<TabixRecord>,
    longest_span: u64,
}

impl ChrRecords {
    fn from_pairs(mut pairs: Vec<(u64, TabixRecord)>) -> Self {
        let mut sorted = true;
        let mut longest_span = 0u64;
        let mut prev = 0u64;
        for (i, (key, record)) in pairs.iter().enumerate() {
            if i > 0 && *key < prev {
                sorted = false;
            }
            prev = *key;
            longest_span = longest_span.max(record.end.saturating_sub(record.start));
        }
        if !sorted {
            pairs.sort_by_key(|(k, _)| *k);
        }
        let mut keys = Vec::with_capacity(pairs.len());
        let mut records = Vec::with_capacity(pairs.len());
        for (k, r) in pairs {
            keys.push(k);
            records.push(r);
        }
        Self {
            keys,
            records,
            longest_span,
        }
    }

    fn from_records_by_start(mut records: Vec<TabixRecord>) -> Self {
        let mut sorted = true;
        let mut longest_span = 0u64;
        let mut prev = 0u64;
        for (i, record) in records.iter().enumerate() {
            if i > 0 && record.start < prev {
                sorted = false;
            }
            prev = record.start;
            longest_span = longest_span.max(record.end.saturating_sub(record.start));
        }
        if !sorted {
            records.sort_by_key(|r| r.start);
        }
        let keys = records.iter().map(|r| r.start).collect();
        Self {
            keys,
            records,
            longest_span,
        }
    }
}

/// Records are stored per chromosome in flat sorted arrays so that per-variant
/// lookups are cache-local O(log N) binary searches instead of linear scans. A
/// record is found by every range its `start..=end` span overlaps, not only by
/// the ranges containing its start.
pub struct BatchQueryResult {
    /// Records indexed by chromosome.
    chromosomes: FxHashMap<String, ChrRecords>,
}

impl BatchQueryResult {
    /// Create an empty batch result.
    pub(crate) fn empty() -> Self {
        Self {
            chromosomes: FxHashMap::default(),
        }
    }

    /// Create a batch result from pre-built records indexed by chromosome and position.
    pub fn from_records(records_by_pos: HashMap<String, BTreeMap<u64, Vec<TabixRecord>>>) -> Self {
        let chromosomes = records_by_pos
            .into_iter()
            .filter(|(_, by_start)| !by_start.is_empty())
            .map(|(chr, by_start)| {
                let total: usize = by_start.values().map(Vec::len).sum();
                let mut keys = Vec::with_capacity(total);
                let mut records = Vec::with_capacity(total);
                let mut longest_span = 0u64;
                for (pos, group) in by_start {
                    for record in group {
                        longest_span = longest_span.max(record.end.saturating_sub(record.start));
                        keys.push(pos);
                        records.push(record);
                    }
                }
                (
                    chr,
                    ChrRecords {
                        keys,
                        records,
                        longest_span,
                    },
                )
            })
            .collect();
        Self { chromosomes }
    }

    /// Build a batch result directly from per-chromosome `(filed_at, record)`
    /// lists, avoiding intermediate `BTreeMap` allocations.
    pub(crate) fn from_chr_vecs(by_chr: HashMap<String, Vec<(u64, TabixRecord)>>) -> Self {
        let chromosomes = by_chr
            .into_iter()
            .filter(|(_, pairs)| !pairs.is_empty())
            .map(|(chr, pairs)| (chr, ChrRecords::from_pairs(pairs)))
            .collect();
        Self { chromosomes }
    }

    /// Build a batch result directly from per-chromosome record lists keyed by
    /// `record.start`, avoiding intermediate `BTreeMap` allocations.
    pub(crate) fn from_sorted_records(by_chr: HashMap<String, Vec<TabixRecord>>) -> Self {
        let chromosomes = by_chr
            .into_iter()
            .filter(|(_, records)| !records.is_empty())
            .map(|(chr, records)| (chr, ChrRecords::from_records_by_start(records)))
            .collect();
        Self { chromosomes }
    }

    /// Iterate all records whose span overlaps a given range without allocating
    /// a temporary `Vec`.
    pub(crate) fn lookup_iter(
        &self,
        chr: &str,
        start: u64,
        end: u64,
    ) -> impl Iterator<Item = &TabixRecord> {
        let (start, end) = normalize_range_bounds(start, end);
        let slice: &[TabixRecord] = match self.chromosomes.get(chr) {
            Some(c) => {
                let reach = start.saturating_sub(c.longest_span);
                let lo = c.keys.partition_point(|&k| k < reach);
                let hi =
                    lo + crate::binary_store::gallop_partition_point(&c.keys[lo..], |&k| k <= end);
                &c.records[lo..hi]
            }
            None => &[],
        };
        slice.iter().filter(move |record| record.end >= start)
    }

    /// Look up all records whose span overlaps a given range.
    pub fn lookup(&self, chr: &str, start: u64, end: u64) -> Vec<&TabixRecord> {
        self.lookup_iter(chr, start, end).collect()
    }

    /// Check if the result is empty.
    pub(crate) fn is_empty(&self) -> bool {
        self.chromosomes.is_empty()
    }

    /// The records of chromosome `chr`, with their filed-at keys in ascending
    /// order and each key's records in file order.
    pub(crate) fn into_records_of(mut self, chr: &str) -> (Vec<u64>, Vec<TabixRecord>) {
        match self.chromosomes.remove(chr) {
            Some(c) => (c.keys, c.records),
            None => (Vec::new(), Vec::new()),
        }
    }
}

/// Configuration for how to parse a tabix file's columns.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct TabixConfig {
    /// Path to the tabix-indexed file.
    pub file_path: PathBuf,
    /// 0-based column index for chromosome (default: 0).
    pub chr_col: usize,
    /// 0-based column index for start position (default: 1).
    pub start_col: usize,
    /// 0-based column index for end position. If None, end = start.
    ///
    /// A record is matched by its `start..=end` span, as `tabix` matches it by
    /// the columns its index was built on (`-b` and `-e`), so this names the
    /// index's `-e` column and is `None` for an index built with `-b` and `-e`
    /// on the same column. With a `ref_col` the column is a VCF `INFO` column,
    /// read for its `END` key as `tabix -p vcf` reads it; without one it is a
    /// generic end column, read to its leading integer ([`Self::record_end`]).
    pub end_col: Option<usize>,
    /// 0-based column index for reference allele, if applicable.
    pub ref_col: Option<usize>,
    /// 0-based column index for alt allele, if applicable.
    pub alt_col: Option<usize>,
    /// Whether positions in the file are 0-based (like BED). Default: false (1-based).
    pub zero_based: bool,
}

impl Default for TabixConfig {
    /// The documented defaults: the chromosome in column 0, a 1-based start in
    /// column 1 that is the record's whole span, no allele columns and no path.
    fn default() -> Self {
        Self {
            file_path: PathBuf::new(),
            chr_col: 0,
            start_col: 1,
            end_col: None,
            ref_col: None,
            alt_col: None,
            zero_based: false,
        }
    }
}

impl TabixConfig {
    /// The 1-based start of a row from its start cell, read as htslib's
    /// `tbx_parse1` reads the cell with `strtol` (`strtoll` from htslib 1.10):
    /// the leading decimal integer after any blanks and a `+`, whatever follows
    /// it (`100x` and `100.5` are 100), so a row carrying such a cell is
    /// indexed and returned at that position, where a module's own reading of
    /// the cell (`$_->{start} == $start`, BayesDel.pm:141) is the module's.
    /// `strtol` also takes a `-` and a hex or octal prefix (`0x1A`, `0103`);
    /// here a `-` leads no integer (a reader
    /// places such a row only under
    /// `TabixAnnotator::reading_rows_as_tabix_indexes_them`) and a prefix
    /// reads as decimal digits. `None` for a cell no integer leads, which htslib
    /// refuses to index, and for a zero-based start with no one-based form.
    pub fn record_start(&self, cell: &str) -> Option<u64> {
        self.record_start_bytes(cell.as_bytes())
    }

    /// [`Self::record_start`] on the cell's bytes.
    fn record_start_bytes(&self, cell: &[u8]) -> Option<u64> {
        let start = leading_integer_bytes(cell)?;
        if self.zero_based {
            start.checked_add(1)
        } else {
            Some(start)
        }
    }

    /// The 1-based end of a row starting at `start` from its `columns`, the
    /// span `tabix` matches the row by. Without an end column, or with the
    /// start column as the end column, the row ends at its start. A
    /// configuration naming a `ref_col` is the VCF preset, whose end column is
    /// the `INFO` column: the row ends at the `END` key read to its first
    /// non-digit when it lies at or past the start, which htslib through 1.21,
    /// Ensembl VEP's 1.9 among them, takes over the reference allele's span
    /// wherever it lies inside it (1.22 ends the row at the larger of the two);
    /// without one the row spans the reference allele from the start, one base
    /// where that cell is empty or missing (the span the start column alone
    /// gives a row, which `tbx_parse1` replaces only for a cell of one or more
    /// bases). The `INFO` column is never read as a number: its one digit-led
    /// key, `1000G`, is no end. A configuration without a `ref_col` is the
    /// generic preset, whose end cell is read to its leading integer as the
    /// start cell is (a BED end, exclusive and zero-based, reads as the
    /// inclusive one-based end as it stands); a cell no integer leads ends the
    /// row at its start.
    pub fn record_end(&self, start: u64, columns: &[String]) -> u64 {
        self.record_end_of(start, columns)
    }

    /// [`Self::record_end`] over cells of any text type, so a reader that
    /// keeps no row ends one from cells borrowed out of its line.
    pub fn record_end_of<S: AsRef<str>>(&self, start: u64, cells: &[S]) -> u64 {
        self.end_or(start, cells, |_| Some(start)).unwrap_or(start)
    }

    /// [`Self::record_end`], with `unread` deciding the end of a generic end
    /// cell no integer leads, which it is handed only once that read fails:
    /// `None` from it is no row at all.
    fn end_or<S: AsRef<str>>(
        &self,
        start: u64,
        columns: &[S],
        unread: impl FnOnce(&str) -> Option<u64>,
    ) -> Option<u64> {
        // An end column that is the start column names a single base, as
        // `tabix -b N -e N` does, so it takes the start's zero-based shift too.
        let Some(end_col) = self.end_col.filter(|&end_col| end_col != self.start_col) else {
            return Some(start);
        };
        let Some(ref_col) = self.ref_col else {
            return match columns.get(end_col).map(AsRef::as_ref) {
                Some(cell) => leading_integer(cell).or_else(|| unread(cell)),
                None => Some(start),
            };
        };
        let ref_allele_end = || {
            let ref_len = columns.get(ref_col).map_or(0, |cell| cell.as_ref().len()) as u64;
            start.saturating_add(ref_len.max(1) - 1)
        };
        // A row short of its INFO cell spans its reference allele, as the VCF
        // preset of tabix ends every row, so a query the allele reaches into
        // returns it.
        Some(
            columns
                .get(end_col)
                .and_then(|cell| info_end(cell.as_ref()))
                .filter(|&end| end >= start)
                .unwrap_or_else(ref_allele_end),
        )
    }
}

/// The leading decimal integer of `cell`: blanks of C's `isspace` skipped, an
/// optional `+`, then at least one digit, the rest of the cell left unread, as
/// C's `strtoll` reads a cell with neither a `-` nor a hex or octal prefix.
/// `None` when no digit leads the cell or the digits overflow.
#[doc(hidden)]
pub fn leading_integer(cell: &str) -> Option<u64> {
    leading_integer_bytes(cell.as_bytes())
}

/// [`leading_integer`] on the cell's bytes: the read ends at the first byte
/// that is no digit, so a cell that is not UTF-8 reads as its lossy text does.
fn leading_integer_bytes(bytes: &[u8]) -> Option<u64> {
    let digits = match without_leading_blanks(bytes) {
        [b'+', digits @ ..] => digits,
        digits => digits,
    };
    let len = digits.iter().take_while(|b| b.is_ascii_digit()).count();
    let digits = &digits[..len];
    let read = |value: u64, digit: &u8| value * 10 + u64::from(digit - b'0');
    match len {
        0 => None,
        // Nineteen digits are below 10^19, which a `u64` holds.
        1..=19 => Some(digits.iter().fold(0, read)),
        _ => digits.iter().try_fold(0u64, |value, digit| {
            value.checked_mul(10)?.checked_add(u64::from(digit - b'0'))
        }),
    }
}

/// `cell` after the blanks of C's `isspace` that lead it.
fn without_leading_blanks(cell: &[u8]) -> &[u8] {
    let blanks = cell
        .iter()
        .take_while(|b| matches!(b, b' ' | b'\t' | b'\n' | b'\x0b' | b'\x0c' | b'\r'))
        .count();
    &cell[blanks..]
}

/// Whether a minus sign leads a number in `cell`: the blanks
/// [`leading_integer`] skips, a `-`, then a digit, which C's `strtol` reads
/// as a number below zero however many digits follow.
pub(crate) fn minus_leads_a_number(cell: &[u8]) -> bool {
    matches!(without_leading_blanks(cell), [b'-', digit, ..] if digit.is_ascii_digit())
}

/// Batch-oriented tabix query engine.
///
/// Opens a tabix-indexed file and provides four query modes:
/// - `query_batch`: accepts multiple regions, merges them, and issues minimal
///   seeks. This is the primary hot path for plugin execution.
/// - `query_windows`: sweeps a batch's sorted windows in one pass, keeping the
///   records inside them alone.
/// - `query_windows_parallel`: the same windows, their span's blocks inflated
///   side by side on the current rayon pool.
/// - `query`: single-region convenience method.
pub struct TabixAnnotator {
    config: TabixConfig,
    /// Column header names parsed from the file header.
    header: Option<Arc<Vec<String>>>,
    /// Whether `header` is the file's first line, taken for a bare header
    /// because no integer leads its start cell ([`parse_header`]).
    bare_header: bool,
    /// Loaded once and reused across queries.
    index: Index,
    /// Where `index` was read from, for error messages.
    index_path: PathBuf,
    /// Whether a record line keeps the whitespace before its line end
    /// ([`Self::keeping_trailing_whitespace`]); by default it is trimmed.
    keep_trailing_whitespace: bool,
    /// The cells of a record built from the line's bytes, each with its
    /// decoder ([`Self::decoding_column_from_bytes`]); by default every cell
    /// is text.
    byte_columns: Vec<(usize, CellDecoder)>,
    /// Whether a row is a record exactly when the index build of `tabix`
    /// parses its start and end cells
    /// ([`Self::reading_rows_as_tabix_indexes_them`]).
    rows_as_tabix_indexes_them: bool,
    /// The run's assembly, which decides the spellings a mitochondrial name
    /// is tried under ([`plugin_table_candidates`]); none by default.
    assembly: Option<Assembly>,
    /// What decides, on GRCh37, whether the rows of a mitochondrial contig
    /// are read for a record of the other pair of names.
    frame: MitochondrialFrame,
    /// Shared read-only file handle advised `FADV_RANDOM` for short scattered
    /// spans via stateless `pread` (`read_at`) on Unix.
    #[cfg(unix)]
    data_file: std::fs::File,
    /// Shared read-only file handle with default kernel readahead for long
    /// sequential spans (`>= SLICE_BYTES`) and whole-chromosome scans, opened
    /// lazily on first sequential read so small/random tables hold only one FD.
    #[cfg(unix)]
    seq_file: std::sync::OnceLock<Option<std::fs::File>>,
    /// Cached byte length of `data_file` at open time, avoiding per-span `fstat`.
    #[cfg(unix)]
    data_len: u64,
}

/// A cell's text read from its bytes, as a format that spells bytes in
/// escapes reads a cell: every other cell is the bytes read as UTF-8 with
/// U+FFFD for a sequence that is not.
pub(crate) type CellDecoder = fn(&[u8]) -> Cow<'_, str>;

/// A loaded `.tbi` or `.csi` index; the query path is the same for both, and
/// keeping the concrete type avoids `noodles-csi`'s per-query `BitVec`
/// allocation and linear scan over every bin in the chromosome.
pub(crate) enum Index {
    Tabix(tabix::Index),
    Csi(noodles::csi::Index),
}

impl Index {
    pub(crate) fn header(&self) -> Option<&noodles::csi::binning_index::index::Header> {
        match self {
            Self::Tabix(i) => i.header(),
            Self::Csi(i) => i.header(),
        }
    }

    pub(crate) fn min_shift(&self) -> u8 {
        match self {
            Self::Tabix(i) => i.min_shift(),
            Self::Csi(i) => i.min_shift(),
        }
    }

    pub(crate) fn depth(&self) -> u8 {
        match self {
            Self::Tabix(i) => i.depth(),
            Self::Csi(i) => i.depth(),
        }
    }

    /// Query chunks overlapping `interval` on `reference_sequence_id`, matching
    /// [`BinningIndex::query`] while probing only overlapping `reg2bins` bin IDs.
    pub(crate) fn query(
        &self,
        reference_sequence_id: usize,
        interval: noodles::core::region::Interval,
    ) -> std::io::Result<Vec<Chunk>> {
        match self {
            Self::Tabix(i) => query_index_fast(i, reference_sequence_id, interval),
            Self::Csi(i) => query_index_fast(i, reference_sequence_id, interval),
        }
    }

    /// Append all chunks overlapping `start..=end` (already filtered by
    /// `min_offset`) directly into `out`, skipping per-cluster `optimize_chunks`
    /// when the caller merges all clusters via `merge_chunks`.
    fn query_unoptimized_into(
        &self,
        reference_sequence_id: usize,
        start: Position,
        end: Position,
        out: &mut Vec<Chunk>,
    ) -> std::io::Result<()> {
        match self {
            Self::Tabix(i) => query_ref_seq_into(i, reference_sequence_id, start, end, out),
            Self::Csi(i) => query_ref_seq_into(i, reference_sequence_id, start, end, out),
        }
    }
}

/// Maximum addressable 1-based position of a CSI/TBI binning index with
/// `(min_shift, depth)`.
fn binning_max_position(min_shift: u8, depth: u8) -> Option<usize> {
    let bits = u32::from(min_shift).checked_add(3 * u32::from(depth))?;
    if bits >= usize::BITS {
        return None;
    }
    Some((1usize << bits) - 1)
}

/// Append chunks overlapping `start..=end` on `reference_sequence_id` with
/// `chunk.end() > min_offset` into `out` by probing only the `reg2bins` bin IDs.
fn query_ref_seq_into<I: noodles::csi::binning_index::index::reference_sequence::Index>(
    index: &noodles::csi::binning_index::Index<I>,
    reference_sequence_id: usize,
    start: Position,
    end: Position,
    out: &mut Vec<Chunk>,
) -> std::io::Result<()> {
    let min_shift = index.min_shift();
    let depth = index.depth();
    let Some(max_pos) = binning_max_position(min_shift, depth) else {
        out.extend(index.query(reference_sequence_id, (start..=end).into())?);
        return Ok(());
    };
    let beg = usize::from(start);
    let fin = usize::from(end);
    if min_shift == 0 || beg > fin || fin > max_pos {
        out.extend(index.query(reference_sequence_id, (start..=end).into())?);
        return Ok(());
    }
    let Some(rs) = index.reference_sequences().get(reference_sequence_id) else {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            format!("invalid reference sequence ID: {reference_sequence_id}"),
        ));
    };
    let bins = rs.bins();
    if bins.is_empty() {
        return Ok(());
    }
    // Check total candidate bin count across levels; fall back to the full scan
    // when a huge span (e.g. 1..=max_pos) would probe more IDs than exist.
    let beg0 = beg - 1;
    let end0 = fin - 1;
    let mut candidate_bins = 0usize;
    let mut s = u32::from(min_shift) + u32::from(depth) * 3;
    for _ in 0..=depth {
        candidate_bins = candidate_bins.saturating_add((end0 >> s) - (beg0 >> s) + 1);
        if candidate_bins > bins.len() {
            out.extend(index.query(reference_sequence_id, (start..=end).into())?);
            return Ok(());
        }
        s = s.saturating_sub(3);
    }
    let min_offset = rs.min_offset(min_shift, depth, start);
    let mut s = u32::from(min_shift) + u32::from(depth) * 3;
    let mut t = 0usize;
    for l in 0..=depth {
        let b = t + (beg0 >> s);
        let e = t + (end0 >> s);
        for bin_id in b..=e {
            if let Some(bin) = bins.get(&bin_id) {
                for &chunk in bin.chunks() {
                    if chunk.end() > min_offset {
                        out.push(chunk);
                    }
                }
            }
        }
        s = s.saturating_sub(3);
        t += 1usize << (u32::from(l) * 3);
    }
    Ok(())
}

/// Fast `BinningIndex::query` equivalent using [`query_ref_seq_into`] plus
/// `optimize_chunks` for bounded intervals, falling back to `BinningIndex::query`
/// on open-ended intervals.
fn query_index_fast<I: noodles::csi::binning_index::index::reference_sequence::Index>(
    index: &noodles::csi::binning_index::Index<I>,
    reference_sequence_id: usize,
    interval: noodles::core::region::Interval,
) -> std::io::Result<Vec<Chunk>> {
    use std::ops::{Bound, RangeBounds as _};
    let (Bound::Included(start), Bound::Included(end)) =
        (interval.start_bound(), interval.end_bound())
    else {
        return index.query(reference_sequence_id, interval);
    };
    let mut raw = Vec::new();
    query_ref_seq_into(index, reference_sequence_id, *start, *end, &mut raw)?;
    // `query_ref_seq_into` already filtered by `min_offset`; pass `MIN` so
    // `optimize_chunks` sorts and coalesces without re-resolving `min_offset`.
    Ok(noodles::csi::binning_index::optimize_chunks(
        &raw,
        bgzf::VirtualPosition::MIN,
    ))
}

/// Where a line's start falls against the windows of one cluster of
/// [`TabixAnnotator::query_windows`].
enum LinePlacement {
    InWindow,
    BetweenWindows,
    PastCluster,
}

impl TabixAnnotator {
    /// Open a tabix-indexed file with the given configuration.
    pub fn open(config: TabixConfig) -> Result<Self, PluginError> {
        let file_path = config.file_path.clone();

        let index_path = find_index_path(&file_path)?;
        let index = load_index(&index_path)?;
        if index.header().is_none() {
            return Err(PluginError::Init(format!(
                "index {} carries no tabix header, so its records cannot be \
                 mapped to chromosomes; index the file with tabix",
                index_path.display()
            )));
        }

        let header_line = header_line(&file_path, config.start_col)?;
        let bare_header = header_line
            .as_ref()
            .is_some_and(|line| !line.starts_with('#'));
        let header = header_line.map(|line| Arc::new(header_names(&line)));
        #[cfg(unix)]
        let data_file = std::fs::File::open(&file_path).map_err(|e| {
            PluginError::Init(format!(
                "failed to open tabix data file {}: {e}",
                file_path.display()
            ))
        })?;
        #[cfg(unix)]
        let data_len = data_file
            .metadata()
            .map_err(|e| {
                PluginError::Init(format!(
                    "failed to stat tabix data file {}: {e}",
                    file_path.display()
                ))
            })?
            .len();
        #[cfg(unix)]
        read_without_readahead(&data_file);

        debug!(
            file = %file_path.display(),
            index = %index_path.display(),
            header_cols = header.as_ref().map(|h| h.len()).unwrap_or(0),
            "opened tabix file"
        );

        let frame = MitochondrialFrame::comparing_column(config.ref_col);
        Ok(Self {
            config,
            header,
            bare_header,
            index,
            index_path,
            keep_trailing_whitespace: false,
            byte_columns: Vec::new(),
            rows_as_tabix_indexes_them: false,
            assembly: None,
            frame,
            #[cfg(unix)]
            data_file,
            #[cfg(unix)]
            seq_file: std::sync::OnceLock::new(),
            #[cfg(unix)]
            data_len,
        })
    }

    /// Open a plugin's data table as Ensembl VEP's tabix plugins open theirs:
    /// [`check_plugin_table`] first, then the index htslib reads
    /// ([`find_index_path`]). A `--custom` file and the cache's variation
    /// files have no such check and open through [`Self::open`].
    pub(crate) fn open_plugin_table(config: TabixConfig) -> Result<Self, PluginError> {
        check_plugin_table(&config.file_path)?;
        Self::open(config)
    }

    /// `self` naming a query's chromosome to the table as a plugin's table is
    /// named it under `assembly` (`plugin_table_candidates`).
    #[doc(hidden)]
    pub fn on_assembly(mut self, assembly: Option<Assembly>) -> Self {
        self.assembly = assembly;
        self
    }

    /// The frame check's inputs, for the caller that holds the run's reference
    /// sequence or names the table's reference-allele column
    /// ([`MitochondrialFrame`]).
    #[doc(hidden)]
    pub fn frame_mut(&mut self) -> &mut MitochondrialFrame {
        &mut self.frame
    }

    /// The index's reference-sequence id for `chr` and the file's own spelling
    /// of the name, which its records carry; `None` for a chromosome the
    /// table is not read under.
    ///
    /// A mitochondrial name on GRCh37 is tried under each spelling of
    /// [`grch37_mitochondrial_candidates`] in turn. A contig of the name's own
    /// pair is read as it stands; a contig of the other pair is read only
    /// when its rows state the run's reference bases
    /// ([`MitochondrialFrame::admits`]). Every other name, and every name on
    /// another assembly, is resolved by [`plugin_table_candidates`] alone.
    fn resolve(&self, chr: &str) -> Result<Option<(usize, &bstr::BString)>, PluginError> {
        let Some(idx_header) = self.index.header() else {
            return Ok(None);
        };
        let names = idx_header.reference_sequence_names();
        if self.assembly != Some(Assembly::Grch37) || !is_mitochondrial_name(chr.trim()) {
            return Ok(resolve_reference_sequence(names, chr, self.assembly));
        }
        for (candidate, crosses) in grch37_mitochondrial_candidates(chr, self.frame.first_name) {
            let Some((id, file_chr)) = names.get_full(&bstr::BString::from(candidate.as_bytes()))
            else {
                continue;
            };
            let read = !crosses
                || self.frame.admits(
                    &self.config.file_path,
                    &candidate,
                    &|start, end, limit| self.region_rows(id, file_chr, start, end, limit),
                )?;
            if read {
                return Ok(Some((id, file_chr)));
            }
        }
        Ok(None)
    }

    /// `self` reading each record line as Ensembl VEP's tabix iterator hands it
    /// to a plugin: the line end removed and the whitespace before it kept, so a
    /// trailing cell that is empty or whitespace stays a cell of the record for
    /// a plugin that counts a row's cells as Ensembl VEP's `split /\t/` does.
    #[doc(hidden)]
    pub fn keeping_trailing_whitespace(mut self) -> Self {
        self.keep_trailing_whitespace = true;
        self
    }

    /// `self` building the cell at `column` of each record from the line's
    /// bytes through `decode` rather than from its text, for a format whose
    /// cell spells bytes in escapes: an escape there can complete a character
    /// whose first byte stands raw in the cell, as it does when a byte-wise
    /// parser decodes it, where the cell's text already holds U+FFFD for that
    /// byte. Each call adds a column, a later call on the same column replacing
    /// its decoder; the other cells, and every record of a reader without this,
    /// are text.
    pub(crate) fn decoding_column_from_bytes(mut self, column: usize, decode: CellDecoder) -> Self {
        self.byte_columns.retain(|(at, _)| *at != column);
        self.byte_columns.push((column, decode));
        self
    }

    /// `self` taking a row for a record exactly when the index build of
    /// `tabix` parses its start and end cells, for a format whose reader takes
    /// each cell's own number from the record. A row whose start cell a minus
    /// sign leads (`-5`) starts where a cell of `0` starts one, the first base
    /// `tabix` indexes it at (htslib 1.9 `tbx.c:99`), so every range from
    /// there to its end returns it; without this the row is dropped with every
    /// other row no integer leads. A row whose generic end cell no number
    /// leads, or a minus sign leads, is no record: the build fails the line
    /// (`tbx.c:105-106`, `:142`) or, for an end that reads zero, files it
    /// where no range returns it; without this it ends at its start
    /// ([`TabixConfig::record_end`]). End digits past the range end the row at
    /// the last position.
    ///
    /// The first line of a file with no `#` header is a row for this reader
    /// whenever its start cell starts one (`Self::cell_start`), so a line
    /// [`parse_header`] took for a bare header because a minus sign leads
    /// that cell is no header here. A batch lists a row that starts below the
    /// first base among the rows written at the first base, in the file's
    /// order ([`Self::query_batch`]).
    pub(crate) fn reading_rows_as_tabix_indexes_them(mut self) -> Self {
        self.rows_as_tabix_indexes_them = true;
        let first_line_is_a_row = self.bare_header
            && self
                .header
                .as_ref()
                .and_then(|cells| cells.get(self.config.start_col))
                .is_some_and(|cell| self.cell_start(cell).is_some());
        if first_line_is_a_row {
            self.header = None;
            self.bare_header = false;
        }
        self
    }

    /// `text` without its line end, and without the whitespace before it unless
    /// [`Self::keeping_trailing_whitespace`] was set.
    fn line_text<'a>(&self, text: &'a str) -> &'a str {
        if self.keep_trailing_whitespace {
            text.trim_end_matches(['\r', '\n'])
        } else {
            text.trim_end()
        }
    }

    /// A record line as [`Self::line_text`] cuts it: its text, read with U+FFFD
    /// for a sequence that is not UTF-8, and the bytes of the line it was cut
    /// from. The characters cut from the end are whitespace, which the lossy
    /// read copies byte for byte, so the text's cut is the bytes' cut.
    fn line_parts<'a>(&self, line: &'a [u8]) -> (Cow<'a, str>, &'a [u8]) {
        // A line that is UTF-8, as nearly every line is, is checked a word at
        // a time; the lossy read walks it a byte at a time.
        let text = match std::str::from_utf8(line) {
            Ok(text) => Cow::Borrowed(text),
            Err(_) => String::from_utf8_lossy(line),
        };
        let kept = self.line_text(&text).len();
        let cut = text.len() - kept;
        let bytes = &line[..line.len() - cut];
        debug_assert_eq!(String::from_utf8_lossy(bytes), text[..kept]);
        let text = match text {
            Cow::Borrowed(text) => Cow::Borrowed(&text[..kept]),
            Cow::Owned(mut text) => {
                text.truncate(kept);
                Cow::Owned(text)
            }
        };
        (text, bytes)
    }

    /// Batch query: accepts a slice of (chr, start, end) regions, merges
    /// overlapping regions, issues minimal tabix seeks, and returns all
    /// records indexed by position.
    ///
    /// On an index built on the start column alone a record lies in a region
    /// by its start, so the regions are read as the windows of
    /// [`query_windows_parallel`](Self::query_windows_parallel), merged only
    /// where they overlap or touch: the rows between two regions are passed
    /// over unparsed, and the result answers [`BatchQueryResult::lookup`] over
    /// each region as the gap-bridged read does.
    pub fn query_batch(
        &self,
        regions: &[(&str, u64, u64)],
    ) -> Result<BatchQueryResult, PluginError> {
        if regions.is_empty() {
            return Ok(BatchQueryResult::empty());
        }

        let mut by_chr: HashMap<&str, Vec<(u64, u64)>> = HashMap::new();
        for &(chr, start, end) in regions {
            let (start, end) = normalize_range_bounds(start, end);
            by_chr.entry(chr).or_default().push((start, end));
        }

        let mut all_records: HashMap<String, Vec<(u64, TabixRecord)>> = HashMap::new();
        // `tabix` files a row that starts below the first base at the first
        // base (htslib 1.9 `tbx.c:99`) and hands it out among the rows written
        // there, in the file's order.
        let filed_at = |record: &TabixRecord| {
            if self.rows_as_tabix_indexes_them {
                record.start.max(1)
            } else {
                record.start
            }
        };
        let start_is_span = self
            .config
            .end_col
            .is_none_or(|end_col| end_col == self.config.start_col);

        for (chr, mut intervals) in by_chr {
            intervals.sort_unstable_by_key(|&(s, _)| s);
            if start_is_span {
                let windows = merge_intervals(&intervals, 1);
                let found = self.query_windows_parallel(chr, &windows)?;
                if !found.is_empty() {
                    let entry = all_records
                        .entry(chr.to_string())
                        .or_insert_with(|| Vec::with_capacity(found.len()));
                    for record in found {
                        entry.push((filed_at(&record), record));
                    }
                }
                continue;
            }
            let merged = merge_intervals(&intervals, GAP_BRIDGE);

            let mut previous_end: Option<u64> = None;
            let mut chr_rows = Vec::new();
            for &(region_start, region_end) in &merged {
                let records = self.query_tabix_region(chr, region_start, region_end)?;
                for record in records {
                    // A record starting at or before the previous region's end
                    // and reaching into this one overlaps both, and the previous
                    // region's read already collected it.
                    if previous_end.is_some_and(|end| record.start <= end) {
                        continue;
                    }
                    chr_rows.push((filed_at(&record), record));
                }
                previous_end = Some(region_end);
            }
            if !chr_rows.is_empty() {
                all_records.insert(chr.to_string(), chr_rows);
            }
        }

        Ok(BatchQueryResult::from_chr_vecs(all_records))
    }

    /// Query a single region. Convenience wrapper. The file is read as tabix
    /// indexed it, sorted by start within a chromosome, so the scan of a chunk
    /// ends at the first record past the interval.
    pub fn query(&self, chr: &str, start: u64, end: u64) -> Result<Vec<TabixRecord>, PluginError> {
        let (start, end) = normalize_range_bounds(start, end);
        self.query_tabix_region(chr, start, end)
    }

    /// The records whose start lies in any of `windows`, sorted and disjoint
    /// `(start, end)` pairs of one chromosome, read in one pass over the file
    /// for an index built on the start column alone (`end_col` none or the
    /// start column; any other index answers window by window).
    ///
    /// Windows within `GAP_BRIDGE` bases of each other share one index
    /// lookup and one scan of its chunks, and the reader stays where the
    /// previous scan ended when the next chunk holds that position, so a block
    /// is inflated once however many windows fall in it. A line between two
    /// windows is skipped by its start alone and nothing between them is kept,
    /// so a sparse batch holds its own records only.
    pub fn query_windows(
        &self,
        chr: &str,
        windows: &[(u64, u64)],
    ) -> Result<Vec<TabixRecord>, PluginError> {
        let mut records = Vec::new();
        let start_is_span = self
            .config
            .end_col
            .is_none_or(|end_col| end_col == self.config.start_col);
        if !start_is_span {
            for &(start, end) in windows {
                records.extend(self.query(chr, start, end)?);
            }
            return Ok(records);
        }
        let Some((ref_seq_id, file_chr)) = self.resolve(chr)? else {
            return Ok(records);
        };
        let file = std::fs::File::open(&self.config.file_path).map_err(|e| self.read_error(e))?;
        let mut bgzf_reader = bgzf::io::Reader::new(file);
        let last_held = self.last_held();
        let mut line = Vec::new();
        let mut last_chunk_end: Option<bgzf::VirtualPosition> = None;
        // The start and bytes of the line read past the previous cluster's last
        // window, carried to the next cluster, which may hold it.
        let mut carried: Option<(u64, Vec<u8>)> = None;
        let mut first = 0;
        while first < windows.len() {
            let past = cluster_end(windows, first);
            let cluster = &windows[first..past];
            first = past;
            let (start, end) = (cluster[0].0, cluster[cluster.len() - 1].1);
            let start_pos = Position::try_from(start.max(1) as usize)
                .map_err(|e| PluginError::Run(format!("invalid start position: {e}")))?;
            let end_pos = Position::try_from(end.max(1) as usize)
                .map_err(|e| PluginError::Run(format!("invalid end position: {e}")))?;
            let chunks = match self.index.query(ref_seq_id, (start_pos..=end_pos).into()) {
                Ok(chunks) => chunks,
                // The index refuses a span that ends past its last addressable
                // position, though the windows short of it may hold records.
                Err(_) => {
                    for &(start, end) in cluster {
                        records.extend(self.query(chr, start, end)?);
                    }
                    continue;
                }
            };
            // The window the next line can fall in; the lines come sorted.
            let mut window = 0;
            let mut place = |line_start: u64| -> LinePlacement {
                while window < cluster.len() && cluster[window].1 < line_start {
                    window += 1;
                }
                if window == cluster.len() {
                    LinePlacement::PastCluster
                } else if line_start >= cluster[window].0 {
                    LinePlacement::InWindow
                } else {
                    LinePlacement::BetweenWindows
                }
            };
            'cluster: for chunk in chunks {
                let position = bgzf_reader.virtual_position();
                let continues = last_chunk_end.is_some_and(|last_end| {
                    chunk.start() <= position && position <= last_end && last_end <= chunk.end()
                });
                if continues {
                    if let Some((line_start, bytes)) = carried.take() {
                        match place(line_start) {
                            LinePlacement::PastCluster => {
                                carried = Some((line_start, bytes));
                                break 'cluster;
                            }
                            LinePlacement::BetweenWindows => {}
                            LinePlacement::InWindow => {
                                let text = String::from_utf8_lossy(&bytes);
                                if let Some(record) = self.record_on(&text, &bytes, file_chr) {
                                    records.push(record);
                                }
                            }
                        }
                    }
                } else {
                    carried = None;
                    self.seek_to_chunk_start(&mut bgzf_reader, chunk.start())?;
                }
                last_chunk_end = Some(chunk.end());
                while bgzf_reader.virtual_position() < chunk.end() {
                    line.clear();
                    let bytes_read = self.read_line(&mut bgzf_reader, &mut line)?;
                    if bytes_read == 0 {
                        break;
                    }
                    let (text, bytes) = self.line_parts(&line);
                    if text.is_empty() || text.starts_with('#') {
                        continue;
                    }
                    let Some(line_start) = self
                        .line_start(&text)
                        .filter(|&line_start| line_start <= last_held)
                    else {
                        continue;
                    };
                    match place(line_start) {
                        LinePlacement::PastCluster => {
                            carried = Some((line_start, bytes.to_vec()));
                            break 'cluster;
                        }
                        LinePlacement::BetweenWindows => {}
                        LinePlacement::InWindow => {
                            if let Some(record) = self.record_on(&text, bytes, file_chr) {
                                records.push(record);
                            }
                        }
                    }
                }
            }
        }
        Ok(records)
    }

    /// The records [`query_windows`](Self::query_windows) returns for `windows`
    /// (sorted and disjoint `(start, end)` pairs of one chromosome), read block
    /// by block on the current rayon pool for an index built on the start
    /// column alone (any other index answers through `query_windows`).
    ///
    /// The windows form the clusters `query_windows` reads, one index lookup
    /// per cluster; the chunks of every cluster are merged where they share a
    /// block, so an index tile several clusters fall in is read once, as the
    /// line-by-line read keeps its place in it, and the blocks between two
    /// clusters apart in the file are not read at all. Each merged span's
    /// blocks are read once, in slices of a bounded byte count, inflated side by
    /// side, and every line is kept when its start lies in a window. A line
    /// that crosses a block boundary belongs to the block it starts in, and one
    /// more block past each span's end is read so the span's last line is
    /// whole. The records come back in file order.
    ///
    /// `query_windows` reads a cluster of windows on one thread; a table with a
    /// row at every base hands a batch's span to that thread as tens of blocks,
    /// and the threads the batch's annotation would run on wait for it. A
    /// cluster the index refuses, a line left open by the blocks read, or a
    /// block that does not inflate sends the windows to `query_windows`.
    pub fn query_windows_parallel(
        &self,
        chr: &str,
        windows: &[(u64, u64)],
    ) -> Result<Vec<TabixRecord>, PluginError> {
        self.query_windows_in_slices(chr, windows, SLICE_BYTES)
    }

    /// [`query_windows_parallel`](Self::query_windows_parallel) with the slice
    /// size it reads a span in, so that a test can drive a span through many
    /// slices.
    fn query_windows_in_slices(
        &self,
        chr: &str,
        windows: &[(u64, u64)],
        slice_bytes: usize,
    ) -> Result<Vec<TabixRecord>, PluginError> {
        match self.query_windows_in_slices_map(
            chr,
            windows,
            slice_bytes,
            None,
            &|line, line_start, file_chr| self.record_on_raw_with_start(line, line_start, file_chr),
        )? {
            Some(records) => Ok(records),
            None => self.query_windows(chr, windows),
        }
    }

    /// Collect raw BGZF-inflated lines whose start lies in any of `windows`
    /// (sorted, disjoint) on `chr` into a chunked byte arena without
    /// materializing `TabixRecord` or per-row heap allocations.
    ///
    /// Returns `Ok(Some((file_chr, chunks, entries)))` where each entry is
    /// `(start, chunk_idx, offset, len)` indexing into `chunks[chunk_idx]`, or
    /// `Ok(None)` when the reader needs the line-by-line fallback (byte column
    /// decoders, `rows_as_tabix_indexes_them`, non-start-only index, or
    /// damaged/unclosed blocks).
    #[doc(hidden)]
    #[allow(clippy::type_complexity)]
    pub fn query_windows_raw_lines(
        &self,
        chr: &str,
        windows: &[(u64, u64)],
    ) -> Result<Option<(Box<[u8]>, Vec<Vec<u8>>, Vec<(u64, u32, u32, u32)>)>, PluginError> {
        if !self.byte_columns.is_empty() || self.rows_as_tabix_indexes_them {
            return Ok(None);
        }
        if windows.is_empty() {
            return Ok(Some((Box::default(), Vec::new(), Vec::new())));
        }
        #[derive(Default)]
        struct RawChunk {
            bytes: Vec<u8>,
            entries: Vec<(u64, u32, u32)>,
            overflow: bool,
        }
        let Some((file_chr, raw_chunks)) = self.query_windows_in_slices_with(
            chr,
            windows,
            SLICE_BYTES,
            None,
            &RawChunk::default,
            &|chunk, line, start, target_chr| {
                if chunk.overflow
                    || self.line_chr_bytes_with_start(line) != Some(target_chr.as_ref())
                {
                    return;
                }
                let (Ok(offset), Ok(len)) =
                    (u32::try_from(chunk.bytes.len()), u32::try_from(line.len()))
                else {
                    chunk.overflow = true;
                    return;
                };
                if offset.checked_add(len).is_none() {
                    chunk.overflow = true;
                    return;
                }
                chunk.bytes.extend_from_slice(line);
                chunk.entries.push((start, offset, len));
            },
        )?
        else {
            return Ok(None);
        };
        let mut chunks = Vec::new();
        let mut entries = Vec::new();
        for chunk in raw_chunks {
            if chunk.overflow {
                return Ok(None);
            }
            if chunk.entries.is_empty() {
                continue;
            }
            let Ok(chunk_idx) = u32::try_from(chunks.len()) else {
                return Ok(None);
            };
            chunks.push(chunk.bytes);
            entries.extend(
                chunk
                    .entries
                    .into_iter()
                    .map(|(start, offset, len)| (start, chunk_idx, offset, len)),
            );
        }
        Ok(Some((
            file_chr.as_slice().to_vec().into_boxed_slice(),
            chunks,
            entries,
        )))
    }

    /// Map rows whose start lies in any of `windows` (sorted, disjoint) on `chr`
    /// directly from raw BGZF-inflated bytes without materializing `TabixRecord`.
    ///
    /// Returns `Ok(None)` when the reader needs the line-by-line fallback (byte
    /// column decoders, `rows_as_tabix_indexes_them`, non-start-only index, or
    /// damaged/unclosed blocks).
    pub(crate) fn query_windows_map<T: Send>(
        &self,
        chr: &str,
        windows: &[(u64, u64)],
        parse_row: &(impl Fn(&[u8], u64, &bstr::BString) -> Option<T> + Sync),
    ) -> Result<Option<Vec<T>>, PluginError> {
        if !self.byte_columns.is_empty() || self.rows_as_tabix_indexes_them {
            return Ok(None);
        }
        self.query_windows_in_slices_map(chr, windows, SLICE_BYTES, None, parse_row)
    }

    /// Like [`Self::query_windows_map`], also returning the number of valid
    /// chromosome rows falling in each window `i` alongside the mapped rows.
    #[allow(clippy::type_complexity)]
    pub(crate) fn query_windows_map_counted<T: Send>(
        &self,
        chr: &str,
        windows: &[(u64, u64)],
        parse_row: &(impl Fn(&[u8], u64, &bstr::BString) -> Option<T> + Sync),
    ) -> Result<Option<(Vec<T>, Vec<u32>)>, PluginError> {
        if !self.byte_columns.is_empty() || self.rows_as_tabix_indexes_them {
            return Ok(None);
        }
        let counts: Vec<AtomicU32> = (0..windows.len()).map(|_| AtomicU32::new(0)).collect();
        let Some(rows) =
            self.query_windows_in_slices_map(chr, windows, SLICE_BYTES, Some(&counts), parse_row)?
        else {
            return Ok(None);
        };
        let counts = counts.into_iter().map(AtomicU32::into_inner).collect();
        Ok(Some((rows, counts)))
    }

    /// Batch query for SNV-oriented tables that filters raw BGZF line bytes by
    /// `chr`, `(pos, ref, alt)` (when `ref_col` is `Some`) or `(pos, alt)`
    /// (when `ref_col` is `None`) before allocating a [`TabixRecord`].
    ///
    /// Every row whose allele cell is not a single ACGT base (indels, MNVs,
    /// malformed or missing allele cells) and every row falling inside a
    /// non-SNV variant's window is kept verbatim via [`Self::record_on_raw_with_start`]
    /// so allele trimming and error reporting stay byte-identical to
    /// [`Self::query_batch`].
    pub(crate) fn query_batch_snv_filtered<'a>(
        &self,
        queries: impl IntoIterator<Item = (&'a str, u64, u64, &'a InputVariant)>,
        ref_col: Option<usize>,
        alt_col: usize,
        required_nonempty_col: Option<usize>,
    ) -> Result<BatchQueryResult, PluginError> {
        use rustc_hash::FxHashMap;

        #[inline]
        fn alt_bit(b: u8) -> Option<u8> {
            match b.to_ascii_uppercase() {
                b'A' => Some(1),
                b'C' => Some(2),
                b'G' => Some(4),
                b'T' => Some(8),
                _ => None,
            }
        }

        type ChrAcc = (Vec<(u64, u64)>, FxHashMap<u64, u16>, Vec<(u64, u64)>);
        let mut by_chr: HashMap<&'a str, ChrAcc> = HashMap::new();
        for (chr, raw_start, raw_end, v) in queries {
            let (s, e) = normalize_range_bounds(raw_start, raw_end);
            let entry = by_chr.entry(chr).or_default();
            entry.0.push((s, e));
            let (var_ref, var_alt) = v.forward_strand_alleles();
            if v.start == v.end && var_ref.len() == 1 && var_alt.len() == 1 {
                if let Some(code) = if ref_col.is_some() {
                    allele_match::snv_code(var_ref[0], var_alt[0]).map(|c| 1u16 << c)
                } else {
                    alt_bit(var_alt[0]).map(u16::from)
                } {
                    *entry.1.entry(v.start).or_insert(0) |= code;
                    continue;
                }
            }
            entry.2.push((s, e));
        }
        if by_chr.is_empty() {
            return Ok(BatchQueryResult::empty());
        }

        let chr_col = self.config.chr_col;
        let max_col = chr_col
            .max(alt_col)
            .max(ref_col.unwrap_or(0))
            .max(required_nonempty_col.unwrap_or(0));
        let start_is_span = self
            .config
            .end_col
            .is_none_or(|end_col| end_col == self.config.start_col);
        let mut all_records: HashMap<String, Vec<(u64, TabixRecord)>> = HashMap::new();

        for (chr, (mut intervals, snv_mask, mut non_snv)) in by_chr {
            intervals.sort_unstable_by_key(|&(s, _)| s);
            let windows = merge_intervals(&intervals, 1);
            non_snv.sort_unstable_by_key(|&(s, _)| s);
            let non_snv_windows = merge_intervals(&non_snv, 1);

            let mapped = self.query_windows_map(chr, &windows, &|line, line_start, file_chr| {
                let trimmed = self.trim_raw_line(line);
                let mut pos = 0usize;
                let mut col = 0usize;
                let mut chr_ok = false;
                let mut ref_cell: Option<&[u8]> = None;
                let mut alt_cell: Option<&[u8]> = None;
                let mut req_cell: Option<&[u8]> = None;
                loop {
                    let end = trimmed[pos..]
                        .find_byte(b'\t')
                        .map_or(trimmed.len(), |i| pos + i);
                    let cell = without_carriage_returns(&trimmed[pos..end]);
                    if col == chr_col {
                        if cell != file_chr.as_slice() {
                            return None;
                        }
                        chr_ok = true;
                    }
                    if ref_col == Some(col) {
                        ref_cell = Some(cell);
                    }
                    if col == alt_col {
                        alt_cell = Some(cell);
                    }
                    if required_nonempty_col == Some(col) {
                        req_cell = Some(cell);
                    }
                    if end == trimmed.len() || col >= max_col {
                        break;
                    }
                    pos = end + 1;
                    col += 1;
                }
                if !chr_ok {
                    return None;
                }
                // Preserve rows missing a required column so plugins that fail
                // on malformed rows at the position still report the error.
                if required_nonempty_col.is_some() && req_cell.is_none_or(|c| c.is_empty()) {
                    return self.record_on_raw_with_start(line, line_start, file_chr);
                }
                let can_skip = match (ref_col, ref_cell, alt_cell) {
                    (Some(_), Some(r), Some(a)) if r.len() == 1 && a.len() == 1 => {
                        allele_match::snv_code(r[0], a[0]).is_some_and(|code| {
                            (snv_mask.get(&line_start).copied().unwrap_or(0) & (1u16 << code)) == 0
                                && !overlaps_sorted(line_start, &non_snv_windows)
                        })
                    }
                    (None, _, Some(a)) if a.len() == 1 => alt_bit(a[0]).is_some_and(|bit| {
                        (snv_mask.get(&line_start).copied().unwrap_or(0) & u16::from(bit)) == 0
                            && !overlaps_sorted(line_start, &non_snv_windows)
                    }),
                    _ => false,
                };
                if can_skip {
                    return None;
                }
                self.record_on_raw_with_start(line, line_start, file_chr)
            })?;

            let found = match mapped {
                Some(found) => Some(found),
                None if start_is_span && !self.rows_as_tabix_indexes_them => {
                    Some(self.query_windows(chr, &windows)?)
                }
                None => None,
            };
            if let Some(found) = found {
                if !found.is_empty() {
                    let entry = all_records
                        .entry(chr.to_string())
                        .or_insert_with(|| Vec::with_capacity(found.len()));
                    for record in found {
                        entry.push((record.start, record));
                    }
                }
            } else {
                let chr_regions: Vec<(&str, u64, u64)> =
                    windows.iter().map(|&(s, e)| (chr, s, e)).collect();
                let batch = self.query_batch(&chr_regions)?;
                let (keys, records) = batch.into_records_of(chr);
                if !records.is_empty() {
                    let entry = all_records
                        .entry(chr.to_string())
                        .or_insert_with(|| Vec::with_capacity(records.len()));
                    for (key, record) in keys.into_iter().zip(records) {
                        entry.push((key, record));
                    }
                }
            }
        }
        Ok(BatchQueryResult::from_chr_vecs(all_records))
    }

    /// Aggregate numeric columns `[first_col..first_col + col_count)` directly
    /// over decompressed tabix line bytes for a batch of `(start, end, orig_idx)`
    /// spans on `chr`, avoiding `TabixRecord` and per-column `String` allocations.
    ///
    /// Returns `Ok(None)` when the fast start-column path cannot handle the file
    /// or encounters a span needing line-by-line fallback (caller falls back to
    /// `query_batch`).
    #[allow(clippy::type_complexity)]
    pub(crate) fn aggregate_spans_f64<const N: usize>(
        &self,
        chr: &str,
        spans: &mut [(u64, u64, usize)],
        first_col: usize,
        col_count: usize,
        parse: impl Fn(&[u8]) -> f64 + Sync,
    ) -> Result<Option<Vec<(usize, [f64; N], u64)>>, PluginError> {
        debug_assert!(col_count <= N);
        let start_is_span = self
            .config
            .end_col
            .is_none_or(|end_col| end_col == self.config.start_col);
        if !start_is_span || !self.byte_columns.is_empty() || spans.is_empty() {
            return Ok(if spans.is_empty() {
                Some(Vec::new())
            } else {
                None
            });
        }
        spans.sort_unstable_by_key(|&(s, e, _)| (s, e));
        let mut windows: Vec<(u64, u64)> = Vec::with_capacity(spans.len());
        for &(s, e, _) in spans.iter() {
            match windows.last_mut() {
                Some(last) if s <= last.1.saturating_add(1) => last.1 = last.1.max(e),
                _ => windows.push((s, e)),
            }
        }
        let chr_col = self.config.chr_col;
        let start_col = self.config.start_col;
        let needed_cols = chr_col.max(start_col);
        let parse_row = |line: &[u8], line_start: u64, file_chr: &bstr::BString| {
            let trimmed = self.trim_raw_line(line);
            let mut pos = 0usize;
            let mut col = 0usize;
            let mut chr_ok = false;
            let mut vals = [0.0f64; N];
            let end_col = first_col + col_count;
            let stop_col = end_col.max(needed_cols + 1);
            loop {
                let end = trimmed[pos..]
                    .find_byte(b'\t')
                    .map_or(trimmed.len(), |i| pos + i);
                let cell = without_carriage_returns(&trimmed[pos..end]);
                if col == chr_col {
                    if cell != file_chr.as_slice() {
                        return None;
                    }
                    chr_ok = true;
                }
                if col >= first_col && col < end_col {
                    vals[col - first_col] = parse(cell);
                }
                col += 1;
                if end == trimmed.len() {
                    break;
                }
                if col >= stop_col {
                    break;
                }
                pos = end + 1;
            }
            if !chr_ok || col <= needed_cols {
                return None;
            }
            Some((line_start, vals))
        };
        let Some(mut rows) =
            self.query_windows_in_slices_map(chr, &windows, SLICE_BYTES, None, &parse_row)?
        else {
            return Ok(None);
        };
        // Rows within a chromosome are almost always sorted by start already;
        // verify in one linear pass and sort only if out-of-order.
        if rows.windows(2).any(|w| w[0].0 > w[1].0) {
            rows.sort_by_key(|&(pos, _)| pos);
        }
        let mut out = Vec::new();
        let mut cursor = 0usize;
        let mut last_span: Option<(u64, u64, [f64; N], u64)> = None;
        for &(start, end, orig_idx) in spans.iter() {
            if let Some((ls, le, lsums, lcount)) = last_span {
                if ls == start && le == end {
                    if lcount > 0 {
                        out.push((orig_idx, lsums, lcount));
                    }
                    continue;
                }
            }
            while cursor < rows.len() && rows[cursor].0 < start {
                cursor += 1;
            }
            let mut sums = [0.0f64; N];
            let mut count = 0u64;
            let mut i = cursor;
            while i < rows.len() && rows[i].0 <= end {
                for (dst, &val) in sums.iter_mut().zip(rows[i].1.iter()).take(col_count) {
                    *dst += val;
                }
                count += 1;
                i += 1;
            }
            last_span = Some((start, end, sums, count));
            if count > 0 {
                out.push((orig_idx, sums, count));
            }
        }
        Ok(Some(out))
    }

    /// Lazily opened sequential-readahead file handle on Unix, falling back to
    /// `data_file` if reopening fails.
    #[cfg(unix)]
    fn seq_file(&self) -> &std::fs::File {
        self.seq_file
            .get_or_init(|| std::fs::File::open(&self.config.file_path).ok())
            .as_ref()
            .unwrap_or(&self.data_file)
    }

    /// Strips a trailing line ending (and trailing ASCII whitespace when
    /// `!self.keep_trailing_whitespace`) from a raw BGZF line slice, matching
    /// [`Self::line_parts`].
    #[inline]
    pub(crate) fn trim_raw_line<'a>(&self, line: &'a [u8]) -> &'a [u8] {
        let line = line.strip_suffix(b"\n").unwrap_or(line);
        if self.keep_trailing_whitespace {
            without_carriage_returns(line)
        } else {
            let mut end = line.len();
            while end > 0 && line[end - 1].is_ascii_whitespace() {
                end -= 1;
            }
            &line[..end]
        }
    }

    /// Reads the BGZF blocks covering `sub_span` in slices of `slice_bytes`
    /// compressed bytes and passes each slice to `on_slice(slice, last_is_tail,
    /// file_ended, is_final)`. Returns `Ok(None)` if a split boundary cannot be
    /// validated or `on_slice` requests line-by-line fallback.
    fn for_each_span_slice(
        &self,
        sub_span: SubSpan,
        slice_bytes: usize,
        #[cfg_attr(not(unix), allow(unused_variables))] always_seq: bool,
        mut on_slice: impl FnMut(&mut Slice, bool, bool, bool) -> Result<bool, PluginError>,
    ) -> Result<Option<()>, PluginError> {
        let not_a_block = |offset: u64| {
            PluginError::Run(format!(
                "index {} does not describe {}: no block at offset {offset}",
                self.index_path.display(),
                self.config.file_path.display()
            ))
        };
        let start_block = sub_span.start.compressed();
        let end_block = sub_span.end.compressed();
        let end_uncompressed = usize::from(sub_span.end.uncompressed());
        #[cfg(unix)]
        let file_len = self.data_len;
        #[cfg(not(unix))]
        let file = std::fs::File::open(&self.config.file_path).map_err(|e| self.read_error(e))?;
        #[cfg(not(unix))]
        let file_len = file.metadata().map_err(|e| self.read_error(e))?.len();
        if end_block > file_len || start_block > end_block {
            return Err(not_a_block(end_block));
        }
        // A span whose last line ends with a block ends at the byte past it, so
        // the end block then holds none of the span's bytes and may be missing
        // (a file with no EOF block) or cut short.
        let end_block_holds_span_bytes = end_block == start_block || end_uncompressed != 0;
        let reach = usize::try_from(end_block - start_block).unwrap_or(usize::MAX);
        #[cfg(unix)]
        let file = if always_seq || reach >= slice_bytes {
            self.seq_file()
        } else {
            &self.data_file
        };
        #[cfg(unix)]
        let mut blocks = PreadBlockReader::new(file, start_block, reach.saturating_add(1 << 17));
        #[cfg(not(unix))]
        let mut blocks = BlockReader::new(file, start_block, reach.saturating_add(1 << 17))
            .map_err(|e| self.read_error(e))?;

        let mut slice = Slice::new(start_block, usize::from(sub_span.start.uncompressed()));
        let max_span_bytes = usize::try_from(file_len - start_block)
            .unwrap_or(usize::MAX)
            .min(reach.saturating_add(1 << 17));
        let reserve_raw = max_span_bytes.min(slice_bytes.saturating_add(1 << 17));
        if reserve_raw > slice.raw.capacity() {
            slice.raw.reserve_exact(reserve_raw);
        }
        let mut slice_len = 0;
        let (last_is_tail, file_ended) = loop {
            let block_offset = blocks.offset();
            if sub_span.split_end && block_offset > end_block {
                return Ok(None);
            }
            let needed = block_offset < end_block
                || (block_offset == end_block && end_block_holds_span_bytes);
            match blocks.next_block_into(&mut slice.raw) {
                Ok(Some(range)) => {
                    slice_len += range.len();
                    slice.blocks.push(range);
                    if sub_span.split_end {
                        if block_offset == end_block {
                            if end_uncompressed > 0 {
                                slice.end_offset = Some(end_uncompressed);
                                break (false, false);
                            } else {
                                break (true, false);
                            }
                        }
                    } else if block_offset > end_block {
                        break (true, false);
                    }
                    if slice_len >= slice_bytes && slice.blocks.len() > 1 {
                        if !on_slice(&mut slice, true, false, false)? {
                            return Ok(None);
                        }
                        slice_len = slice.raw.len();
                    }
                }
                Ok(None)
                    if (sub_span.split_start && block_offset == start_block)
                        || (sub_span.split_end && block_offset == end_block) =>
                {
                    return Ok(None);
                }
                Ok(None) if needed => return Err(not_a_block(block_offset)),
                Ok(None) => break (false, true),
                Err(e)
                    if sub_span.split_start
                        && block_offset == start_block
                        && matches!(
                            e.kind(),
                            std::io::ErrorKind::InvalidData | std::io::ErrorKind::UnexpectedEof
                        ) =>
                {
                    return Ok(None);
                }
                Err(_) if sub_span.split_end && block_offset == end_block => {
                    return Ok(None);
                }
                Err(e) if needed => {
                    return Err(match e.kind() {
                        std::io::ErrorKind::InvalidData => not_a_block(block_offset),
                        _ => self.read_error(e),
                    })
                }
                // The block past the span's end is cut short or is not a
                // block: the span's own last line is judged without it.
                Err(_) => break (false, false),
            }
        };
        if !on_slice(&mut slice, last_is_tail, file_ended, true)? {
            return Ok(None);
        }
        Ok(Some(()))
    }

    /// Scan every record of chromosome `chr` in file order directly from raw
    /// BGZF-inflated bytes (parallelized across blocks with `libdeflater`),
    /// invoking `extract(start, end, trimmed_line_bytes)` without materializing
    /// `TabixRecord` or unreferenced columns.
    ///
    /// Returns `Ok(None)` when the file needs the line-by-line fallback (byte
    /// column decoders, VCF `ref_col`, damaged/unclosed blocks, or invalid offsets).
    #[allow(clippy::type_complexity)]
    pub(crate) fn scan_chr_raw<T: Send>(
        &self,
        chr: &str,
        extract: &(impl Fn(u64, u64, &[u8]) -> Option<T> + Sync),
    ) -> Result<Option<(Vec<u64>, Vec<T>)>, PluginError> {
        if !self.byte_columns.is_empty() || self.config.ref_col.is_some() {
            return Ok(None);
        }
        let Some((ref_seq_id, file_chr)) = self.resolve(chr)? else {
            return Ok(Some((Vec::new(), Vec::new())));
        };
        let Some(max_pos) = binning_max_position(self.index.min_shift(), self.index.depth()) else {
            return Ok(None);
        };
        let end_bound = self.last_held().min(max_pos as u64).max(1);
        let Ok(start_pos) = Position::try_from(1usize) else {
            return Ok(None);
        };
        let Ok(end_pos) = Position::try_from(end_bound as usize) else {
            return Ok(None);
        };
        let mut chunks = Vec::new();
        if self
            .index
            .query_unoptimized_into(ref_seq_id, start_pos, end_pos, &mut chunks)
            .is_err()
        {
            return Ok(None);
        }
        let spans = merge_chunks(&chunks);
        let last_held = self.last_held();
        let target_chr: &[u8] = file_chr.as_ref();
        let start_col = self.config.start_col;
        let end_col = self.config.end_col;
        let parse_line_raw = |line: &[u8]| -> Option<(u64, T)> {
            if line.is_empty() || line.starts_with(b"#") {
                return None;
            }
            let trimmed = self.trim_raw_line(line);
            if self.line_chr_bytes(trimmed) != Some(target_chr) {
                return None;
            }
            let start = self.line_start_bytes(trimmed).filter(|&s| s <= last_held)?;
            let end = match end_col {
                Some(ec) if ec != start_col => {
                    let mut rest = trimmed;
                    let mut found_col = true;
                    for _ in 0..ec {
                        let Some(tab) = rest.find_byte(b'\t') else {
                            found_col = false;
                            break;
                        };
                        rest = &rest[tab + 1..];
                    }
                    if !found_col {
                        start
                    } else {
                        let e_end = rest.find_byte(b'\t').unwrap_or(rest.len());
                        let cell_bytes = without_carriage_returns(&rest[..e_end]);
                        leading_integer_bytes(cell_bytes).or_else(|| {
                            let cow = String::from_utf8_lossy(cell_bytes);
                            self.unread_end(start, &cow)
                        })?
                    }
                }
                _ => start,
            };
            let filed_at = if self.rows_as_tabix_indexes_them {
                start.max(1)
            } else {
                start
            };
            let value = extract(start, end, trimmed)?;
            Some((filed_at, value))
        };

        let mut all_keys = Vec::new();
        let mut all_vals = Vec::new();
        for &(span_start, span_end) in &spans {
            let res = self.for_each_span_slice(
                SubSpan::unsplit(span_start, span_end),
                SLICE_BYTES,
                true,
                |slice, last_is_tail, file_ended, is_final| {
                    if slice.blocks.is_empty() {
                        return Ok(true);
                    }
                    let count = slice.blocks.len();
                    let indices: Vec<usize> = (0..count).collect();
                    let mut slab = InflateSlab::acquire();
                    let parallel = count >= 8 && rayon::current_num_threads() > 1;
                    let Ok(block_texts) =
                        self.inflate_batch_into_slab(slice, &indices, &mut slab, parallel)
                    else {
                        return Ok(false);
                    };
                    let inflated = InflatedBlocks {
                        slab,
                        blocks: block_texts,
                    };
                    let slices = inflated.as_slices();
                    if !slice.open_line_before
                        && slices
                            .first()
                            .is_some_and(|text| slice.first_offset > text.len())
                    {
                        return Ok(false);
                    }
                    let (runs, incomplete, open_line) = block_line_runs(
                        &slices,
                        slice.first_offset,
                        slice.open_line_before,
                        last_is_tail,
                        file_ended,
                    );
                    if incomplete {
                        return Ok(false);
                    }
                    let scan_run = |run: &LineRun<'_>| -> Vec<(u64, T)> {
                        let mut out = Vec::new();
                        let mut body = run.body;
                        while !body.is_empty() {
                            let line = take_line(&mut body);
                            if let Some(pair) = parse_line_raw(line) {
                                out.push(pair);
                            }
                        }
                        if let Some(line) = run.straddle.as_deref() {
                            if let Some(pair) = parse_line_raw(line) {
                                out.push(pair);
                            }
                        }
                        out
                    };
                    let per_run: Vec<Vec<(u64, T)>> =
                        if runs.len() >= 8 && rayon::current_num_threads() > 1 {
                            runs.par_iter().map(scan_run).collect()
                        } else {
                            runs.iter().map(scan_run).collect()
                        };
                    for group in per_run {
                        for (k, v) in group {
                            all_keys.push(k);
                            all_vals.push(v);
                        }
                    }
                    if last_is_tail && slice.blocks.len() > 1 && !is_final {
                        slice.open_line_before = open_line;
                        slice.first_offset = 0;
                        slice.keep_tail_only();
                    } else {
                        slice.clear();
                    }
                    Ok(true)
                },
            );
            match res {
                Ok(Some(())) => {}
                Ok(None) | Err(_) => return Ok(None),
            }
        }
        // Sort by filed_at key (stable, preserving file order within each key)
        // only when out-of-order.
        if all_keys.windows(2).any(|w| w[0] > w[1]) {
            let mut pairs: Vec<(u64, T)> = all_keys.into_iter().zip(all_vals).collect();
            pairs.sort_by_key(|(k, _)| *k);
            let mut sorted_keys = Vec::with_capacity(pairs.len());
            let mut sorted_vals = Vec::with_capacity(pairs.len());
            for (k, v) in pairs {
                sorted_keys.push(k);
                sorted_vals.push(v);
            }
            Ok(Some((sorted_keys, sorted_vals)))
        } else {
            Ok(Some((all_keys, all_vals)))
        }
    }

    fn query_windows_in_slices_map<T: Send>(
        &self,
        chr: &str,
        windows: &[(u64, u64)],
        slice_bytes: usize,
        window_counts: Option<&[AtomicU32]>,
        parse_row: &(impl Fn(&[u8], u64, &bstr::BString) -> Option<T> + Sync),
    ) -> Result<Option<Vec<T>>, PluginError> {
        let Some((_, per_run)) = self.query_windows_in_slices_with(
            chr,
            windows,
            slice_bytes,
            window_counts,
            &Vec::new,
            &|found, line, start, file_chr| {
                if let Some(record) = parse_row(line, start, file_chr) {
                    found.push(record);
                }
            },
        )?
        else {
            return Ok(None);
        };
        let total: usize = per_run.iter().map(Vec::len).sum();
        let mut records = Vec::with_capacity(total);
        for found in per_run {
            records.extend(found);
        }
        Ok(Some(records))
    }

    #[allow(clippy::type_complexity)]
    fn query_windows_in_slices_with<S: Send>(
        &self,
        chr: &str,
        windows: &[(u64, u64)],
        slice_bytes: usize,
        window_counts: Option<&[AtomicU32]>,
        new_sink: &(impl Fn() -> S + Sync),
        push: &(impl Fn(&mut S, &[u8], u64, &bstr::BString) + Sync),
    ) -> Result<Option<(bstr::BString, Vec<S>)>, PluginError> {
        let start_is_span = self
            .config
            .end_col
            .is_none_or(|end_col| end_col == self.config.start_col);
        if !start_is_span {
            return Ok(None);
        }
        let Some((ref_seq_id, file_chr)) = self.resolve(chr)? else {
            return Ok(Some((bstr::BString::default(), Vec::new())));
        };
        let mut chunks = Vec::new();
        let min_shift = u32::from(self.index.min_shift());
        let mut first = 0;
        while first < windows.len() {
            let past = cluster_end_for_shift(windows, first, Some(min_shift));
            let (start, end) = (windows[first].0, windows[past - 1].1);
            first = past;
            let start_pos = Position::try_from(start.max(1) as usize)
                .map_err(|e| PluginError::Run(format!("invalid start position: {e}")))?;
            let end_pos = Position::try_from(end.max(1) as usize)
                .map_err(|e| PluginError::Run(format!("invalid end position: {e}")))?;
            if self
                .index
                .query_unoptimized_into(ref_seq_id, start_pos, end_pos, &mut chunks)
                .is_err()
            {
                // The index refuses a span that ends past its last addressable
                // position, though the windows short of it may hold records.
                return Ok(None);
            }
        }
        let spans = merge_chunks(&chunks);
        let threads = rayon::current_num_threads();
        let sub_spans = if threads > 1 {
            #[cfg(unix)]
            let file_len = self.data_len;
            #[cfg(not(unix))]
            let file_len = std::fs::metadata(&self.config.file_path)
                .map(|m| m.len())
                .unwrap_or(0);
            let total_compressed: u64 = spans
                .iter()
                .map(|&(s, e)| e.compressed().saturating_sub(s.compressed()))
                .sum();
            let target = if slice_bytes < (512 << 10) {
                slice_bytes.max(1) as u64
            } else {
                (total_compressed / (threads as u64 * 2))
                    .clamp(512 << 10, (1 << 20).min(slice_bytes) as u64)
            };
            split_spans(&spans, &chunks, &self.index, ref_seq_id, file_len, target)
        } else {
            spans.iter().map(|&(s, e)| SubSpan::unsplit(s, e)).collect()
        };
        let parallel_inner = threads > 1 && sub_spans.len() < threads;
        let read = |&sub_span: &SubSpan| {
            self.span_records_by_block_with(
                sub_span,
                slice_bytes,
                windows,
                file_chr,
                parallel_inner,
                window_counts,
                new_sink,
                push,
            )
        };
        let per_sub_span: Vec<Result<Option<Vec<S>>, PluginError>> =
            if sub_spans.len() >= 2 && threads > 1 {
                sub_spans.par_iter().map(read).collect()
            } else {
                sub_spans.iter().map(read).collect()
            };
        let mut results = Vec::new();
        for result in per_sub_span {
            match result? {
                Some(found) => results.extend(found),
                None => return Ok(None),
            }
        }
        Ok(Some((file_chr.clone(), results)))
    }

    /// The records of one merged span (or split sub-span) of
    /// [`query_windows_parallel`](Self::query_windows_parallel) whose start
    /// lies in a window, or `None` when the span is to be read line by line
    /// instead: the blocks read leave a line open, or a block does not inflate
    /// (the line-by-line read reaches a damaged block only when a window needs
    /// it, and raises its own error there).
    ///
    /// The span's blocks, the one past its end included, are read in order in
    /// slices of about `slice_bytes` compressed bytes, each inflated and
    /// scanned side by side before the next is read, so a span of any length
    /// holds one slice at a time. The last block of a slice is read for the
    /// line that ends in it alone and opens the next slice, which begins after
    /// that line when the block before it ends inside one.
    #[allow(clippy::too_many_arguments)]
    fn span_records_by_block_with<S: Send>(
        &self,
        sub_span: SubSpan,
        slice_bytes: usize,
        windows: &[(u64, u64)],
        file_chr: &bstr::BString,
        parallel_inner: bool,
        window_counts: Option<&[AtomicU32]>,
        new_sink: &(impl Fn() -> S + Sync),
        push: &(impl Fn(&mut S, &[u8], u64, &bstr::BString) + Sync),
    ) -> Result<Option<Vec<S>>, PluginError> {
        let mut results = Vec::new();
        let done = self.for_each_span_slice(
            sub_span,
            slice_bytes,
            false,
            |slice, last_is_tail, file_ended, is_final| {
                let Some(found) = self.scan_slice_with(
                    slice,
                    sub_span,
                    last_is_tail,
                    file_ended,
                    is_final,
                    windows,
                    file_chr,
                    parallel_inner,
                    window_counts,
                    new_sink,
                    push,
                )?
                else {
                    return Ok(false);
                };
                results.extend(found);
                Ok(true)
            },
        )?;
        Ok(done.map(|()| results))
    }

    /// The records of one slice whose start lies in a window, or `None` when a
    /// line is left open or a block does not inflate. The blocks a window's
    /// line can start in (`inflate_blocks_near_windows`) are inflated
    /// side by side, cut into the lines that start in each
    /// ([`block_line_runs`]), and each block's lines are placed and parsed side
    /// by side. A slice that is not the span's last keeps its last block, read
    /// for the line that ends in it alone, as the first block of the next slice.
    #[allow(clippy::too_many_arguments)]
    fn scan_slice_with<S: Send>(
        &self,
        slice: &mut Slice,
        sub_span: SubSpan,
        last_is_tail: bool,
        file_ended: bool,
        is_final: bool,
        windows: &[(u64, u64)],
        file_chr: &bstr::BString,
        parallel_inner: bool,
        window_counts: Option<&[AtomicU32]>,
        new_sink: &(impl Fn() -> S + Sync),
        push: &(impl Fn(&mut S, &[u8], u64, &bstr::BString) + Sync),
    ) -> Result<Option<Vec<S>>, PluginError> {
        let Ok((inflated, read)) = self.inflate_blocks_near_windows(
            slice,
            last_is_tail,
            windows,
            file_chr,
            parallel_inner,
        ) else {
            return Ok(None);
        };
        let slices = inflated.as_slices();
        if !slice.open_line_before {
            if let Some(text) = slices.first() {
                if slice.first_offset > text.len() {
                    if sub_span.split_start {
                        return Ok(None);
                    }
                    return Err(PluginError::Run(format!(
                        "index {} does not describe {}: no block at offset {} holds byte {}",
                        self.index_path.display(),
                        self.config.file_path.display(),
                        slice.start_block,
                        slice.first_offset
                    )));
                }
                if sub_span.split_start
                    && slice.first_offset > 0
                    && text[slice.first_offset - 1] != b'\n'
                {
                    return Ok(None);
                }
            }
        }
        // Each run of inflated blocks is cut into lines alone. A block passed
        // over starts no line of a window, so the run after it starts past its
        // first line end and the run before it drops the line it leaves open.
        let mut runs = Vec::new();
        let (mut incomplete, mut open_line_before_tail) = (false, slice.open_line_before);
        let tail_skipped = last_is_tail && slices.len() >= 2 && !read[slices.len() - 1];
        if tail_skipped {
            // If the block before the skipped tail was also skipped, its end is
            // unknown so the next slice starts past its first line end.
            open_line_before_tail = !read[slices.len() - 2];
        }
        let mut at = 0;
        while at < slices.len() {
            let past = at + read[at..].iter().take_while(|&&read| read).count();
            if past == at {
                at += 1;
                continue;
            }
            let last = past == slices.len();
            let (found, left_open, open_line) = block_line_runs(
                &slices[at..past],
                if at == 0 { slice.first_offset } else { 0 },
                at > 0 || slice.open_line_before,
                last && last_is_tail,
                last && file_ended,
            );
            runs.extend(found);
            if last {
                (incomplete, open_line_before_tail) = (left_open, open_line);
            } else if tail_skipped && past == slices.len() - 1 {
                open_line_before_tail = open_line;
            }
            at = past;
        }
        if incomplete {
            return Ok(None);
        }
        if is_final && sub_span.split_end && slice.end_offset.is_none() && open_line_before_tail {
            return Ok(None);
        }
        let last_held = self.last_held();
        let per_run: Vec<S> = if parallel_inner && runs.len() >= 8 {
            runs.par_iter()
                .map(|run| {
                    self.run_records_sorted_with(
                        run,
                        windows,
                        last_held,
                        file_chr,
                        window_counts,
                        new_sink,
                        push,
                    )
                })
                .collect()
        } else {
            runs.iter()
                .map(|run| {
                    self.run_records_sorted_with(
                        run,
                        windows,
                        last_held,
                        file_chr,
                        window_counts,
                        new_sink,
                        push,
                    )
                })
                .collect()
        };
        if last_is_tail && slice.blocks.len() > 1 && !is_final {
            // The tail opens the next slice; the next slice's first line starts
            // after the line the blocks before the tail end inside, if any.
            slice.open_line_before = open_line_before_tail;
            slice.first_offset = 0;
            slice.keep_tail_only();
        }
        Ok(Some(per_run))
    }

    /// The records of one run whose start lies in a window. The lines of a run
    /// come sorted by start, so one cursor over the sorted windows, set by a
    /// binary search for the first line, places every line.
    #[allow(clippy::too_many_arguments)]
    fn run_records_with<S>(
        &self,
        run: &LineRun<'_>,
        windows: &[(u64, u64)],
        last_held: u64,
        file_chr: &bstr::BString,
        window_counts: Option<&[AtomicU32]>,
        new_sink: &impl Fn() -> S,
        push: &impl Fn(&mut S, &[u8], u64, &bstr::BString),
    ) -> S {
        let mut found = new_sink();
        let mut window = None;
        let mut body = run.body;
        let mut straddle = run.straddle.as_deref();
        let target_chr: &[u8] = file_chr.as_ref();
        let mut cur_win: Option<(usize, u32)> = None;
        loop {
            let line = if !body.is_empty() {
                take_line(&mut body)
            } else if let Some(line) = straddle.take() {
                line
            } else {
                break;
            };
            // Most lines lie between the windows, so a line is placed from its
            // start column alone before its text is decoded and its record
            // built.
            if line.is_empty() || line.starts_with(b"#") {
                continue;
            }
            let Some(line_start) = self
                .line_start_bytes(line)
                .filter(|&line_start| line_start <= last_held)
            else {
                continue;
            };
            let at =
                window.get_or_insert_with(|| windows.partition_point(|&(_, end)| end < line_start));
            while *at < windows.len() && windows[*at].1 < line_start {
                *at += 1;
            }
            // The cursor never moves back, so past the last window no line of
            // the run is kept.
            let Some(&(window_start, _)) = windows.get(*at) else {
                break;
            };
            if window_start <= line_start {
                if let Some(counts) = window_counts {
                    if self.line_chr_bytes_with_start(line) == Some(target_chr) {
                        match cur_win {
                            Some((wi, ref mut c)) if wi == *at => *c = c.saturating_add(1),
                            Some((wi, c)) => {
                                counts[wi].fetch_add(c, Ordering::Relaxed);
                                cur_win = Some((*at, 1));
                            }
                            None => cur_win = Some((*at, 1)),
                        }
                    }
                }
                push(&mut found, line, line_start, file_chr);
            }
        }
        if let (Some(counts), Some((wi, c))) = (window_counts, cur_win) {
            counts[wi].fetch_add(c, Ordering::Relaxed);
        }
        found
    }

    #[cfg(test)]
    fn run_records(
        &self,
        run: &LineRun<'_>,
        windows: &[(u64, u64)],
        last_held: u64,
        file_chr: &bstr::BString,
    ) -> Vec<TabixRecord> {
        self.run_records_with(
            run,
            windows,
            last_held,
            file_chr,
            None,
            &Vec::new,
            &|found, line, start, chr| {
                if let Some(record) = self.record_on_raw_with_start(line, start, chr) {
                    found.push(record);
                }
            },
        )
    }

    #[cfg(test)]
    fn run_records_sorted(
        &self,
        run: &LineRun<'_>,
        windows: &[(u64, u64)],
        last_held: u64,
        file_chr: &bstr::BString,
    ) -> Vec<TabixRecord> {
        self.run_records_sorted_with(
            run,
            windows,
            last_held,
            file_chr,
            None,
            &Vec::new,
            &|found, line, start, chr| {
                if let Some(record) = self.record_on_raw_with_start(line, start, chr) {
                    found.push(record);
                }
            },
        )
    }

    /// Extract the chromosome column bytes (trailing `\r` stripped) from a raw
    /// line without UTF-8 decoding.
    #[inline]
    pub(crate) fn line_chr_bytes<'a>(&self, line: &'a [u8]) -> Option<&'a [u8]> {
        let mut rest = line;
        for _ in 0..self.config.chr_col {
            let tab = rest.find_byte(b'\t')?;
            rest = &rest[tab + 1..];
        }
        let end = rest.find_byte(b'\t').unwrap_or(rest.len());
        Some(without_carriage_returns(&rest[..end]))
    }

    /// Extract the chromosome column bytes from a line whose `start_col` was
    /// already parsed by [`Self::line_start_bytes`]. When `chr_col < start_col`,
    /// the numeric start cell shields `chr_col` from any trailing newline or
    /// whitespace, avoiding a full-line trim pass.
    #[inline]
    fn line_chr_bytes_with_start<'a>(&self, line: &'a [u8]) -> Option<&'a [u8]> {
        let src = if self.config.chr_col < self.config.start_col {
            line
        } else {
            self.trim_raw_line(line)
        };
        self.line_chr_bytes(src)
    }

    /// Find the first valid `(line_start_offset, next_offset, chr, start)` at or
    /// after `from` within `body[..limit]`.
    fn next_valid_line<'a>(
        &self,
        body: &'a [u8],
        mut from: usize,
        limit: usize,
        last_held: u64,
    ) -> Option<(usize, usize, &'a [u8], u64)> {
        while from < limit {
            let nl = body[from..limit].find_byte(b'\n');
            let line_end = nl.map_or(limit, |i| from + i);
            let next = nl.map_or(limit, |i| from + i + 1);
            let line = &body[from..line_end];
            if !line.is_empty() && !line.starts_with(b"#") {
                if let Some(start) = self.line_start_bytes(line).filter(|&s| s <= last_held) {
                    if let Some(chr) = self.line_chr_bytes_with_start(line) {
                        return Some((from, next, chr, start));
                    }
                }
            }
            from = next;
        }
        None
    }

    /// Find the last valid `(chr, start)` in `body`.
    fn last_valid_line<'a>(&self, body: &'a [u8], last_held: u64) -> Option<(&'a [u8], u64)> {
        let mut end = body.len();
        while end > 0 {
            // Skip trailing newline separating lines.
            if body[end - 1] == b'\n' {
                end -= 1;
                if end == 0 {
                    break;
                }
            }
            let start_off = body[..end].rfind_byte(b'\n').map_or(0, |i| i + 1);
            let line = &body[start_off..end];
            if !line.is_empty() && !line.starts_with(b"#") {
                if let Some(start) = self.line_start_bytes(line).filter(|&s| s <= last_held) {
                    if let Some(chr) = self.line_chr_bytes_with_start(line) {
                        return Some((chr, start));
                    }
                }
            }
            end = start_off;
        }
        None
    }

    /// Sorted fast path for [`Self::run_records_with`] called from `scan_slice_with` on
    /// tabix-indexed start-column files: skips non-overlapping blocks in two
    /// line parses and gallops/bisects to each overlapping window, falling back
    /// to [`Self::run_records_with`] if the block spans chromosomes or is non-monotonic.
    #[allow(clippy::too_many_arguments)]
    fn run_records_sorted_with<S>(
        &self,
        run: &LineRun<'_>,
        windows: &[(u64, u64)],
        last_held: u64,
        file_chr: &bstr::BString,
        window_counts: Option<&[AtomicU32]>,
        new_sink: &impl Fn() -> S,
        push: &impl Fn(&mut S, &[u8], u64, &bstr::BString),
    ) -> S {
        let body = run.body;
        if body.len() <= 1024 || windows.is_empty() {
            return self.run_records_with(
                run,
                windows,
                last_held,
                file_chr,
                window_counts,
                new_sink,
                push,
            );
        }
        let target_chr: &[u8] = file_chr.as_ref();
        let Some((first_off, _, first_chr, first_start)) =
            self.next_valid_line(body, 0, body.len(), last_held)
        else {
            // No valid line in `body`; check `straddle` alone.
            let mut found = new_sink();
            self.straddle_record_into(
                run.straddle.as_deref(),
                windows,
                last_held,
                file_chr,
                window_counts,
                &mut found,
                push,
            );
            return found;
        };
        let Some((last_chr, last_start)) = self.last_valid_line(body, last_held) else {
            let mut found = new_sink();
            self.straddle_record_into(
                run.straddle.as_deref(),
                windows,
                last_held,
                file_chr,
                window_counts,
                &mut found,
                push,
            );
            return found;
        };
        if first_chr != target_chr || last_chr != target_chr || first_start > last_start {
            return self.run_records_with(
                run,
                windows,
                last_held,
                file_chr,
                window_counts,
                new_sink,
                push,
            );
        }
        let mut found = new_sink();
        // Buffer per-window counts locally and flush only if this fast path
        // completes without falling back to `run_records_with`.
        let mut local_counts: Vec<(usize, u32)> = Vec::new();
        let win_idx = windows.partition_point(|&(_, end)| end < first_start);
        if windows
            .get(win_idx)
            .is_some_and(|&(ws, _)| ws <= last_start)
        {
            let mut pos = first_off;
            let mut pos_start = first_start;
            for (rel_wi, &(w_start, w_end)) in windows[win_idx..].iter().enumerate() {
                if w_start > last_start {
                    break;
                }
                let wi = win_idx + rel_wi;
                let mut w_count = 0u32;
                // Gallop + bisect within `body[pos..]` when `w_start` lies ahead.
                if pos_start < w_start && body.len().saturating_sub(pos) > 512 {
                    let mut lo = pos;
                    let mut lo_start = pos_start;
                    let mut hi = body.len();
                    let mut step = 512usize;
                    while let Some(probe_from) = lo.checked_add(step).filter(|&p| p < body.len()) {
                        let Some(nl) = body[probe_from..].find_byte(b'\n') else {
                            break;
                        };
                        let line_start_off = probe_from + nl + 1;
                        let Some((_, next_off, p_chr, p_start)) =
                            self.next_valid_line(body, line_start_off, body.len(), last_held)
                        else {
                            hi = line_start_off;
                            break;
                        };
                        if p_chr != target_chr || p_start < lo_start || p_start > last_start {
                            return self.run_records_with(
                                run,
                                windows,
                                last_held,
                                file_chr,
                                window_counts,
                                new_sink,
                                push,
                            );
                        }
                        if p_start < w_start {
                            lo = next_off;
                            lo_start = p_start;
                            step = step.saturating_mul(2);
                        } else {
                            hi = line_start_off;
                            break;
                        }
                    }
                    while hi.saturating_sub(lo) > 512 {
                        let mid = lo + (hi - lo) / 2;
                        let Some(nl) = body[mid..hi].find_byte(b'\n') else {
                            break;
                        };
                        let mid_line_off = mid + nl + 1;
                        if mid_line_off >= hi {
                            break;
                        }
                        let Some((_, next_off, p_chr, p_start)) =
                            self.next_valid_line(body, mid_line_off, hi, last_held)
                        else {
                            hi = mid_line_off;
                            continue;
                        };
                        if p_chr != target_chr || p_start < lo_start || p_start > last_start {
                            return self.run_records_with(
                                run,
                                windows,
                                last_held,
                                file_chr,
                                window_counts,
                                new_sink,
                                push,
                            );
                        }
                        if p_start < w_start {
                            lo = next_off;
                            lo_start = p_start;
                        } else {
                            hi = mid_line_off;
                        }
                    }
                    pos = lo;
                    pos_start = lo_start;
                }
                while pos < body.len() {
                    let nl = body[pos..].find_byte(b'\n');
                    let line_end = nl.map_or(body.len(), |i| pos + i);
                    let next = nl.map_or(body.len(), |i| pos + i + 1);
                    let line = &body[pos..line_end];
                    if line.is_empty() || line.starts_with(b"#") {
                        pos = next;
                        continue;
                    }
                    let Some(line_start) = self.line_start_bytes(line).filter(|&s| s <= last_held)
                    else {
                        pos = next;
                        continue;
                    };
                    if line_start < w_start {
                        pos_start = line_start;
                        pos = next;
                        continue;
                    }
                    if line_start > w_end {
                        pos_start = line_start;
                        break;
                    }
                    if window_counts.is_some()
                        && self.line_chr_bytes_with_start(line) == Some(target_chr)
                    {
                        w_count = w_count.saturating_add(1);
                    }
                    push(&mut found, line, line_start, file_chr);
                    pos_start = line_start;
                    pos = next;
                }
                if w_count > 0 {
                    local_counts.push((wi, w_count));
                }
            }
        }
        if let Some(counts) = window_counts {
            for (wi, c) in local_counts {
                counts[wi].fetch_add(c, Ordering::Relaxed);
            }
        }
        self.straddle_record_into(
            run.straddle.as_deref(),
            windows,
            last_held,
            file_chr,
            window_counts,
            &mut found,
            push,
        );
        found
    }

    #[allow(clippy::too_many_arguments)]
    fn straddle_record_into<S>(
        &self,
        straddle: Option<&[u8]>,
        windows: &[(u64, u64)],
        last_held: u64,
        file_chr: &bstr::BString,
        window_counts: Option<&[AtomicU32]>,
        found: &mut S,
        push: &impl Fn(&mut S, &[u8], u64, &bstr::BString),
    ) {
        if let Some(line) = straddle {
            if !line.is_empty() && !line.starts_with(b"#") {
                if let Some(line_start) = self.line_start_bytes(line).filter(|&s| s <= last_held) {
                    let at = windows.partition_point(|&(_, end)| end < line_start);
                    if windows.get(at).is_some_and(|&(ws, _)| ws <= line_start) {
                        if let Some(counts) = window_counts {
                            if self.line_chr_bytes_with_start(line) == Some(file_chr.as_slice()) {
                                counts[at].fetch_add(1, Ordering::Relaxed);
                            }
                        }
                        push(found, line, line_start, file_chr);
                    }
                }
            }
        }
    }

    /// Inflate a batch of block indices of `slice` directly into disjoint slices
    /// of `slab.buf`, falling back to `bgzf::io::Reader` on non-canonical blocks.
    fn inflate_batch_into_slab(
        &self,
        slice: &Slice,
        indices: &[usize],
        slab: &mut InflateSlab,
        parallel: bool,
    ) -> Result<Vec<BlockText>, PluginError> {
        let mut extra = 0usize;
        for &i in indices {
            if let Some(sz) = canonical_bgzf_isize(slice.block(i)) {
                extra = extra.saturating_add(sz);
            }
        }
        let base = slab.reserve_append(extra);
        let mut cursor = &mut slab.buf[base..base + extra];
        type InflateJob<'a> = (usize, Option<(usize, &'a mut [u8])>);
        let mut jobs: Vec<InflateJob<'_>> = Vec::with_capacity(indices.len());
        let mut offset = base;
        for &i in indices {
            let dst = match canonical_bgzf_isize(slice.block(i)) {
                Some(sz) if sz > 0 => {
                    let (head, tail) = cursor.split_at_mut(sz);
                    cursor = tail;
                    let start = offset;
                    offset += sz;
                    Some((start, head))
                }
                _ => None,
            };
            jobs.push((i, dst));
        }
        let run_one =
            |(i, dst): (usize, Option<(usize, &mut [u8])>)| -> Result<BlockText, PluginError> {
                let block = slice.block(i);
                if let Some((start, buf)) = dst {
                    if let Some(actual) = inflate_canonical_bgzf_block_into_slice(block, buf) {
                        return Ok(BlockText::Slab(start..start + actual));
                    }
                } else if canonical_bgzf_isize(block) == Some(0)
                    && inflate_canonical_bgzf_block_into_slice(block, &mut []) == Some(0)
                {
                    return Ok(BlockText::Empty);
                }
                let text = self.inflate_block(block)?;
                Ok(if text.is_empty() {
                    BlockText::Empty
                } else {
                    BlockText::Owned(text)
                })
            };
        if parallel && jobs.len() >= 8 {
            jobs.into_par_iter().map(run_one).collect()
        } else {
            jobs.into_iter().map(run_one).collect()
        }
    }

    /// The text of one bgzf block, inflated through a thread-local
    /// `libdeflater::Decompressor` on canonical 18-byte BGZF blocks to avoid
    /// `noodles-bgzf`'s per-block allocations and ~100 KiB `memset`, falling
    /// back to `bgzf::io::Reader` on non-canonical headers or errors so error
    /// messages stay identical.
    fn inflate_block(&self, block: &[u8]) -> Result<Vec<u8>, PluginError> {
        if let Some(text) = inflate_canonical_bgzf_block(block) {
            return Ok(text);
        }
        let inflated_size = block
            .last_chunk::<4>()
            .map_or(0, |trailer| u32::from_le_bytes(*trailer));
        let mut text = Vec::with_capacity((inflated_size as usize).min(1 << 16));
        bgzf::io::Reader::new(std::io::Cursor::new(block))
            .read_to_end(&mut text)
            .map_err(|e| self.read_error(e))?;
        Ok(text)
    }

    /// The text of each block of `slice` a line in a window can start in, and
    /// which blocks those are; a block passed over is left empty and is not
    /// inflated, so damage to its body goes unseen.
    ///
    /// The rows of a chromosome come sorted by start (`tabix` refuses to index
    /// a file whose rows do not), so every row of `file_chr` between a whole
    /// row of one inflated block and a whole row of a later one starts between
    /// their starts: when no window reaches into that range, the blocks between
    /// the two start no line of a window. The slice's first and last blocks
    /// are always inflated; the middle block of each stretch between two
    /// inflated blocks is inflated while a window reaches into the stretch's
    /// range, or the range's ends are out of order.
    fn inflate_blocks_near_windows(
        &self,
        slice: &Slice,
        last_is_tail: bool,
        windows: &[(u64, u64)],
        file_chr: &bstr::BString,
        parallel_inner: bool,
    ) -> Result<(InflatedBlocks, Vec<bool>), PluginError> {
        let count = slice.blocks.len();
        if count == 0 {
            return Ok((
                InflatedBlocks {
                    slab: InflateSlab::acquire(),
                    blocks: Vec::new(),
                },
                Vec::new(),
            ));
        }
        let last_held = self.last_held();
        let target_chr: &[u8] = file_chr.as_ref();
        let start_of = |line: &[u8]| {
            if line.is_empty() || line.starts_with(b"#") {
                return None;
            }
            if self.line_chr_bytes(line) != Some(target_chr) {
                return None;
            }
            self.line_start_bytes(line)
                .filter(|&start| start <= last_held)
        };
        let bounds_of = |i: usize, text: &[u8]| -> (u64, u64) {
            // A block's first line may be the end of one that starts before
            // it, so its rows are read from its first line end.
            let begin = if i == 0 && !slice.open_line_before {
                slice.first_offset.min(text.len())
            } else {
                text.find_byte(b'\n').map_or(text.len(), |at| at + 1)
            };
            let whole = text[begin..].rfind_byte(b'\n').unwrap_or(0);
            let mut lines = text[begin..begin + whole].split(|&b| b == b'\n');
            match lines.by_ref().find_map(start_of) {
                Some(first) => (first, lines.rev().find_map(start_of).unwrap_or(first)),
                None => (u64::MAX, 0),
            }
        };
        let mut slab = InflateSlab::acquire();
        let mut texts = vec![BlockText::Empty; count];
        let mut read = vec![false; count];
        let mut bounds = vec![(u64::MAX, 0); count];
        let inflate_probes = |slab: &mut InflateSlab,
                              probes: &[usize],
                              texts: &mut [BlockText],
                              bounds: &mut [(u64, u64)],
                              read: &mut [bool]|
         -> Result<(), PluginError> {
            let inflated = self.inflate_batch_into_slab(slice, probes, slab, parallel_inner)?;
            for (&i, mut bt) in probes.iter().zip(inflated) {
                if i + 1 == count {
                    if let Some(u) = slice.end_offset {
                        let raw_slice = bt.as_slice(&slab.buf);
                        if u == 0 || u > raw_slice.len() || raw_slice[u - 1] != b'\n' {
                            return Err(PluginError::Run("split end offset invalid".into()));
                        }
                        match &mut bt {
                            BlockText::Slab(range) => range.end = range.start + u,
                            BlockText::Owned(v) => v.truncate(u),
                            BlockText::Empty => {}
                        }
                    }
                }
                let block_bounds = bounds_of(i, bt.as_slice(&slab.buf));
                (texts[i], bounds[i], read[i]) = (bt, block_bounds, true);
            }
            Ok(())
        };
        // When `last_is_tail` and `count >= 2`, block `count - 1` only finishes
        // a line straddling out of `count - 2`; defer inflating it until we know
        // `count - 2` actually left a window-matching line open.
        let span_count = if last_is_tail && count >= 2 {
            count - 1
        } else {
            count
        };
        let mut probes: Vec<usize> = (0..span_count)
            .filter(|&i| i == 0 || i + 1 == span_count)
            .collect();
        while !probes.is_empty() {
            inflate_probes(&mut slab, &probes, &mut texts, &mut bounds, &mut read)?;
            probes.clear();
            let mut before = 0;
            let mut after = 1;
            while after < span_count {
                if !read[after] {
                    after += 1;
                    continue;
                }
                if after - before > 1 {
                    let (from, to) = (bounds[before].1, bounds[after].0);
                    let at = windows.partition_point(|&(_, end)| end < from);
                    if to < from || windows.get(at).is_some_and(|w| w.0 <= to) {
                        probes.push(before + (after - before) / 2);
                    }
                }
                before = after;
                after += 1;
            }
        }
        if last_is_tail && count >= 2 {
            let prev = count - 2;
            let need_tail = if !read[prev] {
                false
            } else {
                let text = texts[prev].as_slice(&slab.buf);
                if text.ends_with(b"\n") {
                    false
                } else {
                    let open_start = if prev == 0 && !slice.open_line_before {
                        slice.first_offset.min(text.len())
                    } else {
                        text.find_byte(b'\n').map_or(text.len(), |at| at + 1)
                    };
                    if open_start >= text.len() {
                        // No line started in `prev` (entire block was continuation
                        // of a prior open line); inflate tail only if `prev == 0`
                        // wasn't already inside an open line or if a multi-block
                        // line needs closing.
                        prev > 0 || !slice.open_line_before
                    } else {
                        let rest = &text[open_start..];
                        let tail_off = rest.rfind_byte(b'\n').map_or(0, |at| at + 1);
                        let partial = &rest[tail_off..];
                        let max_col = self.config.chr_col.max(self.config.start_col);
                        if has_tab_after_col(partial, max_col) {
                            if partial.starts_with(b"#")
                                || self.line_chr_bytes(partial) != Some(target_chr)
                            {
                                false
                            } else if let Some(s) =
                                self.line_start_bytes(partial).filter(|&s| s <= last_held)
                            {
                                let at = windows.partition_point(|&(_, end)| end < s);
                                windows.get(at).is_some_and(|&(ws, _)| ws <= s)
                            } else {
                                true
                            }
                        } else {
                            true
                        }
                    }
                }
            };
            if need_tail {
                let tail = count - 1;
                inflate_probes(&mut slab, &[tail], &mut texts, &mut bounds, &mut read)?;
            }
        }
        Ok((
            InflatedBlocks {
                slab,
                blocks: texts,
            },
            read,
        ))
    }

    /// Query a region using the tabix index and bgzf reader.
    ///
    /// Uses the binning index to find relevant chunks in the bgzf file, seeks
    /// to each chunk, and reads the records whose span overlaps the query
    /// region, as `tabix <file> <region>` does.
    fn query_tabix_region(
        &self,
        chr: &str,
        start: u64,
        end: u64,
    ) -> Result<Vec<TabixRecord>, PluginError> {
        let (start, end) = normalize_range_bounds(start, end);
        let Some((ref_seq_id, file_chr)) = self.resolve(chr)? else {
            return Ok(Vec::new()); // Chromosome not in index
        };
        self.region_rows(ref_seq_id, file_chr, start, end, usize::MAX)
    }

    /// The records of the index's sequence `ref_seq_id`, which the file names
    /// `file_chr`, whose span overlaps `start..=end`, in the file's order, the
    /// read ending once `limit` of them are held.
    fn region_rows(
        &self,
        ref_seq_id: usize,
        file_chr: &bstr::BString,
        start: u64,
        end: u64,
        limit: usize,
    ) -> Result<Vec<TabixRecord>, PluginError> {
        let mut records = Vec::new();
        if limit == 0 {
            return Ok(records);
        }

        // `tabix` reads an interval ending past the last position the index
        // holds to it and finds nothing in one starting past it (htslib
        // `reg2bins` clamps the end). Refusing the interval would drop every
        // record of a merged region that one wide span reaches past the limit.
        let last_held = self.last_held();
        if start > last_held {
            return Ok(records);
        }
        let end = end.min(last_held);
        // The index lookup refuses a bound past `last_held - 1`, which lies in
        // the smallest bin holding `last_held`, so that position names the
        // same bins and stands in for it; the record filter keeps the real end.
        let last_lookup = last_held - 1;
        let start_pos = Position::try_from(start.min(last_lookup).max(1) as usize)
            .map_err(|e| PluginError::Run(format!("invalid start position: {e}")))?;
        let end_pos = Position::try_from(end.min(last_lookup).max(1) as usize)
            .map_err(|e| PluginError::Run(format!("invalid end position: {e}")))?;
        let interval = start_pos..=end_pos;

        let chunks = match self.index.query(ref_seq_id, interval.into()) {
            Ok(chunks) => chunks,
            Err(_) => return Ok(records), // Region not found in index
        };

        if chunks.is_empty() {
            return Ok(records);
        }

        // Each query opens its own handle: a duplicated handle shares the file
        // offset, so two threads seeking the same file would read each other's
        // blocks.
        let file = std::fs::File::open(&self.config.file_path).map_err(|e| self.read_error(e))?;
        let mut bgzf_reader = bgzf::io::Reader::new(file);

        // No `BufReader` wraps the reader: a bulk fill runs past a chunk's end
        // into bytes the next chunk's seek reads again, so records are returned
        // twice and a line cut at the fill's end is glued to the next chunk's
        // first line.

        // A record is found by its span, so a start-only index (`end_col` the
        // start column) can drop a line by its start alone.
        let start_is_span = self
            .config
            .end_col
            .is_none_or(|end_col| end_col == self.config.start_col);
        let mut line = Vec::new();
        'chunks: for chunk in chunks {
            self.seek_to_chunk_start(&mut bgzf_reader, chunk.start())?;

            while bgzf_reader.virtual_position() < chunk.end() {
                line.clear();
                let bytes_read = self.read_line(&mut bgzf_reader, &mut line)?;
                if bytes_read == 0 {
                    break;
                }

                let (text, bytes) = self.line_parts(&line);
                if text.is_empty() || text.starts_with('#') {
                    continue;
                }

                // A bin of a dense file holds thousands of records, so the
                // start is read before the record is built: the file is sorted
                // by start, so the first line past the interval ends the read,
                // as htslib's iterator ends there (the chunks come in file
                // order, so every later chunk holds later starts), and on a
                // start-only index the lines before it need no record either.
                let Some(line_start) = self
                    .line_start(&text)
                    .filter(|&line_start| line_start <= last_held)
                else {
                    continue;
                };
                if line_start > end {
                    break 'chunks;
                }
                if start_is_span && line_start < start {
                    continue;
                }

                let Some(record) = self.parse_line(&text, bytes) else {
                    continue;
                };
                // The index is bin-granular, so a chunk legitimately carries
                // records outside the requested interval; its bounds are also
                // all that keeps another chromosome's records out of the read,
                // so the chromosome is checked as well.
                if record.chr.as_bytes() == file_chr.as_slice()
                    && record.start <= end
                    && record.end >= start
                {
                    records.push(record);
                    if records.len() >= limit {
                        break 'chunks;
                    }
                }
            }
        }

        Ok(records)
    }

    /// Position `reader` at `chunk_start`, refusing an offset the block does
    /// not hold.
    ///
    /// The chunk's block is entered at offset 0 so that its length is known
    /// before the chunk's offset into it is applied: an index built for another
    /// file names offsets no block of this one holds. A seek past the end of
    /// the file reads no block and leaves the one read before in place, so the
    /// block reached must report the offset asked for; a chunk starts at a
    /// record, so a block with no bytes is refused as well.
    ///
    /// One chunk start names a block without bytes and is read: `tabix` gives
    /// the record that opens the block after an empty one (the end marker
    /// inside a file joined from two compressed streams) the empty block's
    /// offset, and reads on from the next block that holds bytes (htslib
    /// `bgzf_read_block` skips empty blocks). The seek skips them likewise, so
    /// the block reached is taken when only empty blocks lie between the offset
    /// asked for and it.
    fn seek_to_chunk_start(
        &self,
        reader: &mut bgzf::io::Reader<std::fs::File>,
        chunk_start: bgzf::VirtualPosition,
    ) -> Result<(), PluginError> {
        let (block_offset, offset_in_block): (u64, u16) = chunk_start.into();
        let offset_in_block = usize::from(offset_in_block);
        let block_start = bgzf::VirtualPosition::try_from((block_offset, 0))
            .map_err(|e| PluginError::Run(format!("invalid index offset: {e}")))?;
        reader.seek(block_start).map_err(|e| self.read_error(e))?;
        let block_len = reader.fill_buf().map_err(|e| self.read_error(e))?.len();
        let reached = reader.virtual_position();
        let at_chunk_start = reached == block_start
            || (offset_in_block == 0
                && reached.uncompressed() == 0
                && self.only_empty_blocks_between(block_offset, reached.compressed()));
        if block_len == 0 || !at_chunk_start || offset_in_block > block_len {
            return Err(PluginError::Run(format!(
                "index {} does not describe {}: no block at offset {block_offset} holds \
                 byte {offset_in_block}",
                self.index_path.display(),
                self.config.file_path.display()
            )));
        }
        reader.consume(offset_in_block);
        Ok(())
    }

    /// Whether the file holds whole bgzf blocks from compressed offset `from`
    /// up to `to`, at least one, each inflating to no bytes (its `ISIZE`
    /// trailer, RFC 1952 § 2.3.1, is zero). Bytes that are no block, a block
    /// that holds text, and a file that ends before `to` are all `false`.
    fn only_empty_blocks_between(&self, from: u64, to: u64) -> bool {
        if from >= to {
            return false;
        }
        let Ok(file) = std::fs::File::open(&self.config.file_path) else {
            return false;
        };
        let Ok(mut blocks) = BlockReader::new(file, from, 1 << 20) else {
            return false;
        };
        while blocks.offset() < to {
            match blocks.next_block() {
                Ok(Some(block)) if block.ends_with(&[0; 4]) => {}
                _ => return false,
            }
        }
        blocks.offset() == to
    }

    /// The last position the index holds, 2^(min_shift + 3 depth): 2^29 for a
    /// `.tbi`. A row that starts past it is not one `tabix` filed in the
    /// file's order, so every read passes over it as over a line that is no
    /// row: it ends no read and moves no window on, and the rows after it are
    /// read as they stand.
    #[doc(hidden)]
    pub fn last_held(&self) -> u64 {
        let address_bits = u32::from(self.index.min_shift()) + 3 * u32::from(self.index.depth());
        1u64.checked_shl(address_bits).unwrap_or(u64::MAX)
    }

    /// The error for an I/O failure while reading the data file.
    fn read_error(&self, e: std::io::Error) -> PluginError {
        PluginError::Run(format!(
            "failed to read {}: {e}",
            self.config.file_path.display()
        ))
    }

    /// Reads the next line of the data file into `line` with its length
    /// capped ([`read_line_bounded`]); a refused line is named by the virtual
    /// position it starts at.
    fn read_line(
        &self,
        reader: &mut bgzf::io::Reader<std::fs::File>,
        line: &mut Vec<u8>,
    ) -> Result<usize, PluginError> {
        let start = reader.virtual_position();
        read_line_bounded(
            reader,
            line,
            &self.config.file_path,
            PluginError::Run,
            || {
                let (block, offset): (u64, u16) = start.into();
                format!("the line at block offset {block} byte {offset}")
            },
        )
    }

    /// [`line_start`](Self::line_start) on the line's bytes: advances tabs via
    /// SIMD `memchr` and parses plain ASCII digit starts in one pass, delegating
    /// any non-digit prefix (whitespace, `+`, `-`, empty cell) to
    /// [`Self::cell_start_bytes`] on the tab-delimited field.
    fn line_start_bytes(&self, line: &[u8]) -> Option<u64> {
        let mut rest = line;
        for _ in 0..self.config.start_col {
            let tab = rest.find_byte(b'\t')?;
            rest = &rest[tab + 1..];
        }
        // Fast path: cell begins directly with an ASCII digit (99.9%+ of rows).
        if let Some(&first) = rest.first().filter(|b| b.is_ascii_digit()) {
            let mut value = u64::from(first - b'0');
            let mut digits = 1usize;
            for &b in &rest[1..] {
                if !b.is_ascii_digit() {
                    break;
                }
                digits += 1;
                if digits <= 19 {
                    value = value * 10 + u64::from(b - b'0');
                } else {
                    value = value.checked_mul(10)?.checked_add(u64::from(b - b'0'))?;
                }
            }
            return if self.config.zero_based {
                value.checked_add(1)
            } else {
                Some(value)
            };
        }
        // Slow path: slice strictly to the next tab so `without_leading_blanks`
        // cannot cross an empty cell into the following column.
        let end = rest.find_byte(b'\t').unwrap_or(rest.len());
        self.cell_start_bytes(&rest[..end])
    }

    /// The 1-based start of a line, read from its start column alone
    /// ([`Self::cell_start`]); `None` for a line `parse_line` would reject on
    /// that column, among them a zero-based start with no one-based form.
    fn line_start(&self, line: &str) -> Option<u64> {
        let field = line.split('\t').nth(self.config.start_col)?;
        self.cell_start(field)
    }

    /// The 1-based start of a row from its start cell
    /// ([`TabixConfig::record_start`]) or, under
    /// [`Self::reading_rows_as_tabix_indexes_them`], the start a cell of `0`
    /// gives for a cell a minus sign leads, whatever its digits. That cell is
    /// read only once no integer leads it, so a row an integer leads costs
    /// what it costs without the option.
    fn cell_start(&self, cell: &str) -> Option<u64> {
        self.cell_start_bytes(cell.as_bytes())
    }

    /// [`Self::cell_start`] on the cell's bytes, which no line is decoded for.
    fn cell_start_bytes(&self, cell: &[u8]) -> Option<u64> {
        self.config.record_start_bytes(cell).or_else(|| {
            (self.rows_as_tabix_indexes_them && minus_leads_a_number(cell))
                .then_some(u64::from(self.config.zero_based))
        })
    }

    /// The end of a generic end cell no integer leads: the row's start, or
    /// under [`Self::reading_rows_as_tabix_indexes_them`] the last position
    /// for digits past the range and no row for any other cell.
    fn unread_end(&self, start: u64, cell: &str) -> Option<u64> {
        if !self.rows_as_tabix_indexes_them {
            return Some(start);
        }
        let cell = cell.trim_start_matches([' ', '\t', '\n', '\x0b', '\x0c', '\r']);
        let digits = cell.strip_prefix('+').unwrap_or(cell);
        digits
            .starts_with(|digit: char| digit.is_ascii_digit())
            .then_some(u64::MAX)
    }

    /// Parse a tab-separated line into a TabixRecord; `bytes` is the line
    /// `line` was read from ([`Self::line_parts`]), which the cell of
    /// [`Self::decoding_column_from_bytes`] is built from.
    ///
    /// A bare (un-prefixed) header row is rejected naturally: no integer leads
    /// its start-column field, so `line_start` below returns `None`. `\r` is
    /// stripped per field because a line ending in CRLF (`dbscSNV.pm:191`
    /// strips the `\r`) would otherwise weld a carriage return onto the last
    /// column's value, corrupting the score that plugins read by name.
    fn parse_line(&self, line: &str, bytes: &[u8]) -> Option<TabixRecord> {
        self.parse_line_with_start(line, bytes, None)
    }

    fn parse_line_with_start(
        &self,
        line: &str,
        bytes: &[u8],
        known_start: Option<u64>,
    ) -> Option<TabixRecord> {
        if line.starts_with('#') {
            return None;
        }

        let line_bytes = line.as_bytes();
        let chr_col = self.config.chr_col;
        let mut chr_slice: Option<&str> = None;
        let mut columns: Vec<String> = if self.byte_columns.is_empty() {
            // A row has its header's cells, so the vector is allocated once,
            // using SIMD `find_byte(b'\t')` instead of scalar `str::split`.
            let mut columns = Vec::with_capacity(self.header.as_ref().map_or(0, |h| h.len()));
            let mut pos = 0usize;
            let mut col_idx = 0usize;
            loop {
                let end = line_bytes[pos..]
                    .find_byte(b'\t')
                    .map_or(line_bytes.len(), |i| pos + i);
                let cell = line[pos..end].trim_end_matches('\r');
                if col_idx == chr_col {
                    chr_slice = Some(cell);
                    columns.push(String::new());
                } else {
                    columns.push(cell.to_string());
                }
                if end == line_bytes.len() {
                    break;
                }
                pos = end + 1;
                col_idx += 1;
            }
            columns
        } else {
            let cells = line.split('\t').map(|s| s.trim_end_matches('\r'));
            // A tab is ASCII, so the bytes split into the text's cells.
            cells
                .zip(bytes.split(|&byte| byte == b'\t'))
                .enumerate()
                .map(|(index, (cell, raw))| {
                    match self.byte_columns.iter().find(|(at, _)| *at == index) {
                        Some((_, decode)) => decode(without_carriage_returns(raw)).into_owned(),
                        None => cell.to_string(),
                    }
                })
                .collect()
        };
        if columns.len() <= chr_col || columns.len() <= self.config.start_col {
            return None;
        }

        let chr = match chr_slice {
            Some(c) => c.to_string(),
            None => std::mem::take(&mut columns[chr_col]),
        };
        let start = match known_start {
            Some(s) => s,
            None => self.line_start(line)?,
        };
        let end = self
            .config
            .end_or(start, &columns, |cell| self.unread_end(start, cell))?;

        Some(TabixRecord {
            chr,
            start,
            end,
            columns,
            header: self.header.clone(),
        })
    }

    /// The record of `line` when it lies on `file_chr`: a chunk's bounds alone
    /// do not keep another chromosome's lines out of a read.
    fn record_on(&self, line: &str, bytes: &[u8], file_chr: &bstr::BString) -> Option<TabixRecord> {
        if self.byte_columns.is_empty() && self.line_chr_bytes(bytes) != Some(file_chr.as_slice()) {
            return None;
        }
        self.parse_line(line, bytes)
            .filter(|record| record.chr.as_bytes() == file_chr.as_slice())
    }

    /// Raw-byte fast path of [`Self::record_on`] when `line_start` was already
    /// parsed: rejects wrong-chromosome lines before UTF-8 validation and reuses
    /// `line_start` without re-splitting the start column.
    pub(crate) fn record_on_raw_with_start(
        &self,
        raw_line: &[u8],
        line_start: u64,
        file_chr: &bstr::BString,
    ) -> Option<TabixRecord> {
        if self.byte_columns.is_empty()
            && self.line_chr_bytes_with_start(raw_line) != Some(file_chr.as_slice())
        {
            return None;
        }
        let (text, bytes) = self.line_parts(raw_line);
        self.parse_line_with_start(&text, bytes, Some(line_start))
            .filter(|record| record.chr.as_bytes() == file_chr.as_slice())
    }

    /// Get the column header names, if available.
    pub fn header(&self) -> Option<&[String]> {
        self.header.as_ref().map(|h| h.as_slice())
    }

    /// Whether the index names `chr`, under any spelling a query resolves
    /// ([`plugin_table_candidates`]): a query on a chromosome it does not
    /// name reads nothing, as `tabix` prints nothing for one, so a plugin that
    /// tells a chromosome the file lacks from a span with no records asks here.
    pub(crate) fn holds_chromosome(&self, chr: &str) -> bool {
        self.resolve(chr).is_ok_and(|found| found.is_some())
    }

    /// Get the config.
    pub(crate) fn config(&self) -> &TabixConfig {
        &self.config
    }
}

/// `cell` without the `\r` bytes at its end, the bytes' form of the per-field
/// `trim_end_matches('\r')` of [`TabixAnnotator::parse_line`].
pub(crate) fn without_carriage_returns(mut cell: &[u8]) -> &[u8] {
    while let Some(stripped) = cell.strip_suffix(b"\r") {
        cell = stripped;
    }
    cell
}

/// The `END` key of a `;`-separated `key=value` column (a VCF `INFO` column):
/// the value's leading integer as [`leading_integer`] reads it, blanks and a
/// `+` skipped as htslib's VCF preset skips them (`strtoll` from htslib 1.10),
/// `None` for a column without the key or a value no digit leads.
fn info_end(column: &str) -> Option<u64> {
    column
        .split(';')
        .find_map(|pair| pair.strip_prefix("END="))
        .and_then(leading_integer)
}

/// A gap of up to this many bases between two regions is read with them: one
/// longer read beats a second seek, and one index lookup serves them both.
const GAP_BRIDGE: u64 = 1000;

/// About how many compressed bytes of a span the block-parallel read holds at
/// once with their text: a few hundred blocks, enough to keep a pool busy, and
/// about half a megabase of a table with three rows at every base.
const SLICE_BYTES: usize = 16 << 20;

/// The index past the cluster of `windows` (sorted, disjoint) that starts at
/// `first`: the windows from `first` on, each within [`GAP_BRIDGE`] of the one
/// before it.
fn cluster_end(windows: &[(u64, u64)], first: usize) -> usize {
    cluster_end_for_shift(windows, first, None)
}

/// Whether `line` contains a tab delimiter after 0-based column `col`, proving
/// every column `0..=col` is complete and not cut by a BGZF block boundary.
#[inline]
fn has_tab_after_col(line: &[u8], col: usize) -> bool {
    let mut rest = line;
    for _ in 0..=col {
        let Some(tab) = rest.find_byte(b'\t') else {
            return false;
        };
        rest = &rest[tab + 1..];
    }
    true
}

/// [`cluster_end`], optionally also bridging windows that fall in the same
/// index leaf bin (`1 << min_shift`) so one index lookup serves them together.
fn cluster_end_for_shift(windows: &[(u64, u64)], first: usize, min_shift: Option<u32>) -> usize {
    let min_shift = min_shift.filter(|&shift| shift < u64::BITS);
    let mut past = first + 1;
    while past < windows.len() {
        let prev_end = windows[past - 1].1;
        let next_start = windows[past].0;
        let same_bin = min_shift.is_some_and(|shift| {
            next_start.saturating_sub(1) >> shift == prev_end.saturating_sub(1) >> shift
        });
        if same_bin || next_start <= prev_end.saturating_add(GAP_BRIDGE) {
            past += 1;
        } else {
            break;
        }
    }
    past
}

/// Reads into `buf` until it is full or the reader ends: the bytes read.
fn read_up_to<R: Read>(reader: &mut R, buf: &mut [u8]) -> std::io::Result<usize> {
    let mut filled = 0;
    while filled < buf.len() {
        match reader.read(&mut buf[filled..]) {
            Ok(0) => break,
            Ok(n) => filled += n,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(filled)
}

/// The bytes of a bgzf block header: the gzip header (10) and its extra
/// field's length (2); the `BC` subfield that follows them carries the block
/// size (RFC 1952 § 2.3.1.1; the BGZF format of the SAM specification § 4.1).
const BGZF_HEADER_BYTES: usize = 12;

/// The size in bytes of the bgzf block whose first bytes are `bytes`, read
/// from the `BC` subfield of its header (the size less one); `None` when the
/// bytes are not a bgzf block header.
fn bgzf_block_size(bytes: &[u8]) -> Option<usize> {
    let header = bytes.get(..BGZF_HEADER_BYTES)?;
    if header[0] != 0x1f || header[1] != 0x8b || header[2] != 8 || header[3] & 4 == 0 {
        return None;
    }
    let xlen = usize::from(u16::from_le_bytes([header[10], header[11]]));
    let extra = bytes.get(BGZF_HEADER_BYTES..BGZF_HEADER_BYTES + xlen)?;
    let mut at = 0;
    while at + 4 <= extra.len() {
        let slen = usize::from(u16::from_le_bytes([extra[at + 2], extra[at + 3]]));
        if extra[at] == b'B' && extra[at + 1] == b'C' && slen == 2 {
            let bsize = u16::from_le_bytes([*extra.get(at + 4)?, *extra.get(at + 5)?]);
            return Some(usize::from(bsize) + 1);
        }
        at += 4 + slen;
    }
    None
}

/// One contiguous virtual-position range scanned by a single worker; interior
/// boundaries created by [`split_spans`] carry `split_start` / `split_end` so
/// index-derived cut points can fall back cleanly to line-by-line reading if
/// they fail line-boundary validation.
#[derive(Clone, Copy)]
struct SubSpan {
    start: bgzf::VirtualPosition,
    end: bgzf::VirtualPosition,
    split_start: bool,
    split_end: bool,
}

impl SubSpan {
    fn unsplit(start: bgzf::VirtualPosition, end: bgzf::VirtualPosition) -> Self {
        Self {
            start,
            end,
            split_start: false,
            split_end: false,
        }
    }
}

/// Split long merged spans on index-derived [`bgzf::VirtualPosition`]s so a
/// single contiguous span (such as dense WGS CADD/SpliceAI windows) fans out
/// across Rayon workers without nested parallelism barriers.
fn split_spans(
    spans: &[(bgzf::VirtualPosition, bgzf::VirtualPosition)],
    chunks: &[Chunk],
    index: &Index,
    ref_seq_id: usize,
    file_len: u64,
    target: u64,
) -> Vec<SubSpan> {
    let min_split_len = target.saturating_add(target / 2);
    let any_splittable = spans.iter().any(|&(s, e)| {
        e.compressed() <= file_len
            && s.compressed() < e.compressed()
            && e.compressed() - s.compressed() >= min_split_len
    });
    if !any_splittable {
        return spans.iter().map(|&(s, e)| SubSpan::unsplit(s, e)).collect();
    }
    let mut candidates: Vec<bgzf::VirtualPosition> = chunks.iter().map(|c| c.start()).collect();
    if let Index::Tabix(tbi) = index {
        if let Some(rs) = tbi.reference_sequences().get(ref_seq_id) {
            candidates.extend(
                rs.index()
                    .iter()
                    .copied()
                    .filter(|&vp| vp != bgzf::VirtualPosition::MIN),
            );
        }
    }
    candidates.sort_unstable();
    candidates.dedup();

    let mut out = Vec::with_capacity(spans.len());
    for &(span_start, span_end) in spans {
        let compressed_len = span_end
            .compressed()
            .saturating_sub(span_start.compressed());
        if span_end.compressed() > file_len || compressed_len < min_split_len {
            out.push(SubSpan::unsplit(span_start, span_end));
            continue;
        }
        let lo = candidates.partition_point(|vp| vp.compressed() <= span_start.compressed());
        let hi = candidates.partition_point(|vp| vp.compressed() < span_end.compressed());
        let mut cuts: Vec<bgzf::VirtualPosition> = Vec::new();
        let mut last_cut = span_start.compressed();
        for &vp in &candidates[lo..hi] {
            if vp.compressed() >= last_cut.saturating_add(target)
                && span_end.compressed() - vp.compressed() >= target / 2
            {
                cuts.push(vp);
                last_cut = vp.compressed();
            }
        }
        if cuts.is_empty() {
            out.push(SubSpan::unsplit(span_start, span_end));
            continue;
        }
        let mut prev = span_start;
        for (idx, cut) in cuts.into_iter().enumerate() {
            out.push(SubSpan {
                start: prev,
                end: cut,
                split_start: idx > 0,
                split_end: true,
            });
            prev = cut;
        }
        out.push(SubSpan {
            start: prev,
            end: span_end,
            split_start: true,
            split_end: false,
        });
    }
    out
}

/// The chunks' spans as sorted `(start, end)` virtual positions, two spans
/// merged when they share a block: a block is read and its lines kept once.
fn merge_chunks(chunks: &[Chunk]) -> Vec<(bgzf::VirtualPosition, bgzf::VirtualPosition)> {
    let mut spans: Vec<_> = chunks.iter().map(|c| (c.start(), c.end())).collect();
    spans.sort_unstable();
    let mut merged: Vec<(bgzf::VirtualPosition, bgzf::VirtualPosition)> = Vec::new();
    for (start, end) in spans {
        match merged.last_mut() {
            Some((_, last_end)) if start.compressed() <= last_end.compressed() => {
                if end > *last_end {
                    *last_end = end;
                }
            }
            _ => merged.push((start, end)),
        }
    }
    merged
}

/// Asks the kernel not to read ahead of `file`'s reads, which a short span
/// makes alone: the readahead of thousands of scattered spans, on a network
/// file system above all, fetches far more than the spans hold.
pub(crate) fn read_without_readahead(file: &std::fs::File) {
    #[cfg(target_os = "linux")]
    {
        use std::os::fd::AsRawFd;
        // The advice is a hint the read does not depend on, so a refusal is
        // ignored. SAFETY: `file` keeps the descriptor open for the call.
        let _ = unsafe { libc::posix_fadvise(file.as_raw_fd(), 0, 0, libc::POSIX_FADV_RANDOM) };
    }
    #[cfg(not(target_os = "linux"))]
    let _ = file;
}

#[cfg(unix)]
thread_local! {
    static PREAD_BUF: std::cell::RefCell<Vec<u8>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// Whole bgzf blocks read one after another from a compressed offset of a
/// shared file via stateless `pread` (`read_at`), reusing one thread-local
/// scratch buffer across spans to avoid per-span allocation and zero-filling.
#[cfg(unix)]
struct PreadBlockReader<'a> {
    file: &'a std::fs::File,
    buf: Vec<u8>,
    pos: usize,
    filled: usize,
    /// The compressed offset of the next block.
    offset: u64,
    /// The file offset corresponding to `buf[filled]`.
    read_offset: u64,
    chunk_size: usize,
}

#[cfg(unix)]
impl Drop for PreadBlockReader<'_> {
    fn drop(&mut self) {
        let buf = std::mem::take(&mut self.buf);
        if buf.capacity() <= (1 << 20) {
            let _ = PREAD_BUF.try_with(|cell| {
                if let Ok(mut slot) = cell.try_borrow_mut() {
                    if buf.capacity() > slot.capacity() {
                        *slot = buf;
                    }
                }
            });
        }
    }
}

#[cfg(unix)]
impl<'a> PreadBlockReader<'a> {
    fn new(file: &'a std::fs::File, offset: u64, reach: usize) -> Self {
        let chunk_size = reach.clamp(1 << 14, 1 << 20);
        let buf = PREAD_BUF
            .try_with(|cell| {
                cell.try_borrow_mut()
                    .map(|mut b| std::mem::take(&mut *b))
                    .unwrap_or_default()
            })
            .unwrap_or_default();
        Self {
            file,
            buf,
            pos: 0,
            filled: 0,
            offset,
            read_offset: offset,
            chunk_size,
        }
    }

    fn offset(&self) -> u64 {
        self.offset
    }

    fn ensure(&mut self, needed: usize) -> std::io::Result<usize> {
        use std::os::unix::fs::FileExt;
        if self.filled - self.pos >= needed {
            return Ok(self.filled - self.pos);
        }
        let remaining = self.filled - self.pos;
        if self.pos > 0 {
            self.buf.copy_within(self.pos..self.filled, 0);
            self.filled = remaining;
            self.pos = 0;
        }
        let target_cap = (self.filled + self.chunk_size).min(1 << 20).max(needed);
        if self.buf.len() < target_cap {
            self.buf.resize(target_cap, 0);
        }
        while self.filled < needed {
            match self
                .file
                // A buffer reused from a longer span keeps its length, so the
                // read stops at this span's own size.
                .read_at(&mut self.buf[self.filled..target_cap], self.read_offset)
            {
                Ok(0) => break,
                Ok(n) => {
                    self.filled += n;
                    self.read_offset += n as u64;
                }
                Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                Err(e) => return Err(e),
            }
        }
        Ok(self.filled - self.pos)
    }

    fn next_block_into(&mut self, dst: &mut Vec<u8>) -> std::io::Result<Option<Range<usize>>> {
        let avail = self.ensure(BGZF_HEADER_BYTES)?;
        if avail == 0 {
            return Ok(None);
        }
        let short = || std::io::Error::from(std::io::ErrorKind::UnexpectedEof);
        if avail < BGZF_HEADER_BYTES {
            return Err(short());
        }
        let extra_len = usize::from(u16::from_le_bytes([
            self.buf[self.pos + 10],
            self.buf[self.pos + 11],
        ]));
        let header_len = BGZF_HEADER_BYTES + extra_len;
        if self.ensure(header_len)? < header_len {
            return Err(short());
        }
        let size = bgzf_block_size(&self.buf[self.pos..self.pos + header_len])
            .filter(|&size| size >= header_len)
            .ok_or_else(|| std::io::Error::from(std::io::ErrorKind::InvalidData))?;
        if self.ensure(size)? < size {
            return Err(short());
        }
        let start = dst.len();
        dst.extend_from_slice(&self.buf[self.pos..self.pos + size]);
        self.pos += size;
        self.offset += size as u64;
        Ok(Some(start..start + size))
    }

    #[cfg(test)]
    fn next_block(&mut self) -> std::io::Result<Option<Vec<u8>>> {
        let mut block = Vec::new();
        Ok(self.next_block_into(&mut block)?.map(|_| block))
    }
}

/// Whole bgzf blocks read one after another from a compressed offset of a
/// file, each as its compressed bytes.
struct BlockReader {
    reader: BufReader<std::fs::File>,
    /// The compressed offset of the next block.
    offset: u64,
}

impl BlockReader {
    /// A reader from the block at `offset` that reads the file ahead in at
    /// most `reach` bytes, and at most 1 MiB, at a time.
    fn new(file: std::fs::File, offset: u64, reach: usize) -> std::io::Result<Self> {
        use std::io::{Seek, SeekFrom};
        let mut reader = BufReader::with_capacity(reach.min(1 << 20), file);
        reader.seek(SeekFrom::Start(offset))?;
        Ok(Self { reader, offset })
    }

    fn offset(&self) -> u64 {
        self.offset
    }

    /// Append the next compressed bgzf block to `dst`, returning its byte range
    /// in `dst`, or `None` where the file ends cleanly at a block start.
    /// A file that ends inside a block is an `UnexpectedEof` error, and bytes
    /// that are not a bgzf block header an `InvalidData` one.
    fn next_block_into(&mut self, dst: &mut Vec<u8>) -> std::io::Result<Option<Range<usize>>> {
        let start = dst.len();
        dst.resize(start + BGZF_HEADER_BYTES, 0);
        let read = match read_up_to(&mut self.reader, &mut dst[start..start + BGZF_HEADER_BYTES]) {
            Ok(n) => n,
            Err(e) => {
                dst.truncate(start);
                return Err(e);
            }
        };
        if read == 0 {
            dst.truncate(start);
            return Ok(None);
        }
        let short = || std::io::Error::from(std::io::ErrorKind::UnexpectedEof);
        if read < BGZF_HEADER_BYTES {
            dst.truncate(start);
            return Err(short());
        }
        let extra_len = usize::from(u16::from_le_bytes([dst[start + 10], dst[start + 11]]));
        let header_len = BGZF_HEADER_BYTES + extra_len;
        dst.resize(start + header_len, 0);
        if read_up_to(
            &mut self.reader,
            &mut dst[start + BGZF_HEADER_BYTES..start + header_len],
        )
        .inspect_err(|_| dst.truncate(start))?
            < extra_len
        {
            dst.truncate(start);
            return Err(short());
        }
        let Some(size) =
            bgzf_block_size(&dst[start..start + header_len]).filter(|&size| size >= header_len)
        else {
            dst.truncate(start);
            return Err(std::io::Error::from(std::io::ErrorKind::InvalidData));
        };
        dst.resize(start + size, 0);
        if read_up_to(&mut self.reader, &mut dst[start + header_len..start + size])
            .inspect_err(|_| dst.truncate(start))?
            < size - header_len
        {
            dst.truncate(start);
            return Err(short());
        }
        self.offset += size as u64;
        Ok(Some(start..start + size))
    }

    /// The next block, or `None` where the file ends cleanly at a block start.
    fn next_block(&mut self) -> std::io::Result<Option<Vec<u8>>> {
        let mut block = Vec::new();
        Ok(self.next_block_into(&mut block)?.map(|_| block))
    }
}

thread_local! {
    /// Per-thread reusable compressed-block backing buffer for [`Slice`].
    static SLICE_RAW_BUF: std::cell::RefCell<Vec<u8>> =
        const { std::cell::RefCell::new(Vec::new()) };
}

/// The compressed blocks of one slice of a span stored contiguously in `raw`,
/// and where its first line starts: `first_offset` into the first block's text,
/// or after the line the block before the slice ends inside when
/// `open_line_before`. `start_block` is the compressed offset of the span's
/// first block, named when the span's offset into it lies past its text.
/// `end_offset`, when set on a `split_end` final slice with `U > 0`, truncates
/// the last block's inflated text to `&text[..U]` after verifying `text[U - 1] == b'\n'`.
struct Slice {
    raw: Vec<u8>,
    blocks: Vec<Range<usize>>,
    start_block: u64,
    first_offset: usize,
    end_offset: Option<usize>,
    open_line_before: bool,
}

impl Slice {
    fn new(start_block: u64, first_offset: usize) -> Self {
        let mut raw = SLICE_RAW_BUF
            .try_with(|cell| {
                cell.try_borrow_mut()
                    .map(|mut b| std::mem::take(&mut *b))
                    .unwrap_or_default()
            })
            .unwrap_or_default();
        raw.clear();
        Self {
            raw,
            blocks: Vec::new(),
            start_block,
            first_offset,
            end_offset: None,
            open_line_before: false,
        }
    }

    #[inline]
    fn block(&self, index: usize) -> &[u8] {
        &self.raw[self.blocks[index].clone()]
    }

    /// Retain only the final (tail) block in `self`, compacting its compressed
    /// bytes to offset 0 so the next slice starts from it without re-allocating.
    fn keep_tail_only(&mut self) {
        let Some(last) = self.blocks.last().cloned() else {
            self.clear();
            return;
        };
        let len = last.len();
        if last.start > 0 {
            self.raw.copy_within(last, 0);
        }
        self.raw.truncate(len);
        self.blocks.clear();
        self.blocks.push(0..len);
        self.end_offset = None;
    }

    fn clear(&mut self) {
        self.raw.clear();
        self.blocks.clear();
        self.end_offset = None;
    }
}

impl Drop for Slice {
    fn drop(&mut self) {
        let mut raw = std::mem::take(&mut self.raw);
        if raw.capacity() <= (4 << 20) {
            raw.clear();
            let _ = SLICE_RAW_BUF.try_with(|cell| {
                if let Ok(mut slot) = cell.try_borrow_mut() {
                    if raw.capacity() > slot.capacity() {
                        *slot = raw;
                    }
                }
            });
        }
    }
}

/// The lines a block holds that start in it: `body` is the block's text from
/// its first line start to its last line end, and `straddle` the line that
/// starts in the block and ends in a later one, made whole.
struct LineRun<'a> {
    body: &'a [u8],
    straddle: Option<Vec<u8>>,
}

/// The first line of `body`, without its line end, `body` left at the line
/// after it.
fn take_line<'a>(body: &mut &'a [u8]) -> &'a [u8] {
    let end = body.find_byte(b'\n').unwrap_or(body.len());
    let line = &body[..end];
    *body = body.get(end + 1..).unwrap_or_default();
    line
}

/// One [`LineRun`] per block of consecutive block texts that starts a line,
/// whether a line was left incomplete, and whether the blocks scanned end
/// inside a line (an empty block ends no line and leaves that as it was). A
/// block's first line start is `first_offset` in the first block; in every
/// other it is the block's first byte, or the byte after its first line end
/// when the block before ends inside a line (that line is the earlier block's
/// straddle; `open_line_before` says the same of the block before the first).
/// A block that only continues a line starts no run. A final line with no line
/// end is the file's last line when `file_ended` and is kept; otherwise it runs
/// past the blocks read and is reported incomplete. Under `last_is_tail` the
/// last block was read for the line that ends in it alone (the block past a
/// span's end) and starts no run; the blocks scanned end before it.
fn block_line_runs<'a, B: AsRef<[u8]>>(
    blocks: &'a [B],
    first_offset: usize,
    open_line_before: bool,
    last_is_tail: bool,
    file_ended: bool,
) -> (Vec<LineRun<'a>>, bool, bool) {
    let mut runs = Vec::new();
    let mut incomplete = false;
    // Whether the bytes before the current block end inside a line.
    let mut open_line = open_line_before;
    for (i, block) in blocks.iter().enumerate() {
        let block = block.as_ref();
        if last_is_tail && i + 1 == blocks.len() {
            break;
        }
        let begin = if open_line {
            match block.find_byte(b'\n') {
                Some(at) => at + 1,
                None => continue,
            }
        } else if i == 0 {
            first_offset.min(block.len())
        } else {
            0
        };
        if let Some(&last) = block.last() {
            open_line = last != b'\n';
        }
        let rest = &block[begin..];
        let body_end = rest.rfind_byte(b'\n').map_or(0, |at| at + 1);
        let mut straddle = None;
        if body_end < rest.len() {
            let mut line = rest[body_end..].to_vec();
            let mut ended = false;
            for next in blocks.iter().skip(i + 1) {
                let next = next.as_ref();
                match next.find_byte(b'\n') {
                    Some(at) => {
                        line.extend_from_slice(&next[..=at]);
                        ended = true;
                        break;
                    }
                    None => line.extend_from_slice(next),
                }
            }
            if ended || file_ended {
                straddle = Some(line);
            } else {
                incomplete = true;
            }
        }
        if body_end > 0 || straddle.is_some() {
            runs.push(LineRun {
                body: &rest[..body_end],
                straddle,
            });
        }
    }
    (runs, incomplete, open_line)
}

/// `intervals`, sorted by start, merged where one starts within `bridge`
/// bases past the end of the one before.
pub(crate) fn merge_intervals(intervals: &[(u64, u64)], bridge: u64) -> Vec<(u64, u64)> {
    if intervals.is_empty() {
        return Vec::new();
    }

    let mut merged: Vec<(u64, u64)> = Vec::new();
    let (mut cur_start, mut cur_end) = intervals[0];

    for &(s, e) in &intervals[1..] {
        // A small gap is bridged too: one longer read beats a second seek.
        if s <= cur_end.saturating_add(bridge) {
            cur_end = cur_end.max(e);
        } else {
            merged.push((cur_start, cur_end));
            cur_start = s;
            cur_end = e;
        }
    }
    merged.push((cur_start, cur_end));
    merged
}

pub(crate) fn normalize_range_bounds(start: u64, end: u64) -> (u64, u64) {
    if start <= end {
        (start, end)
    } else {
        (end, start)
    }
}

/// Whether `pos` lies in any of `windows`, a sorted, disjoint list of
/// inclusive `(start, end)` intervals.
#[inline]
pub(crate) fn overlaps_sorted(pos: u64, windows: &[(u64, u64)]) -> bool {
    if windows.is_empty() {
        return false;
    }
    let idx = windows.partition_point(|&(s, _)| s <= pos);
    idx > 0 && pos <= windows[idx - 1].1
}

/// Contig-name spellings to try, in order, when resolving a query chromosome
/// against a data file's own naming.
///
/// Annotation files disagree: a table may use bare Ensembl names (`21`), the
/// spelling under which `CADD.pm` queries chromosome 1 (CADD.pm:147), while
/// AlphaMissense uses UCSC names (`chr21`). A query that matches
/// neither returns zero records **silently**, indistinguishable from a file with
/// no record at that locus, so both spellings (plus the `M`/`MT` mitochondrial
/// variants) are tried before giving up.
///
/// Public so the binary (`.vpd`) store applies the identical resolution.
pub(crate) fn chromosome_query_candidates(chr: &str) -> Vec<String> {
    let mut candidates: Vec<String> = Vec::new();
    let mut push_unique = |value: String| {
        if !value.is_empty() && !candidates.iter().any(|existing| existing == &value) {
            candidates.push(value);
        }
    };

    let trimmed = chr.trim().to_string();
    push_unique(trimmed.clone());

    let lower = trimmed.to_ascii_lowercase();
    if lower.starts_with("chr") {
        let stripped = trimmed[3..].to_string();
        push_unique(stripped.clone());
        if stripped.eq_ignore_ascii_case("m") {
            push_unique("MT".to_string());
        }
        if stripped.eq_ignore_ascii_case("mt") {
            push_unique("M".to_string());
        }
    } else {
        push_unique(format!("chr{trimmed}"));
        if trimmed.eq_ignore_ascii_case("m") {
            push_unique("MT".to_string());
            push_unique("chrM".to_string());
            push_unique("chrMT".to_string());
        } else if trimmed.eq_ignore_ascii_case("mt") {
            push_unique("M".to_string());
            push_unique("chrM".to_string());
            push_unique("chrMT".to_string());
        }
    }
    candidates
}

/// Whether `name` spells the mitochondrial contig: `M` or `MT`, bare or after
/// `chr`, in any letter case.
pub(crate) fn is_mitochondrial_name(name: &str) -> bool {
    let bare = match name.get(..3) {
        Some(prefix) if prefix.eq_ignore_ascii_case("chr") => &name[3..],
        _ => name,
    };
    bare.eq_ignore_ascii_case("m") || bare.eq_ignore_ascii_case("mt")
}

/// The spellings a plugin's table is asked for `chr` under with no check of
/// its rows, in order.
///
/// [`chromosome_query_candidates`], except for a mitochondrial name on GRCh37.
/// There `MT` and `chrMT` name the assembly's mitochondrial sequence and
/// `chrM` and `M` the one of the UCSC hg19 naming, another sequence whose
/// positions do not stand at the assembly's, so a row under one pair is a row
/// of a record under the other only in a table that counts on the record's
/// sequence. The name is tried as Ensembl VEP's tabix plugins try it
/// (`BaseVepTabixPlugin.pm:693-708`): as written, then without its `chr`
/// prefix or with `chr` added, which stays inside the pair; a prefix in
/// another letter case is tried in lower case as well. A reader tries the
/// other pair after these, behind its frame check
/// ([`grch37_mitochondrial_candidates`], [`MitochondrialFrame`]).
pub(crate) fn plugin_table_candidates(chr: &str, assembly: Option<Assembly>) -> Vec<String> {
    let name = chr.trim();
    if assembly != Some(Assembly::Grch37) || !is_mitochondrial_name(name) {
        return chromosome_query_candidates(chr);
    }
    let bare = match name.get(..3) {
        Some(prefix) if prefix.eq_ignore_ascii_case("chr") => &name[3..],
        _ => name,
    };
    let mut candidates = vec![name.to_string()];
    for other in [bare.to_string(), format!("chr{bare}")] {
        if !candidates.contains(&other) {
            candidates.push(other);
        }
    }
    candidates
}

/// The contig name a plugin asks its table for a record's rows under.
///
/// The cache's name of the record's contig, which the table's reader spells
/// every way ([`chromosome_query_candidates`]), except for a mitochondrial
/// record on GRCh37: there the name is the record's own spelling, the one an
/// Ensembl VEP module hands its base class (`$vf->{chr}`), which tells a
/// reader opened on that assembly the pair of names the record is of: it
/// tries the name one `chr` step ([`plugin_table_candidates`]) and reads a
/// contig of the other pair only where the table's rows state the reference
/// bases ([`MitochondrialFrame`]).
pub(crate) fn table_contig(variant: &InputVariant, assembly: Option<Assembly>) -> &str {
    if assembly == Some(Assembly::Grch37) && is_mitochondrial_name(&variant.chr) {
        &variant.original_chr
    } else {
        &variant.chr
    }
}

/// Whether `name` is of the pair `MT` and `chrMT`, the names GRCh37 gives its
/// own mitochondrial sequence; the other pair is `M` and `chrM`.
fn names_the_assembly_sequence(name: &str) -> bool {
    let bare = match name.get(..3) {
        Some(prefix) if prefix.eq_ignore_ascii_case("chr") => &name[3..],
        _ => name,
    };
    bare.eq_ignore_ascii_case("mt")
}

/// The spellings a table is asked for the mitochondrial name `chr` under on
/// GRCh37, in order, each with whether it is of the other pair of names than
/// `chr`.
///
/// `first`, the name a plugin's Ensembl VEP module gives every mitochondrial
/// record itself, leads with its `chr` variant. The record's own pair follows
/// ([`plugin_table_candidates`]), then the two names of the other pair, the
/// one with `chr`'s own prefix form first.
pub(crate) fn grch37_mitochondrial_candidates(
    chr: &str,
    first: Option<&str>,
) -> Vec<(String, bool)> {
    let name = chr.trim();
    let own_pair = names_the_assembly_sequence(name);
    let prefixed = name
        .get(..3)
        .is_some_and(|prefix| prefix.eq_ignore_ascii_case("chr"));
    let other_bare = if own_pair { "M" } else { "MT" };
    let other_pair = if prefixed {
        [format!("chr{other_bare}"), other_bare.to_string()]
    } else {
        [other_bare.to_string(), format!("chr{other_bare}")]
    };
    let mut candidates: Vec<(String, bool)> = Vec::new();
    let named_first = first
        .map(|first| plugin_table_candidates(first, Some(Assembly::Grch37)))
        .unwrap_or_default();
    for candidate in named_first
        .into_iter()
        .chain(plugin_table_candidates(name, Some(Assembly::Grch37)))
        .chain(other_pair)
    {
        if !candidates.iter().any(|(held, _)| *held == candidate) {
            let crosses = names_the_assembly_sequence(&candidate) != own_pair;
            candidates.push((candidate, crosses));
        }
    }
    candidates
}

/// The name the frame check reads the run's mitochondrial sequence under: the
/// one GRCh37 gives it, which the reference reader spells as its file does.
const ASSEMBLY_MITOCHONDRIAL_NAME: &str = "MT";

/// The equal stretches of the reference sequence the frame check reads a
/// table's rows from.
pub(crate) const FRAME_STRETCHES: u64 = 16;

/// The rows the frame check reads of one stretch, at most: its first ones.
pub(crate) const FRAME_ROWS_A_STRETCH: usize = 8;

/// The fewest positions at which the frame check compares rows before a
/// table is read across the names.
pub(crate) const FRAME_POSITIONS: usize = 8;

/// The rows of one contig of a table whose span overlaps `start..=end`, in the
/// table's order, at most `limit` of them: how the frame check reads a table
/// or the store built from it.
pub(crate) type FrameRows<'a> =
    dyn Fn(u64, u64, usize) -> Result<Vec<TabixRecord>, PluginError> + 'a;

/// What the frame check found of one mitochondrial contig of a table.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum FrameVerdict {
    /// Every compared row states the reference bases at its own position, over
    /// at least [`FRAME_POSITIONS`] positions: the contig is read.
    StatesTheReference,
    /// A compared row states another base than the reference holds at its
    /// position, or stands past the end of the sequence: the contig is not
    /// read.
    StatesAnotherSequence,
    /// The comparison could not be made, for the reason given: the contig is
    /// not read.
    NotCompared(&'static str),
}

/// The frame check of a plugin's table on GRCh37.
///
/// There `MT` and `chrMT` name the assembly's mitochondrial sequence and
/// `chrM` and `M` another sequence, of another length, whose positions do not
/// stand at the assembly's. A contig a table names under one pair is read for
/// a record of the other pair only where the table's rows state the bases the
/// run's reference sequence holds at the rows' own positions; the reference
/// allele of a row is the base it states.
///
/// The check reads the first `FRAME_ROWS_A_STRETCH` rows of each of
/// `FRAME_STRETCHES` equal stretches of the reference sequence, and one row
/// past its end, through the table's index. A row is compared when its
/// reference allele is made of `A`, `C`, `G` and `T` alone and the reference
/// holds such bases under it. The contig is read when every compared row
/// states the reference and the compared rows stand at
/// `FRAME_POSITIONS` positions or more, so one base that happens to agree
/// admits no table. The verdict is made once for each contig and kept; it is
/// logged with the table's path and the rows compared.
///
/// Without a reference sequence, or for a table with no reference-allele
/// column, the comparison cannot be made: the contig is not read, as Ensembl
/// VEP's base class reads none of the other pair
/// (`BaseVepTabixPlugin.pm:693-708`), and one warning names the table.
#[derive(Debug, Default)]
#[doc(hidden)]
pub struct MitochondrialFrame {
    reference: Option<Arc<vep_fasta::IndexedFasta>>,
    allele_column: Option<usize>,
    first_name: Option<&'static str>,
    own_pair_alone: bool,
    verdicts: Mutex<Vec<(String, FrameVerdict)>>,
}

impl MitochondrialFrame {
    /// A check that reads a row's reference allele from `allele_column`, a
    /// 0-based column, with no reference sequence yet.
    pub(crate) fn comparing_column(allele_column: Option<usize>) -> Self {
        Self {
            allele_column,
            ..Self::default()
        }
    }

    /// Hands the check the run's reference sequence.
    pub(crate) fn set_reference(&mut self, reference: Option<Arc<vep_fasta::IndexedFasta>>) {
        self.reference = reference;
    }

    /// Names the 0-based column that holds a row's reference allele.
    pub(crate) fn set_allele_column(&mut self, allele_column: Option<usize>) {
        self.allele_column = allele_column;
    }

    /// Names the spelling the plugin's Ensembl VEP module gives every
    /// mitochondrial record, which is then the first one tried
    /// ([`grch37_mitochondrial_candidates`]).
    pub(crate) fn set_first_name(&mut self, name: &'static str) {
        self.first_name = Some(name);
    }

    /// Has the reader keep every mitochondrial name to its own pair on GRCh37,
    /// with no comparison made and no warning: the rule of a source that
    /// Ensembl VEP reads through its own resolver (`BaseVEP.pm:689-738`),
    /// which reaches no name of the other pair but through a synonym.
    pub fn keep_to_own_pair(&mut self) {
        self.own_pair_alone = true;
    }

    /// The spelling [`Self::set_first_name`] named, if any.
    pub(crate) fn first_name(&self) -> Option<&'static str> {
        self.first_name
    }

    /// Whether the rows `table` holds under `contig` are read for a
    /// mitochondrial record of the other pair of names: the verdict kept for
    /// the contig, made from `rows` at the first call.
    pub(crate) fn admits(
        &self,
        table: &Path,
        contig: &str,
        rows: &FrameRows<'_>,
    ) -> Result<bool, PluginError> {
        if self.own_pair_alone {
            return Ok(false);
        }
        let mut verdicts = self
            .verdicts
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        if let Some((_, verdict)) = verdicts.iter().find(|(held, _)| held == contig) {
            return Ok(*verdict == FrameVerdict::StatesTheReference);
        }
        let comparison = self.compare(rows)?;
        match comparison.verdict {
            FrameVerdict::NotCompared(reason) => tracing::warn!(
                "{}: its contig {contig} is not read for a mitochondrial record written {}: on \
                 GRCh37 the names MT and chrMT are one sequence and chrM and M another, and the \
                 table's rows could not be compared with the reference sequence ({reason})",
                table.display(),
                if names_the_assembly_sequence(contig) {
                    "chrM or M"
                } else {
                    "MT or chrMT"
                }
            ),
            FrameVerdict::StatesTheReference | FrameVerdict::StatesAnotherSequence => {}
        }
        tracing::info!(
            table = %table.display(),
            contig,
            rows_compared = comparison.compared,
            rows_stating_the_reference = comparison.stating,
            positions = comparison.positions,
            outcome = match comparison.verdict {
                FrameVerdict::StatesTheReference => "read across the mitochondrial names",
                FrameVerdict::StatesAnotherSequence | FrameVerdict::NotCompared(_) =>
                    "read under its own pair of names alone",
            },
            "mitochondrial rows compared with the reference sequence"
        );
        verdicts.push((contig.to_string(), comparison.verdict));
        Ok(comparison.verdict == FrameVerdict::StatesTheReference)
    }

    /// Reads the rows and compares them ([`Self`]).
    fn compare(&self, rows: &FrameRows<'_>) -> Result<FrameComparison, PluginError> {
        let not_compared = |reason| FrameComparison {
            verdict: FrameVerdict::NotCompared(reason),
            ..FrameComparison::default()
        };
        let Some(column) = self.allele_column else {
            return Ok(not_compared("the table has no reference-allele column"));
        };
        let Some(reference) = &self.reference else {
            return Ok(not_compared(
                "no reference sequence was given; pass --fasta",
            ));
        };
        let (Some(name), Some(length)) = (
            reference.record_name(ASSEMBLY_MITOCHONDRIAL_NAME),
            reference.sequence_length(ASSEMBLY_MITOCHONDRIAL_NAME),
        ) else {
            return Ok(not_compared(
                "the reference sequence holds no mitochondrial sequence",
            ));
        };
        // A sequence the reference names `chrM` or `M` at another length than
        // the assembly's is the other naming's own sequence, which a run's
        // synonym table can hand a read of `MT`.
        if !names_the_assembly_sequence(name) && length != vep_fasta::GRCH37_MITOCHONDRIAL_LENGTH {
            return Ok(not_compared(
                "the reference sequence holds its mitochondrial sequence under the other pair \
                 of names, at another length than the assembly's",
            ));
        }
        let mut comparison = FrameComparison::default();
        // A span that reaches past the end of the sequence is read again
        // there, so a position is counted by its start, once.
        let mut positions: Vec<u64> = Vec::new();
        let mut compare = |row: &TabixRecord| {
            let Some(allele) = row.columns.get(column).map(|cell| cell.trim()) else {
                return;
            };
            if allele.is_empty() || !allele.bytes().all(is_base) {
                return;
            }
            let end = row.start.saturating_add(allele.len() as u64 - 1);
            let stated = if row.start == 0 || end > length {
                false
            } else {
                match reference.sequence(ASSEMBLY_MITOCHONDRIAL_NAME, row.start, end) {
                    Some(bases) if bases.iter().copied().all(is_base) => {
                        bases.eq_ignore_ascii_case(allele.as_bytes())
                    }
                    _ => return,
                }
            };
            comparison.compared += 1;
            comparison.stating += usize::from(stated);
            if !positions.contains(&row.start) {
                positions.push(row.start);
            }
        };
        let stretch = length.div_ceil(FRAME_STRETCHES).max(1);
        let mut start = 1;
        while start <= length {
            let end = (start + stretch - 1).min(length);
            for row in rows(start, end, FRAME_ROWS_A_STRETCH)?
                .iter()
                .filter(|row| row.start >= start)
            {
                compare(row);
            }
            start = end + 1;
        }
        for row in &rows(length + 1, u64::MAX, 1)? {
            compare(row);
        }
        comparison.positions = positions.len();
        comparison.verdict = if comparison.stating < comparison.compared {
            FrameVerdict::StatesAnotherSequence
        } else if comparison.positions < FRAME_POSITIONS {
            FrameVerdict::NotCompared("too few of its rows state a reference allele to tell")
        } else {
            FrameVerdict::StatesTheReference
        };
        Ok(comparison)
    }
}

/// Whether `byte` is one of the four bases, in either letter case.
fn is_base(byte: u8) -> bool {
    matches!(byte.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T')
}

/// What [`MitochondrialFrame::compare`] counted, with its verdict.
#[derive(Debug)]
struct FrameComparison {
    compared: usize,
    stating: usize,
    positions: usize,
    verdict: FrameVerdict,
}

impl Default for FrameComparison {
    fn default() -> Self {
        Self {
            compared: 0,
            stating: 0,
            positions: 0,
            verdict: FrameVerdict::NotCompared("no row was read"),
        }
    }
}

/// Resolve a query chromosome to the index's reference-sequence id and the
/// file's own spelling of the name, which its records carry.
fn resolve_reference_sequence<'a>(
    ref_seq_names: &'a indexmap::IndexSet<bstr::BString>,
    chr: &str,
    assembly: Option<Assembly>,
) -> Option<(usize, &'a bstr::BString)> {
    for candidate in plugin_table_candidates(chr, assembly) {
        let chr_bytes = bstr::BString::from(candidate.as_bytes());
        if let Some(found) = ref_seq_names.get_full(&chr_bytes) {
            return Some(found);
        }
    }
    None
}

/// Ensembl VEP's check on a plugin's data table before anything of it is read
/// (`BaseVepTabixPlugin.pm`, `check_file`): the table exists and `<file>.tbi`
/// sits beside it. A table indexed by `tabix -C` alone, or whose index is named
/// on the file's stem, is refused naming the missing `.tbi`, though htslib
/// alone would read it. A plugin that reads the table's header or index before
/// opening it runs this check first, as Ensembl VEP's plugins do.
pub(crate) fn check_plugin_table(data_path: &Path) -> Result<(), PluginError> {
    if !data_path.exists() {
        return Err(PluginError::Init(format!(
            "data file {} not found",
            data_path.display()
        )));
    }
    let tbi = PathBuf::from(format!("{}.tbi", data_path.display()));
    if !tbi.exists() {
        return Err(PluginError::Init(format!(
            "tabix index {} not found; a plugin data file needs its .tbi index beside \
             it, so index it with tabix without -C",
            tbi.display()
        )));
    }
    Ok(())
}

/// The paths the index of a data file is looked for at, in the order htslib
/// searches: `<file>.csi` (the format `tabix -C` writes), `<stem>.csi`,
/// `<file>.tbi`, `<stem>.tbi`, where `<stem>` drops the data file's last
/// extension; a data file without an extension has the two appended names.
#[doc(hidden)]
pub fn index_path_candidates(data_path: &Path) -> Vec<PathBuf> {
    let mut candidates = Vec::with_capacity(4);
    for extension in ["csi", "tbi"] {
        candidates.push(PathBuf::from(format!(
            "{}.{extension}",
            data_path.display()
        )));
        if data_path.extension().is_some() {
            candidates.push(data_path.with_extension(extension));
        }
    }
    candidates
}

/// Find the index file for a given data file: the first of
/// [`index_path_candidates`] that exists.
#[doc(hidden)]
pub fn find_index_path(data_path: &Path) -> Result<PathBuf, PluginError> {
    index_path_candidates(data_path)
        .into_iter()
        .find(|candidate| candidate.exists())
        .ok_or_else(|| {
            PluginError::Init(format!(
                "tabix index not found for {path}. Expected {path}.csi or {path}.tbi",
                path = data_path.display(),
            ))
        })
}

/// Load a tabix index from a `.tbi` or `.csi` file, by its extension, through
/// `read_tabix_index` or `read_csi_index`.
pub(crate) fn load_index(index_path: &Path) -> Result<Index, PluginError> {
    if index_path.extension().is_some_and(|ext| ext == "csi") {
        Ok(Index::Csi(read_csi_index(index_path)?))
    } else {
        Ok(Index::Tabix(read_tabix_index(index_path)?))
    }
}

thread_local! {
    /// Per-thread reusable libdeflate decompressor for canonical BGZF blocks.
    static DECOMPRESSOR: std::cell::RefCell<libdeflater::Decompressor> =
        std::cell::RefCell::new(libdeflater::Decompressor::new());
    /// Per-thread reusable inflated-output slab whose `len` stays at the
    /// high-water mark so subsequent slices incur zero `memset` and zero page
    /// faults.
    static INFLATE_SLAB: std::cell::RefCell<Vec<u8>> =
        const { std::cell::RefCell::new(Vec::new()) };
}

/// Reusable contiguous buffer for inflating a slice's BGZF blocks in place.
struct InflateSlab {
    buf: Vec<u8>,
    used: usize,
}

impl InflateSlab {
    fn acquire() -> Self {
        let buf = INFLATE_SLAB
            .try_with(|cell| {
                cell.try_borrow_mut()
                    .map(|mut b| std::mem::take(&mut *b))
                    .unwrap_or_default()
            })
            .unwrap_or_default();
        Self { buf, used: 0 }
    }

    fn reserve_append(&mut self, extra: usize) -> usize {
        let base = self.used;
        let needed = base.saturating_add(extra);
        if needed > self.buf.len() {
            if needed > self.buf.capacity() {
                let target = if needed <= (16 << 20) {
                    self.buf
                        .capacity()
                        .saturating_mul(2)
                        .max(needed)
                        .min(16 << 20)
                } else {
                    needed
                };
                self.buf.reserve_exact(target - self.buf.len());
            }
            self.buf.resize(needed, 0);
        }
        self.used = needed;
        base
    }
}

impl Drop for InflateSlab {
    fn drop(&mut self) {
        let buf = std::mem::take(&mut self.buf);
        if buf.capacity() <= (16 << 20) {
            let _ = INFLATE_SLAB.try_with(|cell| {
                if let Ok(mut slot) = cell.try_borrow_mut() {
                    if buf.capacity() > slot.capacity() {
                        *slot = buf;
                    }
                }
            });
        }
    }
}

/// Inflated bytes of one BGZF block: empty, stored inside an [`InflateSlab`],
/// or heap-owned from the `bgzf::io::Reader` non-canonical fallback.
#[derive(Clone)]
enum BlockText {
    Empty,
    Slab(Range<usize>),
    Owned(Vec<u8>),
}

impl BlockText {
    #[inline]
    fn as_slice<'a>(&'a self, slab: &'a [u8]) -> &'a [u8] {
        match self {
            Self::Empty => &[],
            Self::Slab(range) => &slab[range.clone()],
            Self::Owned(buf) => buf.as_slice(),
        }
    }
}

/// Inflated blocks of a slice paired with the [`InflateSlab`] backing them.
struct InflatedBlocks {
    slab: InflateSlab,
    blocks: Vec<BlockText>,
}

impl InflatedBlocks {
    fn as_slices(&self) -> Vec<&[u8]> {
        self.blocks
            .iter()
            .map(|bt| bt.as_slice(&self.slab.buf))
            .collect()
    }
}

const BGZF_CANONICAL_HEADER_LEN: usize = 18;
const BGZF_TRAILER_LEN: usize = 8;
const MAX_BGZF_UNCOMPRESSED: usize = 1 << 16;

/// Expected uncompressed size (`ISIZE`) of a canonical 18-byte-header BGZF
/// block (`RFC 1952` + SAMv1 `BC` subfield), or `None` if non-canonical.
#[inline]
fn canonical_bgzf_isize(block: &[u8]) -> Option<usize> {
    if block.len() < BGZF_CANONICAL_HEADER_LEN + BGZF_TRAILER_LEN {
        return None;
    }
    if block[0] != 0x1f
        || block[1] != 0x8b
        || block[2] != 8
        || block[3] != 4
        || u16::from_le_bytes([block[10], block[11]]) != 6
        || block[12] != b'B'
        || block[13] != b'C'
        || u16::from_le_bytes([block[14], block[15]]) != 2
    {
        return None;
    }
    let bsize = usize::from(u16::from_le_bytes([block[16], block[17]]));
    if bsize + 1 != block.len() {
        return None;
    }
    let trailer = &block[block.len() - BGZF_TRAILER_LEN..];
    let isize = u32::from_le_bytes([trailer[4], trailer[5], trailer[6], trailer[7]]) as usize;
    (isize <= MAX_BGZF_UNCOMPRESSED).then_some(isize)
}

/// Inflate a canonical 18-byte-header BGZF block directly into `out` using
/// [`DECOMPRESSOR`]; returns `None` on non-canonical headers, CRC/ISIZE
/// mismatches, or inflate errors so the caller falls back to `bgzf::io::Reader`.
fn inflate_canonical_bgzf_block_into_slice(block: &[u8], out: &mut [u8]) -> Option<usize> {
    let isize = canonical_bgzf_isize(block)?;
    if out.len() < isize {
        return None;
    }
    let trailer = &block[block.len() - BGZF_TRAILER_LEN..];
    let expected_crc = u32::from_le_bytes([trailer[0], trailer[1], trailer[2], trailer[3]]);
    let payload = &block[BGZF_CANONICAL_HEADER_LEN..block.len() - BGZF_TRAILER_LEN];
    DECOMPRESSOR.with(|cell| {
        let Ok(mut decompressor) = cell.try_borrow_mut() else {
            return None;
        };
        if isize == 0 {
            // Pass a 1-byte buffer so libdeflate distinguishes a genuine empty
            // block (`actual == 0`) from insufficient-space on a 0-length slice.
            let mut one = [0u8; 1];
            let actual = decompressor.deflate_decompress(payload, &mut one).ok()?;
            if actual != 0 {
                return None;
            }
            let mut crc = libdeflater::Crc::new();
            crc.update(&[]);
            return (crc.sum() == expected_crc).then_some(0);
        }
        let actual = decompressor
            .deflate_decompress(payload, &mut out[..isize])
            .ok()?;
        if actual != isize {
            return None;
        }
        let mut crc = libdeflater::Crc::new();
        crc.update(&out[..isize]);
        (crc.sum() == expected_crc).then_some(isize)
    })
}

/// Inflate a canonical 18-byte-header BGZF block into an owned `Vec<u8>`.
fn inflate_canonical_bgzf_block(block: &[u8]) -> Option<Vec<u8>> {
    let isize = canonical_bgzf_isize(block)?;
    let mut out = vec![0u8; isize];
    let actual = inflate_canonical_bgzf_block_into_slice(block, &mut out)?;
    debug_assert_eq!(actual, isize);
    Some(out)
}

/// The query configuration of a table as its tabix index describes it: the
/// index's sequence, start and end columns (`tabix -s`, `-b`, `-e`) and a
/// zero-based start where the index is a BED one, so a table is queried as
/// `tabix` queries it, whatever its own header says. The configuration names
/// no allele column.
///
/// `no_header` words the refusal of an index that carries no tabix header: it
/// is handed the index's path and returns the caller's whole message.
///
/// A table with no index takes the configuration a `.vpd` store beside it
/// records (`config_from_store_beside` of the annotation store), the columns
/// the store was built on, so a plugin that reads its columns here before it
/// opens its store loads from an accepted store as the other store-backed
/// plugins do. A caller that reads the table through tabix alone checks the
/// table's index before it calls.
pub(crate) fn indexed_table_config(
    data_path: &Path,
    no_header: impl FnOnce(&Path) -> String,
) -> Result<TabixConfig, PluginError> {
    let index_path = match find_index_path(data_path) {
        Ok(index_path) => index_path,
        Err(no_index) => {
            return crate::annotation_store::config_from_store_beside(data_path, no_index)
        }
    };
    let index = load_index(&index_path)?;
    let header = index
        .header()
        .ok_or_else(|| PluginError::Init(no_header(&index_path)))?;
    Ok(TabixConfig {
        file_path: data_path.to_path_buf(),
        chr_col: header.reference_sequence_name_index(),
        start_col: header.start_position_index(),
        end_col: header.end_position_index(),
        ref_col: None,
        alt_col: None,
        zero_based: header.format().coordinate_system() == CoordinateSystem::Bed,
    })
}

/// Reads a `.tbi` index with its counts checked (`checked_index_stream`).
pub(crate) fn read_tabix_index(index_path: &Path) -> Result<tabix::Index, PluginError> {
    read_checked_index(index_path, false, |stream| {
        tabix::io::Reader::new(stream).read_index()
    })
}

/// Reads a `.csi` index with its counts checked (`checked_index_stream`).
pub(crate) fn read_csi_index(index_path: &Path) -> Result<noodles::csi::Index, PluginError> {
    read_checked_index(index_path, true, |stream| {
        noodles::csi::io::Reader::new(stream).read_index()
    })
}

/// What `parse` reads from the index at `index_path`, a `.csi` index under
/// `csi` and a `.tbi` index otherwise. `parse` is handed the index as the
/// BGZF stream an index reader takes, held in memory, and only once the
/// index's counts are checked (`checked_index_stream`), so a reader that
/// allocates for each count it meets reads counts that fit the index.
///
/// An index that cannot be opened or read is [`PluginError::Run`], naming the
/// index and the read error, and so is an error `parse` returns. An index
/// that decompresses past the size limit, or that the count check refuses, is
/// [`PluginError::Init`], naming the index and what is malformed in it;
/// `parse` is not called for it.
#[doc(hidden)]
pub fn read_checked_index<T>(
    index_path: &Path,
    csi: bool,
    parse: impl FnOnce(std::io::Cursor<Vec<u8>>) -> std::io::Result<T>,
) -> Result<T, PluginError> {
    let stream = checked_index_stream(index_path, csi)?;
    parse(stream).map_err(|e| index_read_error(index_path, e))
}

fn index_read_error(index_path: &Path, e: std::io::Error) -> PluginError {
    PluginError::Run(format!(
        "failed to read tabix index {}: {e}",
        index_path.display()
    ))
}

/// The bytes of the index at `index_path` as the BGZF stream the index readers
/// take, decompressed first, to at most [`MAX_INDEX_BYTES`], with every count
/// in them checked against the bytes that follow it ([`check_index_counts`])
/// before a reader, which allocates for each count as it meets it, reads the
/// same bytes.
fn checked_index_stream(
    index_path: &Path,
    csi: bool,
) -> Result<std::io::Cursor<Vec<u8>>, PluginError> {
    let read_error = |e: std::io::Error| index_read_error(index_path, e);
    let malformed = |why: String| {
        PluginError::Init(format!(
            "tabix index {} is malformed: {why}",
            index_path.display()
        ))
    };
    let file = std::fs::File::open(index_path).map_err(read_error)?;
    let mut bytes = Vec::new();
    bgzf::io::Reader::new(file)
        .take(MAX_INDEX_BYTES as u64 + 1)
        .read_to_end(&mut bytes)
        .map_err(read_error)?;
    if bytes.len() > MAX_INDEX_BYTES {
        return Err(malformed(format!(
            "it decompresses to more than {MAX_INDEX_BYTES} bytes"
        )));
    }
    check_index_counts(&bytes, csi).map_err(malformed)?;
    let mut encoder = bgzf::io::Writer::new(Vec::new());
    encoder.write_all(&bytes).map_err(read_error)?;
    Ok(std::io::Cursor::new(encoder.finish().map_err(read_error)?))
}

/// Checks every count of a decompressed `.tbi` (or, under `csi`, `.csi`)
/// index against the bytes that follow it, in the layout the tabix and CSI
/// index format specifications give: the reference count, a name block's
/// length, each reference's bin count, each bin's chunk count and, in a
/// `.tbi`, each reference's interval count.
/// A count whose entries, at their smallest size, would run past the end of
/// the index is the error, naming the count; the bytes themselves are left to
/// the index reader.
fn check_index_counts(bytes: &[u8], csi: bool) -> Result<(), String> {
    const CHUNK_BYTES: usize = 16;
    const INTERVAL_BYTES: usize = 8;
    let mut cursor = IndexCursor { bytes, at: 0 };
    cursor.skip(4, "magic")?;
    if csi {
        cursor.skip(8, "min_shift and depth")?;
        let aux = cursor.count("l_aux")?;
        cursor.skip(aux, "aux")?;
    }
    let references = cursor.count("n_ref")?;
    if !csi {
        // The tabix header: six integers, then the name block.
        cursor.skip(24, "header")?;
        let names = cursor.count("l_nm")?;
        cursor.skip(names, "names")?;
    }
    // A reference is at least its bin count and, in a `.tbi`, its interval
    // count; a bin at least its id, its chunk count and, in a `.csi`, its
    // offset.
    let (reference_bytes, bin_bytes) = if csi { (4, 16) } else { (8, 8) };
    cursor.fits(references, reference_bytes, "n_ref")?;
    for _ in 0..references {
        let bins = cursor.count("n_bin")?;
        cursor.fits(bins, bin_bytes, "n_bin")?;
        for _ in 0..bins {
            cursor.skip(if csi { 12 } else { 4 }, "bin")?;
            let chunks = cursor.count("n_chunk")?;
            cursor.skip_entries(chunks, CHUNK_BYTES, "n_chunk")?;
        }
        if !csi {
            let intervals = cursor.count("n_intv")?;
            cursor.skip_entries(intervals, INTERVAL_BYTES, "n_intv")?;
        }
    }
    Ok(())
}

/// A position in the decompressed bytes of an index, for
/// [`check_index_counts`].
struct IndexCursor<'a> {
    bytes: &'a [u8],
    at: usize,
}

impl IndexCursor<'_> {
    /// The bytes after the position.
    fn left(&self) -> usize {
        self.bytes.len() - self.at
    }

    /// Moves past `n` bytes of `what`, or reports that the index ends inside
    /// them.
    fn skip(&mut self, n: usize, what: &str) -> Result<(), String> {
        if n > self.left() {
            return Err(format!("the index ends inside its {what}"));
        }
        self.at += n;
        Ok(())
    }

    /// Reads the little-endian `int32_t` count `name`, refusing a negative one.
    fn count(&mut self, name: &str) -> Result<usize, String> {
        let Some(raw) = self.bytes.get(self.at..self.at + 4) else {
            return Err(format!("the index ends inside its {name}"));
        };
        self.at += 4;
        let value = i32::from_le_bytes(raw.try_into().expect("four bytes"));
        usize::try_from(value).map_err(|_| format!("{name} is {value}"))
    }

    /// Checks that `count` entries of at least `entry_bytes` each fit in the
    /// bytes left.
    fn fits(&self, count: usize, entry_bytes: usize, name: &str) -> Result<(), String> {
        let needed = count
            .checked_mul(entry_bytes)
            .ok_or_else(|| format!("{name} is {count}, more entries than the index can hold"))?;
        if needed > self.left() {
            return Err(format!(
                "{name} is {count}, more entries than the {} bytes left in the index can hold",
                self.left()
            ));
        }
        Ok(())
    }

    /// Moves past `count` entries of exactly `entry_bytes` each, once they
    /// [`fit`](Self::fits).
    fn skip_entries(&mut self, count: usize, entry_bytes: usize, name: &str) -> Result<(), String> {
        self.fits(count, entry_bytes, name)?;
        self.at += count * entry_bytes;
        Ok(())
    }
}

/// Read the 0-based column index that a tabix index was built on.
///
/// This is the ground truth for which column a query resolves against, and it is
/// independent of anything in the data file's header. A plugin that parses a
/// different column than the index was built on stamps every record with a
/// position from the wrong column, so the engine's own position filter discards
/// all of them: a silent zero, exit 0.
///
/// That is exactly what happens when a run is pointed at the other assembly's
/// copy of a dual-coordinate file: REVEL ships one table carrying both `hg19_pos`
/// (column 2) and `grch38_pos` (column 3), so the two copies carry the same
/// header and differ in this index field. No header inspection can tell them apart.
///
/// Returns `None` when no index is present, or when the index carries no header
/// block. Callers treat that as "cannot verify" rather than "verified compatible".
#[cfg(test)]
pub(crate) fn indexed_start_column(data_path: &Path) -> Result<Option<usize>, PluginError> {
    // Resolved through the same helper as the query path, so the appended
    // `<file>.tbi` form is tried and an extensionless data file (REVEL unzips to
    // a bare `revel_with_transcript_ids`) resolves.
    let Ok(index_path) = find_index_path(data_path) else {
        return Ok(None);
    };
    let index = load_index(&index_path)?;
    Ok(index.header().map(|h| h.start_position_index()))
}

/// The 0-based sequence-name and start columns a tabix index was built on
/// (`tabix -s` and `-b`), the pair `indexed_start_column` reads the second
/// of: `None` when no index is present or the index carries no header block.
pub(crate) fn indexed_columns(data_path: &Path) -> Result<Option<(usize, usize)>, PluginError> {
    let Ok(index_path) = find_index_path(data_path) else {
        return Ok(None);
    };
    let index = load_index(&index_path)?;
    Ok(index
        .header()
        .map(|h| (h.reference_sequence_name_index(), h.start_position_index())))
}

/// How a table's tabix index stands to the column a plugin reads a record's
/// position from ([`indexed_position`]).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum IndexedPosition {
    /// No index is present, or the index carries no header block, so the
    /// column cannot be checked.
    Unchecked,
    /// The index's start column is the plugin's; `sequence_column` is the
    /// index's 0-based sequence-name column (`tabix -s`).
    Agrees {
        /// The 0-based sequence-name column of the index.
        sequence_column: usize,
    },
    /// The index's start column is another one.
    Disagrees {
        /// The 0-based start column of the index (`tabix -b`).
        indexed_column: usize,
    },
}

/// The file's tabix index checked against `position_column`, the 0-based column
/// a plugin reads a record's position from ([`indexed_columns`]). The answer
/// is data: a plugin that resolved the column by its own rule words its own
/// refusal of a disagreement and takes the sequence-name column of an index
/// that agrees.
pub(crate) fn indexed_position(
    path: &Path,
    position_column: usize,
) -> Result<IndexedPosition, PluginError> {
    Ok(match indexed_columns(path)? {
        None => IndexedPosition::Unchecked,
        Some((sequence_column, start_column)) if start_column == position_column => {
            IndexedPosition::Agrees { sequence_column }
        }
        Some((_, indexed_column)) => IndexedPosition::Disagrees { indexed_column },
    })
}

/// The 0-based index of the column named `wanted_column_name` in `header`, the
/// column the plugin reads a record's position from, checked against the start
/// column of the file's tabix index ([`indexed_position`]).
///
/// A file carrying coordinates on more than one assembly (REVEL's `hg19_pos` and `grch38_pos`,
/// dbNSFP's `pos(1-based)` and `hg19_pos(1-based)`, dbscSNV's `pos` and `hg38_pos`) is indexed
/// on one of them, and Ensembl VEP's plugins choose the column by the run's assembly
/// (dbNSFP.pm:316-334, dbscSNV.pm:209-231) and die when the header lacks it. An index built
/// on the other column passes every header check and annotates nothing at exit 0,
/// since the engine filters records on the position it re-parses from the chosen
/// column, so that disagreement is refused here; a file with no index, or an
/// index with no header block, cannot be checked and is accepted. The message
/// names no plugin: the caller prefixes its own name.
pub(crate) fn resolve_indexed_position_column(
    path: &Path,
    header: &[String],
    wanted_column_name: &str,
) -> Result<usize, PluginError> {
    let column = header
        .iter()
        .position(|name| name.trim() == wanted_column_name)
        .ok_or_else(|| {
            PluginError::Init(format!(
                "the data file {} has no '{wanted_column_name}' column (header: {})",
                path.display(),
                header.join(",")
            ))
        })?;
    if let IndexedPosition::Disagrees {
        indexed_column: indexed,
    } = indexed_position(path, column)?
    {
        let indexed_name = header
            .get(indexed)
            .map(|name| name.trim().to_string())
            .unwrap_or_else(|| format!("column {}", indexed + 1));
        return Err(PluginError::Init(format!(
            "{} is indexed on '{indexed_name}' (column {}), not on '{wanted_column_name}' \
             (column {}); index the file on the '{wanted_column_name}' column",
            path.display(),
            indexed + 1,
            column + 1,
        )));
    }
    Ok(column)
}

/// The last of the file's leading `#` lines, as `tabix -H` prints them: the
/// lines are read from the top of the file and the first line that is empty or
/// does not start with `#` ends the preamble. `None` when no `#` line opens
/// the file.
///
/// The line is returned whole, every `#` included, for a plugin that applies
/// its own rule to the raw header text where [`parse_header`] strips the marks.
pub(crate) fn last_preamble_line(path: &Path) -> Result<Option<String>, PluginError> {
    let file = std::fs::File::open(path)
        .map_err(|e| PluginError::Init(format!("failed to open {}: {e}", path.display())))?;
    let reader = bgzf::io::Reader::new(BufReader::new(file));

    let mut last = None;
    for line_result in BoundedLines::new(reader, path) {
        let line = line_result?;
        if line.is_empty() || !line.starts_with(b"#") {
            break;
        }
        last = Some(line);
    }
    Ok(last.map(lossy_text))
}

/// Read one field from the file's first data row, by 0-based column index.
///
/// Some databases declare their build in a data column rather than in a comment
/// preamble or in their column names: AlphaMissense carries a `genome` column
/// holding the literal UCSC spelling (`hg19` / `hg38`) on every row.
/// [`parse_header`] reads the column names alone and cannot see it, so a
/// wrong-build file passes the header check and then annotates nothing, because
/// its positions do not exist in the requested build.
///
/// Returns `None` when the file has no data row or the row is too short. Reads only
/// as far as the first data line, so it costs one bgzf block.
pub(crate) fn first_data_row_field(path: &Path, col: usize) -> Result<Option<String>, PluginError> {
    let file = std::fs::File::open(path)
        .map_err(|e| PluginError::Init(format!("failed to open {}: {e}", path.display())))?;
    let reader = bgzf::io::Reader::new(BufReader::new(file));

    for line_result in BoundedLines::new(reader, path) {
        let line = lossy_text(line_result?);
        let line = line.trim_end_matches(['\r', '\n']);
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        return Ok(line
            .split('\t')
            .nth(col)
            .map(|f| f.trim().trim_end_matches('\r').to_string()));
    }
    Ok(None)
}

/// The header lines of a bgzipped file, the lines `tabix -h` prints: every
/// leading line opening `#`, each without its line end.
pub(crate) fn header_lines(path: &Path) -> Result<Vec<String>, PluginError> {
    let file = std::fs::File::open(path)
        .map_err(|e| PluginError::Init(format!("failed to open {}: {e}", path.display())))?;
    let reader = bgzf::io::Reader::new(BufReader::new(file));
    let mut lines = Vec::new();
    for line in BoundedLines::new(reader, path) {
        let line = line?;
        if !line.starts_with(b"#") {
            break;
        }
        lines.push(lossy_text(line));
    }
    Ok(lines)
}

/// Parse column names from a bgzf-compressed tabix file's header.
///
/// Handles two conventions, because plugins resolve their score columns **by
/// name** and a file whose header fails to parse annotates nothing at all
/// (every [`TabixRecord::get`] returns `None`) without raising an error:
///
/// 1. **`#`-prefixed** (the common case, e.g. the `#Chrom` line of CADD.pm:161).
///    All leading `#` lines are consumed and the last one is taken as the column
///    names, so a multi-line provenance preamble is handled.
/// 2. **Bare, un-prefixed** (the dbscSNV plugin documents a header line that
///    opens with `c`, indexed with `tabix -c c`: dbscSNV.pm:55-62, with no
///    leading `#`). Detected by checking the column tabix indexed as the start
///    position: a data row's cell leads with an integer, as `tbx_parse1` read
///    it to index the row ([`leading_integer`], the reading the record reader
///    takes), a header row's does not. That test is exact rather than
///    heuristic, which is why `start_col` is a parameter.
///
/// `\r` is stripped so a header line ending in CRLF does not leave a carriage
/// return welded to the final column name.
pub(crate) fn parse_header(
    path: &Path,
    start_col: usize,
) -> Result<Option<Vec<String>>, PluginError> {
    Ok(header_line(path, start_col)?.map(|line| header_names(&line)))
}

/// The line [`parse_header`] reads the column names from, as the file writes
/// it: the last of the leading `#` lines or, in a file with none, a first
/// line whose start cell no integer leads.
fn header_line(path: &Path, start_col: usize) -> Result<Option<String>, PluginError> {
    let file = std::fs::File::open(path)
        .map_err(|e| PluginError::Init(format!("failed to open {}: {e}", path.display())))?;
    let reader = bgzf::io::Reader::new(BufReader::new(file));

    let mut last_header_line = None;
    for line_result in BoundedLines::new(reader, path) {
        let line = lossy_text(line_result?);
        let line = line.trim_end_matches(['\r', '\n']);
        if line.is_empty() {
            continue;
        }
        if line.starts_with('#') {
            last_header_line = Some(line.to_string());
            continue;
        }
        if last_header_line.is_none() && !field_leads_with_integer(line, start_col) {
            last_header_line = Some(line.to_string());
        }
        break;
    }

    Ok(last_header_line)
}

/// The column names of a header line: its cells less the leading `#` marks
/// and each cell's trailing `\r`.
fn header_names(line: &str) -> Vec<String> {
    line.trim_start_matches('#')
        .split('\t')
        .map(|s| s.trim_end_matches('\r').to_string())
        .collect()
}

/// True when the tab-separated `line`'s field at `col` leads with an integer,
/// the reading `tbx_parse1` indexed the row by and [`TabixAnnotator`] reads a
/// record's start with.
///
/// Distinguishes a bare header row from a data row: every row tabix indexed
/// opens its start cell with an integer, whatever follows it (`100x`, `100.5`),
/// and a row whose cell does not was never indexed as a data row.
fn field_leads_with_integer(line: &str, col: usize) -> bool {
    line.split('\t')
        .nth(col)
        .is_some_and(|cell| leading_integer(cell).is_some())
}

/// Allele matching utilities for tabix plugins.
pub(crate) mod allele_match {
    use super::{split_field_count, TabixRecord};
    use crate::perl_format::{numify_arithmetic, perl_number};
    use crate::PluginError;
    use std::borrow::Cow;
    use vep_core::allele_trim::{self, strip_shared_first_base, CaseRule};
    use vep_core::sv_routing::perl_true;
    use vep_core::variant::InputVariant;

    pub use vep_core::allele_trim::trim_directions;

    /// Maps an ASCII DNA base (`A`/`C`/`G`/`T`, either case) to `0..4`.
    #[inline]
    pub(crate) fn acgt_idx(b: u8) -> Option<u8> {
        match b {
            b'A' | b'a' => Some(0),
            b'C' | b'c' => Some(1),
            b'G' | b'g' => Some(2),
            b'T' | b't' => Some(3),
            _ => None,
        }
    }

    /// Encodes a canonical single-nucleotide substitution (`r != a`, both in
    /// `ACGT` case-insensitively) into a 4-bit code `0..16`.
    #[inline]
    pub(crate) fn snv_code(r: u8, a: u8) -> Option<u8> {
        let ri = acgt_idx(r)?;
        let ai = acgt_idx(a)?;
        (ri != ai).then_some((ri << 2) | ai)
    }

    /// The position a module's numeric comparison reads from the record's start
    /// cell (`$_->{start} == $start`, BayesDel.pm:141, PrimateAI.pm:175-176):
    /// the cell's number as Perl's `==` numifies it (`numify_arithmetic`), 0
    /// where none leads the cell, as a `u64` when it is a whole non-negative
    /// number and `None` otherwise, since a fractional or negative number
    /// equals no variant position. The record's `start` is the cell's leading
    /// integer, where tabix indexed the row; the two differ on a cell with a
    /// fraction or an exponent (`100.5`, `1e2`).
    pub fn perl_position(record: &TabixRecord, start_col: usize) -> Option<u64> {
        let number = record
            .columns
            .get(start_col)
            .and_then(|cell| numify_arithmetic(cell))
            .unwrap_or(0.0);
        (number >= 0.0 && number.fract() == 0.0 && number <= u64::MAX as f64)
            .then_some(number as u64)
    }

    /// Normalize a VCF-style allele for comparison.
    /// Trims shared prefix and suffix, returning the prefix offset.
    pub fn normalize_alleles(file_ref: &str, file_alt: &str) -> (String, String, u64) {
        let ref_bytes = file_ref.as_bytes().to_vec();
        let alt_bytes = file_alt.as_bytes().to_vec();
        let mut ref_slice = ref_bytes.as_slice();
        let mut alt_slice = alt_bytes.as_slice();

        let mut prefix_len = 0usize;
        let min_len = ref_slice.len().min(alt_slice.len());
        while prefix_len < min_len
            && ref_slice[prefix_len].eq_ignore_ascii_case(&alt_slice[prefix_len])
        {
            prefix_len += 1;
        }

        ref_slice = &ref_slice[prefix_len..];
        alt_slice = &alt_slice[prefix_len..];

        let mut suffix_len = 0usize;
        let min_post_prefix = ref_slice.len().min(alt_slice.len());
        while suffix_len < min_post_prefix
            && ref_slice[ref_slice.len() - 1 - suffix_len]
                .eq_ignore_ascii_case(&alt_slice[alt_slice.len() - 1 - suffix_len])
        {
            suffix_len += 1;
        }

        if suffix_len > 0 {
            ref_slice = &ref_slice[..ref_slice.len() - suffix_len];
            alt_slice = &alt_slice[..alt_slice.len() - suffix_len];
        }

        let ref_str = if ref_slice.is_empty() {
            "-".to_string()
        } else {
            String::from_utf8_lossy(ref_slice).to_string()
        };
        let alt_str = if alt_slice.is_empty() {
            "-".to_string()
        } else {
            String::from_utf8_lossy(alt_slice).to_string()
        };

        (ref_str, alt_str, prefix_len as u64)
    }

    /// Whether a tabix record matches a variant by allele and position: the
    /// record's alleles, trimmed of their shared prefix and suffix
    /// ([`normalize_alleles`]), equal the variant's in either case, and its
    /// position cell as a module's `==` numifies it ([`perl_position`]), moved
    /// past that prefix, equals the variant's start. The file's alleles are on
    /// the forward strand, so a record given on the reverse strand is compared
    /// through its forward-strand alleles.
    pub fn matches_allele_with_position(
        record: &TabixRecord,
        variant: &InputVariant,
        pos_col: usize,
        ref_col: usize,
        alt_col: usize,
    ) -> bool {
        matched_allele_offset(record, variant, ref_col, alt_col).is_some_and(|offset| {
            perl_position(record, pos_col).and_then(|position| position.checked_add(offset))
                == Some(variant.start)
        })
    }

    /// The position of one side of `get_matched_variant_alleles` as the key
    /// `"$ref\_$alt\_$pos"` holds it (ensembl-variation
    /// Utils/Sequence.pm:1207, 1232).
    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    pub enum KeyPosition<'a> {
        /// The variant's start, a number, plus the bases its trimming moved.
        Number(u64),
        /// A row's position cell as `split` read it, and the bases moved off
        /// its alleles' start, each a `$start++` (`trim_sequences`, `:998`,
        /// `:1013`).
        Cell { text: &'a str, moved: u64 },
    }

    impl KeyPosition<'_> {
        /// The position after one more shared base left the alleles' start.
        #[cfg(test)]
        pub(crate) fn moved(self) -> Self {
            match self {
                Self::Number(start) => Self::Number(start + 1),
                Self::Cell { text, moved } => Self::Cell {
                    text,
                    moved: moved + 1,
                },
            }
        }

        /// The position after `bases` more shared bases left the alleles' start.
        pub fn moved_by(self, bases: u64) -> Self {
            match self {
                Self::Number(start) => Self::Number(start + bases),
                Self::Cell { text, moved } => Self::Cell {
                    text,
                    moved: moved + bases,
                },
            }
        }

        /// Whether two keys hold the same position text (`Self::key_text`);
        /// `==` compares the representation instead. A cell with no base moved
        /// is in the key as its text, equal to a number only as that number's
        /// plain decimal (`30396092`; not `30396092.0`, `+30396092` or
        /// `030396092`). A cell with a base moved was incremented after
        /// `$start + (length($ref) - 1)` (`:971`) numified it, so it is in the
        /// key as the number Perl's `+` reads from it (`numify_arithmetic`,
        /// `0` where nothing numeric leads the cell) plus the bases moved,
        /// equal to a number when that sum is the number exactly: `30396092.0`
        /// moved once is `30396093`, `30396092.5` is no position.
        pub fn equals(self, other: Self) -> bool {
            match (self, other) {
                (Self::Number(start), Self::Number(other_start)) => start == other_start,
                (Self::Cell { text, moved: 0 }, Self::Number(start))
                | (Self::Number(start), Self::Cell { text, moved: 0 }) => {
                    is_plain_decimal(text, start)
                }
                _ => self.key_text() == other.key_text(),
            }
        }

        /// The position as the key's text holds it: a number's decimal, an
        /// unmoved cell's text, or a moved cell's number plus its moves written
        /// as Perl writes a number ([`perl_number`]).
        fn key_text(self) -> String {
            match self {
                Self::Number(start) => start.to_string(),
                Self::Cell { text, moved: 0 } => text.to_string(),
                Self::Cell { text, moved } => {
                    perl_number(numify_arithmetic(text).unwrap_or(0.0) + moved as f64)
                }
            }
        }
    }

    /// `$start++` on a cell no arithmetic has read yet (gnomADMt.pm:310): the
    /// empty string is `1`; a cell of letters then digits, either alone
    /// (`abc`, `21`, `09`), takes Perl's string increment, each character
    /// stepping within its range and carrying leftwards (`abd`, `22`, `10`,
    /// `Az` to `Ba`, `zz` to `aaa`); any other cell is its number as Perl's
    /// `+` reads it (`numify_arithmetic`, `0` where nothing numeric leads
    /// the cell) plus one, written as Perl writes a number ([`perl_number`]:
    /// `21.0` is `22`, `42.5` is `43.5`, `6x` is `7`).
    pub fn perl_increment(text: &str) -> String {
        if text.is_empty() {
            return "1".to_string();
        }
        let letters = text.bytes().take_while(u8::is_ascii_alphabetic).count();
        let magic = text.bytes().skip(letters).all(|byte| byte.is_ascii_digit());
        if !magic {
            return perl_number(numify_arithmetic(text).unwrap_or(0.0) + 1.0);
        }
        let mut bytes = text.as_bytes().to_vec();
        let mut index = bytes.len();
        loop {
            if index == 0 {
                let carried = match bytes[0] {
                    b'0' => b'1',
                    b'a' => b'a',
                    _ => b'A',
                };
                bytes.insert(0, carried);
                break;
            }
            index -= 1;
            match bytes[index] {
                b'z' => bytes[index] = b'a',
                b'Z' => bytes[index] = b'A',
                b'9' => bytes[index] = b'0',
                byte => {
                    bytes[index] = byte + 1;
                    break;
                }
            }
        }
        String::from_utf8(bytes).expect("ASCII letters and digits")
    }

    /// Whether `text` is `value` written as Perl stringifies an integer: its
    /// decimal digits alone, with no sign, point, exponent, blank or leading
    /// zero.
    fn is_plain_decimal(text: &str, value: u64) -> bool {
        let canonical = text == "0" || !text.starts_with('0');
        canonical
            && !text.is_empty()
            && text.bytes().all(|byte| byte.is_ascii_digit())
            && text.parse::<u64>() == Ok(value)
    }

    /// The prefix offset of the record's normalized alleles when they equal the
    /// variant's forward-strand alleles, case-insensitively; `None` when a
    /// column is absent or the alleles differ.
    fn matched_allele_offset(
        record: &TabixRecord,
        variant: &InputVariant,
        ref_col: usize,
        alt_col: usize,
    ) -> Option<u64> {
        let file_ref = record.columns.get(ref_col)?.as_str();
        let file_alt = record.columns.get(alt_col)?.as_str();
        let (norm_ref, norm_alt, offset) = normalize_alleles(file_ref, file_alt);
        let (var_ref, var_alt) = variant.forward_strand_alleles();
        let alleles_match = norm_ref.as_bytes().eq_ignore_ascii_case(&var_ref)
            && norm_alt.as_bytes().eq_ignore_ascii_case(&var_alt);
        alleles_match.then_some(offset)
    }

    /// An empty allele as Ensembl writes it.
    pub fn dashed(allele: &[u8]) -> Vec<u8> {
        allele_trim::dashed(allele).to_vec()
    }

    /// `trim_sequences` (`Utils/Sequence.pm:965-1038`) with empty alleles written
    /// `-`, compared as written ([`allele_trim::trim_sequences`]): the trimmed
    /// pair and its start, moved up by each base that left the left end.
    pub fn trim_sequences(
        reference: &[u8],
        alt: &[u8],
        start: i64,
        end_first: bool,
    ) -> (Vec<u8>, Vec<u8>, i64) {
        let trimmed = allele_trim::trim_sequences(reference, alt, end_first, CaseRule::AsWritten);
        (
            trimmed.reference.to_vec(),
            trimmed.alt.to_vec(),
            start + trimmed.left as i64,
        )
    }

    /// The minimal forms of a reference and alternate pair at `start`, as
    /// `get_matched_variant_alleles` (`Utils/Sequence.pm:1144-1247`) keys them:
    /// the pair trimmed from the left then the right and, when either allele is
    /// longer than one base, from the right then the left too. Two variants
    /// match when a form of one equals a form of the other.
    pub fn minimal_forms(reference: &[u8], alt: &[u8], start: i64) -> Vec<(Vec<u8>, Vec<u8>, i64)> {
        trim_directions(reference, alt)
            .iter()
            .map(|end_first| trim_sequences(reference, alt, start, *end_first))
            .collect()
    }

    /// Whether `record` and `variant` are one change as `get_matched_variant_alleles`
    /// matches them (ensembl-variation Utils/Sequence.pm:1144-1247): both sides'
    /// alleles are trimmed of the bases they share, from the left then the right
    /// and, when either allele is longer than one base, from the right then the
    /// left as well (`trim_sequences`, `:965-1038`), and the two match when a
    /// trimming of each gives the same reference, alternate and position
    /// ([`KeyPosition`]: the row's cell as text, or as a number once a shared
    /// base moved it; a row whose cell is Perl-false, `0` or empty, matches
    /// nothing, `:1173`). The variant's own alleles are trimmed too, so a
    /// substitution written with an unchanged leading base (`GG/GA`) matches
    /// the file's row for the one base that changes, as
    /// [`matches_allele_with_position`], which trims the file's alleles alone,
    /// does not. The variant's alleles are compared on the forward strand, as
    /// the file writes them.
    pub fn matched_variant_alleles(
        record: &TabixRecord,
        variant: &InputVariant,
        pos_col: usize,
        ref_col: usize,
        alt_col: usize,
    ) -> bool {
        let (Some(cell), Some(file_ref), Some(file_alt)) = (
            record.columns.get(pos_col),
            record.columns.get(ref_col),
            record.columns.get(alt_col),
        ) else {
            return false;
        };
        if !perl_true(cell) {
            return false;
        }
        let (var_ref, var_alt) = variant.forward_strand_alleles();
        let file_keys = TrimmedKeys::of(
            file_ref.as_bytes(),
            file_alt.as_bytes(),
            KeyPosition::Cell {
                text: cell,
                moved: 0,
            },
            CaseRule::EitherCase,
        );
        let variant_keys = TrimmedKeys::of(
            &var_ref,
            &var_alt,
            KeyPosition::Number(variant.start),
            CaseRule::EitherCase,
        );
        file_keys.any_equal(&variant_keys, CaseRule::EitherCase)
    }

    /// The row's reference and alternate cells as a module whose `parse_data`
    /// splits the line into a cells array (`split /\t/, $line`) hands them to
    /// `get_matched_variant_alleles`: `None` when either lies past the
    /// row's last filled cell, the undefined value that split leaves
    /// ([`split_field_count`]), which `trim_sequences` dies on before any
    /// comparison (ensembl-variation Utils/Sequence.pm:968, reached from
    /// `:1230` for every row the module's loop puts to the match). An empty cell
    /// before a filled one is the defined empty string and compares as `-`. A
    /// module splitting into a list of scalars keeps its trailing empty cells
    /// (Perl supplies a limit one above the list's length), so for it a cell is
    /// undefined only past the row's last physical cell, which `columns.get`
    /// tells.
    pub fn defined_alleles(
        record: &TabixRecord,
        ref_col: usize,
        alt_col: usize,
    ) -> Option<(&str, &str)> {
        let present = split_field_count(&record.columns);
        let cell = |column: usize| {
            record
                .columns
                .get(column)
                .filter(|_| column < present)
                .map(String::as_str)
        };
        Some((cell(ref_col)?, cell(alt_col)?))
    }

    /// The row as the `parse_data` of gnomADMt (gnomADMt.pm:306-314) and
    /// AlphaMissense (AlphaMissense.pm:293-300) hands it to the match: when its
    /// alleles differ in length and share their first base under `case`, that
    /// base goes, an allele left empty or as the one-character zero is written
    /// `-`, the record's start moves up one and the
    /// position cell steps as `$start++` steps a cell nothing has numified
    /// ([`perl_increment`]: `21.0` is `22`, `42.5` is `43.5`, `0100` is `0101`),
    /// the text the match then compares. The trim inside the match then reads
    /// the shortened pair, so a repeat indel written with its anchor base never
    /// keys the anchor's own start, which the right-then-left trim of the
    /// unstripped pair would reach. Any other row is handed on as it is.
    pub fn vcf_adjusted_row(
        record: &TabixRecord,
        pos_col: usize,
        ref_col: usize,
        alt_col: usize,
        case: CaseRule,
    ) -> Cow<'_, TabixRecord> {
        let (Some(reference), Some(alt)) =
            (record.columns.get(ref_col), record.columns.get(alt_col))
        else {
            return Cow::Borrowed(record);
        };
        let Some((stripped_reference, stripped_alt)) =
            strip_shared_first_base(reference.as_bytes(), alt.as_bytes(), case)
        else {
            return Cow::Borrowed(record);
        };
        // A first base that is one byte of a longer character leaves no text.
        let as_cell = |allele: &[u8]| {
            std::str::from_utf8(allele).map_or_else(|_| "-".to_string(), str::to_string)
        };
        let (stripped_reference, stripped_alt) =
            (as_cell(stripped_reference), as_cell(stripped_alt));
        let mut adjusted = record.clone();
        adjusted.start = adjusted.start.saturating_add(1);
        if let Some(cell) = adjusted.columns.get_mut(pos_col) {
            *cell = perl_increment(cell);
        }
        adjusted.columns[ref_col] = stripped_reference;
        adjusted.columns[alt_col] = stripped_alt;
        Cow::Owned(adjusted)
    }

    /// Whether the row's position cell is Perl-false, `0`, empty or missing:
    /// `!$b->{pos}` (Utils/Sequence.pm:1173) returns the match on such a cell
    /// before `trim_sequences` dies on an undefined allele (`:1230`), so the row
    /// matches nothing and fails nothing, whatever its allele cells hold.
    pub fn perl_false_position(record: &TabixRecord, pos_col: usize) -> bool {
        record
            .columns
            .get(pos_col)
            .is_none_or(|cell| !perl_true(cell))
    }

    /// [`matched_variant_alleles`] for a row whose alleles [`defined_alleles`]
    /// read, or `None` for a row Ensembl VEP's match dies on: a module whose
    /// loop reaches such a row before its match loses its fields for the line,
    /// so the caller fails the variant instead of skipping the row. A row whose
    /// position cell is Perl-false matches nothing before either
    /// ([`perl_false_position`]).
    pub fn matched_or_undefined(
        record: &TabixRecord,
        variant: &InputVariant,
        pos_col: usize,
        ref_col: usize,
        alt_col: usize,
    ) -> Option<bool> {
        if perl_false_position(record, pos_col) {
            return Some(false);
        }
        defined_alleles(record, ref_col, alt_col)
            .map(|_| matched_variant_alleles(record, variant, pos_col, ref_col, alt_col))
    }

    /// The failure of `plugin` on a row of `file` at `chr:start` with no
    /// reference or alternate allele cell, the row Ensembl VEP's
    /// `get_matched_variant_alleles` dies on (Utils/Sequence.pm:968): the
    /// plugin's `went wrong` warning names the row.
    pub fn undefined_allele_row_at(plugin: &str, file: &str, chr: &str, start: u64) -> PluginError {
        PluginError::Run(format!(
            "{plugin}: the row of {file} at {chr}:{start} has no reference or alternate allele cell"
        ))
    }

    /// The failure of `plugin` on a row of `file` with no reference or alternate
    /// allele cell, the row Ensembl VEP's `get_matched_variant_alleles` dies on
    /// (Utils/Sequence.pm:968): the plugin's `went wrong` warning names the row.
    pub fn undefined_allele_row(plugin: &str, file: &str, record: &TabixRecord) -> PluginError {
        undefined_allele_row_at(plugin, file, &record.chr, record.start)
    }

    /// An allele pair trimmed of its shared bases, with the position the trim
    /// leaves: borrowed from the alleles it was cut from, `-` when nothing is
    /// left, as `trim_sequences` writes it.
    type TrimmedKey<'a> = (&'a [u8], &'a [u8], KeyPosition<'a>);

    /// The `(reference, alternate, start)` of an allele pair after each trimming
    /// order `get_matched_variant_alleles` tries (`_get_trim_directions`,
    /// Utils/Sequence.pm:1250-1258): the left-then-right trim, and the
    /// right-then-left trim when either allele is longer than one base.
    struct TrimmedKeys<'a> {
        left_first: TrimmedKey<'a>,
        right_first: Option<TrimmedKey<'a>>,
    }

    impl<'a> TrimmedKeys<'a> {
        /// The keys of a pair whose shared bases are found under `case`
        /// ([`allele_trim::trim_sequences`]), the position moved past each base
        /// that left the alleles' start.
        fn of(
            reference: &'a [u8],
            alternate: &'a [u8],
            position: KeyPosition<'a>,
            case: CaseRule,
        ) -> Self {
            let key = |end_first: bool| -> TrimmedKey<'a> {
                let trimmed = allele_trim::trim_sequences(reference, alternate, end_first, case);
                (
                    trimmed.reference,
                    trimmed.alt,
                    position.moved_by(trimmed.left as u64),
                )
            };
            let mut orders = trim_directions(reference, alternate).iter();
            Self {
                left_first: key(*orders.next().expect("the left-first order")),
                right_first: orders.next().map(|end_first| key(*end_first)),
            }
        }

        fn keys(&self) -> impl Iterator<Item = &TrimmedKey<'a>> {
            std::iter::once(&self.left_first).chain(self.right_first.iter())
        }

        /// Whether a trimming of each side gives the same reference, alternate
        /// and position, the alleles compared under `case`.
        fn any_equal(&self, other: &TrimmedKeys<'_>, case: CaseRule) -> bool {
            self.keys().any(|(reference, alternate, position)| {
                other
                    .keys()
                    .any(|(other_reference, other_alternate, other_position)| {
                        case.same_allele(reference, other_reference)
                            && case.same_allele(alternate, other_alternate)
                            && position.equals(*other_position)
                    })
            })
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use vep_core::variant::InputVariant;

    /// A committed fixture under `tests/data`, each written by `bgzip --binary`
    /// and indexed twice, by `tabix` (`.tbi`) and `tabix -C` (`.csi`):
    /// `spans.tsv.gz` (`-s 1 -b 2 -e 3`; records that start before a query and
    /// reach into it) and `blocks.tsv.gz` (`-s 1 -b 2 -e 2`; 3,400 rows on
    /// chromosome 21 at positions `5010000 + 7i`, enough that the row at
    /// 5031749 straddles the boundary between the file's two bgzf blocks).
    /// `limit.tsv.gz` (`-s 1 -b 2 -e 3`) carries a `.tbi` alone.
    /// `limit_csi.tsv.gz` (`-s 1 -b 2 -e 3`) and `limit_csi_start.tsv.gz`
    /// (`-s 1 -b 2 -e 2`) are indexed by `tabix -C` and carry a `.csi` alone.
    fn fixture(name: &str) -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/data")
            .join(name)
    }

    /// Copy a fixture and one of its indexes into `dir`, so that only
    /// that index sits beside the data file.
    fn fixture_with_index(dir: &Path, name: &str, index_extension: &str) -> PathBuf {
        let data = dir.join(name);
        std::fs::copy(fixture(name), &data).unwrap();
        let index = format!("{name}.{index_extension}");
        std::fs::copy(fixture(&index), dir.join(&index)).unwrap();
        data
    }

    fn config(file_path: PathBuf, end_col: Option<usize>) -> TabixConfig {
        TabixConfig {
            file_path,
            chr_col: 0,
            start_col: 1,
            end_col,
            ref_col: None,
            alt_col: None,
            zero_based: false,
        }
    }

    fn open(file_path: PathBuf, end_col: Option<usize>) -> TabixAnnotator {
        TabixAnnotator::open(config(file_path, end_col)).unwrap()
    }

    /// Ensembl VEP's `split /\t/` keeps an interior empty field and drops the
    /// trailing empty fields alone, a whitespace-only field being a field.
    #[test]
    fn split_field_count_drops_the_trailing_empty_cells_alone() {
        let strings =
            |texts: &[&str]| -> Vec<String> { texts.iter().map(|text| text.to_string()).collect() };
        assert_eq!(split_field_count(&strings(&["a", "", "b", "", ""])), 3);
        assert_eq!(split_field_count(&strings(&["a", "", " "])), 3);
        assert_eq!(split_field_count(&strings(&["", ""])), 0);
        assert_eq!(split_field_count(&[]), 0);
    }

    /// The records as `tabix` prints them, with the chromosome column restored
    /// in place (`parse_line` moves it out of `columns`).
    fn lines<'a>(records: impl IntoIterator<Item = &'a TabixRecord>) -> Vec<String> {
        records
            .into_iter()
            .map(|record| {
                let mut columns = record.columns.clone();
                columns[0] = record.chr.clone();
                columns.join("\t")
            })
            .collect()
    }

    /// The lines `query_windows` returns for `windows` of chromosome 21, which
    /// `query_windows_parallel` returns too.
    fn window_lines(ann: &TabixAnnotator, windows: &[(u64, u64)]) -> Vec<String> {
        let by_sweep = lines(&ann.query_windows("21", windows).unwrap());
        assert_eq!(
            lines(&ann.query_windows_parallel("21", windows).unwrap()),
            by_sweep,
            "{windows:?}"
        );
        by_sweep
    }

    /// Expected lines are the output of `tabix spans.tsv.gz <region>` for each
    /// region: a record is printed when its start..=end overlaps the region,
    /// so a record starting before the region start is included. Read here
    /// through the `.tbi`.
    #[test]
    fn record_spanning_query_start_is_returned() {
        let dir = tempfile::tempdir().unwrap();
        let ann = open(
            fixture_with_index(dir.path(), "spans.tsv.gz", "tbi"),
            Some(2),
        );

        // tabix spans.tsv.gz 21:200-210
        assert_eq!(
            lines(&ann.query("21", 200, 210).unwrap()),
            [
                "21\t150\t260\tspan150_260",
                "21\t180\t320\tspan180_320",
                "21\t200\t200\tp200",
            ]
        );
        // tabix spans.tsv.gz 21:250-255
        assert_eq!(
            lines(&ann.query("21", 250, 255).unwrap()),
            ["21\t150\t260\tspan150_260", "21\t180\t320\tspan180_320"]
        );
        // tabix spans.tsv.gz 21:300-300
        assert_eq!(
            lines(&ann.query("21", 300, 300).unwrap()),
            ["21\t180\t320\tspan180_320", "21\t300\t300\tp300"]
        );
        // tabix spans.tsv.gz 21:321-399 prints nothing.
        assert!(ann.query("21", 321, 399).unwrap().is_empty());
        // tabix spans.tsv.gz 22:200-200
        assert_eq!(
            lines(&ann.query("22", 200, 200).unwrap()),
            ["22\t150\t260\tchr22_span150_260"]
        );

        // The batch path reads the merged region once and answers each
        // variant's lookup by span.
        let batch = ann
            .query_batch(&[("21", 200, 210), ("21", 250, 255), ("22", 200, 200)])
            .unwrap();
        assert_eq!(
            lines(batch.lookup("21", 200, 210)),
            [
                "21\t150\t260\tspan150_260",
                "21\t180\t320\tspan180_320",
                "21\t200\t200\tp200",
            ]
        );
        assert_eq!(
            lines(batch.lookup("21", 250, 255)),
            ["21\t150\t260\tspan150_260", "21\t180\t320\tspan180_320"]
        );
        assert_eq!(
            lines(batch.lookup("22", 200, 200)),
            ["22\t150\t260\tchr22_span150_260"]
        );
    }

    /// Regions farther apart than `merge_intervals` bridges are read separately,
    /// and a record longer than the gap between them overlaps both reads. The
    /// batch holds it once, so a lookup returns it once, as `tabix` prints each
    /// line once.
    #[test]
    fn batch_holds_a_record_spanning_two_merged_regions_once() {
        use crate::test_fixtures::{write_tabix_fixture, IndexSpec};

        let dir = tempfile::tempdir().unwrap();
        let lines_in = [
            "#chrom\tstart\tend\tname",
            "21\t100\t3000\tspan100_3000",
            "21\t150\t150\tp150",
            "21\t2500\t2500\tp2500",
        ];
        let path = write_tabix_fixture(dir.path(), "long.tsv.gz", &lines_in, IndexSpec::standard());
        let ann = open(path, Some(2));

        let batch = ann
            .query_batch(&[("21", 2500, 2500), ("21", 150, 150)])
            .unwrap();
        assert_eq!(
            batch.chromosomes["21"]
                .keys
                .iter()
                .filter(|&&k| k == 100)
                .count(),
            1
        );
        assert_eq!(
            lines(batch.lookup("21", 150, 150)),
            ["21\t100\t3000\tspan100_3000", "21\t150\t150\tp150"]
        );
        assert_eq!(
            lines(batch.lookup("21", 2500, 2500)),
            ["21\t100\t3000\tspan100_3000", "21\t2500\t2500\tp2500"]
        );
        assert!(batch.lookup("21", 3001, 3001).is_empty());
    }

    /// Both chromosomes of `spans.tsv.gz` share one bgzf block, and chromosome
    /// 22's record follows chromosome 21's last one at the same positions, so a
    /// read that runs past chromosome 21's chunk takes it in. `tabix
    /// spans.tsv.gz 21:150-260` prints the four chromosome 21 records and
    /// `tabix spans.tsv.gz 22:150-260` the one chromosome 22 record.
    #[test]
    fn records_of_another_chromosome_in_the_same_block_are_not_returned() {
        let ann = open(fixture("spans.tsv.gz"), Some(2));
        assert_eq!(
            lines(&ann.query("21", 150, 260).unwrap()),
            [
                "21\t150\t260\tspan150_260",
                "21\t180\t320\tspan180_320",
                "21\t190\t195\tspan190_195",
                "21\t200\t200\tp200",
            ]
        );
        assert_eq!(
            lines(&ann.query("22", 150, 260).unwrap()),
            ["22\t150\t260\tchr22_span150_260"]
        );
        // tabix spans.tsv.gz 22:100-100 prints nothing: p100 is chromosome 21's.
        assert!(ann.query("22", 100, 100).unwrap().is_empty());
    }

    /// `tabix spans.tsv.gz 1:100-200` prints nothing, as `22:100-100` does, and
    /// only the index tells the two apart: the file names 21 and 22 (under the
    /// spellings a query resolves) and no other sequence.
    #[test]
    fn holds_chromosome_reads_the_index_names() {
        let ann = open(fixture("spans.tsv.gz"), Some(2));
        assert!(ann.query("1", 100, 200).unwrap().is_empty());
        assert!(ann.holds_chromosome("21"));
        assert!(ann.holds_chromosome("chr21"));
        assert!(ann.holds_chromosome("22"));
        assert!(!ann.holds_chromosome("1"));
        assert!(!ann.holds_chromosome("chr1"));
    }

    /// With only `<file>.csi` beside the data file, the index is found and
    /// answers as `tabix` does with that index: `tabix spans.tsv.gz 21:200-210`
    /// and `tabix blocks.tsv.gz 21:5033779-5033793` print the lines below.
    #[test]
    fn csi_index_is_found_beside_tbi() {
        let dir = tempfile::tempdir().unwrap();

        let spans = fixture_with_index(dir.path(), "spans.tsv.gz", "csi");
        assert_eq!(
            find_index_path(&spans).unwrap(),
            dir.path().join("spans.tsv.gz.csi")
        );
        assert_eq!(indexed_start_column(&spans).unwrap(), Some(1));
        let ann = open(spans, Some(2));
        assert_eq!(
            lines(&ann.query("21", 200, 210).unwrap()),
            [
                "21\t150\t260\tspan150_260",
                "21\t180\t320\tspan180_320",
                "21\t200\t200\tp200",
            ]
        );

        let blocks = fixture_with_index(dir.path(), "blocks.tsv.gz", "csi");
        let ann = open(blocks, None);
        assert_eq!(
            lines(&ann.query("21", 5033779, 5033793).unwrap()),
            [
                "21\t5033779\tC\tG\t0.843",
                "21\t5033786\tG\tT\t0.762",
                "21\t5033793\tT\tA\t0.681",
            ]
        );
        assert_eq!(ann.query("21", 5010000, 5033793).unwrap().len(), 3400);
    }

    /// The committed fixture carries both indexes; `.csi` is the one opened, as
    /// htslib opens it (`tabix` reads `<file>.csi` before `<file>.tbi`), so a
    /// `.tbi` left beside a later `tabix -C` index is not the one read.
    #[test]
    fn csi_preferred_when_both_exist() {
        let data = fixture("spans.tsv.gz");
        assert!(data.with_file_name("spans.tsv.gz.tbi").exists());
        assert_eq!(
            find_index_path(&data).unwrap(),
            data.with_file_name("spans.tsv.gz.csi")
        );

        let ann = open(data, Some(2));
        assert_eq!(
            lines(&ann.query("21", 100, 100).unwrap()),
            ["21\t100\t100\tp100"]
        );

        let orphan = tempfile::tempdir().unwrap();
        let no_index = orphan.path().join("spans.tsv.gz");
        std::fs::copy(fixture("spans.tsv.gz"), &no_index).unwrap();
        let path = no_index.display();
        assert_eq!(
            find_index_path(&no_index).unwrap_err().to_string(),
            format!(
                "plugin initialization failed: tabix index not found for {path}. \
                 Expected {path}.csi or {path}.tbi"
            )
        );
    }

    /// htslib also finds an index named after the data file's stem
    /// (`stem.tsv.tbi` beside `stem.tsv.gz`): `tabix stem.tsv.gz 21:100-100`
    /// prints `21 99 A` from such a pair, and only the `.tbi` is read.
    #[test]
    fn index_named_after_the_data_file_stem_is_found() {
        use crate::test_fixtures::{write_tabix_fixture, IndexSpec};

        let dir = tempfile::tempdir().unwrap();
        let lines_in = ["#chrom\tpos\tname", "21\t99\tA", "21\t100\tB", "21\t199\tC"];
        let data = write_tabix_fixture(dir.path(), "stem.tsv.gz", &lines_in, IndexSpec::standard());
        std::fs::rename(
            dir.path().join("stem.tsv.gz.tbi"),
            dir.path().join("stem.tsv.tbi"),
        )
        .unwrap();

        assert_eq!(
            find_index_path(&data).unwrap(),
            dir.path().join("stem.tsv.tbi")
        );
        let ann = TabixAnnotator::open(TabixConfig {
            zero_based: true,
            ..config(data, None)
        })
        .unwrap();
        assert_eq!(lines(&ann.query("21", 100, 100).unwrap()), ["21\t99\tA"]);
    }

    /// Ensembl VEP's tabix plugins read a table only when `<file>.tbi` sits
    /// beside it (`BaseVepTabixPlugin.pm`, `check_file`): a table indexed by
    /// `tabix -C` alone, or whose index is named on the file's stem, is
    /// refused at initialization naming the missing `.tbi`, where htslib, and
    /// so a `--custom` file, reads the index it finds.
    #[test]
    fn plugin_table_without_its_tbi_is_refused_naming_it() {
        use crate::test_fixtures::{write_tabix_fixture, IndexSpec};

        let dir = tempfile::tempdir().unwrap();
        let csi_only = fixture_with_index(dir.path(), "spans.tsv.gz", "csi");
        let refusal = |data: &Path| {
            TabixAnnotator::open_plugin_table(config(data.to_path_buf(), Some(2)))
                .err()
                .map(|e| e.to_string())
        };
        assert_eq!(
            refusal(&csi_only),
            Some(format!(
                "plugin initialization failed: tabix index {path}.tbi not found; a plugin \
                 data file needs its .tbi index beside it, so index it with tabix without -C",
                path = csi_only.display()
            ))
        );
        assert_eq!(
            lines(&open(csi_only, Some(2)).query("21", 100, 100).unwrap()),
            ["21\t100\t100\tp100"]
        );

        let lines_in = ["#chrom\tpos\tname", "21\t99\tA", "21\t100\tB"];
        let stem = write_tabix_fixture(dir.path(), "stem.tsv.gz", &lines_in, IndexSpec::standard());
        std::fs::rename(
            dir.path().join("stem.tsv.gz.tbi"),
            dir.path().join("stem.tsv.tbi"),
        )
        .unwrap();
        let message = refusal(&stem).unwrap();
        assert!(message.contains("stem.tsv.gz.tbi not found"), "{message}");
        assert!(TabixAnnotator::open(config(stem, Some(2))).is_ok());

        let unindexed = dir.path().join("unindexed.tsv.gz");
        std::fs::copy(fixture("spans.tsv.gz"), &unindexed).unwrap();
        let message = refusal(&unindexed).unwrap();
        assert!(
            message.contains("unindexed.tsv.gz.tbi not found"),
            "{message}"
        );

        let missing = dir.path().join("missing.tsv.gz");
        assert_eq!(
            refusal(&missing),
            Some(format!(
                "plugin initialization failed: data file {} not found",
                missing.display()
            ))
        );
    }

    /// With `<file>.tbi` beside the table the plugin opener reads the index
    /// htslib reads: `<file>.csi` when both are present, else the `.tbi`.
    #[test]
    fn plugin_table_with_its_tbi_opens_through_the_index_htslib_reads() {
        let dir = tempfile::tempdir().unwrap();
        let tbi_only = fixture_with_index(dir.path(), "spans.tsv.gz", "tbi");
        let ann = TabixAnnotator::open_plugin_table(config(tbi_only, Some(2))).unwrap();
        assert_eq!(ann.index_path, dir.path().join("spans.tsv.gz.tbi"));
        assert_eq!(
            lines(&ann.query("21", 100, 100).unwrap()),
            ["21\t100\t100\tp100"]
        );

        let both = fixture("spans.tsv.gz");
        let ann = TabixAnnotator::open_plugin_table(config(both.clone(), Some(2))).unwrap();
        assert_eq!(ann.index_path, both.with_file_name("spans.tsv.gz.csi"));
        assert_eq!(
            lines(&ann.query("21", 100, 100).unwrap()),
            ["21\t100\t100\tp100"]
        );
    }

    /// A record line is trimmed of its trailing whitespace, so a trailing cell
    /// that is empty or whitespace is not a column of the record, unless the
    /// reader keeps the whitespace before the line end, as Ensembl VEP's tabix
    /// iterator hands the line to a plugin: then every cell of the line is a
    /// column, through `query` and `query_batch` alike.
    #[test]
    fn trailing_whitespace_is_trimmed_unless_the_reader_keeps_it() {
        use crate::test_fixtures::{write_tabix_fixture, IndexSpec};

        let dir = tempfile::tempdir().unwrap();
        let lines_in = ["#chrom\tpos\tname\tnote", "21\t100\tA\t", "21\t101\tB\t  "];
        let data =
            write_tabix_fixture(dir.path(), "cells.tsv.gz", &lines_in, IndexSpec::standard());

        let trimmed = open(data.clone(), None);
        assert_eq!(
            lines(&trimmed.query("21", 100, 101).unwrap()),
            ["21\t100\tA", "21\t101\tB"]
        );
        let kept = open(data, None).keeping_trailing_whitespace();
        assert_eq!(
            lines(&kept.query("21", 100, 101).unwrap()),
            ["21\t100\tA\t", "21\t101\tB\t  "]
        );
        let batch = kept.query_batch(&[("21", 100, 101)]).unwrap();
        assert_eq!(
            lines(batch.lookup("21", 100, 101)),
            ["21\t100\tA\t", "21\t101\tB\t  "]
        );
    }

    /// A reader told to build a column from the line's bytes hands that cell
    /// to its decoder as the file holds it, `\r` trimmed, so an escape there can
    /// complete a raw first byte (`decode_type`: every `%XX` spelled as its
    /// byte, then the bytes read as text); every other cell, and every cell of
    /// a reader without the decoder, is the line's text read with U+FFFD for a
    /// byte that is not UTF-8, the line's trailing whitespace of any script and
    /// a cell's `\r` trimmed, through `query`, `query_windows`,
    /// `query_windows_parallel` and `query_batch` alike. A reader told two
    /// columns builds each from the bytes through its own decoder (the second
    /// here spelling a byte that is not UTF-8 as its escape) and leaves the
    /// rest text; a column told twice takes the later decoder.
    #[test]
    fn a_column_decoded_from_bytes_leaves_the_other_cells_as_text() {
        use crate::custom::gff_overlay::attributes_text;
        use crate::test_fixtures::{write_tabix_fixture, IndexSpec};
        use vep_core::regulatory_gff::decode_type;

        let lines_in: &[&[u8]] = &[
            b"#chrom\tpos\tkind\tnote",
            b"21\t100\tmix\xCA%80\tplain",
            b"21\t101\tmix%CA\x80\r\tcaf\xCA%80\r",
            b"21\t102\tcaf%FF\t\xFF\xC2\xA0 ",
            b"21\t103\t\xFFa%41\tz\xE3\x80\x80",
        ];
        let dir = tempfile::tempdir().unwrap();
        let data = write_tabix_fixture(dir.path(), "bytes.tsv.gz", lines_in, IndexSpec::standard());
        let plain = open(data.clone(), None);
        let from_bytes = open(data.clone(), None).decoding_column_from_bytes(2, decode_type);
        let expected_plain = [
            "21\t100\tmix\u{FFFD}%80\tplain",
            "21\t101\tmix%CA\u{FFFD}\tcaf\u{FFFD}%80",
            "21\t102\tcaf%FF\t\u{FFFD}",
            "21\t103\t\u{FFFD}a%41\tz",
        ];
        let expected_decoded = [
            "21\t100\tmix\u{280}\tplain",
            "21\t101\tmix\u{280}\tcaf\u{FFFD}%80",
            "21\t102\tcaf\u{FFFD}\t\u{FFFD}",
            "21\t103\t\u{FFFD}aA\tz",
        ];
        assert_eq!(lines(&plain.query("21", 100, 103).unwrap()), expected_plain);
        assert_eq!(
            lines(&from_bytes.query("21", 100, 103).unwrap()),
            expected_decoded
        );
        let two_columns = open(data, None)
            .decoding_column_from_bytes(3, decode_type)
            .decoding_column_from_bytes(2, decode_type)
            .decoding_column_from_bytes(3, attributes_text);
        assert_eq!(
            lines(&two_columns.query("21", 100, 103).unwrap()),
            [
                "21\t100\tmix\u{280}\tplain",
                "21\t101\tmix\u{280}\tcaf%CA%80",
                "21\t102\tcaf\u{FFFD}\t%FF",
                "21\t103\t\u{FFFD}aA\tz",
            ]
        );
        assert_eq!(
            lines(
                &from_bytes
                    .query_windows("21", &[(100, 101), (103, 103)])
                    .unwrap()
            ),
            [
                expected_decoded[0],
                expected_decoded[1],
                expected_decoded[3]
            ]
        );
        assert_eq!(
            lines(
                &from_bytes
                    .query_windows_parallel("21", &[(100, 101), (103, 103)])
                    .unwrap()
            ),
            [
                expected_decoded[0],
                expected_decoded[1],
                expected_decoded[3]
            ]
        );
        let batch = from_bytes.query_batch(&[("21", 100, 103)]).unwrap();
        assert_eq!(lines(batch.lookup("21", 100, 103)), expected_decoded);
    }

    /// A zero-based file whose index names one position column (`tabix -0 -s 1
    /// -b 2 -e 2`) matches on the shifted position whether the end column is
    /// given as that same column or left out: `tabix bed0.tsv.gz 21:100-100`
    /// prints `21 99 A`, 21:101-101 `21 100 B`, 21:200-200 `21 199 C`, 21:99-99
    /// nothing, and 21:1-1000 all three rows.
    #[test]
    fn zero_based_point_column_matches_on_the_shifted_position() {
        use crate::test_fixtures::{write_tabix_fixture, IndexSpec};

        let dir = tempfile::tempdir().unwrap();
        let lines_in = ["#chrom\tpos\tname", "21\t99\tA", "21\t100\tB", "21\t199\tC"];
        let data = write_tabix_fixture(dir.path(), "bed0.tsv.gz", &lines_in, IndexSpec::standard());

        for end_col in [Some(1), None] {
            let ann = TabixAnnotator::open(TabixConfig {
                zero_based: true,
                ..config(data.clone(), end_col)
            })
            .unwrap();
            assert_eq!(lines(&ann.query("21", 100, 100).unwrap()), ["21\t99\tA"]);
            assert_eq!(lines(&ann.query("21", 101, 101).unwrap()), ["21\t100\tB"]);
            assert_eq!(lines(&ann.query("21", 200, 200).unwrap()), ["21\t199\tC"]);
            assert!(ann.query("21", 99, 99).unwrap().is_empty());
            assert_eq!(ann.query("21", 1, 1000).unwrap().len(), 3);
            let batch = ann.query_batch(&[("21", 100, 100)]).unwrap();
            assert_eq!(lines(batch.lookup("21", 100, 100)), ["21\t99\tA"]);
        }
    }

    /// A start cell with text after its digits is read to the digits, as
    /// htslib's `strtol` reads it, so `tabix` indexes and prints the row at
    /// that position (`tabix -s1 -b2 -e2` on this file prints `21 100x B` and
    /// `21 100.5 C` for `21:100-100`); a cell no digit leads is no record. The
    /// record keeps the cell as written for a module's own reading of it.
    #[test]
    fn a_start_cell_is_read_to_its_leading_integer() {
        use crate::test_fixtures::{write_tabix_fixture, IndexSpec};

        let dir = tempfile::tempdir().unwrap();
        let lines_in = [
            "#chrom\tpos\tname",
            "21\t99\tA",
            "21\t100x\tB",
            "21\t100.5\tC",
            "21\t 101\tD",
            "21\t102\tE",
        ];
        let data = write_tabix_fixture(
            dir.path(),
            "prefix.tsv.gz",
            &lines_in,
            IndexSpec::standard(),
        );
        let ann = open(data, None);
        let at_100 = ann.query("21", 100, 100).unwrap();
        assert_eq!(lines(&at_100), ["21\t100x\tB", "21\t100.5\tC"]);
        let record = &at_100[0];
        assert_eq!(
            (record.start, record.end, record.columns[1].as_str()),
            (100, 100, "100x")
        );
        assert_eq!(lines(&ann.query("21", 101, 101).unwrap()), ["21\t 101\tD"]);
        assert_eq!(ann.line_start("21\tx100\tF"), None);
        assert_eq!(ann.line_start("21\t+100\tF"), Some(100));
        assert_eq!(ann.line_start("21\t\tF"), None);
        assert_eq!(leading_integer("99999999999999999999"), None);
    }

    /// The one-pass read gives what trimming, stripping one `+` and parsing
    /// the leading digits give, at the integer range's edge too.
    #[test]
    fn the_leading_integer_matches_the_trim_strip_parse_reading() {
        let reference = |cell: &str| -> Option<u64> {
            let cell = cell.trim_start_matches([' ', '\t', '\n', '\x0b', '\x0c', '\r']);
            let digits = cell.strip_prefix('+').unwrap_or(cell);
            let len = digits.bytes().take_while(u8::is_ascii_digit).count();
            digits[..len].parse().ok()
        };
        for cell in [
            "",
            "0",
            "007",
            "100",
            "100x",
            "100.5",
            " \t\n\x0b\x0c\r42",
            "+5",
            "++5",
            "+",
            "-5",
            " +7 8",
            "x1",
            "1é",
            "é1",
            "\u{a0}9",
            "18446744073709551615",
            "18446744073709551616",
            "99999999999999999999",
            "000000000000000000000001",
        ] {
            assert_eq!(leading_integer(cell), reference(cell), "{cell:?}");
        }
    }

    /// A row whose start cell a minus sign leads is no record by default, the
    /// reading every plugin's table gets. Under
    /// [`TabixAnnotator::reading_rows_as_tabix_indexes_them`] it is one that
    /// starts where a cell of `0` starts a row, at 0 or, zero-based, at 1, as
    /// `tabix` indexes it at the first base (htslib 1.9 `tbx.c:99`): every
    /// range from there to its end returns it, in the file's order, and the
    /// record keeps the cell as written for its number, digits past the
    /// integer range included. A `-` no digit follows leads no number for
    /// either reader.
    #[test]
    fn a_start_below_zero_is_a_record_only_for_a_reader_that_keeps_it() {
        use crate::test_fixtures::{write_tabix_fixture, IndexSpec};

        let dir = tempfile::tempdir().unwrap();
        let data = write_tabix_fixture(
            dir.path(),
            "below.tsv.gz",
            &[
                "21\t-5\t300\tbelow",
                "21\t-3x\t120\tbelow_too",
                "21\t100\t100\tp100",
                "21\t200\t260\tspan",
            ],
            IndexSpec::standard().with_span_cols(1, 2, 3),
        );
        let dropping = open(data.clone(), Some(2));
        assert!(dropping.query("21", 1, 1).unwrap().is_empty());
        assert_eq!(
            lines(&dropping.query("21", 100, 100).unwrap()),
            ["21\t100\t100\tp100"]
        );
        assert_eq!(dropping.line_start("21\t-5\t300"), None);

        let keeping = open(data.clone(), Some(2)).reading_rows_as_tabix_indexes_them();
        let at_first_base = keeping.query("21", 1, 1).unwrap();
        assert_eq!(
            lines(&at_first_base),
            ["21\t-5\t300\tbelow", "21\t-3x\t120\tbelow_too"]
        );
        let record = &at_first_base[0];
        assert_eq!(
            (record.start, record.end, record.columns[1].as_str()),
            (0, 300, "-5")
        );
        assert_eq!(
            lines(&keeping.query("21", 100, 100).unwrap()),
            [
                "21\t-5\t300\tbelow",
                "21\t-3x\t120\tbelow_too",
                "21\t100\t100\tp100"
            ]
        );
        assert_eq!(
            lines(&keeping.query("21", 121, 150).unwrap()),
            ["21\t-5\t300\tbelow"]
        );
        assert!(keeping.query("21", 301, 310).unwrap().is_empty());
        let batch = keeping
            .query_batch(&[("21", 250, 250), ("21", 110, 110)])
            .unwrap();
        assert_eq!(
            lines(batch.lookup("21", 110, 110)),
            ["21\t-5\t300\tbelow", "21\t-3x\t120\tbelow_too"]
        );
        assert_eq!(
            lines(batch.lookup("21", 250, 250)),
            ["21\t-5\t300\tbelow", "21\t200\t260\tspan"]
        );
        for cell in ["-5", " -5", "-0", "-5x", "-1e2", "-9223372036854775809"] {
            assert_eq!(keeping.line_start(&format!("21\t{cell}\t300")), Some(0));
            assert_eq!(
                keeping.line_start_bytes(format!("21\t{cell}\t300\n").as_bytes()),
                Some(0)
            );
        }
        for cell in ["-", "-x", "- 5", "--5", "+-5", "-+5"] {
            assert_eq!(keeping.line_start(&format!("21\t{cell}\t300")), None);
        }

        let zero_based = TabixAnnotator::open(TabixConfig {
            zero_based: true,
            ..config(data, Some(2))
        })
        .unwrap()
        .reading_rows_as_tabix_indexes_them();
        let record = &zero_based.query("21", 1, 1).unwrap()[0];
        assert_eq!((record.start, record.columns[1].as_str()), (1, "-5"));
    }

    /// A row whose generic end cell no number leads, or a minus sign leads,
    /// ends at its start by default, the reading every plugin's table gets.
    /// Under [`TabixAnnotator::reading_rows_as_tabix_indexes_them`] it is no
    /// record, as the index build of `tabix` fails the line (htslib 1.9
    /// `tbx.c:105-106`, `:142`), the rows around it are read as they are by
    /// default, and end digits past the range end a row at the last position.
    #[test]
    fn a_row_whose_end_tabix_fails_is_a_record_only_for_a_reader_that_falls_back() {
        use crate::test_fixtures::{write_tabix_fixture, IndexSpec};

        let dir = tempfile::tempdir().unwrap();
        let data = write_tabix_fixture(
            dir.path(),
            "ends.tsv.gz",
            &[
                "21\t50\t60\tbefore",
                "21\t100\txyz\tno_number",
                "21\t100\t-9\tminus",
                "21\t100\t\tempty",
                "21\t100\t+300\tplus",
                "21\t100\t99999999999999999999\tpast",
                "21\t120\t130\tafter",
            ],
            IndexSpec::standard().with_span_cols(1, 2, 3),
        );
        let spans = |records: &[TabixRecord]| -> Vec<(String, u64, u64)> {
            records
                .iter()
                .map(|record| (record.columns[3].clone(), record.start, record.end))
                .collect()
        };
        let named = |rows: &[(&str, u64, u64)]| -> Vec<(String, u64, u64)> {
            rows.iter()
                .map(|(name, start, end)| (name.to_string(), *start, *end))
                .collect()
        };

        let falling_back = open(data.clone(), Some(2));
        assert_eq!(
            spans(&falling_back.query("21", 100, 100).unwrap()),
            named(&[
                ("no_number", 100, 100),
                ("minus", 100, 100),
                ("empty", 100, 100),
                ("plus", 100, 300),
                ("past", 100, 100),
            ])
        );

        let as_tabix = open(data, Some(2)).reading_rows_as_tabix_indexes_them();
        assert_eq!(
            spans(&as_tabix.query("21", 100, 100).unwrap()),
            named(&[("plus", 100, 300), ("past", 100, u64::MAX)])
        );
        assert_eq!(
            spans(&as_tabix.query("21", 55, 125).unwrap()),
            named(&[
                ("before", 50, 60),
                ("plus", 100, 300),
                ("past", 100, u64::MAX),
                ("after", 120, 130),
            ])
        );
    }

    /// A minus sign leads a number where a digit follows it, after any blank
    /// and whatever follows the digit, however many digits there are.
    #[test]
    fn a_minus_sign_leads_a_number_where_a_digit_follows_it() {
        for cell in [
            "-5",
            " -5",
            "\x0b-5",
            "-5x",
            "-5.9",
            "-1e2",
            "-0",
            "-0x1A",
            "-9223372036854775809",
        ] {
            assert!(minus_leads_a_number(cell.as_bytes()), "{cell:?}");
        }
        for cell in [
            "", "5", "+5", "-", "-x", "-.5", "- 5", "--5", "+-5", "-+5", "x-5",
        ] {
            assert!(!minus_leads_a_number(cell.as_bytes()), "{cell:?}");
        }
    }

    /// `record_end` reads a generic end cell to its leading integer, as the
    /// generic preset of `tabix` reads it (`300x` is 300); under the VCF preset,
    /// the configuration naming a `ref_col`, it takes the INFO column's `END` at
    /// or past the start, blanks before the value skipped (`END= 101`), and
    /// never reads the column as a number (an INFO opening with the digit-led
    /// key `1000G`, or that key alone, is no end), falling back on the
    /// reference allele's span from the start, one base for an empty or missing
    /// reference cell; without an end column the row ends at its start.
    #[test]
    fn record_end_reads_the_end_cell_as_tabix_does() {
        let cells =
            |texts: &[&str]| -> Vec<String> { texts.iter().map(|t| t.to_string()).collect() };
        let generic = config(PathBuf::from("rows.tsv.gz"), Some(2));
        assert_eq!(generic.record_end(100, &cells(&["21", "100", "300"])), 300);
        assert_eq!(generic.record_end(100, &cells(&["21", "100", "300x"])), 300);
        assert_eq!(generic.record_end(100, &cells(&["21", "100", " 300"])), 300);
        assert_eq!(generic.record_end(100, &cells(&["21", "100", "x"])), 100);
        assert_eq!(generic.record_end(100, &cells(&["21", "100"])), 100);
        let vcf = TabixConfig {
            end_col: Some(7),
            ref_col: Some(3),
            ..generic.clone()
        };
        let row = |info: &str| cells(&["21", "100", ".", "ACGT", "A", ".", ".", info]);
        assert_eq!(vcf.record_end(100, &row("END=101")), 101);
        assert_eq!(vcf.record_end(100, &row("END= 101")), 101);
        assert_eq!(vcf.record_end(100, &row("END=500;SVTYPE=DEL")), 500);
        assert_eq!(vcf.record_end(100, &row("1000G;END=300")), 300);
        assert_eq!(vcf.record_end(100, &row("1000G")), 103);
        assert_eq!(vcf.record_end(100, &row("END=50")), 103);
        assert_eq!(vcf.record_end(100, &row("DP=3")), 103);
        assert_eq!(
            vcf.record_end(100, &cells(&["21", "100", ".", "ACGT"])),
            103
        );
        assert_eq!(vcf.record_end(100, &cells(&["21", "100", "."])), 100);
        assert_eq!(
            vcf.record_end(100, &cells(&["21", "100", ".", "", "A", ".", ".", "DP=3"])),
            100
        );
        let point = TabixConfig {
            end_col: None,
            ..generic
        };
        assert_eq!(point.record_end(100, &cells(&["21", "100", "300"])), 100);
    }

    /// A row whose start column is the `u64` maximum. Zero-based, it has no
    /// one-based start, so a query over the file prints the rows before it and
    /// never a row at position 0, the start's sum modulo 2^64; one-based, with
    /// a four-base REF and an end column naming no end, its end saturates at
    /// the maximum.
    #[test]
    fn start_at_the_u64_maximum_is_skipped_zero_based_and_its_end_saturates_one_based() {
        use crate::test_fixtures::{write_tabix_fixture, IndexSpec};

        let dir = tempfile::tempdir().unwrap();
        let max_row = format!("21\t{}\tACGT\tDP=3", u64::MAX);
        let lines_in = [
            "#chrom\tpos\tref\tinfo",
            "21\t99\tA\tDP=1",
            "21\t100\tACGT\tDP=2",
            max_row.as_str(),
        ];
        let data = write_tabix_fixture(dir.path(), "max.tsv.gz", &lines_in, IndexSpec::standard());

        let zero_based = TabixAnnotator::open(TabixConfig {
            zero_based: true,
            ..config(data.clone(), None)
        })
        .unwrap();
        let before_it = ["21\t99\tA\tDP=1", "21\t100\tACGT\tDP=2"];
        assert_eq!(lines(&zero_based.query("21", 0, 1000).unwrap()), before_it);
        assert_eq!(
            lines(&zero_based.query_windows("21", &[(0, 1000)]).unwrap()),
            before_it
        );
        assert_eq!(zero_based.line_start(&max_row), None);
        assert!(zero_based
            .parse_line(&max_row, max_row.as_bytes())
            .is_none());

        let one_based = TabixAnnotator::open(TabixConfig {
            ref_col: Some(2),
            ..config(data, Some(3))
        })
        .unwrap();
        let record = one_based.parse_line(&max_row, max_row.as_bytes()).unwrap();
        assert_eq!((record.start, record.end), (u64::MAX, u64::MAX));
    }

    /// A `.csi` written without the tabix header (the shape an index of a BCF
    /// has) names no chromosome, so every query through it would return
    /// nothing; opening the file is refused instead.
    #[test]
    fn csi_without_a_tabix_header_is_refused() {
        let dir = tempfile::tempdir().unwrap();
        let data = fixture_with_index(dir.path(), "spans.tsv.gz", "csi");
        let csi = dir.path().join("spans.tsv.gz.csi");
        noodles::csi::fs::write(&csi, &noodles::csi::Index::default()).unwrap();

        let err = match TabixAnnotator::open(config(data, Some(2))) {
            Ok(_) => panic!("a header-less index must be refused"),
            Err(e) => e.to_string(),
        };
        assert_eq!(
            err,
            format!(
                "plugin initialization failed: index {} carries no tabix header, so its \
                 records cannot be mapped to chromosomes; index the file with tabix",
                csi.display()
            )
        );
    }

    /// Write `lines_in` as one bgzf block with a `.tbi` whose one bin holds one
    /// chunk per entry of `chunks_in` (a range of line indexes and the
    /// compressed offset the chunk names as its block; the data's one block
    /// sits at 0), the shape a span-indexed file's bins give a query: several
    /// chunks apart in the file.
    fn write_multi_chunk_fixture(
        dir: &Path,
        lines_in: &[&str],
        chunks_in: &[(std::ops::Range<usize>, u64)],
    ) -> PathBuf {
        use noodles::csi::binning_index::index::reference_sequence::bin::Chunk;
        use std::io::Write;

        let data_path = dir.join("chunks.tsv.gz");
        let body: String = lines_in.iter().map(|l| format!("{l}\n")).collect();
        let mut writer = bgzf::io::Writer::new(std::fs::File::create(&data_path).unwrap());
        writer.write_all(body.as_bytes()).unwrap();
        writer.try_finish().unwrap();

        let mut line_offsets = vec![0usize];
        for line in lines_in {
            line_offsets.push(line_offsets.last().unwrap() + line.len() + 1);
        }
        let position = |block_offset: u64, offset: usize| {
            bgzf::VirtualPosition::try_from((block_offset, u16::try_from(offset).unwrap())).unwrap()
        };
        let chunks: Vec<Chunk> = chunks_in
            .iter()
            .map(|(range, block_offset)| {
                Chunk::new(
                    position(*block_offset, line_offsets[range.start]),
                    position(*block_offset, line_offsets[range.end]),
                )
            })
            .collect();

        write_tbi(&data_path, chunks);
        data_path
    }

    /// Write `<data_path>.tbi` for a span-indexed file of chromosome 21 whose
    /// one bin holds `chunks`.
    fn write_tbi(data_path: &Path, chunks: Vec<Chunk>) {
        let first = chunks[0].start();
        write_tbi_bins(data_path, vec![(0, chunks)], vec![first]);
    }

    /// Write `<data_path>.tbi` for a span-indexed file of chromosome 21 with
    /// `bins` (bin number, its chunks) and `linear` the least offset of each
    /// 16 kb tile from the first.
    fn write_tbi_bins(
        data_path: &Path,
        bins: Vec<(usize, Vec<Chunk>)>,
        linear: Vec<bgzf::VirtualPosition>,
    ) {
        use noodles::csi::binning_index::index::header;
        use noodles::csi::binning_index::index::reference_sequence::index::LinearIndex;
        use noodles::csi::binning_index::index::reference_sequence::Bin;
        use noodles::csi::binning_index::index::ReferenceSequence;

        let bins = bins
            .into_iter()
            .map(|(number, chunks)| (number, Bin::new(chunks)))
            .collect();
        let reference = ReferenceSequence::<LinearIndex>::new(bins, linear, None);
        let header = header::Builder::default()
            .set_reference_sequence_name_index(0)
            .set_start_position_index(1)
            .set_end_position_index(Some(2))
            .set_reference_sequence_names(["21".as_bytes().into()].into_iter().collect())
            .build();
        let index = tabix::Index::builder()
            .set_header(header)
            .set_reference_sequences(vec![reference])
            .build();
        tabix::fs::write(format!("{}.tbi", data_path.display()), &index).unwrap();
    }

    /// A chunk that ends 7 bytes short of a buffered read's 8,192-byte fill
    /// (817 lines of 10 bytes and one of 15 after the header) is followed by
    /// lines at 20005: a read that fills past the chunk's end cuts the first of
    /// them to `21\t2000`, a fragment that parses as a record inside a wide
    /// query, so `tabix` would print 818 lines and the engine 819.
    #[test]
    fn fragment_of_a_line_cut_at_a_buffer_boundary_is_not_a_record() {
        let dir = tempfile::tempdir().unwrap();
        let mut rows: Vec<String> = vec!["#chrom\tpos\tname".to_string()];
        rows.extend((1000..1817).map(|pos| format!("21\t{pos}\tX")));
        rows.push("21\t1817\tpadded".to_string());
        rows.extend((20005..20045).map(|pos| format!("21\t{pos}\tX")));
        let lines_in: Vec<&str> = rows.iter().map(String::as_str).collect();
        assert_eq!(
            lines_in[1..819].iter().map(|l| l.len() + 1).sum::<usize>(),
            8185
        );
        let data = write_multi_chunk_fixture(dir.path(), &lines_in, &[(1..819, 0)]);
        let ann = open(data, Some(1));

        let found = ann.query("21", 1, 16384).unwrap();
        assert_eq!(found.len(), 818);
        assert!(found
            .iter()
            .all(|r| r.columns.len() == 3 && (1000..=1817).contains(&r.start)));
    }

    /// An index built for another file names offsets its blocks do not hold;
    /// the query is refused with both files named instead of reading past the
    /// block. A chunk whose offset the block does hold is read as usual.
    #[test]
    fn index_of_another_file_is_an_error() {
        let dir = tempfile::tempdir().unwrap();
        let data = dir.path().join("blocks.tsv.gz");
        std::fs::copy(fixture("spans.tsv.gz"), &data).unwrap();
        std::fs::copy(
            fixture("blocks.tsv.gz.tbi"),
            dir.path().join("blocks.tsv.gz.tbi"),
        )
        .unwrap();
        let ann = open(data.clone(), None);

        assert!(ann.query("21", 5010000, 5010007).unwrap().is_empty());
        let err = match ann.query("21", 5033779, 5033793) {
            Ok(_) => panic!("an offset past the block must be refused"),
            Err(e) => e.to_string(),
        };
        let path = data.display();
        assert_eq!(
            err,
            format!(
                "plugin execution failed: index {path}.tbi does not describe {path}: no block \
                 at offset 0 holds byte 59707"
            )
        );
    }

    /// An index whose chunk begins past the end of the data file reaches no
    /// block; a chunk begins at a record, so the pair is refused rather than
    /// answered with nothing. The seek past the end leaves the block read for
    /// an earlier chunk in place, so a second chunk past the end is likewise
    /// refused, not read again from that block.
    #[test]
    fn index_reaching_past_the_end_of_the_data_file_is_an_error() {
        let dir = tempfile::tempdir().unwrap();
        let lines_in = ["#chrom\tstart\tend\tname", "21\t100\t100\tp100"];
        let past_the_end = 1_000_000;
        let refused = |data: &Path| {
            let ann = open(data.to_path_buf(), Some(2));
            let err = match ann.query("21", 100, 100) {
                Ok(_) => panic!("a chunk past the end of the file must be refused"),
                Err(e) => e.to_string(),
            };
            let path = data.display();
            assert_eq!(
                err,
                format!(
                    "plugin execution failed: index {path}.tbi does not describe {path}: no \
                     block at offset {past_the_end} holds byte 0"
                )
            );
        };

        let first_chunk_past_the_end =
            write_multi_chunk_fixture(dir.path(), &lines_in, &[(0..2, past_the_end)]);
        refused(&first_chunk_past_the_end);

        let other_dir = tempfile::tempdir().unwrap();
        let second_chunk_past_the_end = write_multi_chunk_fixture(
            other_dir.path(),
            &lines_in,
            &[(0..2, 0), (0..2, past_the_end)],
        );
        refused(&second_chunk_past_the_end);
    }

    /// Writes `decompressed` as a BGZF stream at `path`.
    fn write_bgzf(path: &Path, decompressed: &[u8]) {
        let mut writer = bgzf::io::Writer::new(std::fs::File::create(path).unwrap());
        writer.write_all(decompressed).unwrap();
        writer.try_finish().unwrap();
    }

    /// The decompressed bytes of a `.tbi` up to its first reference's bin
    /// count: a header with the format and columns of `spans.tsv.gz.tbi` and
    /// one reference, `21`, then `n_bin`.
    fn tbi_head(n_bin: i32) -> Vec<u8> {
        let mut bytes = b"TBI\x01".to_vec();
        for value in [1i32, 0, 1, 2, 3, i32::from(b'#'), 0, 3] {
            bytes.extend_from_slice(&value.to_le_bytes());
        }
        bytes.extend_from_slice(b"21\0");
        bytes.extend_from_slice(&n_bin.to_le_bytes());
        bytes
    }

    /// An index whose bin, interval, chunk or reference count claims more
    /// entries than the bytes after it can hold is refused when the file is
    /// opened, naming the count, before the index reader allocates for it; so
    /// is a negative count, a name block running past the end, a `.csi` with
    /// the same shape, and an index decompressing past the size cap. An index
    /// whose counts fit opens and answers queries.
    #[test]
    fn index_counts_are_checked_against_its_size() {
        let dir = tempfile::tempdir().unwrap();
        let data = fixture_with_index(dir.path(), "spans.tsv.gz", "tbi");
        let tbi_path = dir.path().join("spans.tsv.gz.tbi");
        let refused = |index_path: &Path, decompressed: &[u8], why: &str| {
            write_bgzf(index_path, decompressed);
            let error = TabixAnnotator::open(config(data.clone(), Some(2)))
                .err()
                .map(|e| e.to_string())
                .unwrap_or_else(|| panic!("an index with {why} is refused"));
            assert_eq!(
                error,
                format!(
                    "plugin initialization failed: tabix index {} is malformed: {why}",
                    index_path.display()
                )
            );
        };
        let mut many_bins = tbi_head(i32::MAX);
        many_bins.extend_from_slice(&[0; 4]);
        refused(
            &tbi_path,
            &many_bins,
            "n_bin is 2147483647, more entries than the 4 bytes left in the index can hold",
        );
        let mut negative_bins = tbi_head(-1);
        negative_bins.extend_from_slice(&[0; 4]);
        refused(&tbi_path, &negative_bins, "n_bin is -1");
        let mut many_chunks = tbi_head(1);
        many_chunks.extend_from_slice(&4681u32.to_le_bytes());
        many_chunks.extend_from_slice(&i32::MAX.to_le_bytes());
        refused(
            &tbi_path,
            &many_chunks,
            "n_chunk is 2147483647, more entries than the 0 bytes left in the index can hold",
        );
        let mut many_intervals = tbi_head(0);
        many_intervals.extend_from_slice(&1_000_000i32.to_le_bytes());
        many_intervals.extend_from_slice(&[0; 8]);
        refused(
            &tbi_path,
            &many_intervals,
            "n_intv is 1000000, more entries than the 8 bytes left in the index can hold",
        );
        let mut many_references = tbi_head(0);
        many_references[4..8].copy_from_slice(&i32::MAX.to_le_bytes());
        refused(
            &tbi_path,
            &many_references,
            "n_ref is 2147483647, more entries than the 4 bytes left in the index can hold",
        );
        let mut long_names = tbi_head(0);
        long_names[32..36].copy_from_slice(&1_000i32.to_le_bytes());
        refused(&tbi_path, &long_names, "the index ends inside its names");
        refused(
            &tbi_path,
            &tbi_head(0)[..39],
            "n_ref is 1, more entries than the 0 bytes left in the index can hold",
        );
        let csi_path = dir.path().join("spans.tsv.gz.csi");
        let mut csi = b"CSI\x01".to_vec();
        for value in [14i32, 5, 0, 1, i32::MAX] {
            csi.extend_from_slice(&value.to_le_bytes());
        }
        refused(
            &csi_path,
            &csi,
            "n_bin is 2147483647, more entries than the 0 bytes left in the index can hold",
        );
        std::fs::remove_file(&csi_path).unwrap();
        {
            let mut writer = bgzf::io::Writer::new(std::fs::File::create(&tbi_path).unwrap());
            let block = vec![0u8; 1 << 16];
            for _ in 0..(MAX_INDEX_BYTES >> 16) + 1 {
                writer.write_all(&block).unwrap();
            }
            writer.try_finish().unwrap();
        }
        let error = TabixAnnotator::open(config(data.clone(), Some(2)))
            .err()
            .map(|e| e.to_string())
            .expect("an oversize index is refused");
        assert_eq!(
            error,
            format!(
                "plugin initialization failed: tabix index {} is malformed: it decompresses to \
                 more than {MAX_INDEX_BYTES} bytes",
                tbi_path.display()
            )
        );
        std::fs::copy(fixture("spans.tsv.gz.tbi"), &tbi_path).unwrap();
        let records = open(data, Some(2)).query("21", 100, 100).unwrap();
        assert!(!records.is_empty());
    }

    /// A data line longer than the cap is refused where it is met: by the
    /// header read when the file is opened, and by a query naming the line's
    /// block offset when it sits past the header.
    #[test]
    fn data_line_past_the_cap_is_refused() {
        use noodles::csi::binning_index::index::header;
        use noodles::csi::binning_index::index::reference_sequence::bin::Chunk;
        use noodles::csi::binning_index::index::reference_sequence::index::LinearIndex;
        use noodles::csi::binning_index::index::reference_sequence::Bin;
        use noodles::csi::binning_index::index::ReferenceSequence;
        let dir = tempfile::tempdir().unwrap();
        let data = dir.path().join("long.tsv.gz");
        // The header read when the file is opened stops at the first data line,
        // so the long line is the second one, 35 bytes in.
        let mut body = b"#chrom\tstart\tend\tname\n21\t50\t50\tp50\n21\t100\t100\tp100\t".to_vec();
        body.extend(std::iter::repeat_n(b'x', MAX_LINE_BYTES));
        body.push(b'\n');
        write_bgzf(&data, &body);
        let position = |offset: u64| {
            bgzf::VirtualPosition::try_from((0u64, u16::try_from(offset).unwrap())).unwrap()
        };
        let chunk = Chunk::new(position(35), position(60));
        let mut bins = indexmap::IndexMap::new();
        bins.insert(4681, Bin::new(vec![chunk]));
        let reference = ReferenceSequence::<LinearIndex>::new(bins, vec![chunk.start()], None);
        let header = header::Builder::default()
            .set_reference_sequence_name_index(0)
            .set_start_position_index(1)
            .set_end_position_index(Some(2))
            .set_reference_sequence_names(["21".as_bytes().into()].into_iter().collect())
            .build();
        let index = tabix::Index::builder()
            .set_header(header)
            .set_reference_sequences(vec![reference])
            .build();
        tabix::fs::write(format!("{}.tbi", data.display()), &index).unwrap();
        let error = open(data.clone(), Some(2))
            .query("21", 100, 100)
            .err()
            .map(|e| e.to_string())
            .expect("the long line is refused");
        assert_eq!(
            error,
            format!(
                "plugin execution failed: {}: the line at block offset 0 byte 35 is longer than \
                 the {MAX_LINE_BYTES}-byte limit for one line",
                data.display()
            )
        );

        let mut header_only = Vec::new();
        header_only.extend(std::iter::repeat_n(b'#', MAX_LINE_BYTES + 1));
        header_only.push(b'\n');
        write_bgzf(&data, &header_only);
        let error = TabixAnnotator::open(config(data.clone(), Some(2)))
            .err()
            .map(|e| e.to_string())
            .expect("the long header line is refused");
        assert_eq!(
            error,
            format!(
                "plugin initialization failed: {}: line 1 is longer than the \
                 {MAX_LINE_BYTES}-byte limit for one line",
                data.display()
            )
        );
    }

    /// `new` strips `\n` or `\r\n` as `BufRead::lines` does; `chomped` strips
    /// the `\n` alone, as Perl's `chomp` does, and keeps the `\r`.
    #[test]
    fn bounded_lines_strip_the_line_end_or_the_newline_alone() {
        let path = Path::new("scores.txt");
        let text = b"a\tb\r\nc\r\nd\n\r\ne";
        let lines: Vec<Vec<u8>> = BoundedLines::new(&text[..], path)
            .collect::<Result<_, _>>()
            .unwrap();
        assert_eq!(lines, [&b"a\tb"[..], b"c", b"d", b"", b"e"]);
        let lines: Vec<Vec<u8>> = BoundedLines::chomped(&text[..], path)
            .collect::<Result<_, _>>()
            .unwrap();
        assert_eq!(lines, [&b"a\tb\r"[..], b"c\r", b"d", b"\r", b"e"]);
    }

    /// A line holding a byte that is not UTF-8 (Latin-1 `é`, 0xE9) is handed
    /// over as its bytes, as `<$fh>` hands it to an Ensembl VEP plugin, and the text
    /// made of it keeps every other byte, writing the one byte as U+FFFD;
    /// valid UTF-8 is kept as it stands.
    #[test]
    fn bounded_lines_hand_a_line_that_is_not_utf8_as_its_bytes() {
        let path = Path::new("scores.txt");
        let text = b"# caf\xE9\nSOD1\t0.44\xE9\tcaf\xC3\xA9\n";
        let lines: Vec<Vec<u8>> = BoundedLines::new(&text[..], path)
            .collect::<Result<_, _>>()
            .unwrap();
        assert_eq!(lines, [&b"# caf\xE9"[..], b"SOD1\t0.44\xE9\tcaf\xC3\xA9"]);
        let mut reused = BoundedLines::new(&text[..], path);
        assert_eq!(reused.next_line().unwrap().unwrap(), lines[0]);
        assert_eq!(reused.next_line().unwrap().unwrap(), lines[1]);
        assert!(reused.next_line().is_none());
        assert_eq!(lossy_text(lines[0].clone()), "# caf\u{FFFD}");
        assert_eq!(lossy_text(lines[1].clone()), "SOD1\t0.44\u{FFFD}\tcafé");
        assert_eq!(lossy_text(b"caf\xC3\xA9".to_vec()), "café");
    }

    /// The header readers read a bgzipped file whose preamble holds a byte that
    /// is not UTF-8 as `tabix -H` prints it: the last preamble line, the column
    /// names and the first data row's field are all read, the byte written as
    /// U+FFFD in the text they return.
    #[test]
    fn header_readers_read_a_preamble_that_is_not_utf8() {
        let dir = tempfile::tempdir().unwrap();
        let data = dir.path().join("synthetic_scores.tsv.gz");
        write_bgzf(
            &data,
            b"##CADD GRCh38-v1.7 made-up fixtur\xE9\n#Chrom\tPos\tRef\tAlt\tcaf\xE9\n21\t5\tA\tC\t0.5\xE9\n",
        );
        assert_eq!(
            last_preamble_line(&data).unwrap().as_deref(),
            Some("#Chrom\tPos\tRef\tAlt\tcaf\u{FFFD}")
        );
        assert_eq!(
            parse_header(&data, 1).unwrap().unwrap(),
            ["Chrom", "Pos", "Ref", "Alt", "caf\u{FFFD}"]
        );
        assert_eq!(
            first_data_row_field(&data, 4).unwrap().as_deref(),
            Some("0.5\u{FFFD}")
        );
    }

    /// The bare-header test reads the start cell as the record reader does, to
    /// its leading integer: a table with no header whose first row's start cell
    /// carries a fraction or a suffix has no header, and the reader returns the
    /// row at the integer `tabix` indexed it by, where a bare header row, whose
    /// start cell opens with no integer, is the header.
    #[test]
    fn a_bare_header_is_told_from_a_data_row_by_its_leading_integer() {
        use crate::test_fixtures::{write_tabix_fixture, IndexSpec};

        let dir = tempfile::tempdir().unwrap();
        let headerless = write_tabix_fixture(
            dir.path(),
            "headerless.tsv.gz",
            &["21\t100.5\tA\tC\t0.5", "21\t200x\tA\tG\t0.7"],
            IndexSpec::standard(),
        );
        assert_eq!(parse_header(&headerless, 1).unwrap(), None);
        let ann = open(headerless, None);
        assert!(ann.header().is_none());
        assert_eq!(
            lines(&ann.query("21", 100, 200).unwrap()),
            ["21\t100.5\tA\tC\t0.5", "21\t200x\tA\tG\t0.7"]
        );

        let bare = write_tabix_fixture(
            dir.path(),
            "bare.tsv.gz",
            &["chr\tpos\tref\talt\tscore", "21\t100.5\tA\tC\t0.5"],
            IndexSpec::standard().bare_header(),
        );
        assert_eq!(
            parse_header(&bare, 1).unwrap().unwrap(),
            ["chr", "pos", "ref", "alt", "score"]
        );
        let ann = open(bare, None);
        assert_eq!(
            ann.query("21", 100, 100).unwrap()[0].get("score"),
            Some("0.5")
        );
    }

    /// A headerless file whose first row's start cell a minus sign leads has
    /// no header under [`TabixAnnotator::reading_rows_as_tabix_indexes_them`],
    /// the reader that takes the row for a record, where a plugin's table
    /// reads the line as a bare header and drops the row. A bare header whose
    /// start cell leads no number, and a `#` header whatever that cell holds,
    /// stay the header for that reader too.
    #[test]
    fn a_headerless_files_minus_led_first_row_is_a_row() {
        use crate::test_fixtures::{write_tabix_fixture, IndexSpec};

        let dir = tempfile::tempdir().unwrap();
        let first_row = ["21", "-5", "300", "below"];
        let headerless = write_tabix_fixture(
            dir.path(),
            "headerless.tsv.gz",
            &["21\t-5\t300\tbelow", "21\t100\t100\tp100"],
            IndexSpec::standard().with_span_cols(1, 2, 3),
        );
        assert_eq!(parse_header(&headerless, 1).unwrap().unwrap(), first_row);
        let table = open(headerless.clone(), Some(2));
        assert_eq!(table.header().unwrap(), first_row);
        assert!(table.query("21", 1, 1).unwrap().is_empty());

        let as_tabix = open(headerless, Some(2)).reading_rows_as_tabix_indexes_them();
        assert!(as_tabix.header().is_none());
        let at_first_base = as_tabix.query("21", 1, 1).unwrap();
        assert_eq!(lines(&at_first_base), ["21\t-5\t300\tbelow"]);
        assert!(at_first_base[0].header.is_none());

        let bare = write_tabix_fixture(
            dir.path(),
            "bare.tsv.gz",
            &["chr\tstart\tend\tname", "21\t-5\t300\tbelow"],
            IndexSpec::standard().with_span_cols(1, 2, 3).bare_header(),
        );
        let as_tabix = open(bare, Some(2)).reading_rows_as_tabix_indexes_them();
        assert_eq!(as_tabix.header().unwrap(), ["chr", "start", "end", "name"]);
        assert_eq!(
            as_tabix.query("21", 1, 1).unwrap()[0].get("name"),
            Some("below")
        );

        let hashed = write_tabix_fixture(
            dir.path(),
            "hashed.tsv.gz",
            &["#chr\t-1\tend\tname", "21\t-5\t300\tbelow"],
            IndexSpec::standard().with_span_cols(1, 2, 3),
        );
        let as_tabix = open(hashed, Some(2)).reading_rows_as_tabix_indexes_them();
        assert_eq!(as_tabix.header().unwrap(), ["chr", "-1", "end", "name"]);
        assert_eq!(
            as_tabix.query("21", 1, 1).unwrap()[0].get("name"),
            Some("below")
        );
    }

    /// A line of exactly the cap is read whole, whether a line end or the end
    /// of the input closes it, and the line after it follows; one byte more is
    /// refused by its line number.
    #[test]
    fn bounded_lines_admit_a_line_of_exactly_the_cap() {
        let path = Path::new("catalogue.tsv");
        let mut text: Vec<u8> = std::iter::repeat_n(b'x', MAX_LINE_BYTES).collect();
        text.extend(b"\ny\n");
        let lines: Vec<Vec<u8>> = BoundedLines::new(&text[..], path)
            .collect::<Result<_, _>>()
            .unwrap();
        assert_eq!(lines.len(), 2);
        assert_eq!(lines[0].len(), MAX_LINE_BYTES);
        assert_eq!(lines[1], b"y");

        let lines: Vec<Vec<u8>> = BoundedLines::new(&text[..MAX_LINE_BYTES], path)
            .collect::<Result<_, _>>()
            .unwrap();
        assert_eq!(lines.len(), 1);
        assert_eq!(lines[0].len(), MAX_LINE_BYTES);

        let mut text: Vec<u8> = std::iter::repeat_n(b'x', MAX_LINE_BYTES + 1).collect();
        text.push(b'\n');
        let error = BoundedLines::new(&text[..], path)
            .next()
            .unwrap()
            .unwrap_err();
        assert_eq!(
            error.to_string(),
            format!(
                "plugin initialization failed: catalogue.tsv: line 1 is longer than the \
                 {MAX_LINE_BYTES}-byte limit for one line"
            )
        );
    }

    /// The one-pass sweep over a batch's windows answers exactly as the
    /// per-window query does: windows of one bin, a window straddling the
    /// 16 kb bin boundary and the bgzf block boundary, windows holding no
    /// record, and a window past the last record.
    #[test]
    fn query_windows_equals_the_per_window_query() {
        let dir = tempfile::tempdir().unwrap();
        let blocks = fixture_with_index(dir.path(), "blocks.tsv.gz", "csi");
        let ann = open(blocks, None);
        // Records sit at 5010000 + 7i; the 16 kb bin boundary at 5029888 falls
        // between the rows at 5029887 and 5029894, and the bgzf block boundary
        // falls at the row at 5031749.
        let mut windows: Vec<(u64, u64)> = Vec::new();
        for i in [
            0u64, 1, 2, 5, 6, 7, 100, 2840, 2841, 2842, 3105, 3106, 3107, 3399,
        ] {
            let start = 5_010_000 + 7 * i;
            windows.push((start - 1, start + 1));
        }
        windows.push((5_010_002, 5_010_005)); // between two records
        windows.push((5_029_885, 5_029_895)); // across the bin boundary
        windows.push((5_031_745, 5_031_752)); // across the block boundary
        windows.push((5_033_800, 5_033_900)); // past the last record
        windows.sort_unstable();
        // The sweep takes disjoint windows, as a caller merges them.
        let mut disjoint: Vec<(u64, u64)> = Vec::new();
        for (start, end) in windows {
            match disjoint.last_mut() {
                Some(last) if start <= last.1 => last.1 = last.1.max(end),
                _ => disjoint.push((start, end)),
            }
        }
        let windows = disjoint;
        let mut by_query: Vec<String> = Vec::new();
        for &(start, end) in &windows {
            by_query.extend(lines(&ann.query("21", start, end).unwrap()));
        }
        let by_sweep = lines(&ann.query_windows("21", &windows).unwrap());
        assert_eq!(by_sweep, by_query);
        assert!(by_sweep.iter().any(|l| l.starts_with("21\t5029887\t")));
        assert!(by_sweep.iter().any(|l| l.starts_with("21\t5029894\t")));
        assert!(by_sweep.iter().any(|l| l.starts_with("21\t5031749\t")));
        assert_eq!(
            by_sweep
                .iter()
                .filter(|l| l.starts_with("21\t5010000\t"))
                .count(),
            1
        );
        assert!(ann.query_windows("21", &[]).unwrap().is_empty());
        assert!(ann.query_windows("22", &windows).unwrap().is_empty());
    }

    /// The block-parallel read returns the rows `query_windows` returns, in its
    /// order: windows of one bin, a window across the 16 kb bin boundary, one
    /// across the bgzf block boundary (the row at 5031749 straddles it), windows
    /// holding no record, a window past the last record, single-base windows at
    /// every row, no window, and a chromosome the file lacks.
    #[test]
    fn query_windows_parallel_equals_query_windows() {
        let dir = tempfile::tempdir().unwrap();
        let blocks = fixture_with_index(dir.path(), "blocks.tsv.gz", "csi");
        let ann = open(blocks, None);
        let mut windows: Vec<(u64, u64)> = Vec::new();
        for i in [
            0u64, 1, 2, 5, 6, 7, 100, 2840, 2841, 2842, 3105, 3106, 3107, 3399,
        ] {
            let start = 5_010_000 + 7 * i;
            windows.push((start - 1, start + 1));
        }
        windows.push((5_010_002, 5_010_005));
        windows.push((5_029_885, 5_029_895));
        windows.push((5_031_745, 5_031_752));
        windows.push((5_033_800, 5_033_900));
        windows.sort_unstable();
        let mut disjoint: Vec<(u64, u64)> = Vec::new();
        for (start, end) in windows {
            match disjoint.last_mut() {
                Some(last) if start <= last.1 => last.1 = last.1.max(end),
                _ => disjoint.push((start, end)),
            }
        }
        let by_sweep = lines(&ann.query_windows("21", &disjoint).unwrap());
        let by_blocks = lines(&ann.query_windows_parallel("21", &disjoint).unwrap());
        assert_eq!(by_blocks, by_sweep);
        assert!(by_blocks.iter().any(|l| l.starts_with("21\t5031749\t")));

        let every_row: Vec<(u64, u64)> = (0..3400u64)
            .map(|i| (5_010_000 + 7 * i, 5_010_000 + 7 * i))
            .collect();
        let all = lines(&ann.query_windows_parallel("21", &every_row).unwrap());
        assert_eq!(all.len(), 3400);
        assert_eq!(all, lines(&ann.query_windows("21", &every_row).unwrap()));
        assert_eq!(all[0], "21\t5010000\tA\tC\t0.000");
        assert_eq!(all[3399], "21\t5033793\tT\tA\t0.681");

        let one = lines(
            &ann.query_windows_parallel("21", &[(5_031_749, 5_031_749)])
                .unwrap(),
        );
        assert_eq!(one.len(), 1);
        assert!(one[0].starts_with("21\t5031749\t"));
        assert!(ann.query_windows_parallel("21", &[]).unwrap().is_empty());
        assert!(ann
            .query_windows_parallel("22", &disjoint)
            .unwrap()
            .is_empty());
    }

    /// A line read whole across a block boundary keeps its line end, so a
    /// start column that is the file's last column is read to its digits with
    /// the line end left unread, as `line_start` reads it; a byte that is not
    /// UTF-8 after the digits is left unread the same way, so the two readers
    /// place such a line alike.
    #[test]
    fn line_start_bytes_reads_a_last_column_with_its_line_end() {
        let ann = open(fixture("blocks.tsv.gz"), None);
        assert_eq!(
            ann.line_start_bytes(b"21\t5031749\tA\tC\t0.5"),
            Some(5_031_749)
        );
        assert_eq!(ann.line_start_bytes(b"21\t5031749\n"), Some(5_031_749));
        assert_eq!(ann.line_start_bytes(b"21\t5031749\r\n"), Some(5_031_749));
        assert_eq!(ann.line_start_bytes(b"21\t5031749 \n"), Some(5_031_749));
        assert_eq!(ann.line_start_bytes(b"#chr\tpos"), None);
        assert_eq!(ann.line_start_bytes(b"21"), None);
        let latin1 = b"21\t5031749\xE9\tA\n";
        assert_eq!(ann.line_start_bytes(latin1), Some(5_031_749));
        assert_eq!(
            ann.line_start(&String::from_utf8_lossy(latin1)),
            ann.line_start_bytes(latin1)
        );
        assert_eq!(ann.line_start_bytes(b"21\t\xE95031749\tA\n"), None);
    }

    /// The readers of a line's bytes agree with the readers of its text, which
    /// they replace on the block-parallel read: the leading integer and the
    /// minus sign of a start cell, the start of a line, a line cut and decoded,
    /// and its record, over cells and lines of every shape a table can hold.
    #[test]
    fn the_byte_readers_read_a_line_as_the_text_readers_do() {
        fn text_integer(cell: &str) -> Option<u64> {
            let bytes = cell.as_bytes();
            let mut at = bytes
                .iter()
                .position(|b| !matches!(b, b' ' | b'\t' | b'\n' | b'\x0b' | b'\x0c' | b'\r'))
                .unwrap_or(bytes.len());
            if bytes.get(at) == Some(&b'+') {
                at += 1;
            }
            let digits = &bytes[at..];
            let len = digits.iter().take_while(|b| b.is_ascii_digit()).count();
            if len == 0 {
                return None;
            }
            digits[..len].iter().try_fold(0u64, |value, digit| {
                value.checked_mul(10)?.checked_add(u64::from(digit - b'0'))
            })
        }
        fn text_minus(cell: &str) -> bool {
            cell.trim_start_matches([' ', '\t', '\n', '\x0b', '\x0c', '\r'])
                .strip_prefix('-')
                .is_some_and(|digits| digits.starts_with(|digit: char| digit.is_ascii_digit()))
        }
        let cells: &[&[u8]] = &[
            b"",
            b" ",
            b"0",
            b"007",
            b"100",
            b"100x",
            b"100.5",
            b"+100",
            b"++100",
            b"+ 100",
            b"+-100",
            b"-100",
            b"--100",
            b"-",
            b"- 5",
            b"-x",
            b" \t\n\x0b\x0c\r42",
            b" \x0b\x0c\r42",
            b" -100",
            b"\x0b\x0c\r-100",
            b" +100",
            b"-0",
            b"10000000000000000000",
            b"18446744073709551614",
            b"18446744073709551620",
            b"+18446744073709551615",
            b"\x1c42",
            b"\xc2\xa042",
            b"42\r",
            b"42\r\n",
            b"42 ",
            b"x42",
            b"0x1A",
            b"1e3",
            b"\xe9100",
            b"100\xe9",
            b"-5\xe9",
            b"\xff",
            b"-\xff5",
            b"9999999999999999999",
            b"18446744073709551615",
            b"18446744073709551616",
            b"00000000000000000000000000000000000042",
            b"99999999999999999999999999",
            b"-99999999999999999999999999",
            "\u{ff11}00".as_bytes(),
            "1\u{0660}".as_bytes(),
        ];
        let data = fixture("blocks.tsv.gz");
        let zero_based = TabixConfig {
            file_path: data.clone(),
            zero_based: true,
            ..TabixConfig::default()
        };
        let readers = [
            open(data.clone(), None),
            open(data.clone(), None).keeping_trailing_whitespace(),
            open(data.clone(), Some(2)).reading_rows_as_tabix_indexes_them(),
            open(data.clone(), None)
                .decoding_column_from_bytes(2, |cell| format!("{cell:x?}").into()),
            TabixAnnotator::open(zero_based.clone()).unwrap(),
            TabixAnnotator::open(zero_based)
                .unwrap()
                .reading_rows_as_tabix_indexes_them(),
        ];
        let tails: &[&[u8]] = &[
            b"",
            b"\n",
            b"\r\n",
            b"\r\r\n",
            b" \n",
            b"\t\n",
            b"\t\t",
            b"\tA\tC\t0.5\n",
            b"\tA\r\tC\t0.5\r\n",
            b"\t\xe9\tC\xff\t0.5\n",
            b"\t\xf0\x9f\tC\n",
            b"\t\xc3\xa9\t\xe2\x80\xa8\n",
            b"\t5\xc2\xa0\n",
            b"\t5\xc2\x85\n",
            b"\t5\xc2\n",
            b"\t\x0b\x0c\n",
            b"\t\x1c\n",
            b"\t7\t\t\t\n",
            b"\t18446744073709551616\tx",
        ];
        for cell in cells {
            let text = String::from_utf8_lossy(cell);
            assert_eq!(leading_integer_bytes(cell), text_integer(&text), "{text:?}");
            assert_eq!(leading_integer(&text), text_integer(&text), "{text:?}");
            assert_eq!(minus_leads_a_number(cell), text_minus(&text), "{text:?}");
            for (chr, tail) in [&b"21"[..], b"", b"#21", b"\xe9"]
                .into_iter()
                .flat_map(|chr| tails.iter().map(move |tail| (chr, *tail)))
            {
                let line = [chr, b"\t", cell, tail].concat();
                for ann in &readers {
                    let lossy = String::from_utf8_lossy(&line);
                    let text_start = lossy.split('\t').nth(1).and_then(|cell| {
                        let shift = u64::from(ann.config.zero_based);
                        text_integer(cell)
                            .map(|start| start.checked_add(shift))
                            .unwrap_or_else(|| {
                                (ann.rows_as_tabix_indexes_them && text_minus(cell))
                                    .then_some(shift)
                            })
                    });
                    assert_eq!(ann.line_start_bytes(&line), text_start, "{lossy:?}");
                    assert_eq!(ann.line_start(&lossy), text_start, "{lossy:?}");
                    let cut = ann.line_text(&lossy);
                    let (text, bytes) = ann.line_parts(&line);
                    assert_eq!(text, cut, "{lossy:?}");
                    assert!(line.starts_with(bytes), "{lossy:?}");
                    assert_eq!(String::from_utf8_lossy(bytes), cut, "{lossy:?}");
                    assert_eq!(
                        matches!(text, Cow::Borrowed(_)),
                        std::str::from_utf8(&line).is_ok(),
                        "{lossy:?}"
                    );
                    // The record the text reader builds: every cell a text
                    // cell cut at the tabs, or the decoded bytes of its column.
                    let found = ann.parse_line(&text, bytes);
                    let cells: Vec<&str> =
                        cut.split('\t').map(|c| c.trim_end_matches('\r')).collect();
                    let expected = (!cut.starts_with('#') && cells.len() > 1)
                        .then_some(text_start)
                        .flatten()
                        .and_then(|start| {
                            let end = ann
                                .config
                                .end_or(start, &cells, |cell| ann.unread_end(start, cell))?;
                            Some((start, end))
                        });
                    assert_eq!(
                        found.as_ref().map(|record| (record.start, record.end)),
                        expected,
                        "{lossy:?}"
                    );
                    if let Some(record) = found {
                        let mut cells: Vec<String> = cells.iter().map(|c| c.to_string()).collect();
                        if let Some((at, decode)) = ann.byte_columns.first() {
                            if let Some(raw) = bytes.split(|&b| b == b'\t').nth(*at) {
                                cells[*at] = decode(without_carriage_returns(raw)).into_owned();
                            }
                        }
                        assert_eq!(record.chr, cells[0], "{lossy:?}");
                        assert_eq!(record.columns[0], "", "{lossy:?}");
                        assert_eq!(record.columns[1..], cells[1..], "{lossy:?}");
                    }
                }
            }
        }
        for body in [
            &b""[..],
            b"\n",
            b"\n\n",
            b"a",
            b"a\n",
            b"a\nb",
            b"a\n\nb\n",
            b"\na\r\n\n",
        ] {
            let mut split: Vec<&[u8]> = body.split(|&b| b == b'\n').collect();
            split.pop_if(|last| last.is_empty());
            let mut rest = body;
            let taken: Vec<&[u8]> =
                std::iter::from_fn(|| (!rest.is_empty()).then(|| take_line(&mut rest))).collect();
            assert_eq!(taken, split, "{body:?}");
        }
    }

    /// A run's records are the ones the read that decodes every line's start
    /// cell as text keeps, and that reads on past the last window: in a run of
    /// two chromosomes with comment, empty and unreadable lines among its
    /// rows, rows out of order, zero-padded or sharing a start, and a last
    /// line cut from the next block, under each way a reader takes a start.
    #[test]
    fn a_run_holds_the_records_of_a_run_read_line_by_line_as_text() {
        for ann in [
            open(fixture("blocks.tsv.gz"), None),
            open(fixture("blocks.tsv.gz"), None).reading_rows_as_tabix_indexes_them(),
        ] {
            a_run_read_as_text_holds_the_same_records(&ann);
        }
    }

    fn a_run_read_as_text_holds_the_same_records(ann: &TabixAnnotator) {
        let last_held = ann.last_held();
        let every_line = |run: &LineRun<'_>, windows: &[(u64, u64)], chr: &bstr::BString| {
            let mut found = Vec::new();
            let mut window = None;
            let lines = run
                .body
                .split(|&b| b == b'\n')
                .chain(run.straddle.as_deref());
            for line in lines {
                if line.is_empty() || line.starts_with(b"#") {
                    continue;
                }
                let lossy = String::from_utf8_lossy(line);
                let Some(line_start) = ann.line_start(&lossy).filter(|&s| s <= last_held) else {
                    continue;
                };
                let at = window
                    .get_or_insert_with(|| windows.partition_point(|&(_, end)| end < line_start));
                while *at < windows.len() && windows[*at].1 < line_start {
                    *at += 1;
                }
                if *at < windows.len() && windows[*at].0 <= line_start {
                    let (text, bytes) = ann.line_parts(line);
                    found.extend(ann.record_on(&text, bytes, chr));
                }
            }
            found
        };
        let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
        let mut random = move |below: u64| {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (seed >> 33) % below
        };
        let mut kept = 0;
        for round in 0..200 {
            // Narrow rows in one round and rows wider than a stride in the next.
            let pad = "x".repeat(if round % 2 == 0 { 3 } else { 700 });
            let mut body = Vec::new();
            for chr in ["1", "2"] {
                let mut start = random(50);
                for _ in 0..random(900) {
                    start += random(4) * random(4);
                    let line = match random(40) {
                        6 => format!("{chr}\t0{start}\t{pad}\n"),
                        7 => format!("{chr}\t{}\t{pad}\n", random(60)),
                        8 => format!("{chr}\t{start}\u{1}\t\u{1}{pad}\n"),
                        0 => format!("#{chr}\t{start}\tcomment\n"),
                        1 => "\n".to_string(),
                        2 => format!("{chr}\tx{start}\t{pad}\n"),
                        3 => format!("{chr}\t{start}\t{pad}\r\n"),
                        4 => format!("{chr}\n"),
                        5 => format!("{chr}\t-{start}\t{pad}\n"),
                        _ => format!("{chr}\t{start}\t{pad}\n"),
                    };
                    // A byte that is not UTF-8 stands where the row spells U+0001.
                    body.extend(line.bytes().map(|b| if b == 1 { 0xe9 } else { b }));
                }
            }
            let straddle = (round % 3 == 0).then(|| b"2\t999999\tlast\n".to_vec());
            let run = LineRun {
                body: &body,
                straddle,
            };
            let mut windows = Vec::new();
            let mut at = random(30);
            let gap = [3, 40, 600][round % 3];
            for _ in 0..random(400) {
                let end = at + random(3);
                windows.push((at, end));
                at = end + 1 + random(gap);
            }
            if round % 5 == 0 {
                windows.push((999_999, 999_999));
            }
            for chr in ["1", "2", "3"] {
                let chr = bstr::BString::from(chr);
                let expected = every_line(&run, &windows, &chr);
                let found = ann.run_records(&run, &windows, last_held, &chr);
                kept += found.len();
                assert_eq!(
                    format!("{found:?}"),
                    format!("{expected:?}"),
                    "round {round}, {chr}, {windows:?}"
                );
            }
        }
        assert!(kept > 10_000, "{kept} records kept");
    }

    /// An index that does not describe the data file is refused by the
    /// block-parallel read as by the line-by-line one: a chunk whose block lies
    /// past the end of the file; a longer file's index over a shorter file,
    /// whose chunk names a block at or past the shorter file's end; a chunk
    /// whose block exists but holds fewer bytes than the chunk's offset into it;
    /// and a chunk that reaches past the file's end, refused from the file's
    /// length before any block of it is read.
    #[test]
    fn query_windows_parallel_refuses_an_index_the_file_does_not_describe() {
        let dir = tempfile::tempdir().unwrap();
        let past_the_end = 1_000_000;
        let data = write_multi_chunk_fixture(
            dir.path(),
            &["#chrom\tstart\tend\tname", "21\t100\t100\tp100"],
            &[(0..2, past_the_end)],
        );
        let ann = open(data.clone(), None);
        let err = ann
            .query_windows_parallel("21", &[(100, 100)])
            .expect_err("a chunk past the end of the file must be refused")
            .to_string();
        let path = data.display();
        assert_eq!(
            err,
            format!(
                "plugin execution failed: index {path}.tbi does not describe {path}: no block \
                 at offset {past_the_end}"
            )
        );

        let other = tempfile::tempdir().unwrap();
        let data = other.path().join("blocks.tsv.gz");
        std::fs::copy(fixture("spans.tsv.gz"), &data).unwrap();
        std::fs::copy(
            fixture("blocks.tsv.gz.tbi"),
            other.path().join("blocks.tsv.gz.tbi"),
        )
        .unwrap();
        let ann = open(data.clone(), None);
        let err = ann
            .query_windows_parallel("21", &[(5_033_779, 5_033_793)])
            .expect_err("a block the shorter file lacks must be refused")
            .to_string();
        let path = data.display();
        let prefix = format!(
            "plugin execution failed: index {path}.tbi does not describe {path}: no block \
             at offset "
        );
        let named_offset: u64 = err
            .strip_prefix(&prefix)
            .unwrap_or_else(|| panic!("{err}"))
            .parse()
            .unwrap();
        assert!(
            named_offset >= std::fs::metadata(&data).unwrap().len(),
            "{err}"
        );

        let third = tempfile::tempdir().unwrap();
        let data = third.path().join("chunks.tsv.gz");
        write_bgzf(&data, b"#chrom\tstart\tend\tname\n21\t100\t100\tp100\n");
        let position = |offset: u16| bgzf::VirtualPosition::try_from((0u64, offset)).unwrap();
        write_tbi(&data, vec![Chunk::new(position(60_000), position(60_001))]);
        let ann = open(data.clone(), None);
        let err = ann
            .query_windows_parallel("21", &[(100, 100)])
            .expect_err("an offset past the block's text must be refused")
            .to_string();
        let path = data.display();
        assert_eq!(
            err,
            format!(
                "plugin execution failed: index {path}.tbi does not describe {path}: no block \
                 at offset 0 holds byte 60000"
            )
        );

        let span_to = |block: u64| bgzf::VirtualPosition::try_from((block, 0u16)).unwrap();
        let past = 1u64 << 20;
        write_tbi(&data, vec![Chunk::new(position(0), span_to(past))]);
        let ann = open(data.clone(), None);
        let err = ann
            .query_windows_parallel("21", &[(100, 100)])
            .expect_err("a span past the end of the file must be refused")
            .to_string();
        assert_eq!(
            err,
            format!(
                "plugin execution failed: index {path}.tbi does not describe {path}: no block \
                 at offset {past}"
            )
        );
    }

    /// A block past the span's end whose header is sound but whose body does
    /// not inflate sends the span to the line-by-line read, which never enters
    /// that block and answers the span's own rows.
    #[test]
    fn query_windows_parallel_defers_to_the_sweep_when_a_block_does_not_inflate() {
        let dir = tempfile::tempdir().unwrap();
        let data = dir.path().join("damaged.tsv.gz");
        let first = b"#chrom\tpos\tref\talt\tscore\n21\t100\tA\tC\t0.5\n21\t100\tA\tG\t0.6\n";
        let second = b"21\t40000\tA\tC\t0.7\n21\t40001\tA\tC\t0.8\n";
        let offsets = write_blocks(&data, &[first, second]);
        let mut bytes = std::fs::read(&data).unwrap();
        // The deflate body follows the header's fixed bytes and its six-byte
        // `BC` subfield.
        let body = usize::try_from(offsets[1]).unwrap() + BGZF_HEADER_BYTES + 6 + 3;
        bytes[body] ^= 0xff;
        bytes[body + 1] ^= 0xff;
        std::fs::write(&data, &bytes).unwrap();
        let header_len = first.iter().position(|&b| b == b'\n').unwrap() + 1;
        let position = |offset: usize| {
            bgzf::VirtualPosition::try_from((0u64, u16::try_from(offset).unwrap())).unwrap()
        };
        write_tbi(
            &data,
            vec![Chunk::new(position(header_len), position(first.len()))],
        );
        let ann = open(data, None);
        let damaged =
            &bytes[usize::try_from(offsets[1]).unwrap()..usize::try_from(offsets[2]).unwrap()];
        assert!(ann.inflate_block(damaged).is_err());
        let windows = [(100, 100)];
        let by_sweep = lines(&ann.query_windows("21", &windows).unwrap());
        assert_eq!(by_sweep, ["21\t100\tA\tC\t0.5", "21\t100\tA\tG\t0.6"]);
        assert_eq!(
            lines(&ann.query_windows_parallel("21", &windows).unwrap()),
            by_sweep
        );
    }

    /// A span read in slices of one block answers as the one-slice read, the
    /// side-by-side read of short spans and the line-by-line read do: every
    /// line that crosses a slice boundary is made whole from the block that
    /// opens the next slice and scanned once.
    #[test]
    fn query_windows_parallel_reads_a_span_in_slices_of_one_block() {
        let dir = tempfile::tempdir().unwrap();
        let ann = open(fixture_with_index(dir.path(), "blocks.tsv.gz", "tbi"), None);
        let every_row: Vec<(u64, u64)> = (0..3400)
            .map(|i| (5_010_000 + 7 * i, 5_010_000 + 7 * i))
            .collect();
        for windows in [
            vec![
                (5_010_000, 5_010_007),
                (5_014_000, 5_014_010),
                (5_033_790, 5_033_793),
            ],
            every_row,
        ] {
            let by_sweep = lines(&ann.query_windows("21", &windows).unwrap());
            assert!(by_sweep.len() >= 4, "{by_sweep:?}");
            // A slice of one byte reads every span in turn, the others side by
            // side.
            for slice_bytes in [1, SLICE_BYTES, usize::MAX] {
                assert_eq!(
                    lines(
                        &ann.query_windows_in_slices("21", &windows, slice_bytes)
                            .unwrap()
                    ),
                    by_sweep
                );
            }
        }
    }

    /// An empty block between two blocks (the end marker of a concatenated
    /// file) ends no line: read in slices of one block, the slice that opens
    /// with the block after it starts at that block's first byte and keeps the
    /// line there.
    #[test]
    fn query_windows_parallel_keeps_the_line_after_an_empty_block() {
        let dir = tempfile::tempdir().unwrap();
        let data = dir.path().join("concatenated.tsv.gz");
        let offsets = write_blocks(&data, &[b"21\t100\tX\n", b"21\t200\tX\n21\t300\tX\n"]);
        let bytes = std::fs::read(&data).unwrap();
        let eof_block = &bytes[usize::try_from(offsets[2]).unwrap()..];
        let second = usize::try_from(offsets[1]).unwrap();
        let mut concatenated = bytes[..second].to_vec();
        concatenated.extend_from_slice(eof_block);
        concatenated.extend_from_slice(&bytes[second..]);
        std::fs::write(&data, &concatenated).unwrap();
        let position = |block: usize| {
            bgzf::VirtualPosition::try_from((u64::try_from(block).unwrap(), 0u16)).unwrap()
        };
        let eof_at = concatenated.len() - eof_block.len();
        write_tbi(&data, vec![Chunk::new(position(0), position(eof_at))]);
        let ann = open(data, None);
        let windows = [(100, 300)];
        let by_sweep = lines(&ann.query_windows("21", &windows).unwrap());
        assert_eq!(by_sweep, ["21\t100\tX", "21\t200\tX", "21\t300\tX"]);
        assert_eq!(
            lines(&ann.query_windows_in_slices("21", &windows, 1).unwrap()),
            by_sweep
        );
        assert_eq!(
            lines(&ann.query_windows_parallel("21", &windows).unwrap()),
            by_sweep
        );
    }

    /// Write `first` and `second` as one bgzf block each with `empty_blocks`
    /// empty blocks between them, the shape of a file joined from compressed
    /// streams, then the EOF block; the compressed offsets of the first empty
    /// block, of `second`'s block and of the EOF block.
    fn write_joined_streams(
        path: &Path,
        first: &[u8],
        second: &[u8],
        empty_blocks: usize,
    ) -> (u64, u64, u64) {
        let offsets = write_blocks(path, &[first, second]);
        let bytes = std::fs::read(path).unwrap();
        let eof_block = &bytes[usize::try_from(offsets[2]).unwrap()..];
        let second_at = usize::try_from(offsets[1]).unwrap();
        let mut joined = bytes[..second_at].to_vec();
        for _ in 0..empty_blocks {
            joined.extend_from_slice(eof_block);
        }
        joined.extend_from_slice(&bytes[second_at..]);
        std::fs::write(path, &joined).unwrap();
        let moved = u64::try_from(empty_blocks * eof_block.len()).unwrap();
        (offsets[1], offsets[1] + moved, offsets[2] + moved)
    }

    /// `tabix` gives the record that opens the block after an empty one the
    /// empty block's offset as its chunk start, and reads on from the next
    /// block that holds bytes (htslib `bgzf_read_block`). A chunk that starts
    /// at one empty block, or at two, is read from the block after them, by
    /// the line-by-line reads and the block-by-block one alike. The two
    /// blocks' rows lie in two 16 kb tiles, each with its own bin and chunk,
    /// so a query inside the second tile enters the file at the empty block.
    #[test]
    fn a_chunk_that_starts_at_an_empty_block_is_read_from_the_next_block() {
        let position = |block: u64| bgzf::VirtualPosition::try_from((block, 0u16)).unwrap();
        for empty_blocks in [1, 2] {
            let dir = tempfile::tempdir().unwrap();
            let data = dir.path().join("joined.tsv.gz");
            let (empty_at, _, eof_at) = write_joined_streams(
                &data,
                b"21\t100\tX\n",
                b"21\t20000\tX\n21\t20100\tX\n",
                empty_blocks,
            );
            write_tbi_bins(
                &data,
                vec![
                    (
                        tile_bin(100),
                        vec![Chunk::new(position(0), position(empty_at))],
                    ),
                    (
                        tile_bin(20_000),
                        vec![Chunk::new(position(empty_at), position(eof_at))],
                    ),
                ],
                vec![position(0), position(empty_at)],
            );
            let ann = open(data, None);
            let after = ["21\t20000\tX", "21\t20100\tX"];
            assert_eq!(lines(&ann.query("21", 20_000, 20_100).unwrap()), after);
            assert_eq!(
                lines(&ann.query("21", 100, 20_100).unwrap()),
                ["21\t100\tX", "21\t20000\tX", "21\t20100\tX"]
            );
            let windows = [(20_000, 20_100)];
            assert_eq!(lines(&ann.query_windows("21", &windows).unwrap()), after);
            assert_eq!(
                lines(&ann.query_windows_parallel("21", &windows).unwrap()),
                after
            );
            let batch = ann.query_batch(&[("21", 20_100, 20_100)]).unwrap();
            assert_eq!(lines(batch.lookup("21", 20_100, 20_100)), ["21\t20100\tX"]);
        }
    }

    /// An empty block is taken as a chunk's start only for the block after it:
    /// a chunk at the file's last block, empty with nothing after it, and an
    /// offset past the first byte of an empty block, which holds none, name
    /// no record and are refused.
    #[test]
    fn a_chunk_at_an_empty_block_that_opens_no_record_is_an_error() {
        let position =
            |block: u64, offset: u16| bgzf::VirtualPosition::try_from((block, offset)).unwrap();
        let refused = |chunk_start: bgzf::VirtualPosition| {
            let dir = tempfile::tempdir().unwrap();
            let data = dir.path().join("joined.tsv.gz");
            write_joined_streams(&data, b"21\t100\tX\n", b"21\t200\tX\n21\t300\tX\n", 1);
            let file_end = position(std::fs::metadata(&data).unwrap().len(), 0);
            write_tbi(&data, vec![Chunk::new(chunk_start, file_end)]);
            let err = match open(data.clone(), None).query("21", 200, 300) {
                Ok(_) => panic!("a chunk that opens no record must be refused"),
                Err(e) => e.to_string(),
            };
            let path = data.display();
            let (block, offset): (u64, u16) = chunk_start.into();
            assert_eq!(
                err,
                format!(
                    "plugin execution failed: index {path}.tbi does not describe {path}: no \
                     block at offset {block} holds byte {offset}"
                )
            );
        };
        let dir = tempfile::tempdir().unwrap();
        let (empty_at, _, eof_at) = write_joined_streams(
            &dir.path().join("offsets.tsv.gz"),
            b"21\t100\tX\n",
            b"21\t200\tX\n21\t300\tX\n",
            1,
        );
        refused(position(eof_at, 0));
        refused(position(empty_at, 1));
    }

    /// Two clusters more than `GAP_BRIDGE` apart inside one index tile name the
    /// tile's chunk twice; the chunks merge into one span, read once, and the
    /// records are the line-by-line read's.
    #[test]
    fn query_windows_parallel_equals_query_windows_on_two_clusters_in_one_tile() {
        let dir = tempfile::tempdir().unwrap();
        let ann = open(fixture_with_index(dir.path(), "blocks.tsv.gz", "tbi"), None);
        let windows = [
            (5_010_000, 5_010_007),
            (5_014_000, 5_014_010),
            (5_020_000, 5_020_010),
            (5_033_790, 5_033_793),
        ];
        let by_sweep = lines(&ann.query_windows("21", &windows).unwrap());
        assert!(by_sweep.len() >= 5, "{by_sweep:?}");
        assert_eq!(
            lines(&ann.query_windows_parallel("21", &windows).unwrap()),
            by_sweep
        );
    }

    /// Chunks that share a block merge into one span (two clusters in one tile
    /// name the same chunk; a bin's chunk may end in the block the next bin's
    /// begins in); chunks in different blocks stay apart.
    #[test]
    fn merge_chunks_joins_chunks_that_share_a_block() {
        let position =
            |block: u64, offset: u16| bgzf::VirtualPosition::try_from((block, offset)).unwrap();
        let chunks = [
            Chunk::new(position(700, 0), position(900, 40)),
            Chunk::new(position(0, 10), position(300, 0)),
            Chunk::new(position(0, 10), position(300, 0)),
            Chunk::new(position(300, 0), position(500, 20)),
        ];
        assert_eq!(
            merge_chunks(&chunks),
            [
                (position(0, 10), position(500, 20)),
                (position(700, 0), position(900, 40)),
            ]
        );
    }

    /// An index built on a span (`-e` a column of its own) answers through
    /// `query_windows`, so the two agree on `spans.tsv.gz` too.
    #[test]
    fn query_windows_parallel_defers_to_query_windows_on_a_span_index() {
        let dir = tempfile::tempdir().unwrap();
        let ann = open(
            fixture_with_index(dir.path(), "spans.tsv.gz", "tbi"),
            Some(2),
        );
        let windows = [(150, 160), (200, 210), (300, 300)];
        assert_eq!(
            lines(&ann.query_windows_parallel("21", &windows).unwrap()),
            lines(&ann.query_windows("21", &windows).unwrap())
        );
    }

    /// `bgzf_block_size` reads the `BC` subfield of a block header and refuses
    /// bytes that are not one; `block_line_runs` gives each block the lines
    /// that start in it, whole across the block boundary, drops a block with no
    /// line end into its predecessor's run, keeps a final line with no line
    /// end only when the file ends with it, reporting it incomplete otherwise,
    /// and says whether the blocks scanned end inside a line, an empty block
    /// leaving that as it was.
    #[test]
    fn block_helpers_cut_at_boundaries_and_keep_lines_whole() {
        let mut header = vec![0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0];
        header.extend_from_slice(&[b'B', b'C', 2, 0, 0x0f, 0x01]);
        assert_eq!(bgzf_block_size(&header), Some(0x010f + 1));
        assert_eq!(bgzf_block_size(&header[..11]), None);
        assert_eq!(bgzf_block_size(b"not a block header at all"), None);
        let mut other = header.clone();
        other[12] = b'X';
        assert_eq!(bgzf_block_size(&other), None);

        let blocks: Vec<Vec<u8>> = vec![
            b"skip\nfirst\nsec".to_vec(),
            b"ond\nthird-starts-here-and-goes-on".to_vec(),
            b"-and-on".to_vec(),
            b"-done\nfourth\nfif".to_vec(),
            b"th".to_vec(),
        ];
        let run_texts = |runs: &[LineRun<'_>]| -> Vec<Vec<u8>> {
            runs.iter()
                .map(|run| {
                    let mut all = run.body.to_vec();
                    all.extend(run.straddle.iter().flatten());
                    all
                })
                .collect()
        };
        assert_eq!(
            run_texts(&block_line_runs(&blocks, 5, false, false, false).0),
            vec![
                b"first\nsecond\n".to_vec(),
                b"third-starts-here-and-goes-on-and-on-done\n".to_vec(),
                b"fourth\n".to_vec(),
            ]
        );
        let two = [b"a\nb\n".to_vec(), b"c\n".to_vec()];
        assert_eq!(
            run_texts(&block_line_runs(&two, 0, false, false, false).0),
            vec![b"a\nb\n".to_vec(), b"c\n".to_vec()]
        );
        assert_eq!(
            run_texts(&block_line_runs(&two, 0, false, true, false).0),
            vec![b"a\nb\n".to_vec()]
        );
        assert_eq!(
            run_texts(
                &block_line_runs(
                    &[b"a\nb".to_vec(), b"c\nd\n".to_vec()],
                    0,
                    false,
                    true,
                    false
                )
                .0
            ),
            vec![b"a\nbc\n".to_vec()]
        );
        // A final line with no line end is the file's last line when the file
        // ends there, and an incomplete line otherwise.
        let tail = [b"a\ntail".to_vec()];
        let (runs, incomplete, open_line) = block_line_runs(&tail, 0, false, false, false);
        assert_eq!(run_texts(&runs), vec![b"a\n".to_vec()]);
        assert!(incomplete);
        assert!(open_line);
        let (runs, incomplete, open_line) = block_line_runs(&tail, 0, false, false, true);
        assert_eq!(run_texts(&runs), vec![b"a\ntail".to_vec()]);
        assert!(!incomplete);
        assert!(open_line);
        // The blocks scanned end inside a line when the last byte of the last
        // non-empty one is not a line end; the tail is not scanned.
        let open_after = |blocks: &[Vec<u8>], open_before: bool, last_is_tail: bool| {
            block_line_runs(blocks, 0, open_before, last_is_tail, false).2
        };
        assert!(!open_after(
            &[b"a\n".to_vec(), b"".to_vec(), b"c".to_vec()],
            false,
            true
        ));
        assert!(open_after(
            &[b"a\nb".to_vec(), b"".to_vec(), b"c\n".to_vec()],
            false,
            true
        ));
        assert!(open_after(&[b"".to_vec(), b"c\n".to_vec()], true, true));
        assert!(!open_after(&[b"".to_vec(), b"c\n".to_vec()], false, true));
        assert!(!open_after(
            &[b"a\nb".to_vec(), b"c\n".to_vec()],
            false,
            false
        ));
        assert!(block_line_runs(&[b"tail".to_vec()], 0, false, false, false)
            .0
            .is_empty());
        // A first block that continues a line of the block before it starts
        // its first run after that line's end, or starts none without one.
        assert_eq!(
            run_texts(&block_line_runs(&two, 0, true, false, false).0),
            vec![b"b\n".to_vec(), b"c\n".to_vec()]
        );
        assert_eq!(
            run_texts(
                &block_line_runs(
                    &[b"no line end".to_vec(), b"x\ny\n".to_vec()],
                    0,
                    true,
                    false,
                    false
                )
                .0
            ),
            vec![b"y\n".to_vec()]
        );
    }

    /// Write each of `blocks` as one bgzf block of `path`, then the EOF block;
    /// the compressed offset of each block, the EOF block's last.
    fn write_blocks(path: &Path, blocks: &[&[u8]]) -> Vec<u64> {
        let mut writer = bgzf::io::Writer::new(std::fs::File::create(path).unwrap());
        let mut offsets = Vec::new();
        for block in blocks {
            offsets.push(writer.virtual_position().compressed());
            writer.write_all(block).unwrap();
            writer.flush().unwrap();
        }
        offsets.push(writer.virtual_position().compressed());
        writer.try_finish().unwrap();
        offsets
    }

    /// The bin of a single-base record at `position`: the 16 kb tile's bin on
    /// the deepest level of a `.tbi`.
    fn tile_bin(position: u64) -> usize {
        4681 + usize::try_from((position - 1) >> 14).unwrap()
    }

    /// A file cut inside the block past a span's end block: the span's own
    /// bytes are whole, so its records are the line-by-line read's, which never
    /// enters that block.
    #[test]
    fn query_windows_parallel_reads_a_span_whose_tail_block_is_cut_short() {
        let dir = tempfile::tempdir().unwrap();
        let data = dir.path().join("cut.tsv.gz");
        let first = b"#chrom\tpos\tref\talt\tscore\n21\t100\tA\tC\t0.5\n21\t100\tA\tG\t0.6\n";
        let second = b"21\t40000\tA\tC\t0.7\n";
        let offsets = write_blocks(&data, &[first, second]);
        let bytes = std::fs::read(&data).unwrap();
        let cut_inside_second = usize::try_from(offsets[1]).unwrap() + 20;
        std::fs::write(&data, &bytes[..cut_inside_second]).unwrap();
        let header_len = first.iter().position(|&b| b == b'\n').unwrap() + 1;
        let position = |offset: usize| {
            bgzf::VirtualPosition::try_from((0u64, u16::try_from(offset).unwrap())).unwrap()
        };
        write_tbi(
            &data,
            vec![Chunk::new(position(header_len), position(first.len()))],
        );
        let ann = open(data, None);
        let windows = [(100, 100)];
        let by_sweep = lines(&ann.query_windows("21", &windows).unwrap());
        assert_eq!(by_sweep, ["21\t100\tA\tC\t0.5", "21\t100\tA\tG\t0.6"]);
        assert_eq!(
            lines(&ann.query_windows_parallel("21", &windows).unwrap()),
            by_sweep
        );
    }

    /// The advice against readahead leaves what a read of the file returns as
    /// it was.
    #[test]
    fn a_file_read_without_readahead_reads_its_bytes() {
        use std::io::Read;
        let path = fixture("blocks.tsv.gz");
        let mut file = std::fs::File::open(&path).unwrap();
        read_without_readahead(&file);
        let mut bytes = Vec::new();
        file.read_to_end(&mut bytes).unwrap();
        assert_eq!(bytes, std::fs::read(&path).unwrap());
    }

    /// The block past a span's end block holds no whole bgzf header: the file
    /// is cut inside the header's fixed bytes, inside its extra field, or the
    /// block's first byte is not the gzip magic. The span's own bytes are
    /// whole, so its records are the line-by-line read's, which never enters
    /// that block.
    #[test]
    fn query_windows_parallel_reads_a_span_whose_tail_block_has_no_whole_header() {
        let dir = tempfile::tempdir().unwrap();
        let data = dir.path().join("cut.tsv.gz");
        let first = b"#chrom\tpos\tref\talt\tscore\n21\t100\tA\tC\t0.5\n21\t100\tA\tG\t0.6\n";
        let second = b"21\t40000\tA\tC\t0.7\n";
        let offsets = write_blocks(&data, &[first, second]);
        let bytes = std::fs::read(&data).unwrap();
        let tail = usize::try_from(offsets[1]).unwrap();
        let header_len = first.iter().position(|&b| b == b'\n').unwrap() + 1;
        let position = |offset: usize| {
            bgzf::VirtualPosition::try_from((0u64, u16::try_from(offset).unwrap())).unwrap()
        };
        write_tbi(
            &data,
            vec![Chunk::new(position(header_len), position(first.len()))],
        );
        let mut not_bgzf = bytes.clone();
        not_bgzf[tail] = b'~';
        for damaged in [
            &bytes[..tail + BGZF_HEADER_BYTES - 7],
            &bytes[..tail + BGZF_HEADER_BYTES + 2],
            &not_bgzf[..],
        ] {
            std::fs::write(&data, damaged).unwrap();
            let ann = open(data.clone(), None);
            let windows = [(100, 100)];
            let by_sweep = lines(&ann.query_windows("21", &windows).unwrap());
            assert_eq!(by_sweep, ["21\t100\tA\tC\t0.5", "21\t100\tA\tG\t0.6"]);
            assert_eq!(
                lines(&ann.query_windows_parallel("21", &windows).unwrap()),
                by_sweep,
                "{} bytes",
                damaged.len()
            );
        }
    }

    /// `blocks.tsv.gz` with its EOF block cut off, under its own `.tbi`, whose
    /// last chunk ends at the offset the EOF block had: the end of the file.
    /// Both reads answer the file's first and last rows.
    #[test]
    fn query_windows_parallel_reads_a_file_whose_eof_block_is_missing() {
        let dir = tempfile::tempdir().unwrap();
        let data = fixture_with_index(dir.path(), "blocks.tsv.gz", "tbi");
        let bytes = std::fs::read(&data).unwrap();
        std::fs::write(&data, &bytes[..bytes.len() - 28]).unwrap();
        let ann = open(data, None);
        let windows = [(5_010_000, 5_010_007), (5_033_779, 5_033_793)];
        let by_sweep = lines(&ann.query_windows("21", &windows).unwrap());
        assert_eq!(by_sweep.len(), 5);
        assert_eq!(by_sweep[4], "21\t5033793\tT\tA\t0.681");
        assert_eq!(
            lines(&ann.query_windows_parallel("21", &windows).unwrap()),
            by_sweep
        );
    }

    /// Two clusters more than `GAP_BRIDGE` apart read their own blocks alone:
    /// the block between them (the fourth, overwritten so that it is not bgzf)
    /// is never reached, where a read of the whole span from the first window
    /// to the last would refuse it. Each bin's chunk ends where the next block
    /// starts, as `tabix` records a chunk that ends with its block.
    #[test]
    fn query_windows_parallel_reads_the_blocks_of_each_cluster_alone() {
        let dir = tempfile::tempdir().unwrap();
        let data = dir.path().join("tiles.tsv.gz");
        let rows = |first: u64| -> Vec<u8> {
            (first..first + 5)
                .map(|position| format!("21\t{position}\tX\n"))
                .collect::<String>()
                .into_bytes()
        };
        let tiles: Vec<Vec<u8>> = [1, 2, 3, 4, 5]
            .iter()
            .map(|&tile| rows(16_384 * tile + 1))
            .collect();
        let offsets = write_blocks(&data, &tiles.iter().map(Vec::as_slice).collect::<Vec<_>>());
        {
            use std::io::{Seek, SeekFrom};
            let mut file = std::fs::OpenOptions::new().write(true).open(&data).unwrap();
            file.seek(SeekFrom::Start(offsets[3])).unwrap();
            let garbage = vec![b'~'; usize::try_from(offsets[4] - offsets[3]).unwrap()];
            file.write_all(&garbage).unwrap();
        }
        let position = |block: u64| bgzf::VirtualPosition::try_from((block, 0)).unwrap();
        let bins: Vec<(usize, Vec<Chunk>)> = [0usize, 1, 2, 4]
            .iter()
            .map(|&i| {
                let chunk = Chunk::new(position(offsets[i]), position(offsets[i + 1]));
                (tile_bin(16_384 * (i as u64 + 1) + 1), vec![chunk])
            })
            .collect();
        // Tile 0 holds no row and takes the first row's offset; tile 4's rows
        // were overwritten and it repeats tile 3's, as `tabix` fills a tile
        // without a row.
        let linear = [0usize, 0, 1, 2, 2, 4]
            .iter()
            .map(|&block| position(offsets[block]))
            .collect();
        write_tbi_bins(&data, bins, linear);
        let ann = open(data, None);

        let windows = [(16_387, 16_387), (16_389, 16_389), (81_922, 81_923)];
        let by_sweep = lines(&ann.query_windows("21", &windows).unwrap());
        assert_eq!(
            by_sweep,
            [
                "21\t16387\tX",
                "21\t16389\tX",
                "21\t81922\tX",
                "21\t81923\tX"
            ]
        );
        assert_eq!(
            lines(&ann.query_windows_parallel("21", &windows).unwrap()),
            by_sweep
        );
    }

    /// A span of a hundred blocks answers as the line-by-line read does for
    /// windows anywhere in it, though the blocks no window's line can start in
    /// are not inflated: rows repeat a start, cross block boundaries, lie among
    /// comment lines and a row past the index's last position, and another
    /// chromosome's rows, at starts the windows hold, follow in the end block.
    #[test]
    fn query_windows_parallel_passes_over_the_blocks_between_windows() {
        let dir = tempfile::tempdir().unwrap();
        let data = dir.path().join("dense.tsv.gz");
        let mut text = Vec::new();
        for position in 1000..4000u64 {
            for alt in ["C", "G", "T"] {
                text.extend(format!("21\t{position}\tA\t{alt}\t0.{position}\n").bytes());
            }
            if position % 500 == 0 {
                text.extend(b"#a comment\n21\t999999999999\tA\tC\tpast\n\n");
            }
        }
        let chromosome_end = text.len();
        for position in 1000..1200u64 {
            text.extend(format!("22\t{position}\tA\tC\tother\n").bytes());
        }
        let block_len = 997;
        let offsets = write_blocks(&data, &text.chunks(block_len).collect::<Vec<_>>());
        let position = |at: usize| {
            let within = u16::try_from(at % block_len).unwrap();
            bgzf::VirtualPosition::try_from((offsets[at / block_len], within)).unwrap()
        };
        // A chunk a hand-made index runs on through the next chromosome's rows
        // is read as the chromosome's own.
        write_tbi(&data, vec![Chunk::new(position(0), position(text.len()))]);
        let through_next_chromosome = open(data.clone(), None);
        write_tbi(
            &data,
            vec![Chunk::new(position(0), position(chromosome_end))],
        );
        let ann = open(data.clone(), None);

        let mut seed = 7u64;
        let mut random = |below: u64| {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 33) % below
        };
        let mut window_sets: Vec<Vec<(u64, u64)>> = vec![
            vec![(2500, 2500)],
            vec![(1, 999)],
            vec![(1000, 1000), (3999, 3999)],
            vec![(4000, 9000)],
            vec![(1, 9000)],
        ];
        for _ in 0..40 {
            let mut windows = Vec::new();
            let mut start = 900 + random(400);
            while start < 4100 && windows.len() < 6 {
                let end = start + random(3) * random(40);
                windows.push((start, end));
                start = end + 2 + random(1500);
            }
            window_sets.push(windows);
        }
        for windows in &window_sets {
            let by_sweep = lines(&ann.query_windows("21", windows).unwrap());
            for (ann, slice_bytes) in [
                (&ann, 1),
                (&ann, 5000),
                (&ann, SLICE_BYTES),
                (&through_next_chromosome, SLICE_BYTES),
            ] {
                assert_eq!(
                    lines(
                        &ann.query_windows_in_slices("21", windows, slice_bytes)
                            .unwrap()
                    ),
                    by_sweep,
                    "{windows:?} in slices of {slice_bytes}"
                );
            }
        }

        let mut blocks = BlockReader::new(std::fs::File::open(&data).unwrap(), 0, 1 << 20).unwrap();
        let mut slice = Slice::new(0, 0);
        while slice.blocks.len() < chromosome_end / block_len + 2 {
            let range = blocks.next_block_into(&mut slice.raw).unwrap().unwrap();
            slice.blocks.push(range);
        }
        let chr = bstr::BString::from("21");
        let inflated = |windows: &[(u64, u64)]| {
            let (_, read) = ann
                .inflate_blocks_near_windows(&slice, false, windows, &chr, false)
                .unwrap();
            read.iter().filter(|&&read| read).count()
        };
        let all = slice.blocks.len();
        assert!(all > 100, "{all}");
        assert_eq!(inflated(&[(1, 9000)]), all);
        assert!(inflated(&[(2500, 2500)]) <= 12);
        assert!(inflated(&[(1, 999)]) <= 8);

        // `last_is_tail = true` skips inflating the trailing tail block when
        // the preceding block ends on a newline.
        let (_, read_tail) = ann
            .inflate_blocks_near_windows(&slice, true, &[(1, 9000)], &chr, false)
            .unwrap();
        assert!(!read_tail[all - 1], "tail block should stay skipped");
    }

    #[test]
    fn scan_chr_raw_and_aggregate_spans_f64_handle_straddles_and_edge_rows() {
        let dir = tempfile::tempdir().unwrap();
        // Multi-block BGZF where rows straddle block boundaries, end in CRLF,
        // omit `end_col`, or hold non-UTF-8 bytes after digits in `end_col`.
        let data = dir.path().join("raw-straddle.tsv.gz");
        let b0 = b"21\t100\t120\tG1\r\n21\t200\t220\tG2".to_vec();
        let mut b1 = b"_tail\r\n21\t300\n21\t400\t450".to_vec();
        b1.push(0xff);
        b1.extend_from_slice(b"\tG4\n");
        let offsets = write_blocks(&data, &[&b0, &b1]);
        let position = |block: usize| bgzf::VirtualPosition::try_from((offsets[block], 0)).unwrap();
        write_tbi(&data, vec![Chunk::new(position(0), position(2))]);
        let config = TabixConfig {
            file_path: data,
            chr_col: 0,
            start_col: 1,
            end_col: Some(2),
            ref_col: None,
            alt_col: None,
            zero_based: false,
        };
        let ann = TabixAnnotator::open(config)
            .unwrap()
            .keeping_trailing_whitespace();
        let (keys, vals) = ann
            .scan_chr_raw("21", &|start, end, line| {
                assert!(!line.ends_with(b"\n") && !line.ends_with(b"\r"));
                Some((start, end, line.to_vec()))
            })
            .unwrap()
            .expect("scan_chr_raw should succeed");
        assert_eq!(keys, [100, 200, 300, 400]);
        assert_eq!(vals[0].0, 100);
        assert_eq!(vals[0].1, 120);
        assert_eq!(vals[1].2, b"21\t200\t220\tG2_tail");
        assert_eq!((vals[2].0, vals[2].1), (300, 300));
        assert_eq!((vals[3].0, vals[3].1), (400, 450));

        // `aggregate_spans_f64` with `chr_col` in the last column across a
        // straddling line and duplicate query spans.
        let agg_path = dir.path().join("agg-last-chr.tsv.gz");
        let a0 = b"10\t2.5\t21\n20\t3.5\t2".to_vec();
        let a1 = b"1\n30\t4.0\t21  \n".to_vec();
        let a_off = write_blocks(&agg_path, &[&a0, &a1]);
        let a_pos = |block: usize| bgzf::VirtualPosition::try_from((a_off[block], 0)).unwrap();
        write_tbi(&agg_path, vec![Chunk::new(a_pos(0), a_pos(2))]);
        let agg_ann = TabixAnnotator::open(TabixConfig {
            file_path: agg_path,
            chr_col: 2,
            start_col: 0,
            end_col: None,
            ref_col: None,
            alt_col: None,
            zero_based: false,
        })
        .unwrap();
        let mut spans = vec![(10, 30, 0), (10, 30, 1), (20, 20, 2)];
        let got = agg_ann
            .aggregate_spans_f64::<1>("21", &mut spans, 1, 1, |b| {
                std::str::from_utf8(b).unwrap().parse::<f64>().unwrap()
            })
            .unwrap()
            .expect("aggregate_spans_f64 should succeed");
        assert_eq!(got, vec![(0, [10.0], 3), (1, [10.0], 3), (2, [3.5], 1)]);
    }

    /// A block whose deflate body is damaged is not read when it lies between
    /// the queried rows, so the read answers as it does on the intact file;
    /// with a queried row in it the read fails, as the line-by-line read does.
    #[test]
    fn query_windows_parallel_passes_over_a_damaged_block_between_windows() {
        let dir = tempfile::tempdir().unwrap();
        let data = dir.path().join("damaged-between.tsv.gz");
        let blocks: Vec<Vec<u8>> = (1..=6u64)
            .map(|block| {
                (0..3)
                    .map(|row| format!("21\t{}\tX\n", 100 * block + row))
                    .collect::<String>()
                    .into_bytes()
            })
            .collect();
        let offsets = write_blocks(&data, &blocks.iter().map(Vec::as_slice).collect::<Vec<_>>());
        let position = |block: usize| bgzf::VirtualPosition::try_from((offsets[block], 0)).unwrap();
        write_tbi(&data, vec![Chunk::new(position(0), position(6))]);
        let ann = open(data.clone(), None);
        let between = [(100, 100), (501, 501)];
        let intact = lines(&ann.query_windows_parallel("21", &between).unwrap());
        assert_eq!(intact, ["21\t100\tX", "21\t501\tX"]);

        let mut bytes = std::fs::read(&data).unwrap();
        let body = usize::try_from(offsets[2]).unwrap() + BGZF_HEADER_BYTES + 6 + 3;
        bytes[body] ^= 0xff;
        bytes[body + 1] ^= 0xff;
        std::fs::write(&data, &bytes).unwrap();
        let damaged =
            &bytes[usize::try_from(offsets[2]).unwrap()..usize::try_from(offsets[3]).unwrap()];
        assert!(ann.inflate_block(damaged).is_err());

        assert_eq!(
            lines(&ann.query_windows_parallel("21", &between).unwrap()),
            intact
        );
        let inside = [(100, 100), (301, 301), (501, 501)];
        let by_sweep = ann.query_windows("21", &inside).unwrap_err().to_string();
        assert_eq!(
            ann.query_windows_parallel("21", &inside)
                .unwrap_err()
                .to_string(),
            by_sweep
        );
    }

    /// Rows out of order, which no `tabix` index is built on, are read as the
    /// line-by-line read reads them: a block whose rows start before those of
    /// the block before it bounds no stretch of blocks to pass over.
    #[test]
    fn query_windows_parallel_passes_over_no_block_among_rows_out_of_order() {
        let dir = tempfile::tempdir().unwrap();
        let data = dir.path().join("unsorted.tsv.gz");
        let blocks: [&[u8]; 5] = [
            b"21\t50\tX\n21\t51\tX\n",
            b"21\t100\tX\n",
            b"\n21\t7\tX\n21\t8\tX\n",
            b"\n21\t300\tX\n",
            b"21\t400\tX\n",
        ];
        let offsets = write_blocks(&data, &blocks);
        let position = |block: usize| bgzf::VirtualPosition::try_from((offsets[block], 0)).unwrap();
        write_tbi(&data, vec![Chunk::new(position(0), position(5))]);
        let ann = open(data, None);
        let windows = [(100, 100)];
        let by_sweep = lines(&ann.query_windows("21", &windows).unwrap());
        assert_eq!(by_sweep, ["21\t100\tX"]);
        assert_eq!(
            lines(&ann.query_windows_parallel("21", &windows).unwrap()),
            by_sweep
        );
    }

    /// A line that starts in the block past a chunk's end block and runs
    /// through the one after it is left open by the blocks read for the chunk,
    /// so the cluster answers through `query_windows`; read as its own chunk,
    /// the line comes whole from the three blocks it spans.
    #[test]
    fn query_windows_parallel_answers_a_cluster_whose_blocks_leave_a_line_open() {
        let dir = tempfile::tempdir().unwrap();
        let data = dir.path().join("long.tsv.gz");
        let mut first = b"21\t1000\tX\n21\t1002\tX\n21\t1004\tX\n".to_vec();
        let long_line_at = first.len();
        first.extend_from_slice(b"21\t20000\t");
        first.extend(std::iter::repeat_n(b'X', 40));
        let middle = vec![b'X'; 60_000];
        let mut last = vec![b'X'; 100];
        last.push(b'\n');
        let after_long_line = last.len();
        last.extend_from_slice(b"21\t40000\tX\n21\t40002\tX\n");
        let offsets = write_blocks(&data, &[&first, &middle, &last]);
        let position = |block: u64, offset: usize| {
            bgzf::VirtualPosition::try_from((block, u16::try_from(offset).unwrap())).unwrap()
        };
        let bins = vec![
            (
                tile_bin(1000),
                vec![Chunk::new(
                    position(offsets[0], 0),
                    position(offsets[0], long_line_at),
                )],
            ),
            (
                tile_bin(20000),
                vec![Chunk::new(
                    position(offsets[0], long_line_at),
                    position(offsets[2], after_long_line),
                )],
            ),
            (
                tile_bin(40000),
                vec![Chunk::new(
                    position(offsets[2], after_long_line),
                    position(offsets[3], 0),
                )],
            ),
        ];
        let linear = vec![
            position(offsets[0], 0),
            position(offsets[0], long_line_at),
            position(offsets[2], after_long_line),
        ];
        write_tbi_bins(&data, bins, linear);
        let ann = open(data, None);

        for windows in [
            vec![(1000, 1000), (1004, 1004)],
            vec![(20000, 20000)],
            vec![(1002, 1002), (20000, 20000), (40002, 40002)],
        ] {
            let by_sweep = lines(&ann.query_windows("21", &windows).unwrap());
            assert_eq!(by_sweep.len(), windows.len(), "{windows:?}");
            assert_eq!(
                lines(&ann.query_windows_parallel("21", &windows).unwrap()),
                by_sweep,
                "{windows:?}"
            );
        }
        let long = ann.query_windows_parallel("21", &[(20000, 20000)]).unwrap();
        assert_eq!(long[0].columns[2].len(), 60_140);
    }

    /// A cluster whose span ends past the index's last addressable position
    /// (2^29 for a `.tbi`) still answers as the per-window query does: the
    /// index refuses the span, the window short of that position holds two
    /// records, and the window reaching past it is read to that position, as
    /// `tabix blocks.tsv.gz 21:5010500-600000000` prints the file's 3328
    /// records from 5010504 on.
    #[test]
    fn query_windows_answers_a_cluster_the_index_refuses_window_by_window() {
        let dir = tempfile::tempdir().unwrap();
        let blocks = fixture_with_index(dir.path(), "blocks.tsv.gz", "tbi");
        let ann = open(blocks, None);
        let windows = [(5_010_000, 5_010_010), (5_010_500, 600_000_000)];
        let mut by_query: Vec<String> = Vec::new();
        for &(start, end) in &windows {
            by_query.extend(lines(&ann.query("21", start, end).unwrap()));
        }
        assert_eq!(by_query.len(), 2 + 3328);
        assert_eq!(
            by_query[..3],
            [
                "21\t5010000\tA\tC\t0.000",
                "21\t5010007\tC\tG\t0.919",
                "21\t5010504\tA\tC\t0.168"
            ]
        );
        assert_eq!(by_query[by_query.len() - 1], "21\t5033793\tT\tA\t0.681");
        assert_eq!(
            lines(&ann.query("21", 5_010_500, 600_000_000).unwrap()),
            lines(&ann.query("21", 5_010_500, 1 << 29).unwrap())
        );
        assert_eq!(lines(&ann.query_windows("21", &windows).unwrap()), by_query);
    }

    /// `query_batch` as it reads an index the start column alone does not
    /// build: the regions bridged across `GAP_BRIDGE`, each merged region read
    /// whole and every record of it kept, filed as the batch files it.
    fn gap_bridged_batch(
        ann: &TabixAnnotator,
        chr: &str,
        regions: &[(u64, u64)],
    ) -> BatchQueryResult {
        let mut intervals: Vec<(u64, u64)> = regions
            .iter()
            .map(|&(start, end)| normalize_range_bounds(start, end))
            .collect();
        intervals.sort_by_key(|&(start, _)| start);
        let mut by_start: BTreeMap<u64, Vec<TabixRecord>> = BTreeMap::new();
        let mut previous_end: Option<u64> = None;
        for (start, end) in merge_intervals(&intervals, GAP_BRIDGE) {
            for record in ann.query_tabix_region(chr, start, end).unwrap() {
                if previous_end.is_some_and(|end| record.start <= end) {
                    continue;
                }
                let filed_at = if ann.rows_as_tabix_indexes_them {
                    record.start.max(1)
                } else {
                    record.start
                };
                by_start.entry(filed_at).or_default().push(record);
            }
            previous_end = Some(end);
        }
        BatchQueryResult::from_records(HashMap::from([(chr.to_string(), by_start)]))
    }

    /// On a start-only index `query_batch` reads the regions as windows, with
    /// no bridge across the bases between them, and each region's `lookup`
    /// is the bridged read's: a dense table with regions 900 bases apart, two
    /// clusters in one index tile, overlapping and touching regions, an
    /// insertion's swapped pair, a region past the index's last position, and
    /// rows at position 0 filed at the first base.
    #[test]
    fn query_batch_on_a_start_only_index_looks_up_each_region_as_the_bridged_read() {
        use crate::test_fixtures::{write_tabix_fixture, IndexSpec};

        let dir = tempfile::tempdir().unwrap();
        let dense = open(fixture_with_index(dir.path(), "blocks.tsv.gz", "tbi"), None);
        let regions: Vec<(u64, u64)> = vec![
            (5_010_000, 5_010_000),
            (5_010_900, 5_010_910),
            (5_010_905, 5_010_920),
            (5_010_921, 5_010_930),
            (5_016_000, 5_016_050),
            (5_029_890, 5_029_880),
            (5_033_790, 600_000_000),
        ];
        let below = write_tabix_fixture(
            dir.path(),
            "zero.tsv.gz",
            &[
                "21\t0\tat_zero",
                "21\t-2\tbelow",
                "21\t1\tat_one",
                "21\t2\tat_two",
            ],
            IndexSpec::standard(),
        );
        let at_zero = open(below, None).reading_rows_as_tabix_indexes_them();
        let first_bases: Vec<(u64, u64)> = vec![(1, 0), (2, 2), (0, 3)];
        for (ann, regions) in [(&dense, &regions), (&at_zero, &first_bases)] {
            let queried: Vec<(&str, u64, u64)> = regions
                .iter()
                .map(|&(start, end)| ("21", start, end))
                .collect();
            let windowed = ann.query_batch(&queried).unwrap();
            let bridged = gap_bridged_batch(ann, "21", regions);
            for &(start, end) in regions {
                assert_eq!(
                    lines(windowed.lookup("21", start, end)),
                    lines(bridged.lookup("21", start, end)),
                    "{start}-{end}"
                );
            }
        }
        let from_zero = at_zero.query_batch(&[("21", 0, 3)]).unwrap();
        assert_eq!(
            from_zero.lookup("21", 0, 3).len(),
            4,
            "the rows at 0 are read"
        );
        // The rows between two regions 900 bases apart are not kept.
        let apart = [(5_010_000, 5_010_000), (5_010_903, 5_010_903)];
        let windowed = dense
            .query_batch(&apart.map(|(start, end)| ("21", start, end)))
            .unwrap();
        let bridged = gap_bridged_batch(&dense, "21", &apart);
        assert_eq!(windowed.lookup("21", 5_010_000, 5_010_903).len(), 2);
        assert_eq!(bridged.lookup("21", 5_010_000, 5_010_903).len(), 130);
    }

    /// A batch whose one wide span ends past the index's last addressable
    /// position merges with its neighbours' spans into one region; the region
    /// is read to that position, so the neighbours keep their records.
    #[test]
    fn query_batch_keeps_a_merged_region_one_span_reaches_past_the_index_limit() {
        let dir = tempfile::tempdir().unwrap();
        let blocks = fixture_with_index(dir.path(), "blocks.tsv.gz", "tbi");
        let ann = open(blocks, None);
        let batch = ann
            .query_batch(&[
                ("21", 5_010_000, 600_000_000),
                ("21", 5_010_007, 5_010_007),
                ("21", 5_033_793, 5_033_793),
            ])
            .unwrap();
        assert_eq!(
            lines(batch.lookup("21", 5_010_007, 5_010_007)),
            ["21\t5010007\tC\tG\t0.919"]
        );
        assert_eq!(
            lines(batch.lookup("21", 5_033_793, 5_033_793)),
            ["21\t5033793\tT\tA\t0.681"]
        );
    }

    /// `limit.tsv.gz` holds the rows `tabix` indexes at 2^29, the last
    /// position a `.tbi` holds: one ending there, one starting there and one
    /// ending a base short of it. Expected lines are the output of
    /// `tabix limit.tsv.gz <region>` for each region, which prints nothing
    /// for a region starting past that position.
    #[test]
    fn query_returns_the_rows_at_the_last_position_a_tbi_holds() {
        let dir = tempfile::tempdir().unwrap();
        let limit = fixture_with_index(dir.path(), "limit.tsv.gz", "tbi");
        let ann = open(limit, Some(2));
        let last: u64 = 1 << 29;
        let one_short = "21\t536869000\t536870911\tends_one_short";
        let at_last = [
            "21\t536870000\t536870912\tends_at_limit",
            "21\t536870912\t536870912\tstarts_at_limit",
        ];
        assert_eq!(lines(&ann.query("21", last, last).unwrap()), at_last);
        assert_eq!(
            lines(&ann.query("21", last - 1, last - 1).unwrap()),
            [one_short, at_last[0]]
        );
        assert_eq!(lines(&ann.query("21", last, 600_000_000).unwrap()), at_last);
        assert_eq!(
            lines(&ann.query("21", 1_500, 600_000_000).unwrap()),
            [
                "21\t1000\t2000\tordinary",
                one_short,
                at_last[0],
                at_last[1]
            ]
        );
        assert!(ann.query("21", last + 1, last + 1).unwrap().is_empty());
        let batch = ann
            .query_batch(&[("21", 1_500, 1_500), ("21", last, last)])
            .unwrap();
        assert_eq!(
            lines(batch.lookup("21", 1_500, 1_500)),
            ["21\t1000\t2000\tordinary"]
        );
        assert_eq!(lines(batch.lookup("21", last, last)), at_last);
        // Each region as a window: a span index answers a window as `query`
        // answers its region.
        assert_eq!(window_lines(&ann, &[(last, last)]), at_last);
        assert_eq!(
            window_lines(&ann, &[(last - 1, last - 1)]),
            [one_short, at_last[0]]
        );
        assert_eq!(window_lines(&ann, &[(last, 600_000_000)]), at_last);
        assert_eq!(
            window_lines(&ann, &[(1_500, 600_000_000)]),
            [
                "21\t1000\t2000\tordinary",
                one_short,
                at_last[0],
                at_last[1]
            ]
        );
        assert!(window_lines(&ann, &[(last + 1, last + 1)]).is_empty());
        assert_eq!(
            window_lines(&ann, &[(1_500, 1_500), (last, last)]),
            ["21\t1000\t2000\tordinary", at_last[0], at_last[1]]
        );
    }

    /// `limit_csi.tsv.gz`, written by `bgzip --binary` and indexed by
    /// `tabix -C -s 1 -b 2 -e 3`, holds the rows at 2^38, the last position
    /// that `.csi` holds (`min_shift` 14, depth 8): one ending there, one
    /// starting there and one ending a base short of it. Expected lines are
    /// the output of `tabix limit_csi.tsv.gz <region>` for each region, which
    /// prints nothing for a region starting past that position.
    #[test]
    fn query_returns_the_rows_at_the_last_position_a_csi_holds() {
        let dir = tempfile::tempdir().unwrap();
        let limit = fixture_with_index(dir.path(), "limit_csi.tsv.gz", "csi");
        let ann = open(limit, Some(2));
        assert_eq!((ann.index.min_shift(), ann.index.depth()), (14, 8));
        let last: u64 = 1 << 38;
        let one_short = "21\t274877906000\t274877906943\tends_one_short";
        let at_last = [
            "21\t274877906500\t274877906944\tends_at_limit",
            "21\t274877906944\t274877906944\tstarts_at_limit",
        ];
        assert_eq!(lines(&ann.query("21", last, last).unwrap()), at_last);
        assert_eq!(
            lines(&ann.query("21", last - 1, last - 1).unwrap()),
            [one_short, at_last[0]]
        );
        assert_eq!(
            lines(&ann.query("21", last, 300_000_000_000).unwrap()),
            at_last
        );
        assert_eq!(
            lines(&ann.query("21", 1_500, 300_000_000_000).unwrap()),
            [
                "21\t1000\t2000\tordinary",
                one_short,
                at_last[0],
                at_last[1]
            ]
        );
        assert!(ann.query("21", last + 1, last + 1).unwrap().is_empty());
        let batch = ann
            .query_batch(&[("21", 1_500, 1_500), ("21", last, last)])
            .unwrap();
        assert_eq!(
            lines(batch.lookup("21", 1_500, 1_500)),
            ["21\t1000\t2000\tordinary"]
        );
        assert_eq!(lines(batch.lookup("21", last, last)), at_last);
        // Each region as a window: a span index answers a window as `query`
        // answers its region.
        assert_eq!(window_lines(&ann, &[(last, last)]), at_last);
        assert_eq!(
            window_lines(&ann, &[(last - 1, last - 1)]),
            [one_short, at_last[0]]
        );
        assert_eq!(window_lines(&ann, &[(last, 300_000_000_000)]), at_last);
        assert_eq!(
            window_lines(&ann, &[(1_500, 300_000_000_000)]),
            [
                "21\t1000\t2000\tordinary",
                one_short,
                at_last[0],
                at_last[1]
            ]
        );
        assert!(window_lines(&ann, &[(last + 1, last + 1)]).is_empty());
        assert_eq!(
            window_lines(&ann, &[(1_500, 1_500), (last, last)]),
            ["21\t1000\t2000\tordinary", at_last[0], at_last[1]]
        );
    }

    /// `limit_csi_start.tsv.gz`, written by `bgzip --binary` and indexed by
    /// `tabix -C -s 1 -b 2 -e 2`, holds two rows at 2^38, the last position
    /// that `.csi` holds (`min_shift` 14, depth 8), one a base short of it and
    /// one at 1000. An index on the start column alone takes `query_windows`
    /// past the window-by-window answer of a span index, to the read of a
    /// batch in one pass. Expected lines are the output of
    /// `tabix limit_csi_start.tsv.gz <region>` for the region of each window,
    /// in window order. The index lookup takes no bound past 2^38 - 1, so
    /// `query` answers a cluster of windows that reaches 2^38 and the sweep a
    /// cluster short of it.
    #[test]
    fn query_windows_reads_the_last_position_a_csi_holds_in_one_pass() {
        let dir = tempfile::tempdir().unwrap();
        let limit = fixture_with_index(dir.path(), "limit_csi_start.tsv.gz", "csi");
        let ann = open(limit, None);
        assert_eq!((ann.index.min_shift(), ann.index.depth()), (14, 8));
        let last: u64 = 1 << 38;
        let one_short = "21\t274877906943\tone_short";
        let at_last = [
            "21\t274877906944\tat_limit",
            "21\t274877906944\talso_at_limit",
        ];
        let lookup = |position: u64| {
            let position = Position::try_from(position as usize).unwrap();
            ann.index.query(0, (position..=position).into())
        };
        assert!(lookup(last - 1).is_ok());
        assert!(lookup(last).is_err());

        assert_eq!(window_lines(&ann, &[(last, last)]), at_last);
        assert_eq!(window_lines(&ann, &[(last - 1, last - 1)]), [one_short]);
        assert_eq!(window_lines(&ann, &[(last, 300_000_000_000)]), at_last);
        assert_eq!(
            window_lines(&ann, &[(1_500, 300_000_000_000)]),
            [one_short, at_last[0], at_last[1]]
        );
        assert!(window_lines(&ann, &[(last + 1, last + 1)]).is_empty());
        // One batch of two clusters, the second reaching 2^38 and past it.
        assert_eq!(
            window_lines(
                &ann,
                &[
                    (1_000, 1_000),
                    (last - 1, last - 1),
                    (last, last),
                    (last + 1, last + 10)
                ]
            ),
            ["21\t1000\tordinary", one_short, at_last[0], at_last[1]]
        );
    }

    /// A query answered from two chunks returns every record of both, each
    /// once. A span record sits in a bin above the point records', so its chunk
    /// lies apart from theirs in the file, and a read buffered in bulk past its
    /// chunk's end takes in the second chunk's records before the seek to that
    /// chunk reads them again.
    #[test]
    fn records_from_a_second_index_chunk_are_returned() {
        let dir = tempfile::tempdir().unwrap();
        // Points every 100 bp from 100 to 47900, with one record spanning
        // 16000..40000 inserted in start order: 480 records, about 10 KB, so
        // the bytes from the span record to the end fit one 8 KB fill.
        let mut rows: Vec<String> = vec!["#chrom\tstart\tend\tname".to_string()];
        for start in (100..48000).step_by(100) {
            if start == 16000 {
                rows.push("21\t16000\t40000\tlong16000_40000".to_string());
            }
            rows.push(format!("21\t{start}\t{start}\tp{start}"));
        }
        let lines_in: Vec<&str> = rows.iter().map(String::as_str).collect();
        let long = lines_in.iter().position(|l| l.contains("long")).unwrap();
        let first_in_window = lines_in
            .iter()
            .position(|l| l.starts_with("21\t32800\t"))
            .unwrap();
        let data = write_multi_chunk_fixture(
            dir.path(),
            &lines_in,
            &[(long..long + 1, 0), (first_in_window..lines_in.len(), 0)],
        );
        let ann = open(data, Some(2));

        // The precondition the test rests on: the index answers with two chunks.
        let chunks = ann
            .index
            .query(
                0,
                (Position::new(39000).unwrap()..=Position::new(39000).unwrap()).into(),
            )
            .unwrap();
        assert_eq!(chunks.len(), 2);

        assert_eq!(
            lines(&ann.query("21", 39000, 39000).unwrap()),
            [
                "21\t16000\t40000\tlong16000_40000",
                "21\t39000\t39000\tp39000"
            ]
        );
        // The long record and the 152 points from 32800 to 47900, each once.
        let window = lines(&ann.query("21", 32800, 47900).unwrap());
        assert_eq!(window.len(), 153);
        assert_eq!(window[0], "21\t16000\t40000\tlong16000_40000");
        assert_eq!(window[1], "21\t32800\t32800\tp32800");
        let batch = ann
            .query_batch(&[("21", 39000, 39000), ("21", 40000, 40000)])
            .unwrap();
        assert_eq!(
            lines(batch.lookup("21", 39000, 39000)),
            [
                "21\t16000\t40000\tlong16000_40000",
                "21\t39000\t39000\tp39000"
            ]
        );
        assert_eq!(
            lines(batch.lookup("21", 40000, 40000)),
            [
                "21\t16000\t40000\tlong16000_40000",
                "21\t40000\t40000\tp40000"
            ]
        );
    }

    /// The row at 5031749 straddles the boundary between the fixture's two
    /// bgzf blocks, read here through the `.tbi`. Expected lines are the output
    /// of `tabix blocks.tsv.gz <region>` for each region, and
    /// `tabix blocks.tsv.gz 21 | wc -l` is 3400.
    #[test]
    fn bgzf_block_boundary_record_is_returned() {
        let dir = tempfile::tempdir().unwrap();
        let data = fixture_with_index(dir.path(), "blocks.tsv.gz", "tbi");
        assert_eq!(
            find_index_path(&data).unwrap(),
            dir.path().join("blocks.tsv.gz.tbi")
        );
        let ann = open(data, None);

        // tabix blocks.tsv.gz 21:5031749-5031749
        assert_eq!(
            lines(&ann.query("21", 5031749, 5031749).unwrap()),
            ["21\t5031749\tT\tG\t0.333"]
        );
        // tabix blocks.tsv.gz 21:5031735-5031763
        assert_eq!(
            lines(&ann.query("21", 5031735, 5031763).unwrap()),
            [
                "21\t5031735\tC\tA\t0.495",
                "21\t5031742\tG\tC\t0.414",
                "21\t5031749\tT\tG\t0.333",
                "21\t5031756\tA\tC\t0.252",
                "21\t5031763\tC\tG\t0.171",
            ]
        );
        // tabix blocks.tsv.gz 21:5031748-5031748 and 21:5031750-5031750 print nothing.
        assert!(ann.query("21", 5031748, 5031748).unwrap().is_empty());
        assert!(ann.query("21", 5031750, 5031750).unwrap().is_empty());
        // tabix blocks.tsv.gz 21:5010000-5010007
        assert_eq!(
            lines(&ann.query("21", 5010000, 5010007).unwrap()),
            ["21\t5010000\tA\tC\t0.000", "21\t5010007\tC\tG\t0.919"]
        );
        // tabix blocks.tsv.gz 21:5033779-5033793, entirely in the second block.
        assert_eq!(
            lines(&ann.query("21", 5033779, 5033793).unwrap()),
            [
                "21\t5033779\tC\tG\t0.843",
                "21\t5033786\tG\tT\t0.762",
                "21\t5033793\tT\tA\t0.681",
            ]
        );
        assert_eq!(ann.query("21", 5010000, 5033793).unwrap().len(), 3400);
        // `tabix blocks.tsv.gz 21` prints 3400 lines: a wide query returns each
        // record once and no fragment of a line cut by the reader.
        let every = ann.query("21", 1, 10_000_000).unwrap();
        assert_eq!(every.len(), 3400);
        assert!(every
            .iter()
            .all(|r| r.columns.len() == 5 && r.start >= 5010000));

        let batch = ann
            .query_batch(&[("21", 5031749, 5031749), ("21", 5033779, 5033793)])
            .unwrap();
        assert_eq!(
            lines(batch.lookup("21", 5031749, 5031749)),
            ["21\t5031749\tT\tG\t0.333"]
        );
        assert_eq!(batch.lookup("21", 5033779, 5033793).len(), 3);
    }

    /// A region query must return every record in range, not only the first.
    ///
    /// Records in a small file share one bgzf block, so a chunk's end is that
    /// block's boundary. A loop that compares the reader's `virtual_position()`
    /// against `chunk.end()` after each `read_line` exits holding one record,
    /// because `BufReader` fills in bulk and the position reaches the boundary as
    /// soon as the first line is pulled. `tabix f.gz 21:100-102` on an
    /// htslib-built copy of this fixture returns 3 rows.
    #[test]
    fn region_query_returns_every_record_in_range() {
        use crate::test_fixtures::{write_tabix_fixture, IndexSpec};

        let dir = tempfile::tempdir().unwrap();
        let lines = ["#chrom\tpos\tval", "21\t100\t1", "21\t101\t2", "21\t102\t3"];
        let path = write_tabix_fixture(dir.path(), "multi.txt.gz", &lines, IndexSpec::standard());
        let ann = TabixAnnotator::open(TabixConfig {
            file_path: path,
            chr_col: 0,
            start_col: 1,
            end_col: None,
            ref_col: None,
            alt_col: None,
            zero_based: false,
        })
        .unwrap();

        let recs = ann.query("21", 100, 102).unwrap();
        assert_eq!(
            recs.len(),
            3,
            "all three records share one bgzf block and must all be returned"
        );
        assert_eq!(
            recs.iter().map(|r| r.start).collect::<Vec<_>>(),
            vec![100, 101, 102]
        );

        // The region filter must still exclude out-of-range records that the
        // coarse, bin-granular index legitimately includes in the chunk.
        let narrowed = ann.query("21", 101, 101).unwrap();
        assert_eq!(narrowed.len(), 1);
        assert_eq!(narrowed[0].start, 101);

        let batch = ann.query_batch(&[("21", 100, 102)]).unwrap();
        assert_eq!(batch.lookup("21", 100, 102).len(), 3);
    }

    /// A VCF's records end at their INFO `END` when `end_col` names the INFO
    /// column and `ref_col` the REF column, as `tabix -p vcf` (htslib 1.11 or
    /// later) reads them (`tabix -p vcf` on this file prints the deletion for
    /// `21:250-250` and `21:300-300`, nothing for `21:301-301`); an `END` is
    /// read to its first non-digit (`END=165abc` ends at 165) and one before
    /// the start is ignored, as htslib 1.11 and later ignore it with one
    /// warning (`tabix` 1.22 indexes the file and prints the record for
    /// `21:153-153` by its reference allele's span), where 1.10 refuses to
    /// index the file (`hts_idx_push`: `end < begin`) and 1.9 indexes the
    /// inverted span silently, so `tabix` 1.9 prints the record for no
    /// position, `21:153-153` included; a record without a usable `END` ends
    /// at its start plus its REF allele's length less one (`tabix -p vcf`
    /// prints the four-base `del_ref` for `21:143-143` and not for
    /// `21:144-144`, and the `END=50` record for `21:153-153`), one base for a
    /// row with no REF cell. Without a `ref_col` the column is a generic end
    /// column, which no INFO text leads with an integer, so every record ends
    /// at its start.
    #[test]
    fn vcf_info_end_key_is_the_record_end() {
        use crate::test_fixtures::{write_tabix_fixture, IndexSpec};

        let dir = tempfile::tempdir().unwrap();
        let lines_in = [
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
            "21\t100\tsv_del\tN\t<deletion>\t.\t.\tdbVar;SVTYPE=deletion;END=300;IMPRECISE",
            "21\t120\tsv_no_end\tN\t<insertion>\t.\t.\tSVTYPE=insertion",
            "21\t130\tsv_bad_end\tN\t<insertion>\t.\t.\tSVTYPE=insertion;END=x",
            "21\t140\tdel_ref\tACGT\tA\t.\t.\tDP=3",
            "21\t145\tend_in_ref\tACGT\tA\t.\t.\tEND=146",
            "21\t150\tend_before_start\tACGT\t<deletion>\t.\t.\tSVTYPE=deletion;END=50",
            "21\t160\tend_with_tail\tN\t<deletion>\t.\t.\tSVTYPE=deletion;END=165abc",
            "21\t170\tshort_row\tTAC",
            "21\t180\tno_ref",
        ];
        let path = write_tabix_fixture(dir.path(), "svs.vcf.gz", &lines_in, IndexSpec::standard());
        let spans_at = |ann: &TabixAnnotator, pos: u64| -> Vec<String> {
            ann.query("21", pos, pos)
                .unwrap()
                .iter()
                .map(|r| format!("{}:{}-{}", r.columns[2], r.start, r.end))
                .collect()
        };

        let without_ref = open(path.clone(), Some(7));
        assert_eq!(spans_at(&without_ref, 100), ["sv_del:100-100"]);
        assert!(spans_at(&without_ref, 250).is_empty());
        assert_eq!(spans_at(&without_ref, 120), ["sv_no_end:120-120"]);
        assert_eq!(spans_at(&without_ref, 130), ["sv_bad_end:130-130"]);
        assert!(spans_at(&without_ref, 141).is_empty());

        let with_ref = TabixAnnotator::open(TabixConfig {
            ref_col: Some(3),
            ..config(path, Some(7))
        })
        .unwrap();
        assert_eq!(
            spans_at(&with_ref, 143),
            ["sv_del:100-300", "del_ref:140-143"]
        );
        assert_eq!(spans_at(&with_ref, 144), ["sv_del:100-300"]);
        // An `END` inside the reference allele's span is the end, as htslib
        // through 1.21, Ensembl VEP's 1.9 among them, takes the key over the
        // allele (`tabix -p vcf` prints the record for `21:146-146` and nothing
        // for `21:147-147`); 1.22 ends the record at the larger of the two.
        assert_eq!(
            spans_at(&with_ref, 146),
            ["sv_del:100-300", "end_in_ref:145-146"]
        );
        assert_eq!(spans_at(&with_ref, 147), ["sv_del:100-300"]);
        assert_eq!(spans_at(&with_ref, 131), ["sv_del:100-300"]);
        assert_eq!(
            spans_at(&with_ref, 153),
            ["sv_del:100-300", "end_before_start:150-153"]
        );
        assert_eq!(spans_at(&with_ref, 154), ["sv_del:100-300"]);
        assert_eq!(
            spans_at(&with_ref, 165),
            ["sv_del:100-300", "end_with_tail:160-165"]
        );
        assert_eq!(spans_at(&without_ref, 150), ["end_before_start:150-150"]);
        // A row short of its end cell spans its reference allele, as the VCF
        // preset ends it, so the query two bases past its start still returns it.
        assert_eq!(
            spans_at(&with_ref, 172),
            ["sv_del:100-300", "short_row:170-172"]
        );
        assert_eq!(spans_at(&with_ref, 173), ["sv_del:100-300"]);
        assert!(spans_at(&without_ref, 171).is_empty());
        // A row with no reference cell keeps the one base its start column
        // gives it, the span htslib's `tbx_parse1` replaces only for a REF cell
        // of one or more bases, so a query from its start returns it and one
        // ending the base before it does not; without a reference column it is
        // one base as well.
        let spans_in = |ann: &TabixAnnotator, start: u64, end: u64| -> Vec<String> {
            ann.query("21", start, end)
                .unwrap()
                .iter()
                .map(|r| format!("{}:{}-{}", r.columns[2], r.start, r.end))
                .collect()
        };
        assert_eq!(
            spans_in(&with_ref, 180, 182),
            ["sv_del:100-300", "no_ref:180-180"]
        );
        assert_eq!(spans_in(&with_ref, 179, 179), ["sv_del:100-300"]);
        assert_eq!(spans_in(&without_ref, 180, 182), ["no_ref:180-180"]);

        assert_eq!(info_end("SVTYPE=deletion;END=300;IMPRECISE"), Some(300));
        assert_eq!(info_end("END=300"), Some(300));
        assert_eq!(info_end("END=300abc"), Some(300));
        assert_eq!(info_end("SVTYPE=deletion;END=x"), None);
        assert_eq!(info_end("SVTYPE=deletion"), None);
        assert_eq!(info_end("CIEND=1;SEND=5"), None);
    }

    #[test]
    fn test_merge_intervals_empty() {
        assert!(merge_intervals(&[], GAP_BRIDGE).is_empty());
    }

    #[test]
    fn test_merge_intervals_single() {
        let merged = merge_intervals(&[(100, 200)], GAP_BRIDGE);
        assert_eq!(merged, vec![(100, 200)]);
    }

    #[test]
    fn test_merge_intervals_overlapping() {
        // All three intervals are within 1000bp gap, so they merge into one.
        let merged = merge_intervals(&[(100, 200), (150, 300), (500, 600)], GAP_BRIDGE);
        assert_eq!(merged, vec![(100, 600)]);
    }

    #[test]
    fn test_merge_intervals_adjacent_within_gap() {
        let merged = merge_intervals(&[(100, 200), (800, 900)], GAP_BRIDGE);
        assert_eq!(merged, vec![(100, 900)]);
    }

    #[test]
    fn test_merge_intervals_far_apart() {
        let merged = merge_intervals(&[(100, 200), (5000, 6000)], GAP_BRIDGE);
        assert_eq!(merged, vec![(100, 200), (5000, 6000)]);
    }

    #[test]
    fn test_allele_normalize_snv() {
        let (r, a, offset) = allele_match::normalize_alleles("A", "G");
        assert_eq!(r, "A");
        assert_eq!(a, "G");
        assert_eq!(offset, 0);
    }

    #[test]
    fn test_allele_normalize_deletion() {
        let (r, a, offset) = allele_match::normalize_alleles("ACGT", "A");
        assert_eq!(r, "CGT");
        assert_eq!(a, "-");
        assert_eq!(offset, 1);
    }

    #[test]
    fn test_allele_normalize_insertion() {
        let (r, a, offset) = allele_match::normalize_alleles("A", "ACGT");
        assert_eq!(r, "-");
        assert_eq!(a, "CGT");
        assert_eq!(offset, 1);
    }

    #[test]
    fn test_allele_normalize_suffix_trim() {
        let (r, a, offset) = allele_match::normalize_alleles("TAC", "TC");
        assert_eq!(r, "A");
        assert_eq!(a, "-");
        assert_eq!(offset, 1);
    }

    #[test]
    fn test_chr_candidate_resolution() {
        let cands = chromosome_query_candidates("1");
        assert!(cands.contains(&"1".to_string()));
        assert!(cands.contains(&"chr1".to_string()));

        let cands_mt = chromosome_query_candidates("chrM");
        assert!(cands_mt.contains(&"chrM".to_string()));
        assert!(cands_mt.contains(&"M".to_string()));
        assert!(cands_mt.contains(&"MT".to_string()));
    }

    /// On GRCh37 `MT` and `chrMT` name the assembly's mitochondrial sequence
    /// and `chrM` and `M` another one, so the names tried with no check of
    /// the table's rows are those `BaseVepTabixPlugin.pm:693-708` tries,
    /// inside the name's pair; every other name, GRCh38 and a run without an
    /// assembly keep every spelling.
    #[test]
    fn a_mitochondrial_name_stays_in_its_pair_on_grch37() {
        let grch37 = Some(Assembly::Grch37);
        for (name, tried) in [
            ("MT", ["MT", "chrMT"]),
            ("chrMT", ["chrMT", "MT"]),
            ("chrM", ["chrM", "M"]),
            ("M", ["M", "chrM"]),
            ("mt", ["mt", "chrmt"]),
        ] {
            assert_eq!(plugin_table_candidates(name, grch37), tried, "{name}");
        }
        assert_eq!(
            plugin_table_candidates("ChrM", grch37),
            ["ChrM", "M", "chrM"]
        );
        assert_eq!(
            plugin_table_candidates("21", grch37),
            chromosome_query_candidates("21")
        );
        for assembly in [Some(Assembly::Grch38), None] {
            for name in ["MT", "chrM"] {
                assert_eq!(
                    plugin_table_candidates(name, assembly),
                    chromosome_query_candidates(name),
                    "{name} under {assembly:?}"
                );
            }
        }
        for name in ["M", "MT", "chrM", "chrMT", "ChrMt"] {
            assert!(is_mitochondrial_name(name), "{name}");
        }
        for name in ["1", "chr1", "MT2", "chrMito", "Mito", ""] {
            assert!(!is_mitochondrial_name(name), "{name}");
        }
    }

    /// A mitochondrial record on GRCh37 is named to its table by its own
    /// spelling (`$vf->{chr}`), which says which pair of names it is of; every
    /// other record, and every record on GRCh38 or without an assembly, by the
    /// cache's name of its contig.
    #[test]
    fn table_contig_is_the_records_own_spelling_for_a_mitochondrial_record_on_grch37() {
        let record = |spelling: &str| {
            InputVariant::new(spelling.into(), 3460, 3460, b"G".to_vec(), b"A".to_vec())
        };
        for spelling in ["MT", "chrMT", "chrM", "M"] {
            let record = record(spelling);
            assert_eq!(table_contig(&record, Some(Assembly::Grch37)), spelling);
            for assembly in [Some(Assembly::Grch38), None] {
                assert_eq!(
                    table_contig(&record, assembly),
                    "MT",
                    "{spelling} under {assembly:?}"
                );
            }
        }
        assert_eq!(table_contig(&record("chr21"), Some(Assembly::Grch37)), "21");
    }

    use crate::test_fixtures::{made_up_alternate, made_up_reference, made_up_rows, repeated_base};

    /// A made-up five-column table naming its one contig `contig`, with one
    /// row at each of `positions` ([`made_up_rows`]).
    fn made_up_table(
        dir: &Path,
        name: &str,
        contig: &str,
        bases: &[u8],
        positions: impl Iterator<Item = usize>,
        offset: usize,
    ) -> PathBuf {
        use crate::test_fixtures::{write_tabix_fixture, IndexSpec};
        let mut lines = vec!["#chr\tpos\tref\talt\tscore".to_string()];
        lines.extend(made_up_rows(
            contig,
            bases,
            positions,
            offset,
            |contig, position, reference, alt| {
                format!("{contig}\t{position}\t{reference}\t{alt}\t0.{position}")
            },
        ));
        write_tabix_fixture(dir, name, &lines, IndexSpec::standard())
    }

    fn allele_config(file_path: PathBuf) -> TabixConfig {
        TabixConfig {
            file_path,
            chr_col: 0,
            start_col: 1,
            end_col: None,
            ref_col: Some(2),
            alt_col: Some(3),
            zero_based: false,
        }
    }

    /// The table at `path` opened on GRCh37 with the made-up `reference`.
    fn on_grch37(path: &Path, reference: Option<&Arc<vep_fasta::IndexedFasta>>) -> TabixAnnotator {
        let mut table = TabixAnnotator::open(allele_config(path.to_path_buf()))
            .unwrap()
            .on_assembly(Some(Assembly::Grch37));
        table.frame_mut().set_reference(reference.cloned());
        table
    }

    /// On GRCh37 a contig the table names under the other pair of names than
    /// the record's is read once the table's rows are found to state the
    /// reference bases at their own positions: a record on `MT` or `chrMT`
    /// reads a table naming `chrM` or `M`, and a record on `chrM` or `M` one
    /// naming `MT` or `chrMT`.
    #[test]
    fn on_grch37_a_table_under_the_other_pair_is_read_when_its_rows_state_the_reference() {
        let dir = tempfile::tempdir().unwrap();
        let (reference, bases) = made_up_reference(dir.path(), 1600);
        for (contig, records) in [
            ("chrM", ["MT", "chrMT"]),
            ("M", ["MT", "chrMT"]),
            ("MT", ["chrM", "M"]),
            ("chrMT", ["chrM", "M"]),
        ] {
            let path = made_up_table(
                dir.path(),
                &format!("stating_{contig}_synthetic.tsv.gz"),
                contig,
                &bases,
                (13..1590).step_by(13),
                0,
            );
            let table = on_grch37(&path, Some(&reference));
            for record in records {
                let rows = table.query(record, 130, 130).unwrap();
                assert_eq!(rows.len(), 1, "record {record}, table {contig}");
                assert_eq!(rows[0].chr, contig);
                assert_eq!(rows[0].columns[4], "0.130");
                assert!(table.holds_chromosome(record), "{record} against {contig}");
                assert_eq!(table.query_windows(record, &[(130, 130)]).unwrap().len(), 1);
                assert_eq!(
                    table
                        .query_batch(&[(record, 130, 130)])
                        .unwrap()
                        .lookup(record, 130, 130)
                        .len(),
                    1
                );
            }
        }
    }

    /// A table whose rows state the bases one position on counts on another
    /// sequence: on GRCh37 no row of it is read for a record of the other
    /// pair of names, the row included whose alleles are the record's because
    /// the reference repeats its base there. A record of the table's own pair
    /// reads it, as `BaseVepTabixPlugin.pm:693-708` does.
    #[test]
    fn on_grch37_a_table_one_position_on_is_not_read_across_the_pairs() {
        let dir = tempfile::tempdir().unwrap();
        let (reference, bases) = made_up_reference(dir.path(), 1600);
        let repeated = repeated_base(&bases, 100);
        let path = made_up_table(
            dir.path(),
            "one_position_on_synthetic.tsv.gz",
            "chrM",
            &bases,
            10..1590,
            1,
        );
        let table = on_grch37(&path, Some(&reference));
        for record in ["MT", "chrMT"] {
            for position in [130, repeated as u64] {
                assert!(
                    table.query(record, position, position).unwrap().is_empty(),
                    "record {record} at {position}"
                );
            }
            assert!(!table.holds_chromosome(record));
        }
        for record in ["chrM", "M"] {
            let rows = table
                .query(record, repeated as u64, repeated as u64)
                .unwrap();
            assert_eq!(rows.len(), 1, "record {record}");
            assert_eq!(rows[0].columns[2].as_bytes(), [bases[repeated - 1]]);
        }
    }

    /// The check takes more than rows that agree: a table of rows at fewer
    /// than eight positions is not read across the pairs though each of its
    /// rows states the reference, a row past the end of the reference
    /// sequence refuses a table whose other rows state it, and one row that
    /// states another base refuses a table.
    #[test]
    fn on_grch37_a_few_agreeing_rows_do_not_pass_and_one_row_of_another_sequence_refuses() {
        let dir = tempfile::tempdir().unwrap();
        let (reference, bases) = made_up_reference(dir.path(), 1600);
        let read = |name: &str, lines: Vec<String>| {
            use crate::test_fixtures::{write_tabix_fixture, IndexSpec};
            let path = write_tabix_fixture(dir.path(), name, &lines, IndexSpec::standard());
            let table = on_grch37(&path, Some(&reference));
            table.query("MT", 130, 130).unwrap().len()
        };
        let row = |position: usize, offset: usize| {
            let reference = bases[position - 1 + offset];
            format!(
                "chrM\t{position}\t{}\t{}\t0.{position}",
                reference as char,
                made_up_alternate(reference) as char
            )
        };
        let header = "#chr\tpos\tref\talt\tscore".to_string();

        let seven: Vec<String> = std::iter::once(header.clone())
            .chain((0..7).map(|i| row(130 + 100 * i, 0)))
            .collect();
        assert_eq!(read("seven_positions_synthetic.tsv.gz", seven), 0);

        let eight: Vec<String> = std::iter::once(header.clone())
            .chain((0..8).map(|i| row(130 + 100 * i, 0)))
            .collect();
        assert_eq!(read("eight_positions_synthetic.tsv.gz", eight), 1);

        let mut past_the_end: Vec<String> = std::iter::once(header.clone())
            .chain((13..1590).step_by(13).map(|position| row(position, 0)))
            .collect();
        past_the_end.push("chrM\t1601\tA\tC\t0.1601".to_string());
        assert_eq!(read("past_the_end_synthetic.tsv.gz", past_the_end), 0);

        let one_other_base: Vec<String> = std::iter::once(header)
            .chain((13..1590).step_by(13).map(|position| {
                if position == 650 {
                    let stated = made_up_alternate(bases[position - 1]);
                    format!("chrM\t{position}\t{}\tN\t0.{position}", stated as char)
                } else {
                    row(position, 0)
                }
            }))
            .collect();
        assert_eq!(read("one_other_base_synthetic.tsv.gz", one_other_base), 0);
    }

    /// A row is one position however often the check reads it: a table of
    /// rows at seven positions, one of them a span that reaches past the end
    /// of the reference sequence and is read again there, is not read across
    /// the pairs though each of its rows states the reference.
    #[test]
    fn on_grch37_a_span_read_again_past_the_end_is_one_position() {
        use crate::test_fixtures::{write_tabix_fixture, IndexSpec};
        let dir = tempfile::tempdir().unwrap();
        let (reference, bases) = made_up_reference(dir.path(), 1600);
        let mut lines = vec!["#chr\tpos\tend\tref\talt\tscore".to_string()];
        lines.extend((0..7).map(|i| {
            let position = 130 + 100 * i;
            let end = if i == 5 { 1700 } else { position };
            let reference = bases[position - 1];
            format!(
                "chrM\t{position}\t{end}\t{}\t{}\t0.{position}",
                reference as char,
                made_up_alternate(reference) as char
            )
        }));
        let path = write_tabix_fixture(
            dir.path(),
            "seven_positions_one_span_synthetic.tsv.gz",
            &lines,
            IndexSpec::standard().with_span_cols(1, 2, 3),
        );
        let mut table = TabixAnnotator::open(config(path, Some(2)))
            .unwrap()
            .on_assembly(Some(Assembly::Grch37));
        table.frame_mut().set_reference(Some(reference));
        table.frame_mut().set_allele_column(Some(3));
        assert!(table.query("MT", 130, 130).unwrap().is_empty());
        assert_eq!(table.query("chrM", 130, 130).unwrap().len(), 1);
    }

    /// Without a reference sequence the comparison cannot be made: on GRCh37
    /// the table is read under the record's own pair alone, as
    /// `BaseVepTabixPlugin.pm:693-708` reads it, and one warning names the
    /// table, however many records ask.
    #[test]
    fn without_a_reference_sequence_the_pairs_stay_apart_and_one_warning_names_the_table() {
        use crate::test_fixtures::Warnings;
        let dir = tempfile::tempdir().unwrap();
        let (_, bases) = made_up_reference(dir.path(), 1600);
        let path = made_up_table(
            dir.path(),
            "no_reference_synthetic.tsv.gz",
            "chrM",
            &bases,
            (13..1590).step_by(13),
            0,
        );
        let table = on_grch37(&path, None);
        let warnings = Arc::new(Warnings::default());
        tracing::subscriber::with_default(Arc::clone(&warnings), || {
            for record in ["MT", "chrMT", "MT"] {
                assert!(
                    table.query(record, 130, 130).unwrap().is_empty(),
                    "{record}"
                );
            }
            assert_eq!(table.query("chrM", 130, 130).unwrap().len(), 1);
            assert_eq!(table.query("M", 130, 130).unwrap().len(), 1);
        });
        let warnings = warnings.0.lock().unwrap();
        assert_eq!(warnings.len(), 1, "{warnings:?}");
        assert_eq!(
            warnings[0],
            format!(
                "{}: its contig chrM is not read for a mitochondrial record written MT or \
                 chrMT: on GRCh37 the names MT and chrMT are one sequence and chrM and M \
                 another, and the table's rows could not be compared with the reference \
                 sequence (no reference sequence was given; pass --fasta)",
                path.display()
            )
        );
    }

    /// A reference that holds its mitochondrial sequence as `chrM` at another
    /// length than the assembly's holds the other naming's sequence: a table
    /// whose rows state its bases is not read for a record on `MT`, and the
    /// warning says why.
    #[test]
    fn a_reference_of_the_other_naming_and_length_is_not_compared_with() {
        use crate::test_fixtures::{made_up_reference_named, Warnings};
        let dir = tempfile::tempdir().unwrap();
        let (reference, bases) = made_up_reference_named(dir.path(), "chrM", 1600);
        assert_eq!(reference.record_name("MT"), Some("chrM"));
        let path = made_up_table(
            dir.path(),
            "other_naming_synthetic.tsv.gz",
            "chrM",
            &bases,
            (13..1590).step_by(13),
            0,
        );
        let table = on_grch37(&path, Some(&reference));
        let warnings = Arc::new(Warnings::default());
        tracing::subscriber::with_default(Arc::clone(&warnings), || {
            assert!(table.query("MT", 130, 130).unwrap().is_empty());
            assert_eq!(table.query("chrM", 130, 130).unwrap().len(), 1);
        });
        let warnings = warnings.0.lock().unwrap();
        assert_eq!(warnings.len(), 1, "{warnings:?}");
        assert!(
            warnings[0].ends_with(
                "(the reference sequence holds its mitochondrial sequence under the other pair \
                 of names, at another length than the assembly's)"
            ),
            "{}",
            warnings[0]
        );
    }

    /// A reader told to keep to the record's own pair reads no contig of the
    /// other pair on GRCh37 though its rows state the reference, and warns of
    /// nothing; on GRCh38 it reads every spelling.
    #[test]
    fn a_reader_kept_to_the_own_pair_makes_no_comparison() {
        use crate::test_fixtures::Warnings;
        let dir = tempfile::tempdir().unwrap();
        let (reference, bases) = made_up_reference(dir.path(), 1600);
        let path = made_up_table(
            dir.path(),
            "own_pair_alone_synthetic.tsv.gz",
            "M",
            &bases,
            (13..1590).step_by(13),
            0,
        );
        let warnings = Arc::new(Warnings::default());
        tracing::subscriber::with_default(Arc::clone(&warnings), || {
            let mut table = on_grch37(&path, Some(&reference));
            table.frame_mut().keep_to_own_pair();
            assert!(table.query("MT", 130, 130).unwrap().is_empty());
            assert!(table.query("chrMT", 130, 130).unwrap().is_empty());
            assert_eq!(table.query("chrM", 130, 130).unwrap().len(), 1);
            let mut table = TabixAnnotator::open(allele_config(path.clone()))
                .unwrap()
                .on_assembly(Some(Assembly::Grch38));
            table.frame_mut().keep_to_own_pair();
            assert_eq!(table.query("MT", 130, 130).unwrap().len(), 1);
        });
        assert!(warnings.0.lock().unwrap().is_empty());
    }

    /// A table with no reference-allele column states no base to compare: on
    /// GRCh37 it is read under the record's own pair alone, with or without a
    /// reference sequence, and one warning names the table and the reason.
    #[test]
    fn a_table_with_no_reference_column_stays_in_the_records_pair() {
        use crate::test_fixtures::Warnings;
        let dir = tempfile::tempdir().unwrap();
        let (reference, bases) = made_up_reference(dir.path(), 1600);
        let path = made_up_table(
            dir.path(),
            "no_allele_column_synthetic.tsv.gz",
            "chrM",
            &bases,
            (13..1590).step_by(13),
            0,
        );
        let mut table = TabixAnnotator::open(config(path.clone(), None))
            .unwrap()
            .on_assembly(Some(Assembly::Grch37));
        table.frame_mut().set_reference(Some(reference));
        let warnings = Arc::new(Warnings::default());
        tracing::subscriber::with_default(Arc::clone(&warnings), || {
            assert!(table.query("MT", 130, 130).unwrap().is_empty());
            assert!(table.query("MT", 143, 143).unwrap().is_empty());
            assert_eq!(table.query("chrM", 130, 130).unwrap().len(), 1);
        });
        let warnings = warnings.0.lock().unwrap();
        assert_eq!(warnings.len(), 1, "{warnings:?}");
        assert!(
            warnings[0].starts_with(&format!("{}: its contig chrM is not read", path.display()))
                && warnings[0].ends_with("(the table has no reference-allele column)"),
            "{}",
            warnings[0]
        );
    }

    /// On GRCh38, and in a run without an assembly, the four names are one
    /// sequence: a record, named there by the cache's `MT` whatever its own
    /// spelling ([`table_contig`]), reads every spelling of the table with no
    /// comparison made, a table one position on included, and no reference
    /// sequence is asked for.
    #[test]
    fn off_grch37_every_spelling_is_read_as_before() {
        use crate::test_fixtures::Warnings;
        let dir = tempfile::tempdir().unwrap();
        let (_, bases) = made_up_reference(dir.path(), 1600);
        let warnings = Arc::new(Warnings::default());
        tracing::subscriber::with_default(Arc::clone(&warnings), || {
            for contig in ["MT", "chrMT", "M", "chrM"] {
                let path = made_up_table(
                    dir.path(),
                    &format!("one_position_on_{contig}_synthetic.tsv.gz"),
                    contig,
                    &bases,
                    10..1590,
                    1,
                );
                for assembly in [Some(Assembly::Grch38), None] {
                    let table = TabixAnnotator::open(allele_config(path.clone()))
                        .unwrap()
                        .on_assembly(assembly);
                    for spelling in ["MT", "chrMT", "M", "chrM"] {
                        let record = InputVariant::new(
                            spelling.into(),
                            130,
                            130,
                            vec![bases[130]],
                            b"N".to_vec(),
                        );
                        assert_eq!(
                            table
                                .query(table_contig(&record, assembly), 130, 130)
                                .unwrap()
                                .len(),
                            1,
                            "record {spelling}, table {contig}, {assembly:?}"
                        );
                    }
                }
            }
        });
        assert!(warnings.0.lock().unwrap().is_empty());
    }

    /// The store built from a table gets the table's verdict, since it holds
    /// the table's rows: on GRCh37 it is read across the pairs when its rows
    /// state the reference and not when they state the bases one position on.
    #[test]
    fn on_grch37_a_store_is_read_across_the_pairs_as_its_table_is() {
        use crate::annotation_store::{open_backend, AnnotationStore, Backend};
        use crate::binary_store::{BinaryStoreWriter, ContentIdentity};
        let dir = tempfile::tempdir().unwrap();
        let (reference, bases) = made_up_reference(dir.path(), 1600);
        for (name, offset, read) in [("stating", 0, 1), ("one_on", 1, 0)] {
            let path = made_up_table(
                dir.path(),
                &format!("{name}_store_synthetic.tsv.gz"),
                "chrM",
                &bases,
                10..1590,
                offset,
            );
            let table = on_grch37(&path, Some(&reference));
            let rows = table.query("chrM", 1, 1600).unwrap();
            let header: Vec<String> = table.header().unwrap().to_vec();
            let rows: Vec<TabixRecord> = rows
                .into_iter()
                .map(|mut row| {
                    row.columns[0] = "chrM".to_string();
                    row
                })
                .collect();
            BinaryStoreWriter::new(dir.path().join(format!("{name}_store_synthetic.tsv.vpd")))
                .write(
                    &header,
                    &[("chrM".to_string(), rows)],
                    &allele_config(path.clone()),
                    &ContentIdentity::of_file(&path).unwrap(),
                )
                .unwrap();
            let backend = open_backend(
                &path,
                allele_config(path.clone()),
                Some(Assembly::Grch37),
                |table| table,
            )
            .unwrap();
            let Backend::Store(mut store) = backend else {
                panic!("{name}: the store beside the table was not opened");
            };
            store.set_reference_fasta(Some(Arc::clone(&reference)));
            assert_eq!(store.query("MT", 130, 130).unwrap().len(), read, "{name}");
            assert_eq!(
                store
                    .query_batch(&[("chrMT", 130, 130)])
                    .unwrap()
                    .lookup("chrMT", 130, 130)
                    .len(),
                read,
                "{name}"
            );
            assert_eq!(store.query("chrM", 130, 130).unwrap().len(), 1, "{name}");
            assert_eq!(table.query("MT", 130, 130).unwrap().len(), read, "{name}");
        }
    }

    /// The names a mitochondrial record's rows are asked under on GRCh37: its
    /// own pair first, then the other pair, marked as read only after the
    /// check; a name a plugin's module gives every such record leads.
    #[test]
    fn on_grch37_the_other_pair_follows_the_records_own_and_a_modules_name_leads() {
        let names = |chr: &str, first: Option<&str>| -> Vec<(String, bool)> {
            grch37_mitochondrial_candidates(chr, first)
        };
        let listed = |pairs: &[(&str, bool)]| -> Vec<(String, bool)> {
            pairs
                .iter()
                .map(|(name, crosses)| (name.to_string(), *crosses))
                .collect()
        };
        assert_eq!(
            names("MT", None),
            listed(&[("MT", false), ("chrMT", false), ("M", true), ("chrM", true)])
        );
        assert_eq!(
            names("chrMT", None),
            listed(&[("chrMT", false), ("MT", false), ("chrM", true), ("M", true)])
        );
        assert_eq!(
            names("chrM", None),
            listed(&[("chrM", false), ("M", false), ("chrMT", true), ("MT", true)])
        );
        assert_eq!(
            names("M", None),
            listed(&[("M", false), ("chrM", false), ("MT", true), ("chrMT", true)])
        );
        assert_eq!(
            names("MT", Some("M")),
            listed(&[("M", true), ("chrM", true), ("MT", false), ("chrMT", false)])
        );
        assert_eq!(
            names("chrM", Some("M")),
            listed(&[("M", false), ("chrM", false), ("chrMT", true), ("MT", true)])
        );
    }

    #[test]
    fn test_matches_allele_with_position_requires_normalized_start() {
        let record = TabixRecord {
            chr: "1".to_string(),
            start: 100,
            end: 102,
            columns: vec!["1".into(), "100".into(), "TAC".into(), "TC".into()],
            header: None,
        };
        let variant = InputVariant::new("1".into(), 101, 101, b"A".to_vec(), b"-".to_vec());
        assert!(allele_match::matches_allele_with_position(
            &record, &variant, 1, 2, 3
        ));

        let variant_wrong_pos =
            InputVariant::new("1".into(), 100, 100, b"A".to_vec(), b"-".to_vec());
        assert!(!allele_match::matches_allele_with_position(
            &record,
            &variant_wrong_pos,
            1,
            2,
            3
        ));
    }

    /// A record given on the reverse strand is matched through its forward-strand
    /// alleles, as `get_matched_variant_alleles` reverse-complements them
    /// (Utils/Sequence.pm:1182, 1196): `T/C` on strand -1 matches the file's `A G`
    /// row and not its `T C` row.
    #[test]
    fn reverse_strand_record_matches_the_complemented_file_row() {
        use vep_core::coordinate::Strand;
        let row = |reference: &str, alt: &str| TabixRecord {
            chr: "21".to_string(),
            start: 100,
            end: 100,
            columns: vec!["21".into(), "100".into(), reference.into(), alt.into()],
            header: None,
        };
        let mut reverse = InputVariant::new("21".into(), 100, 100, b"T".to_vec(), b"C".to_vec());
        reverse.strand = Strand::Reverse;
        assert!(allele_match::matches_allele_with_position(
            &row("A", "G"),
            &reverse,
            1,
            2,
            3
        ));
        assert!(!allele_match::matches_allele_with_position(
            &row("T", "C"),
            &reverse,
            1,
            2,
            3
        ));
    }

    /// A row whose allele cells are written in lower case matches the record it
    /// describes, whose alleles the parser upper-cases: the shared bases are
    /// found and the trimmed alleles compared in either letter case, where
    /// Ensembl VEP's key is compared as written (Utils/Sequence.pm:1207, 1232;
    /// the documented class `tabix_allele_case_insensitive_match`). A row in
    /// mixed case loses the bases it shares as letters.
    #[test]
    fn matched_variant_alleles_reads_a_row_in_either_letter_case() {
        let row = |start: u64, reference: &str, alt: &str| TabixRecord {
            chr: "21".to_string(),
            start,
            end: start + reference.len() as u64 - 1,
            columns: vec!["21".into(), start.to_string(), reference.into(), alt.into()],
            header: None,
        };
        let substitution = InputVariant::new("21".into(), 100, 100, b"G".to_vec(), b"A".to_vec());
        for (reference, alt) in [("g", "a"), ("G", "a"), ("g", "A"), ("G", "A")] {
            assert!(
                allele_match::matched_variant_alleles(
                    &row(100, reference, alt),
                    &substitution,
                    1,
                    2,
                    3
                ),
                "{reference}/{alt}"
            );
            assert_eq!(
                allele_match::matched_or_undefined(
                    &row(100, reference, alt),
                    &substitution,
                    1,
                    2,
                    3
                ),
                Some(true),
                "{reference}/{alt}"
            );
        }
        assert!(!allele_match::matched_variant_alleles(
            &row(100, "g", "t"),
            &substitution,
            1,
            2,
            3
        ));

        let insertion = InputVariant::new("21".into(), 101, 100, b"-".to_vec(), b"AT".to_vec());
        for (reference, alt) in [("g", "gat"), ("G", "gat"), ("g", "GAT")] {
            assert!(
                allele_match::matched_variant_alleles(
                    &row(100, reference, alt),
                    &insertion,
                    1,
                    2,
                    3
                ),
                "{reference}/{alt}"
            );
        }
    }

    /// `get_matched_variant_alleles` trims the variant's alleles as well as the
    /// file's (Utils/Sequence.pm:1199-1208, 1223-1241): a substitution written
    /// with an unchanged leading base (`GG/GA` at 100) is the file's `G A` row at
    /// 101, which the one-sided match misses; an insertion written VCF-style in
    /// the file (`G GAT` at 100) is the variant `-/AT` at 101; a deletion inside
    /// a repeat (`ATA/A` at 100) matches a row trimmed in either order; a row at
    /// another position, or of other alleles, does not match; and a variant on
    /// the reverse strand compares through its forward-strand alleles.
    #[test]
    fn matched_variant_alleles_trims_both_sides_in_either_order() {
        use vep_core::coordinate::Strand;
        let row = |start: u64, reference: &str, alt: &str| TabixRecord {
            chr: "21".to_string(),
            start,
            end: start + reference.len() as u64 - 1,
            columns: vec!["21".into(), start.to_string(), reference.into(), alt.into()],
            header: None,
        };
        let variant = |start: u64, end: u64, reference: &[u8], alt: &[u8]| {
            InputVariant::new("21".into(), start, end, reference.to_vec(), alt.to_vec())
        };

        let shared_base = variant(100, 101, b"GG", b"GA");
        assert!(allele_match::matched_variant_alleles(
            &row(101, "G", "A"),
            &shared_base,
            1,
            2,
            3
        ));
        assert!(!allele_match::matches_allele_with_position(
            &row(101, "G", "A"),
            &shared_base,
            1,
            2,
            3
        ));
        assert!(!allele_match::matched_variant_alleles(
            &row(100, "G", "A"),
            &shared_base,
            1,
            2,
            3
        ));
        assert!(!allele_match::matched_variant_alleles(
            &row(101, "G", "T"),
            &shared_base,
            1,
            2,
            3
        ));

        let snv = variant(101, 101, b"G", b"A");
        assert!(allele_match::matched_variant_alleles(
            &row(101, "G", "A"),
            &snv,
            1,
            2,
            3
        ));
        assert!(allele_match::matched_variant_alleles(
            &row(100, "GG", "GA"),
            &snv,
            1,
            2,
            3
        ));
        assert!(!allele_match::matched_variant_alleles(
            &row(102, "G", "A"),
            &snv,
            1,
            2,
            3
        ));

        let insertion = variant(101, 100, b"-", b"AT");
        assert!(allele_match::matched_variant_alleles(
            &row(100, "G", "GAT"),
            &insertion,
            1,
            2,
            3
        ));
        assert!(!allele_match::matched_variant_alleles(
            &row(100, "G", "GTA"),
            &insertion,
            1,
            2,
            3
        ));

        let deletion = variant(100, 102, b"ATA", b"A");
        assert!(allele_match::matched_variant_alleles(
            &row(101, "TA", "-"),
            &deletion,
            1,
            2,
            3
        ));
        assert!(allele_match::matched_variant_alleles(
            &row(100, "AT", "-"),
            &deletion,
            1,
            2,
            3
        ));
        assert!(allele_match::matched_variant_alleles(
            &row(99, "GATA", "GA"),
            &deletion,
            1,
            2,
            3
        ));
        assert!(!allele_match::matched_variant_alleles(
            &row(100, "TA", "-"),
            &deletion,
            1,
            2,
            3
        ));

        let mut reverse = variant(100, 101, b"CC", b"TC");
        reverse.strand = Strand::Reverse;
        assert!(allele_match::matched_variant_alleles(
            &row(101, "G", "A"),
            &reverse,
            1,
            2,
            3
        ));
        assert!(!allele_match::matched_variant_alleles(
            &row(100, "G", "A"),
            &reverse,
            1,
            2,
            3
        ));
    }

    #[test]
    fn test_lookup_handles_reversed_range_bounds() {
        let mut chr_positions: BTreeMap<u64, Vec<TabixRecord>> = BTreeMap::new();
        chr_positions.insert(
            150,
            vec![TabixRecord {
                chr: "1".to_string(),
                start: 150,
                end: 150,
                columns: vec![],
                header: None,
            }],
        );

        let mut records_by_pos: HashMap<String, BTreeMap<u64, Vec<TabixRecord>>> = HashMap::new();
        records_by_pos.insert("1".to_string(), chr_positions);

        let batch = BatchQueryResult::from_records(records_by_pos);
        let hits = batch.lookup("1", 200, 100);
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].start, 150);
    }

    /// A long record keyed by its start must be found from every position it
    /// covers, including after many shorter records that follow it. Expected
    /// hits are the records whose `start..=end` overlaps the range.
    #[test]
    fn lookup_finds_records_spanning_the_range_start() {
        let record = |start: u64, end: u64| TabixRecord {
            chr: "1".to_string(),
            start,
            end,
            columns: vec![],
            header: None,
        };
        let mut by_start: BTreeMap<u64, Vec<TabixRecord>> = BTreeMap::new();
        by_start.insert(100, vec![record(100, 5000)]);
        for start in (200..=4900).step_by(100) {
            by_start.insert(start, vec![record(start, start)]);
        }
        let mut records_by_pos = HashMap::new();
        records_by_pos.insert("1".to_string(), by_start);
        let batch = BatchQueryResult::from_records(records_by_pos);

        let starts = |hits: Vec<&TabixRecord>| hits.iter().map(|r| r.start).collect::<Vec<_>>();
        assert_eq!(starts(batch.lookup("1", 3000, 3000)), vec![100, 3000]);
        assert_eq!(starts(batch.lookup("1", 4950, 4999)), vec![100]);
        assert_eq!(starts(batch.lookup("1", 5001, 6000)), Vec::<u64>::new());
        assert_eq!(starts(batch.lookup("1", 50, 99)), Vec::<u64>::new());
        assert!(batch.lookup("2", 3000, 3000).is_empty());
    }

    /// The index's own recorded start column is the only thing distinguishing
    /// the two same-header copies of a dual-coordinate file (REVEL). If this
    /// reads the wrong field, the wrong-assembly guards built on it are inert.
    #[test]
    fn indexed_start_column_reports_the_column_the_tbi_was_built_on() {
        use crate::test_fixtures::{write_tabix_fixture, IndexSpec};

        let dir = tempfile::tempdir().unwrap();
        let lines = [
            "#chr\thg19_pos\tgrch38_pos\tref\talt",
            "21\t9907250\t9068417\tC\tA",
        ];

        let on_col2 = write_tabix_fixture(
            dir.path(),
            "col2.tsv.gz",
            &lines,
            IndexSpec::standard().with_start_col(2),
        );
        let on_col3 = write_tabix_fixture(
            dir.path(),
            "col3.tsv.gz",
            &lines,
            IndexSpec::standard().with_start_col(3),
        );

        // 0-based: tabix's 1-based -b 2 / -b 3 become 1 / 2.
        assert_eq!(indexed_start_column(&on_col2).unwrap(), Some(1));
        assert_eq!(indexed_start_column(&on_col3).unwrap(), Some(2));

        // No index present is not an error: callers skip the check.
        let orphan = dir.path().join("no_index.tsv.gz");
        std::fs::write(&orphan, b"").unwrap();
        assert_eq!(indexed_start_column(&orphan).unwrap(), None);
    }

    /// A data file with no extension must still resolve its index: REVEL's
    /// upstream zip member unzips to a bare `revel_with_transcript_ids`, and
    /// replacing the extension yields `revel_with_transcript_ids..tbi`, a path
    /// that never exists.
    #[test]
    fn indexed_start_column_resolves_an_extensionless_data_file() {
        use crate::test_fixtures::{write_tabix_fixture, IndexSpec};

        let dir = tempfile::tempdir().unwrap();
        let lines = [
            "#chr\thg19_pos\tgrch38_pos\tref\talt",
            "21\t9907250\t9068417\tC\tA",
        ];

        // Written with an extension, then renamed to the bare upstream shape so
        // both the data file and its `.tbi` carry no extension of their own.
        let staged = write_tabix_fixture(
            dir.path(),
            "staged.tsv.gz",
            &lines,
            IndexSpec::standard().with_start_col(3),
        );
        let bare = dir.path().join("revel_with_transcript_ids");
        std::fs::rename(&staged, &bare).unwrap();
        std::fs::rename(
            staged.with_file_name("staged.tsv.gz.tbi"),
            dir.path().join("revel_with_transcript_ids.tbi"),
        )
        .unwrap();

        assert_eq!(indexed_start_column(&bare).unwrap(), Some(2));
    }

    /// A dual-coordinate file resolves the position column by its header name
    /// and is refused when its index was built on the other coordinate column;
    /// a header without the column is refused by name, and a file without an
    /// index is accepted on the header alone.
    #[test]
    fn resolve_indexed_position_column_checks_the_header_and_the_index() {
        use crate::test_fixtures::{write_tabix_fixture, IndexSpec};

        let dir = tempfile::tempdir().unwrap();
        let lines = [
            "#chr\thg19_pos\tgrch38_pos\tref\talt",
            "21\t9907250\t9068417\tC\tA",
        ];
        let header: Vec<String> = ["chr", "hg19_pos", "grch38_pos", "ref", "alt"]
            .iter()
            .map(|name| name.to_string())
            .collect();
        let on_col2 = write_tabix_fixture(
            dir.path(),
            "col2.tsv.gz",
            &lines,
            IndexSpec::standard().with_start_col(2),
        );
        let on_col3 = write_tabix_fixture(
            dir.path(),
            "col3.tsv.gz",
            &lines,
            IndexSpec::standard().with_start_col(3),
        );

        assert_eq!(
            resolve_indexed_position_column(&on_col2, &header, "hg19_pos").unwrap(),
            1
        );
        assert_eq!(
            resolve_indexed_position_column(&on_col3, &header, "grch38_pos").unwrap(),
            2
        );

        let mismatch = resolve_indexed_position_column(&on_col2, &header, "grch38_pos")
            .expect_err("an index on hg19_pos must be refused for grch38_pos")
            .to_string();
        assert!(
            mismatch.contains("indexed on 'hg19_pos' (column 2)")
                && mismatch.contains("not on 'grch38_pos' (column 3)"),
            "{mismatch}"
        );

        let missing = resolve_indexed_position_column(&on_col2, &header, "pos")
            .expect_err("a header without the column must be refused")
            .to_string();
        assert!(
            missing.contains("has no 'pos' column") && missing.contains("hg19_pos,grch38_pos"),
            "{missing}"
        );

        let orphan = dir.path().join("no_index.tsv.gz");
        std::fs::write(&orphan, b"").unwrap();
        assert_eq!(
            resolve_indexed_position_column(&orphan, &header, "grch38_pos").unwrap(),
            2
        );

        // The check alone, for a plugin that resolves the column by its own
        // rule: the answer names the index's sequence-name column where the
        // index agrees and its start column where it does not.
        assert_eq!(
            indexed_position(&on_col2, 1).unwrap(),
            IndexedPosition::Agrees { sequence_column: 0 }
        );
        assert_eq!(
            indexed_position(&on_col2, 2).unwrap(),
            IndexedPosition::Disagrees { indexed_column: 1 }
        );
        assert_eq!(
            indexed_position(&orphan, 2).unwrap(),
            IndexedPosition::Unchecked
        );
    }

    /// A row whose start cell is a digit string at 2^63 - 1, 2^63 or 2^64 - 1
    /// starts past the last position a `.tbi` holds, so no read takes it for
    /// a row of the file's order: the per-window query, the sweep and the
    /// block read, on one thread, on four and in slices of one block, each
    /// pass over it and return the sound rows on both sides of it, whether
    /// the row after it shares its block, opens the next block or lies in
    /// another tile. `tabix` (htslib 1.9) indexes such a row only where it
    /// opens its chromosome, and prints the rows after it for every region
    /// that holds them: the last layout.
    #[test]
    fn sound_rows_read_alike_beside_a_start_at_the_integer_limit() {
        type Layout = (Vec<String>, usize, Vec<(u64, u64)>, &'static [&'static str]);
        let position = |block: u64| bgzf::VirtualPosition::try_from((block, 0)).unwrap();
        let names = |records: Vec<TabixRecord>| -> Vec<String> {
            records
                .into_iter()
                .map(|record| record.columns[2].clone())
                .collect()
        };
        let pool = |threads: usize| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap()
        };
        let before = "21\t100\tb1\n21\t200\tb2\n21\t300\tb3\n";
        for limit in [i64::MAX as u64, 1 << 63, u64::MAX] {
            let limit_row = format!("21\t{limit}\tlimit\n");
            // The blocks of each file, the block the tile of 40000 opens with,
            // the windows asked for and the rows they hold.
            let layouts: [Layout; 3] = [
                (
                    vec![
                        format!("{before}{limit_row}21\t400\ta1\n"),
                        "21\t500\ta2\n21\t600\ta3\n".to_string(),
                    ],
                    0,
                    vec![(100, 100), (200, 300), (400, 400), (500, 600)],
                    &["b1", "b2", "b3", "a1", "a2", "a3"],
                ),
                (
                    vec![
                        format!("{before}{limit_row}"),
                        "21\t40000\ta1\n21\t40100\ta2\n21\t40200\ta3\n".to_string(),
                    ],
                    1,
                    vec![(100, 300), (40_000, 40_200)],
                    &["b1", "b2", "b3", "a1", "a2", "a3"],
                ),
                (
                    vec![format!(
                        "{limit_row}21\t400\ta1\n21\t500\ta2\n21\t600\ta3\n"
                    )],
                    0,
                    vec![(400, 400), (500, 600)],
                    &["a1", "a2", "a3"],
                ),
            ];
            for (blocks, far_tile_block, windows, sound) in layouts {
                let dir = tempfile::tempdir().unwrap();
                let data = dir.path().join("limit_row.tsv.gz");
                let blocks: Vec<&[u8]> = blocks.iter().map(String::as_bytes).collect();
                let offsets = write_blocks(&data, &blocks);
                write_tbi_bins(
                    &data,
                    vec![(
                        0,
                        vec![Chunk::new(position(0), position(offsets[blocks.len()]))],
                    )],
                    vec![position(0), position(0), position(offsets[far_tile_block])],
                );
                for ann in [
                    open(data.clone(), None),
                    open(data.clone(), None).reading_rows_as_tabix_indexes_them(),
                ] {
                    for asked in [windows.clone(), vec![(1, 50_000)]] {
                        let case = format!("{limit} in {} blocks, {asked:?}", blocks.len());
                        let mut by_query = Vec::new();
                        for &(start, end) in &asked {
                            by_query.extend(ann.query("21", start, end).unwrap());
                        }
                        assert_eq!(names(by_query), sound, "{case}");
                        assert_eq!(
                            names(ann.query_windows("21", &asked).unwrap()),
                            sound,
                            "{case}"
                        );
                        for threads in [1, 4] {
                            let by_blocks = pool(threads)
                                .install(|| ann.query_windows_parallel("21", &asked))
                                .unwrap();
                            assert_eq!(names(by_blocks), sound, "{case}, {threads} threads");
                        }
                        assert_eq!(
                            names(ann.query_windows_in_slices("21", &asked, 1).unwrap()),
                            sound,
                            "{case}"
                        );
                    }
                }
            }
        }
    }

    #[cfg(unix)]
    #[test]
    fn pread_block_reader_matches_block_reader_on_intact_and_truncated_files() {
        let dir = tempfile::tempdir().unwrap();
        let data = dir.path().join("blocks.tsv.gz");
        let blocks: Vec<Vec<u8>> = (1..=5u64)
            .map(|b| format!("21\t{}\tX\n", b * 100).into_bytes())
            .collect();
        let offsets = write_blocks(&data, &blocks.iter().map(Vec::as_slice).collect::<Vec<_>>());
        let file = std::fs::File::open(&data).unwrap();
        for &start in &offsets[..4] {
            let mut expected =
                BlockReader::new(std::fs::File::open(&data).unwrap(), start, 1 << 16).unwrap();
            let mut actual = PreadBlockReader::new(&file, start, 1 << 16);
            loop {
                let e = expected.next_block().unwrap();
                let a = actual.next_block().unwrap();
                assert_eq!(a, e);
                assert_eq!(actual.offset(), expected.offset());
                if e.is_none() {
                    break;
                }
            }
        }
        // Truncate inside the second block: both readers report UnexpectedEof.
        let bytes = std::fs::read(&data).unwrap();
        let cut = usize::try_from(offsets[1]).unwrap() + 10;
        std::fs::write(&data, &bytes[..cut]).unwrap();
        let file = std::fs::File::open(&data).unwrap();
        let mut expected =
            BlockReader::new(std::fs::File::open(&data).unwrap(), 0, 1 << 16).unwrap();
        let mut actual = PreadBlockReader::new(&file, 0, 1 << 16);
        assert_eq!(actual.next_block().unwrap(), expected.next_block().unwrap());
        assert_eq!(
            actual.next_block().unwrap_err().kind(),
            expected.next_block().unwrap_err().kind()
        );
    }

    #[test]
    fn query_windows_parallel_keeps_last_line_without_trailing_newline() {
        let dir = tempfile::tempdir().unwrap();
        let data = dir.path().join("no-trailing-nl.tsv.gz");
        let offsets = write_blocks(&data, &[b"21\t100\tA\n21\t200\tB"]);
        let position = |block: usize| bgzf::VirtualPosition::try_from((offsets[block], 0)).unwrap();
        // End virtual position sits at (EOF-block, 0), so `end_block_holds_span_bytes` is false.
        write_tbi(&data, vec![Chunk::new(position(0), position(1))]);
        let ann = open(data, None);
        let found = ann
            .query_windows_parallel("21", &[(100, 100), (200, 200)])
            .unwrap();
        assert_eq!(lines(&found), ["21\t100\tA", "21\t200\tB"]);
    }

    #[test]
    fn inflate_canonical_bgzf_block_matches_noodles_reader() {
        let dir = tempfile::tempdir().unwrap();
        let data = dir.path().join("inflate.tsv.gz");
        let full_block = vec![b'A'; 65_200];
        let payloads: Vec<&[u8]> = vec![b"21\t100\tX\n", &full_block];
        let offsets = write_blocks(&data, &payloads);
        let raw = std::fs::read(&data).unwrap();
        // Every written block plus the trailing 28-byte EOF block matches.
        let mut blocks: Vec<&[u8]> = offsets
            .windows(2)
            .map(|pair| &raw[pair[0] as usize..pair[1] as usize])
            .collect();
        let eof_start = *offsets.last().unwrap() as usize;
        blocks.push(&raw[eof_start..eof_start + 28]);
        for block in blocks {
            let mut expected = Vec::new();
            bgzf::io::Reader::new(std::io::Cursor::new(block))
                .read_to_end(&mut expected)
                .unwrap();
            assert_eq!(inflate_canonical_bgzf_block(block).unwrap(), expected);
        }
        // Corrupt CRC, corrupt ISIZE, truncated block, and non-canonical XLEN all return None.
        let mut bad_crc = raw[offsets[0] as usize..offsets[1] as usize].to_vec();
        let crc_idx = bad_crc.len() - 8;
        bad_crc[crc_idx] ^= 0xff;
        assert!(inflate_canonical_bgzf_block(&bad_crc).is_none());

        let mut bad_isize = raw[offsets[0] as usize..offsets[1] as usize].to_vec();
        let isize_idx = bad_isize.len() - 4;
        bad_isize[isize_idx] ^= 1;
        assert!(inflate_canonical_bgzf_block(&bad_isize).is_none());

        assert!(inflate_canonical_bgzf_block(&raw[..10]).is_none());
    }

    #[test]
    fn sorted_run_records_matches_linear_run_records() {
        let dir = tempfile::tempdir().unwrap();
        let data = dir.path().join("sorted_runs.tsv.gz");
        let offsets = write_blocks(&data, &[b"21\t1\tA\n"]);
        let vp = |b: usize| bgzf::VirtualPosition::try_from((offsets[b], 0)).unwrap();
        write_tbi(&data, vec![Chunk::new(vp(0), vp(1))]);
        let ann = open(data, None);
        let file_chr = bstr::BString::from("21");

        // Long lines (3,000+ bytes, as in dbNSFP/SpliceAI/gnomAD) can span from
        // `mid` past `hi` during bisection; verify termination and exact parity.
        let pad = "X".repeat(3000);
        let mut long_body = Vec::new();
        for i in 1..=16u64 {
            long_body.extend_from_slice(format!("21\t{}\t{pad}\n", i * 100).as_bytes());
        }
        let long_run = LineRun {
            body: &long_body,
            straddle: None,
        };
        for windows in [
            vec![(150u64, 150)],
            vec![(100, 100), (150, 150), (1600, 1600)],
            vec![(50, 50)],
            vec![(2000, 2000)],
            vec![(300, 900)],
        ] {
            let fast = ann.run_records_sorted(&long_run, &windows, 2000, &file_chr);
            let slow = ann.run_records(&long_run, &windows, 2000, &file_chr);
            assert_eq!(fast.len(), slow.len(), "long_lines windows={windows:?}");
            for (a, b) in fast.iter().zip(slow.iter()) {
                assert_eq!(a.start, b.start);
                assert_eq!(a.columns, b.columns);
            }
        }

        // Build a large (~24 KiB) sorted block with duplicates, comments, empty
        // lines, CRLF, zero-padded starts, and a straddle line.
        let mut body = Vec::new();
        for i in 0u64..400 {
            let pos = 1_000 + i * 25;
            if i % 30 == 0 {
                body.extend_from_slice(b"# comment line in block\n\n");
            }
            if i % 17 == 0 {
                body.extend_from_slice(format!("21\t000{pos}\tdup1\r\n").as_bytes());
                body.extend_from_slice(format!("21\t+{pos}\tdup2\n").as_bytes());
            } else {
                body.extend_from_slice(format!("21\t{pos}\trow{i}\n").as_bytes());
            }
        }
        let run = LineRun {
            body: &body,
            straddle: Some(b"21\t12000\tstraddle".to_vec()),
        };
        for windows in [
            vec![(1_000, 1_000), (3_500, 3_600), (10_975, 12_000)],
            vec![(1, 500)],
            vec![(20_000, 30_000)],
            vec![(1_000, 12_000)],
            vec![(1_425, 1_425), (4_000, 4_000), (9_900, 9_950)],
        ] {
            let linear = ann.run_records(&run, &windows, u64::MAX, &file_chr);
            let sorted = ann.run_records_sorted(&run, &windows, u64::MAX, &file_chr);
            assert_eq!(lines(&sorted), lines(&linear), "windows={windows:?}");
        }
        // Out-of-order block falls back cleanly to linear scan.
        let mut unsorted = body.clone();
        unsorted.extend_from_slice(b"21\t50\tout_of_order\n");
        let unsorted_run = LineRun {
            body: &unsorted,
            straddle: None,
        };
        let windows = vec![(50, 50), (3_500, 3_600)];
        assert_eq!(
            lines(&ann.run_records_sorted(&unsorted_run, &windows, u64::MAX, &file_chr)),
            lines(&ann.run_records(&unsorted_run, &windows, u64::MAX, &file_chr)),
        );
    }

    #[test]
    fn fast_index_query_matches_binning_index_query() {
        let dir = tempfile::tempdir().unwrap();
        let data = dir.path().join("idx_parity.tsv.gz");
        let mut text = Vec::new();
        for pos in [100u64, 16_384, 16_385, 50_000, 131_072, 1_000_000] {
            text.extend_from_slice(format!("21\t{pos}\tval{pos}\n").as_bytes());
        }
        let offsets = write_blocks(&data, &[&text]);
        let vp = |b: usize| bgzf::VirtualPosition::try_from((offsets[b], 0)).unwrap();
        write_tbi(&data, vec![Chunk::new(vp(0), vp(1))]);
        let idx = load_index(&data.with_extension("gz.tbi")).unwrap();
        let raw_tbi = read_tabix_index(&data.with_extension("gz.tbi")).unwrap();
        for (s, e) in [
            (1usize, 100),
            (100, 100),
            (16_380, 16_390),
            (50_000, 1_000_000),
            (1, 500_000_000),
        ] {
            let interval: noodles::core::region::Interval =
                (Position::try_from(s).unwrap()..=Position::try_from(e).unwrap()).into();
            assert_eq!(
                idx.query(0, interval).unwrap(),
                raw_tbi.query(0, interval).unwrap(),
                "interval {s}..={e}"
            );
        }
    }

    #[test]
    fn sub_span_splitting_covers_zero_nonzero_straddle_multiblock_corrupt_and_csi() {
        let dir = tempfile::tempdir().unwrap();
        let pool4 = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap();

        // 1. Sub-span splits at both `U == 0` and `0 < U < len`, with lines
        //    straddling block boundaries before and after the cuts.
        let data = dir.path().join("split_bounds.tsv.gz");
        let b0 = b"21\t10\tA\n21\t20\tB\n".to_vec();
        let b1 = b"21\t30\tC\n21\t40\tD_str".to_vec();
        let b2 = b"addle\n21\t50\tE\n21\t60\tF\n".to_vec();
        let b3 = b"21\t70\tG\n21\t80\tH_str".to_vec();
        let b4 = b"addle2\n21\t90\tI\n".to_vec();
        let b5 = b"21\t100\tJ\n21\t110\tK\n".to_vec();
        let offsets = write_blocks(&data, &[&b0, &b1, &b2, &b3, &b4, &b5]);
        let vp = |b: usize, u: u16| bgzf::VirtualPosition::try_from((offsets[b], u)).unwrap();
        let u_b2 = b"addle\n".len() as u16; // 0 < U < b2.len(), right after straddle '\n'
        let u_b4 = b"addle2\n".len() as u16;
        // Single merged span [b0..b6), linear index offers cuts at (b2, u_b2) and (b5, 0) (U == 0).
        write_tbi_bins(
            &data,
            vec![(0, vec![Chunk::new(vp(0, 0), vp(6, 0))])],
            vec![vp(0, 0), vp(2, u_b2), vp(4, u_b4), vp(5, 0)],
        );
        let ann = open(data.clone(), None);
        let windows = [(10, 110)];
        let expected = lines(&ann.query_windows("21", &windows).unwrap());
        assert_eq!(expected.len(), 11);
        let file_len = std::fs::metadata(&data).unwrap().len();
        let spans = vec![(vp(0, 0), vp(6, 0))];
        let sub_spans = split_spans(&spans, &[], &ann.index, 0, file_len, 1);
        assert!(
            sub_spans.len() >= 3,
            "expected >= 3 sub-spans, got {}",
            sub_spans.len()
        );
        assert!(sub_spans
            .iter()
            .any(|s| s.split_end && s.end.uncompressed() == 0));
        assert!(sub_spans
            .iter()
            .any(|s| s.split_end && s.end.uncompressed() > 0));
        let map_fn = |a: &TabixAnnotator, line: &[u8], start: u64, chr: &bstr::BString| {
            a.record_on_raw_with_start(line, start, chr)
        };
        let mapped = pool4.install(|| {
            ann.query_windows_in_slices_map("21", &windows, 1, None, &|line, start, chr| {
                map_fn(&ann, line, start, chr)
            })
            .unwrap()
        });
        assert!(
            mapped.is_some(),
            "valid U==0 and U>0 split cuts must stay on parallel path"
        );
        assert_eq!(lines(&mapped.unwrap()), expected);
        let got = pool4.install(|| ann.query_windows_in_slices("21", &windows, 1).unwrap());
        assert_eq!(lines(&got), expected);

        // 2. Multi-block line crossing a `U == 0` cut triggers clean fallback.
        let mb_data = dir.path().join("split_multiblock.tsv.gz");
        let mb0 = b"21\t10\tA\n21\t20\tpart1_".to_vec();
        let mb1 = b"part2_no_newline_".to_vec();
        let mb2 = b"part3_end\n21\t30\tB\n".to_vec();
        let mb_offsets = write_blocks(&mb_data, &[&mb0, &mb1, &mb2]);
        let mb_vp = |b: usize, u: u16| bgzf::VirtualPosition::try_from((mb_offsets[b], u)).unwrap();
        write_tbi_bins(
            &mb_data,
            vec![(0, vec![Chunk::new(mb_vp(0, 0), mb_vp(3, 0))])],
            vec![mb_vp(0, 0), mb_vp(2, 0)],
        );
        let mb_ann = open(mb_data, None);
        let mb_expected = lines(&mb_ann.query_windows("21", &[(10, 30)]).unwrap());
        let mb_mapped = pool4.install(|| {
            mb_ann
                .query_windows_in_slices_map("21", &[(10, 30)], 1, None, &|line, start, chr| {
                    map_fn(&mb_ann, line, start, chr)
                })
                .unwrap()
        });
        assert!(
            mb_mapped.is_none(),
            "multi-block line crossing a U==0 cut must trigger fallback"
        );
        let mb_got = pool4.install(|| {
            mb_ann
                .query_windows_in_slices("21", &[(10, 30)], 1)
                .unwrap()
        });
        assert_eq!(lines(&mb_got), mb_expected);
        assert_eq!(
            mb_expected,
            [
                "21\t10\tA",
                "21\t20\tpart1_part2_no_newline_part3_end",
                "21\t30\tB"
            ]
        );

        // 3. Corrupt interior split candidate (non-block compressed offset / mid-line U)
        //    falls back cleanly without panicking or losing rows.
        let bad_data = dir.path().join("split_corrupt_cut.tsv.gz");
        let bad_offsets = write_blocks(&bad_data, &[&b0, &b1, &b2, &b5]);
        let bad_vp =
            |b: usize, u: u16| bgzf::VirtualPosition::try_from((bad_offsets[b], u)).unwrap();
        // Mid-block compressed offset and mid-line uncompressed offset in linear index.
        let mid_compressed = bgzf::VirtualPosition::try_from((bad_offsets[1] + 5, 0)).unwrap();
        let mid_line = bgzf::VirtualPosition::try_from((bad_offsets[2], 3)).unwrap();
        write_tbi_bins(
            &bad_data,
            vec![(0, vec![Chunk::new(bad_vp(0, 0), bad_vp(4, 0))])],
            vec![bad_vp(0, 0), mid_compressed, mid_line],
        );
        let bad_ann = open(bad_data, None);
        let bad_expected = lines(&bad_ann.query_windows("21", &[(10, 110)]).unwrap());
        let bad_mapped = pool4.install(|| {
            bad_ann
                .query_windows_in_slices_map("21", &[(10, 110)], 1, None, &|line, start, chr| {
                    map_fn(&bad_ann, line, start, chr)
                })
                .unwrap()
        });
        assert!(
            bad_mapped.is_none(),
            "corrupt interior split cut must trigger fallback"
        );
        let bad_got = pool4.install(|| {
            bad_ann
                .query_windows_in_slices("21", &[(10, 110)], 1)
                .unwrap()
        });
        assert_eq!(lines(&bad_got), bad_expected);

        // 4. `.csi` sub-span splitting uses `chunks` (`c.start()`).
        let csi_data = dir.path().join("split_csi.tsv.gz");
        let csi_offsets = write_blocks(&csi_data, &[&b0, &b1, &b2, &b5]);
        let csi_vp =
            |b: usize, u: u16| bgzf::VirtualPosition::try_from((csi_offsets[b], u)).unwrap();
        {
            use noodles::csi::binning_index::index::header;
            use noodles::csi::binning_index::index::reference_sequence::index::BinnedIndex;
            use noodles::csi::binning_index::index::reference_sequence::Bin;
            use noodles::csi::binning_index::index::ReferenceSequence;
            let chunks = vec![
                Chunk::new(csi_vp(0, 0), csi_vp(2, u_b2)),
                Chunk::new(csi_vp(2, u_b2), csi_vp(3, 0)),
                Chunk::new(csi_vp(3, 0), csi_vp(4, 0)),
            ];
            let bins = [(0usize, Bin::new(chunks))].into_iter().collect();
            let reference = ReferenceSequence::new(bins, BinnedIndex::default(), None);
            let hdr = header::Builder::default()
                .set_reference_sequence_name_index(0)
                .set_start_position_index(1)
                .set_end_position_index(Some(2))
                .set_reference_sequence_names(["21".as_bytes().into()].into_iter().collect())
                .build();
            let csi_index = noodles::csi::Index::builder()
                .set_min_shift(14)
                .set_depth(5)
                .set_header(hdr)
                .set_reference_sequences(vec![reference])
                .build();
            noodles::csi::fs::write(format!("{}.csi", csi_data.display()), &csi_index).unwrap();
        }
        let csi_ann = open(csi_data.clone(), None);
        let csi_expected = lines(&csi_ann.query_windows("21", &[(10, 110)]).unwrap());
        let csi_mapped = pool4.install(|| {
            csi_ann
                .query_windows_in_slices_map("21", &[(10, 110)], 1, None, &|line, start, chr| {
                    map_fn(&csi_ann, line, start, chr)
                })
                .unwrap()
        });
        assert!(
            csi_mapped.is_some(),
            "valid CSI sub-span cuts must stay on parallel path"
        );
        assert_eq!(lines(&csi_mapped.unwrap()), csi_expected);
        let csi_got = pool4.install(|| {
            csi_ann
                .query_windows_in_slices("21", &[(10, 110)], 1)
                .unwrap()
        });
        assert_eq!(lines(&csi_got), csi_expected);
        assert_eq!(csi_expected.len(), 8);
    }

    #[test]
    fn inflate_slab_handles_canonical_empty_and_non_canonical_blocks() {
        let dir = tempfile::tempdir().unwrap();
        let data = dir.path().join("mixed_blocks.tsv.gz");
        let offsets = write_blocks(&data, &[b"21\t10\tA\n", b"21\t20\t", b"B\n"]);
        let raw = std::fs::read(&data).unwrap();
        let b0 = raw[offsets[0] as usize..offsets[1] as usize].to_vec();
        // 28-byte BGZF EOF block (canonical with ISIZE == 0).
        let eof_start = *offsets.last().unwrap() as usize;
        let b1 = raw[eof_start..eof_start + 28].to_vec();
        // Two concatenated BGZF blocks in one entry: `bsize + 1 != block.len()`,
        // so `canonical_bgzf_isize` returns `None` and the slab takes the
        // `bgzf::io::Reader` -> `BlockText::Owned` fallback path.
        let b2_noncanon = raw[offsets[1] as usize..offsets[3] as usize].to_vec();
        assert!(canonical_bgzf_isize(&b0).is_some());
        assert_eq!(canonical_bgzf_isize(&b1), Some(0));
        assert!(canonical_bgzf_isize(&b2_noncanon).is_none());

        // Write a valid file + tbi just to open a TabixAnnotator.
        let vp = |b: usize| bgzf::VirtualPosition::try_from((offsets[b], 0)).unwrap();
        write_tbi(&data, vec![Chunk::new(vp(0), vp(3))]);
        let ann = open(data, None);

        let mut slice = Slice::new(0, 0);
        for blk in [&b0, &b1, &b2_noncanon] {
            let start = slice.raw.len();
            slice.raw.extend_from_slice(blk);
            slice.blocks.push(start..slice.raw.len());
        }
        let mut slab = InflateSlab::acquire();
        let texts = ann
            .inflate_batch_into_slab(&slice, &[0, 1, 2], &mut slab, false)
            .unwrap();
        assert!(matches!(texts[0], BlockText::Slab(_)));
        assert!(matches!(texts[1], BlockText::Empty));
        assert!(matches!(texts[2], BlockText::Owned(_)));
        let inflated = InflatedBlocks {
            slab,
            blocks: texts,
        };
        assert_eq!(
            inflated.as_slices(),
            vec![&b"21\t10\tA\n"[..], &b""[..], &b"21\t20\tB\n"[..]]
        );
    }

    #[test]
    fn query_windows_map_counted_covers_sorted_fallback_wrong_chr_and_straddle() {
        let dir = tempfile::tempdir().unwrap();

        // 1. Sorted fast-path (`body.len() > 1024`) with wrong-chr row outside
        //    the block endpoints, a filtered `parse_row`, and a straddling record.
        let sorted_path = dir.path().join("counted_sorted.tsv.gz");
        let mut b0 = Vec::new();
        for pos in 100u64..=300 {
            b0.extend_from_slice(format!("21\t{pos}\tval_{pos}\n").as_bytes());
        }
        assert!(b0.len() > 1024);
        // Straddling row at pos 301 on chr 21, plus wrong-chr straddling row at 302.
        b0.extend_from_slice(b"21\t301\tstrad");
        let mut b1 = b"dle_ok\n22\t302\twrong_chr_str".to_vec();
        b1.extend_from_slice(b"");
        let b2 = b"addle\n21\t302\tright_chr\n22\t302\twrong_chr\n".to_vec();
        let offsets = write_blocks(&sorted_path, &[&b0, &b1, &b2]);
        let vp = |b: usize| bgzf::VirtualPosition::try_from((offsets[b], 0)).unwrap();
        write_tbi(&sorted_path, vec![Chunk::new(vp(0), vp(3))]);
        let ann = open(sorted_path, None);
        let windows = [(110, 115), (250, 255), (301, 303)];
        // Only emit even positions from `parse_row`, while `counts` must count
        // every valid chr-21 row in each window (including odd positions and
        // straddling chr-21 rows, excluding chr-22 rows).
        let (rows, counts) = ann
            .query_windows_map_counted("21", &windows, &|line, start, file_chr| {
                (start % 2 == 0)
                    .then(|| ann.record_on_raw_with_start(line, start, file_chr))
                    .flatten()
                    .map(|r| r.start)
            })
            .unwrap()
            .expect("sorted fast-path must succeed");
        assert_eq!(counts, vec![6, 6, 2]);
        assert_eq!(rows, vec![110, 112, 114, 250, 252, 254, 302]);

        // 2. Out-of-order / wrong-chr mid-block probe after window 0 is already
        //    counted: `run_records_sorted_with` must fall back to `run_records_with`
        //    without double-counting window 0.
        let fallback_path = dir.path().join("counted_fallback.tsv.gz");
        let mut fb = Vec::new();
        for pos in 10u64..=12 {
            fb.extend_from_slice(format!("21\t{pos}\tkeep_{pos}\n").as_bytes());
        }
        fb.extend_from_slice(b"22\t11\twrong_chr_in_win0\n");
        // Pad > 1024 bytes with out-of-order / wrong-chr rows so the gallop probe
        // toward window 1 `(500, 505)` triggers fallback after window 0 is tallied.
        for _ in 0..80 {
            fb.extend_from_slice(b"22\t20\ttrigger_fallback_probe_padding\n");
        }
        for pos in 500u64..=502 {
            fb.extend_from_slice(format!("21\t{pos}\ttail_{pos}\n").as_bytes());
        }
        assert!(fb.len() > 1024);
        let fb_offsets = write_blocks(&fallback_path, &[&fb]);
        let fb_vp = |b: usize| bgzf::VirtualPosition::try_from((fb_offsets[b], 0)).unwrap();
        write_tbi(&fallback_path, vec![Chunk::new(fb_vp(0), fb_vp(1))]);
        let fb_ann = open(fallback_path, None);
        let fb_windows = [(10, 12), (500, 505)];
        let (fb_rows, fb_counts) = fb_ann
            .query_windows_map_counted("21", &fb_windows, &|line, start, file_chr| {
                fb_ann
                    .record_on_raw_with_start(line, start, file_chr)
                    .map(|r| r.start)
            })
            .unwrap()
            .expect("fallback inside block still succeeds without double-counting");
        assert_eq!(fb_counts, vec![3, 3]);
        assert_eq!(fb_rows, vec![10, 11, 12, 500, 501, 502]);

        // 3. `query_windows_raw_lines` matches `query_windows_map` and handles
        //    empty windows and missing chromosomes.
        let (file_chr, chunks, entries) = fb_ann
            .query_windows_raw_lines("21", &fb_windows)
            .unwrap()
            .expect("raw lines fast path must succeed");
        assert_eq!(file_chr.as_ref(), b"21");
        let raw_starts: Vec<u64> = entries.iter().map(|&(s, _, _, _)| s).collect();
        assert_eq!(raw_starts, fb_rows);
        for &(start, chunk, offset, len) in &entries {
            let line = &chunks[chunk as usize][offset as usize..(offset + len) as usize];
            assert!(
                line.starts_with(format!("21\t{start}\t").as_bytes()),
                "unexpected raw line {:?}",
                String::from_utf8_lossy(line)
            );
        }
        let (_, empty_chunks, empty_entries) = fb_ann
            .query_windows_raw_lines("21", &[])
            .unwrap()
            .expect("empty windows must return empty arena");
        assert!(empty_chunks.is_empty() && empty_entries.is_empty());
        let (_, miss_chunks, miss_entries) = fb_ann
            .query_windows_raw_lines("99", &fb_windows)
            .unwrap()
            .expect("missing chromosome must return empty arena");
        assert!(miss_chunks.is_empty() && miss_entries.is_empty());

        // 4. `rows_as_tabix_indexes_them` returns `Ok(None)` cleanly on both.
        let opt_out = fb_ann.reading_rows_as_tabix_indexes_them();
        assert!(opt_out
            .query_windows_map_counted("21", &fb_windows, &|_, start, _| Some(start))
            .unwrap()
            .is_none());
        assert!(opt_out
            .query_windows_raw_lines("21", &fb_windows)
            .unwrap()
            .is_none());
    }
}

#[cfg(test)]
mod key_position_tests {
    use super::allele_match::{self, KeyPosition};
    use super::TabixRecord;
    use vep_core::variant::InputVariant;

    fn row(start: u64, cell: &str, reference: &str, alt: &str) -> TabixRecord {
        TabixRecord {
            chr: "21".to_string(),
            start,
            end: start + reference.len() as u64 - 1,
            columns: vec!["21".into(), cell.into(), reference.into(), alt.into()],
            header: None,
        }
    }

    /// The key of a row whose alleles lose no leading base holds the cell as
    /// text (`"$ref\_$alt\_$pos"`, Utils/Sequence.pm:1232), equal to the
    /// variant's start only as its plain decimal: a fraction, an exponent, a
    /// trailing character, a sign, a leading zero or a blank is another text,
    /// and a Perl-false cell matches nothing (`:1173`).
    #[test]
    fn an_untrimmed_position_cell_is_compared_as_text() {
        let snv = InputVariant::new(
            "21".into(),
            30396092,
            30396092,
            b"C".to_vec(),
            b"A".to_vec(),
        );
        let matched = |cell: &str| {
            allele_match::matched_variant_alleles(&row(30396092, cell, "C", "A"), &snv, 1, 2, 3)
        };
        assert!(matched("30396092"));
        for cell in [
            "30396092.0",
            "30396092.5",
            "30396092x",
            "3.0396092e7",
            "abc",
            "+30396092",
            "030396092",
            " 30396092",
            "0",
            "",
        ] {
            assert!(!matched(cell), "{cell:?}");
        }
        assert!(KeyPosition::Cell {
            text: "100",
            moved: 0
        }
        .equals(KeyPosition::Number(100)));
        assert!(!KeyPosition::Cell {
            text: "100.0",
            moved: 0
        }
        .equals(KeyPosition::Number(100)));
    }

    /// A leading base shared by the row's alleles is a `$start++` on a scalar
    /// `$start + (length($ref) - 1)` numified (`:971, :1013`), so the key holds
    /// the cell's number plus the bases moved: a fraction of `.0`, an exponent
    /// and a trailing character reach the deletion's start, a fraction of `.5`
    /// and a cell nothing numeric leads do not.
    #[test]
    fn a_position_cell_moved_by_a_shared_base_is_compared_as_its_number() {
        let deletion = InputVariant::new(
            "21".into(),
            30881494,
            30881494,
            b"A".to_vec(),
            b"-".to_vec(),
        );
        let matched = |cell: &str| {
            allele_match::matched_variant_alleles(
                &row(30881493, cell, "GA", "G"),
                &deletion,
                1,
                2,
                3,
            )
        };
        for cell in [
            "30881493",
            "30881493.0",
            "3.0881493e7",
            "30881493x",
            " 30881493",
        ] {
            assert!(matched(cell), "{cell:?}");
        }
        for cell in ["30881493.5", "abc", "30881494", "0", ""] {
            assert!(!matched(cell), "{cell:?}");
        }
        // A Perl-false cell returns the match before an undefined allele would
        // fail it (`:1173` before `:1230`); a Perl-true one still fails it.
        let short = |cell: &str| TabixRecord {
            chr: "21".to_string(),
            start: 30881493,
            end: 30881493,
            columns: vec!["21".into(), cell.into(), "GA".into()],
            header: None,
        };
        assert_eq!(
            allele_match::matched_or_undefined(&short("0"), &deletion, 1, 2, 3),
            Some(false)
        );
        assert_eq!(
            allele_match::matched_or_undefined(&short("30881493"), &deletion, 1, 2, 3),
            None
        );
        let cell = KeyPosition::Cell {
            text: "30881493.0",
            moved: 0,
        };
        assert!(cell.moved().equals(KeyPosition::Number(30881494)));
        assert!(!cell.equals(KeyPosition::Number(30881493)));
        assert_eq!(KeyPosition::Number(5).moved(), KeyPosition::Number(6));
    }

    /// `$start++` on a cell nothing has numified (gnomADMt.pm:310): digits and
    /// letters step as a string, anything else as a number plus one.
    #[test]
    fn perl_increment_steps_a_string_as_perl_does() {
        for (cell, incremented) in [
            ("21", "22"),
            ("09", "10"),
            ("99", "100"),
            ("abc", "abd"),
            ("Az", "Ba"),
            ("zz", "aaa"),
            ("Zz", "AAa"),
            ("a9", "b0"),
            ("", "1"),
            ("21.0", "22"),
            ("42.5", "43.5"),
            ("6x", "7"),
            ("3.0881493e7", "30881494"),
            ("ab c", "1"),
            ("-1", "0"),
        ] {
            assert_eq!(allele_match::perl_increment(cell), incremented, "{cell:?}");
        }
    }

    #[test]
    fn cluster_end_for_shift_guards_large_csi_min_shift() {
        let windows = [(10, 10), (5_000, 5_000)];
        // A malformed CSI `min_shift >= 64` must fall back to gap-bridging
        // without shift overflow.
        assert_eq!(super::cluster_end_for_shift(&windows, 0, Some(64)), 1);
        assert_eq!(super::cluster_end_for_shift(&windows, 0, Some(100)), 1);
        assert_eq!(super::cluster_end_for_shift(&windows, 0, Some(14)), 2);
    }

    #[test]
    fn query_batch_snv_filtered_skips_non_matching_and_preserves_malformed_and_indels() {
        use super::{TabixAnnotator, TabixConfig};
        use crate::test_fixtures::{write_tabix_fixture, IndexSpec};
        use vep_core::coordinate::Strand;

        let dir = tempfile::tempdir().unwrap();
        let rows = [
            "21\t99\tCT\tGA\t0.77",
            "21\t99\tC\tG\t0.22",
            "21\t100\tA\tG\t0.91",
            "21\t100\tA\tC\t0.11",
            "21\t100\tA\tT\t",
            "21\t100\tG\tC",
            "21\t200\tAT\tA\t0.55",
            "21\t200\tA\tG\t0.44",
        ];
        let path = write_tabix_fixture(
            dir.path(),
            "snv_filter.tsv.gz",
            &rows,
            IndexSpec::standard(),
        );
        let config = TabixConfig {
            file_path: path,
            chr_col: 0,
            start_col: 1,
            end_col: None,
            ref_col: Some(2),
            alt_col: Some(3),
            zero_based: false,
        };
        let table = TabixAnnotator::open(config.clone()).unwrap();
        let snv = InputVariant::new("21".into(), 100, 100, b"A".to_vec(), b"G".to_vec());
        let del = InputVariant::new("21".into(), 200, 201, b"AT".to_vec(), b"A".to_vec());
        // With ref_col + alt_col, non-matching SNVs at 100 are skipped while the
        // non-SNV window at 200 retains every overlapping row.
        let batch = table
            .query_batch_snv_filtered(
                [("21", 100, 100, &snv), ("21", 200, 201, &del)],
                Some(2),
                3,
                None,
            )
            .unwrap();
        let at_100: Vec<&str> = batch
            .lookup_iter("21", 100, 100)
            .map(|r| r.columns[3].as_str())
            .collect();
        assert_eq!(at_100, ["G"]);
        assert_eq!(batch.lookup_iter("21", 200, 201).count(), 2);

        // Reverse-strand SNV `T>C` matches forward-strand `A>G` at 100.
        let mut rev_snv = InputVariant::new("21".into(), 100, 100, b"T".to_vec(), b"C".to_vec());
        rev_snv.strand = Strand::Reverse;
        let rev_batch = table
            .query_batch_snv_filtered([("21", 100, 100, &rev_snv)], Some(2), 3, None)
            .unwrap();
        let rev_at_100: Vec<(&str, &str)> = rev_batch
            .lookup_iter("21", 100, 100)
            .map(|r| (r.columns[2].as_str(), r.columns[3].as_str()))
            .collect();
        assert_eq!(rev_at_100, [("A", "G")]);

        // A wider window `(start - 2, end)` keeps a 2-base MNV at `start - 1`
        // while skipping a 1-base SNV at `start - 1`.
        let wide = table
            .query_batch_snv_filtered([("21", 98, 100, &snv)], Some(2), 3, None)
            .unwrap();
        let in_wide: Vec<(u64, &str, &str)> = wide
            .lookup_iter("21", 98, 100)
            .map(|r| (r.start, r.columns[2].as_str(), r.columns[3].as_str()))
            .collect();
        assert_eq!(in_wide, [(99, "CT", "GA"), (100, "A", "G")]);

        // With required_nonempty_col = Some(4), both the empty-cell row and the
        // short row whose column 4 is absent (`None`) are preserved.
        let with_req = table
            .query_batch_snv_filtered([("21", 100, 100, &snv)], None, 3, Some(4))
            .unwrap();
        let at_100_req: Vec<(&str, &str)> = with_req
            .lookup_iter("21", 100, 100)
            .map(|r| (r.columns[2].as_str(), r.columns[3].as_str()))
            .collect();
        assert_eq!(at_100_req, [("A", "G"), ("A", "T"), ("G", "C")]);

        // Start-only `query_windows_map -> Ok(None)` fallback (coordinate past
        // the tabix index limit) reads via `query_windows` and returns every row
        // at 100 identically to `query_batch`.
        let far_snv = InputVariant::new(
            "21".into(),
            600_000_000,
            600_000_000,
            b"A".to_vec(),
            b"G".to_vec(),
        );
        assert!(table
            .query_windows_map(
                "21",
                &[(100, 100), (600_000_000, 600_000_000)],
                &|_, _, _| Some(())
            )
            .unwrap()
            .is_none());
        let fallback_start_only = table
            .query_batch_snv_filtered(
                [
                    ("21", 100, 100, &snv),
                    ("21", 600_000_000, 600_000_000, &far_snv),
                ],
                Some(2),
                3,
                None,
            )
            .unwrap();
        let expected_batch = table.query_batch(&[("21", 100, 100)]).unwrap();
        let expected_all: Vec<(&str, &str)> = expected_batch
            .lookup_iter("21", 100, 100)
            .map(|r| (r.columns[2].as_str(), r.columns[3].as_str()))
            .collect();
        let got_start_only: Vec<(&str, &str)> = fallback_start_only
            .lookup_iter("21", 100, 100)
            .map(|r| (r.columns[2].as_str(), r.columns[3].as_str()))
            .collect();
        assert_eq!(got_start_only, expected_all);
        assert_eq!(
            fallback_start_only
                .lookup_iter("21", 600_000_000, 600_000_000)
                .count(),
            0
        );

        // `rows_as_tabix_indexes_them` fallback takes `query_batch` directly.
        let tabix_rows = TabixAnnotator::open(config)
            .unwrap()
            .reading_rows_as_tabix_indexes_them();
        let fallback_tabix_rows = tabix_rows
            .query_batch_snv_filtered([("21", 100, 100, &snv)], Some(2), 3, None)
            .unwrap();
        let got_tabix_rows: Vec<(&str, &str)> = fallback_tabix_rows
            .lookup_iter("21", 100, 100)
            .map(|r| (r.columns[2].as_str(), r.columns[3].as_str()))
            .collect();
        assert_eq!(got_tabix_rows, expected_all);
    }
}
