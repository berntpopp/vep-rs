// Copyright (c) 2026-present Natera, Inc.
// Licensed under the Apache License, Version 2.0 (see LICENSE).

//! Compressed output for `--compress_output`.
//!
//! Ensembl VEP pipes the output file, standard output included, through the
//! external `gzip -c` or `bgzip -c` (`BaseRunner.pm` `get_output_file_handle`).
//! vep-rs encodes in process instead: the decompressed bytes are the same
//! output, the compressed bytes are this encoder's, and the output file keeps the
//! name it was given. The BGZF encoder deflates its blocks on worker threads
//! (`--compression_threads`); the gzip encoder, one member, runs on the thread
//! that writes.

use std::cell::RefCell;
use std::io::{self, Write};
use std::sync::{mpsc, Arc, Mutex};
use std::thread;

use flate2::write::GzEncoder;
use rayon::prelude::*;

/// The 28-byte empty BGZF member (`bgzip`'s end-of-file marker).
pub(crate) const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

/// Uncompressed bytes per BGZF block (`BGZF_MAX_BLOCK_SIZE - 256`, SAMv1 §4.1).
const BGZF_BLOCK_SIZE: usize = 65_280;

/// Maximum encoded BGZF block size in bytes (`u16::MAX + 1`).
const BGZF_MAX_BLOCK_SIZE: usize = 65_536;

/// Canonical BGZF header size: 10-byte gzip header, 2-byte XLEN, 6-byte `BC` subfield.
const BGZF_HEADER_LEN: usize = 18;

/// Gzip member trailer size: 4-byte CRC32 and 4-byte ISIZE.
const BGZF_TRAILER_LEN: usize = 8;

/// Maximum compressed deflate payload bytes inside one BGZF block.
const BGZF_MAX_CDATA: usize = BGZF_MAX_BLOCK_SIZE - BGZF_HEADER_LEN - BGZF_TRAILER_LEN;

/// Maximum BGZF blocks buffered in one parallel batch (~2 MiB uncompressed).
const MAX_BATCH_BLOCKS: usize = 32;

/// Maximum completed batches queued ahead of the background BGZF writer thread.
const ASYNC_QUEUE_DEPTH: usize = 2;

thread_local! {
    /// Per-thread reusable libdeflate compressor and 64 KiB scratch buffer so
    /// BGZF encoding avoids allocating a ~320 KiB compressor per block.
    static BGZF_COMPRESSOR: RefCell<(libdeflater::Compressor, Box<[u8; BGZF_MAX_BLOCK_SIZE]>)> =
        RefCell::new((
            libdeflater::Compressor::new(libdeflater::CompressionLvl::default()),
            Box::new([0u8; BGZF_MAX_BLOCK_SIZE]),
        ));
}

/// Encodes one non-empty slice of at most [`BGZF_BLOCK_SIZE`] bytes as a
/// canonical BGZF block and appends it to `dst`.
fn compress_one_block(chunk: &[u8], dst: &mut Vec<u8>) {
    debug_assert!(!chunk.is_empty() && chunk.len() <= BGZF_BLOCK_SIZE);
    BGZF_COMPRESSOR.with(|cell| {
        let mut state = cell.borrow_mut();
        let (compressor, scratch) = &mut *state;
        let cdata_len = match compressor.deflate_compress(chunk, &mut scratch[..BGZF_MAX_CDATA]) {
            Ok(n) => n,
            Err(_) => {
                let mut stored = libdeflater::Compressor::new(
                    libdeflater::CompressionLvl::new(0).expect("level 0 is valid"),
                );
                stored
                    .deflate_compress(chunk, &mut scratch[..BGZF_MAX_CDATA])
                    .expect("stored deflate of <= 65280 bytes fits in a 64 KiB BGZF block")
            }
        };
        let bsize = (BGZF_HEADER_LEN + cdata_len + BGZF_TRAILER_LEN - 1) as u16;
        let [bsize_lo, bsize_hi] = bsize.to_le_bytes();
        let header: [u8; BGZF_HEADER_LEN] = [
            0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, b'B', b'C',
            0x02, 0x00, bsize_lo, bsize_hi,
        ];
        let mut crc = libdeflater::Crc::new();
        crc.update(chunk);
        dst.reserve(BGZF_HEADER_LEN + cdata_len + BGZF_TRAILER_LEN);
        dst.extend_from_slice(&header);
        dst.extend_from_slice(&scratch[..cdata_len]);
        dst.extend_from_slice(&crc.sum().to_le_bytes());
        dst.extend_from_slice(&(chunk.len() as u32).to_le_bytes());
    });
}

/// Compresses `src` into one or more canonical BGZF blocks appended to `dst`.
/// Emits nothing when `src` is empty.
fn compress_bgzf_into(src: &[u8], dst: &mut Vec<u8>) {
    for chunk in src.chunks(BGZF_BLOCK_SIZE) {
        compress_one_block(chunk, dst);
    }
}

/// The encoders `--compress_output` names (`Config.pm` `%VALID`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutputCompression {
    /// One gzip member, as `gzip -c` writes.
    Gzip,
    /// A BGZF stream, as `bgzip -c` writes: gzip members of at most 64 KiB, each
    /// carrying the `BC` extra subfield, closed by the empty end-of-file member,
    /// which `bgzip`, `tabix` and `samtools` read.
    Bgzip,
}

impl OutputCompression {
    /// The encoder a `--compress_output` value names; `None` for a value outside
    /// the flag's enumeration.
    pub fn parse(value: &str) -> Option<Self> {
        match value {
            "gzip" => Some(OutputCompression::Gzip),
            "bgzip" => Some(OutputCompression::Bgzip),
            _ => None,
        }
    }

    /// Opens the encoder over `inner`: the writer the output goes through, and
    /// the handle whose [`CompressedOutput::finish`] writes the stream's trailer
    /// once every line is written. A handle dropped unfinished still closes the
    /// stream, without reporting a failure.
    ///
    /// `workers` is the BGZF encoder's deflate thread count: above one, the
    /// blocks are deflated in parallel on that many worker threads and written
    /// in order; at one (or zero), on the thread that writes. Both cut the text
    /// into blocks at the same fill and deflate each block with the same call,
    /// so every count writes the same bytes. The gzip encoder is one member and
    /// runs on the writing thread whatever the count.
    pub fn open(
        self,
        inner: Box<dyn Write + Send>,
        workers: usize,
    ) -> (Box<dyn Write + Send>, CompressedOutput) {
        let encoder = match self {
            OutputCompression::Gzip => {
                Encoder::Gzip(GzEncoder::new(inner, flate2::Compression::default()))
            }
            OutputCompression::Bgzip => Encoder::Bgzip(FastBgzfWriter::new(inner, workers)),
        };
        wrap_encoder(encoder)
    }
}

fn wrap_encoder(encoder: Encoder) -> (Box<dyn Write + Send>, CompressedOutput) {
    let shared = Arc::new(Mutex::new(Some(encoder)));
    (
        Box::new(CompressedWriter {
            shared: Arc::clone(&shared),
            failure: None,
        }),
        CompressedOutput(shared),
    )
}

/// Message sent from [`FastBgzfWriter`] to its background deflate-and-write thread.
enum BgMsg {
    Batch(Vec<u8>),
    Flush(mpsc::Sender<io::Result<()>>),
    Finish,
}

enum BgzfBackend {
    Sync {
        inner: Option<Box<dyn Write + Send>>,
        compressed: Vec<u8>,
    },
    Async {
        tx: Option<mpsc::SyncSender<BgMsg>>,
        free_rx: mpsc::Receiver<Vec<u8>>,
        err_rx: mpsc::Receiver<io::Error>,
        handle: Option<thread::JoinHandle<io::Result<Box<dyn Write + Send>>>>,
    },
}

fn write_batch_parallel(
    pool: &rayon::ThreadPool,
    buf: &[u8],
    block_bufs: &mut Vec<Vec<u8>>,
    compressed: &mut Vec<u8>,
    inner: &mut dyn Write,
) -> io::Result<()> {
    let block_count = buf.len().div_ceil(BGZF_BLOCK_SIZE);
    compressed.clear();
    if block_count <= 1 {
        compress_bgzf_into(buf, compressed);
        return inner.write_all(compressed);
    }
    block_bufs.resize_with(block_count, Vec::new);
    let dsts = &mut block_bufs[..block_count];
    pool.install(|| {
        buf.par_chunks(BGZF_BLOCK_SIZE)
            .zip(dsts.par_iter_mut())
            .for_each(|(chunk, out)| {
                out.clear();
                compress_one_block(chunk, out);
            });
    });
    let total_compressed: usize = block_bufs[..block_count].iter().map(Vec::len).sum();
    compressed.reserve(total_compressed);
    for block in &block_bufs[..block_count] {
        compressed.extend_from_slice(block);
    }
    inner.write_all(compressed)
}

/// Batched BGZF writer backed by thread-local `libdeflater::Compressor` state.
///
/// Accumulates full 65,280-byte blocks up to a batch cap, deflating each block
/// identically whether `workers` is one or greater so output bytes are
/// invariant across worker counts and write chunk sizes. When `workers > 1`, a
/// dedicated background thread compresses and writes batches so the caller's
/// `write()` returns as soon as the batch is handed off.
struct FastBgzfWriter {
    backend: BgzfBackend,
    buf: Vec<u8>,
    batch_bytes: usize,
    finished: bool,
}

impl FastBgzfWriter {
    fn new(inner: Box<dyn Write + Send>, workers: usize) -> Self {
        let workers = workers.max(1);
        if workers > 1 {
            if let Ok(pool) = rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .thread_name(|i| format!("vep-bgzf-out-{i}"))
                .build()
            {
                let (tx, rx) = mpsc::sync_channel::<BgMsg>(ASYNC_QUEUE_DEPTH);
                let (free_tx, free_rx) = mpsc::channel::<Vec<u8>>();
                let (err_tx, err_rx) = mpsc::channel::<io::Error>();
                let (init_tx, init_rx) = mpsc::sync_channel::<Box<dyn Write + Send>>(1);
                let batch_blocks = (workers * 2).min(MAX_BATCH_BLOCKS);
                let batch_bytes = batch_blocks * BGZF_BLOCK_SIZE;
                if let Ok(handle) = thread::Builder::new()
                    .name("vep-bgzf-io".to_string())
                    .spawn(move || {
                        let Ok(mut inner) = init_rx.recv() else {
                            return Err(io::Error::other("BGZF writer closed before start"));
                        };
                        let mut block_bufs: Vec<Vec<u8>> = Vec::new();
                        let mut compressed: Vec<u8> = Vec::new();
                        let mut first_err: Option<io::Error> = None;
                        let mut explicit_finish = false;
                        while let Ok(msg) = rx.recv() {
                            match msg {
                                BgMsg::Batch(mut batch) => {
                                    if first_err.is_none() && !batch.is_empty() {
                                        if let Err(err) = write_batch_parallel(
                                            &pool,
                                            &batch,
                                            &mut block_bufs,
                                            &mut compressed,
                                            &mut *inner,
                                        ) {
                                            let _ = err_tx
                                                .send(io::Error::new(err.kind(), err.to_string()));
                                            first_err = Some(err);
                                        }
                                    }
                                    batch.clear();
                                    let _ = free_tx.send(batch);
                                }
                                BgMsg::Flush(ack) => {
                                    let res = if let Some(err) = &first_err {
                                        Err(io::Error::new(err.kind(), err.to_string()))
                                    } else {
                                        match inner.flush() {
                                            Ok(()) => Ok(()),
                                            Err(err) => {
                                                let copy =
                                                    io::Error::new(err.kind(), err.to_string());
                                                let _ = err_tx.send(io::Error::new(
                                                    err.kind(),
                                                    err.to_string(),
                                                ));
                                                first_err = Some(err);
                                                Err(copy)
                                            }
                                        }
                                    };
                                    let _ = ack.send(res);
                                }
                                BgMsg::Finish => {
                                    explicit_finish = true;
                                    break;
                                }
                            }
                        }
                        if let Some(err) = first_err {
                            return Err(err);
                        }
                        inner.write_all(&BGZF_EOF)?;
                        if !explicit_finish {
                            let _ = inner.flush();
                        }
                        Ok(inner)
                    })
                {
                    let _ = init_tx.send(inner);
                    return Self {
                        backend: BgzfBackend::Async {
                            tx: Some(tx),
                            free_rx,
                            err_rx,
                            handle: Some(handle),
                        },
                        buf: Vec::new(),
                        batch_bytes,
                        finished: false,
                    };
                }
            }
        }
        Self {
            backend: BgzfBackend::Sync {
                inner: Some(inner),
                compressed: Vec::new(),
            },
            buf: Vec::new(),
            batch_bytes: BGZF_BLOCK_SIZE,
            finished: false,
        }
    }

    /// Submits (async) or writes (sync) every byte currently buffered.
    fn flush_buffered(&mut self) -> io::Result<()> {
        if self.buf.is_empty() {
            if let BgzfBackend::Async { err_rx, .. } = &self.backend {
                if let Ok(err) = err_rx.try_recv() {
                    self.finished = true;
                    return Err(err);
                }
            }
            return Ok(());
        }
        match &mut self.backend {
            BgzfBackend::Sync { inner, compressed } => {
                let Some(inner) = inner.as_mut() else {
                    self.buf.clear();
                    return Ok(());
                };
                compressed.clear();
                compress_bgzf_into(&self.buf, compressed);
                self.buf.clear();
                let res = inner.write_all(compressed);
                if res.is_err() {
                    self.finished = true;
                }
                res
            }
            BgzfBackend::Async {
                tx,
                free_rx,
                err_rx,
                ..
            } => {
                if let Ok(err) = err_rx.try_recv() {
                    self.buf.clear();
                    self.finished = true;
                    return Err(err);
                }
                let next_buf = free_rx.try_recv().unwrap_or_default();
                let batch = std::mem::replace(&mut self.buf, next_buf);
                let Some(sender) = tx.as_ref() else {
                    return Ok(());
                };
                if sender.send(BgMsg::Batch(batch)).is_err() {
                    self.finished = true;
                    return Err(err_rx
                        .try_recv()
                        .unwrap_or_else(|_| io::Error::other("BGZF writer thread stopped")));
                }
                Ok(())
            }
        }
    }

    fn finish(mut self) -> io::Result<Box<dyn Write + Send>> {
        self.finished = true;
        self.flush_buffered()?;
        match &mut self.backend {
            BgzfBackend::Sync { inner, .. } => {
                let mut inner = inner
                    .take()
                    .ok_or_else(|| io::Error::other("the compressed output is finished"))?;
                inner.write_all(&BGZF_EOF)?;
                Ok(inner)
            }
            BgzfBackend::Async { tx, handle, .. } => {
                if let Some(sender) = tx.take() {
                    let _ = sender.send(BgMsg::Finish);
                }
                let handle = handle
                    .take()
                    .ok_or_else(|| io::Error::other("the compressed output is finished"))?;
                match handle.join() {
                    Ok(res) => res,
                    Err(_) => Err(io::Error::other("BGZF writer thread panicked")),
                }
            }
        }
    }
}

impl Write for FastBgzfWriter {
    fn write(&mut self, mut src: &[u8]) -> io::Result<usize> {
        let total = src.len();
        while !src.is_empty() {
            let space = self.batch_bytes - self.buf.len();
            let take = src.len().min(space);
            if self.buf.len() + take > self.buf.capacity() {
                let target = self
                    .buf
                    .capacity()
                    .saturating_mul(2)
                    .max(self.buf.len() + take)
                    .min(self.batch_bytes);
                self.buf.reserve_exact(target - self.buf.len());
            }
            self.buf.extend_from_slice(&src[..take]);
            src = &src[take..];
            if self.buf.len() == self.batch_bytes {
                self.flush_buffered()?;
            }
        }
        Ok(total)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.flush_buffered()?;
        match &mut self.backend {
            BgzfBackend::Sync { inner, .. } => {
                let Some(inner) = inner.as_mut() else {
                    return Ok(());
                };
                let res = inner.flush();
                if res.is_err() {
                    self.finished = true;
                }
                res
            }
            BgzfBackend::Async { tx, err_rx, .. } => {
                let Some(sender) = tx.as_ref() else {
                    return Ok(());
                };
                let (ack_tx, ack_rx) = mpsc::channel();
                if sender.send(BgMsg::Flush(ack_tx)).is_err() {
                    self.finished = true;
                    return Err(err_rx
                        .try_recv()
                        .unwrap_or_else(|_| io::Error::other("BGZF writer thread stopped")));
                }
                let res = ack_rx.recv().unwrap_or_else(|_| {
                    Err(err_rx
                        .try_recv()
                        .unwrap_or_else(|_| io::Error::other("BGZF writer thread stopped")))
                });
                if res.is_err() {
                    self.finished = true;
                }
                res
            }
        }
    }
}

impl Drop for FastBgzfWriter {
    fn drop(&mut self) {
        if !self.finished {
            self.finished = true;
            if self.flush_buffered().is_ok() {
                if let BgzfBackend::Sync { inner, .. } = &mut self.backend {
                    if let Some(mut inner) = inner.take() {
                        let _ = inner.write_all(&BGZF_EOF);
                        let _ = inner.flush();
                    }
                }
            }
        }
        if let BgzfBackend::Async { tx, handle, .. } = &mut self.backend {
            drop(tx.take());
            if let Some(handle) = handle.take() {
                let _ = handle.join();
            }
        }
    }
}

enum Encoder {
    Gzip(GzEncoder<Box<dyn Write + Send>>),
    Bgzip(FastBgzfWriter),
}

impl Write for Encoder {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self {
            Encoder::Gzip(e) => e.write(buf),
            Encoder::Bgzip(e) => e.write(buf),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            Encoder::Gzip(e) => e.flush(),
            Encoder::Bgzip(e) => e.flush(),
        }
    }
}

impl Encoder {
    /// Writes the stream's trailer and hands back the writer beneath.
    fn finish(self) -> io::Result<Box<dyn Write + Send>> {
        match self {
            Encoder::Gzip(e) => e.finish(),
            Encoder::Bgzip(e) => e.finish(),
        }
    }
}

type Shared = Arc<Mutex<Option<Encoder>>>;

fn lock(shared: &Shared) -> std::sync::MutexGuard<'_, Option<Encoder>> {
    shared
        .lock()
        .unwrap_or_else(|poisoned| poisoned.into_inner())
}

/// The writer the output pipeline holds. A write after the stream is finished
/// is refused; a write after a failed write or flush repeats that failure, so
/// a buffer above the writer that retries its bytes reports the output's own
/// error.
struct CompressedWriter {
    shared: Shared,
    /// The kind and text of the error that closed the encoder.
    failure: Option<(io::ErrorKind, String)>,
}

/// Drops the encoder after `error` and hands back the record of it.
fn close(encoder: &mut Option<Encoder>, error: &io::Error) -> (io::ErrorKind, String) {
    // Drop the failed encoder immediately so later writes repeat the stored
    // failure and `finish` or `Drop` cannot emit a trailing EOF member after
    // an error.
    *encoder = None;
    (error.kind(), error.to_string())
}

impl CompressedWriter {
    /// The error a write meets once the encoder is gone.
    fn closed(&self) -> io::Error {
        match &self.failure {
            Some((kind, message)) => io::Error::new(*kind, message.clone()),
            None => io::Error::other("the compressed output is finished"),
        }
    }
}

impl Write for CompressedWriter {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        let mut guard = lock(&self.shared);
        let Some(encoder) = guard.as_mut() else {
            return Err(self.closed());
        };
        let written = encoder.write(buf);
        if let Err(error) = &written {
            self.failure = Some(close(&mut guard, error));
        }
        written
    }

    fn flush(&mut self) -> io::Result<()> {
        let mut guard = lock(&self.shared);
        let Some(encoder) = guard.as_mut() else {
            return Ok(());
        };
        let flushed = encoder.flush();
        if let Err(error) = &flushed {
            self.failure = Some(close(&mut guard, error));
        }
        flushed
    }
}

/// The handle that closes a compressed output.
pub struct CompressedOutput(Shared);

impl CompressedOutput {
    /// Writes the stream's trailer (the gzip member's end, or BGZF's last block
    /// and end-of-file member) and flushes the file beneath; a second call does
    /// nothing, as does a call after a failed write.
    pub fn finish(&self) -> io::Result<()> {
        let Some(encoder) = lock(&self.0).take() else {
            return Ok(());
        };
        encoder.finish()?.flush()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use noodles::bgzf;
    use std::io::Read;

    /// A writer whose bytes the test reads back after the pipeline is done with it.
    #[derive(Clone, Default)]
    struct Sink(Arc<Mutex<Vec<u8>>>);

    impl Write for Sink {
        fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
            self.0.lock().unwrap().extend_from_slice(buf);
            Ok(buf.len())
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    /// The counts the tests open the BGZF encoder with: the single-threaded
    /// encoder (one, and zero, which reads as one) and worker pools of several
    /// sizes.
    const WORKER_COUNTS: [usize; 5] = [0, 1, 2, 3, 8];

    /// `text` through the encoder `kind` with `workers`, written in `chunk`-byte
    /// pieces and finished twice (the second call is a no-op).
    fn compress_in_chunks(
        kind: OutputCompression,
        workers: usize,
        text: &[u8],
        chunk: usize,
    ) -> Vec<u8> {
        let sink = Sink::default();
        let (mut writer, output) = kind.open(Box::new(sink.clone()), workers);
        for piece in text.chunks(chunk) {
            writer.write_all(piece).unwrap();
        }
        writer.flush().unwrap();
        drop(writer);
        output.finish().unwrap();
        output.finish().unwrap();
        let bytes = sink.0.lock().unwrap().clone();
        bytes
    }

    fn compress(kind: OutputCompression, workers: usize, text: &[u8]) -> Vec<u8> {
        compress_in_chunks(kind, workers, text, text.len().max(1))
    }

    /// Output-shaped text wide enough for several BGZF blocks: `lines` tab-separated
    /// rows of about 70 bytes, so 5,000 rows fill five blocks and part of a sixth.
    fn rows(lines: usize) -> Vec<u8> {
        (0..lines)
            .flat_map(|i| {
                format!(
                    "rs{i}\t21:{}\tA\tENSG00000{i:05}\tENST00000{i:05}\tTranscript\tmissense_variant\n",
                    10_000 + i
                )
                .into_bytes()
            })
            .collect()
    }

    /// Every worker count writes a BGZF stream (gzip members carrying the `BC`
    /// extra subfield, RFC 1952 `FEXTRA` with subfield id `B` `C`) that a BGZF
    /// reader and a multi-member gzip reader both decompress to the text written,
    /// whether the text arrives in one write or in pieces smaller than a block.
    #[test]
    fn bgzip_stream_decompresses_to_the_plain_output_at_every_worker_count() {
        let text = rows(5_000);
        for workers in WORKER_COUNTS {
            for chunk in [text.len(), 4_096, 100] {
                let bgzip = compress_in_chunks(OutputCompression::Bgzip, workers, &text, chunk);
                assert_eq!(&bgzip[..4], &[0x1f, 0x8b, 0x08, 0x04], "{workers} workers");
                assert_eq!(
                    &bgzip[12..14],
                    b"BC",
                    "{workers} workers: the BGZF extra subfield"
                );
                let mut back = Vec::new();
                bgzf::io::Reader::new(&bgzip[..])
                    .read_to_end(&mut back)
                    .unwrap();
                assert_eq!(back, text, "{workers} workers, {chunk}-byte writes");
                let mut back = Vec::new();
                flate2::read::MultiGzDecoder::new(&bgzip[..])
                    .read_to_end(&mut back)
                    .unwrap();
                assert_eq!(
                    back, text,
                    "{workers} workers, {chunk}-byte writes: a BGZF stream is also a multi-member gzip stream"
                );
            }
        }
    }

    /// Every worker count ends the stream with the empty end-of-file member, once,
    /// after the last data block; an empty output is the end-of-file member alone.
    #[test]
    fn bgzip_stream_ends_with_the_eof_member() {
        let text = rows(5_000);
        for workers in WORKER_COUNTS {
            let bgzip = compress(OutputCompression::Bgzip, workers, &text);
            assert_eq!(
                &bgzip[bgzip.len() - 28..],
                &BGZF_EOF,
                "{workers} workers: the BGZF end-of-file member"
            );
            assert_ne!(
                &bgzip[bgzip.len() - 56..bgzip.len() - 28],
                &BGZF_EOF,
                "{workers} workers: one end-of-file member"
            );
            let empty = compress(OutputCompression::Bgzip, workers, b"");
            assert_eq!(empty, BGZF_EOF, "{workers} workers: an empty output");
        }
    }

    /// The uncompressed size (`ISIZE`) of each BGZF block of `stream`, walked
    /// header to header: a block opens with the gzip magic and the `FEXTRA`
    /// flag, carries `BC` at offset 12 and its own length minus one as `BSIZE`
    /// at offset 16, little-endian, and ends with its `ISIZE`; the walk must end
    /// exactly at the stream's end.
    fn bgzf_block_sizes(stream: &[u8]) -> Vec<usize> {
        let mut sizes = Vec::new();
        let mut at = 0;
        while at < stream.len() {
            let block = &stream[at..];
            assert_eq!(
                &block[..4],
                &[0x1f, 0x8b, 0x08, 0x04],
                "block header at {at}"
            );
            assert_eq!(&block[12..14], b"BC", "block header at {at}");
            let len = usize::from(u16::from_le_bytes([block[16], block[17]])) + 1;
            assert!(len <= block.len(), "the block at {at} runs past the stream");
            let trailer: [u8; 4] = block[len - 4..len].try_into().unwrap();
            sizes.push(u32::from_le_bytes(trailer) as usize);
            at += len;
        }
        sizes
    }

    /// The single-threaded encoder and every worker pool cut the text into blocks
    /// at the same fill and deflate each block with the same call, so the
    /// compressed bytes are identical whatever the count and however the text is
    /// split across writes.
    #[test]
    fn bgzip_stream_is_byte_identical_across_worker_counts() {
        let text = rows(5_000);
        let reference = compress(OutputCompression::Bgzip, 1, &text);
        let sizes = bgzf_block_sizes(&reference);
        let (eof, blocks) = sizes.split_last().unwrap();
        assert_eq!(*eof, 0, "the end-of-file member closes the stream");
        assert!(
            blocks.len() >= 6,
            "several blocks, {} written",
            blocks.len()
        );
        assert!(
            blocks[..blocks.len() - 1].iter().all(|&n| n == blocks[0]),
            "every block but the last is filled to the same size: {blocks:?}"
        );
        assert_eq!(
            blocks.iter().sum::<usize>(),
            text.len(),
            "the blocks carry the whole text"
        );
        for workers in WORKER_COUNTS {
            for chunk in [text.len(), 4_096, 100] {
                let bgzip = compress_in_chunks(OutputCompression::Bgzip, workers, &text, chunk);
                assert!(
                    bgzip == reference,
                    "{workers} workers, {chunk}-byte writes: the compressed bytes differ from the single-threaded encoder's"
                );
            }
        }
    }

    /// `gzip -c` writes one member with no extra field; the gzip encoder ignores
    /// the worker count and writes the same member at every value, decompressed
    /// whole by a single-member reader.
    #[test]
    fn gzip_member_is_unchanged() {
        let text = rows(5_000);
        let reference = compress_in_chunks(OutputCompression::Gzip, 1, &text, 4_096);
        assert_eq!(&reference[..2], &[0x1f, 0x8b]);
        assert_eq!(reference[3] & 0x04, 0, "gzip -c writes no FEXTRA field");
        let mut back = Vec::new();
        flate2::read::MultiGzDecoder::new(&reference[..])
            .read_to_end(&mut back)
            .unwrap();
        assert_eq!(back, text);
        // One member: the first member alone decodes to the whole text.
        let mut first_member = Vec::new();
        flate2::read::GzDecoder::new(&reference[..])
            .read_to_end(&mut first_member)
            .unwrap();
        assert_eq!(first_member, text);
        for workers in WORKER_COUNTS {
            let gzip = compress_in_chunks(OutputCompression::Gzip, workers, &text, 4_096);
            assert!(
                gzip == reference,
                "{workers} workers: the gzip member differs"
            );
        }
        assert_ne!(reference, compress(OutputCompression::Bgzip, 1, &text));
    }

    /// The encoders the write-pattern tests open: gzip, and BGZF on the writing
    /// thread and on a worker pool.
    const ENCODERS: [(OutputCompression, usize); 3] = [
        (OutputCompression::Gzip, 1),
        (OutputCompression::Bgzip, 1),
        (OutputCompression::Bgzip, 4),
    ];

    /// `text` through the encoder as the output sink writes a run: in pieces of
    /// the sizes `sizes` cycles through, beneath a buffer of `buffer` bytes when
    /// one is given, flushed once every byte is written, then finished.
    fn compress_as_the_sink_writes(
        kind: OutputCompression,
        workers: usize,
        text: &[u8],
        sizes: &[usize],
        buffer: Option<usize>,
    ) -> Vec<u8> {
        let sink = Sink::default();
        let (writer, output) = kind.open(Box::new(sink.clone()), workers);
        let mut writer: Box<dyn Write> = match buffer {
            Some(bytes) => Box::new(io::BufWriter::with_capacity(bytes, writer)),
            None => writer,
        };
        let mut rest = text;
        for &size in sizes.iter().cycle() {
            if rest.is_empty() {
                break;
            }
            let (piece, tail) = rest.split_at(size.min(rest.len()));
            writer.write_all(piece).unwrap();
            rest = tail;
        }
        writer.flush().unwrap();
        drop(writer);
        output.finish().unwrap();
        let bytes = sink.0.lock().unwrap().clone();
        bytes
    }

    /// The compressed bytes follow the text alone. The output sink hands the
    /// encoder each rendered chunk whole, or flushes a buffer into it wherever a
    /// chunk overflows the buffer, so the sizes of the writes follow the task
    /// split and the buffer size; its one `flush` call comes when every byte is
    /// written. Each encoder writes the same stream under every such pattern:
    /// the gzip encoder's deflate stream takes no flush before its end, and the
    /// BGZF encoders cut the text at the block fill.
    #[test]
    fn a_compressed_stream_is_the_same_bytes_under_any_write_sizes_and_flushes() {
        let text = rows(5_000);
        let sizes: [&[usize]; 6] = [
            &[text.len()],
            &[65_536],
            &[4_096],
            &[100],
            &[7],
            &[1, 13, 70, 911, 4_097, 70_000],
        ];
        let buffers = [None, Some(1), Some(4_096), Some(4 << 20)];
        for (kind, workers) in ENCODERS {
            let reference = compress(kind, workers, &text);
            for pieces in sizes {
                for buffer in buffers {
                    let stream = compress_as_the_sink_writes(kind, workers, &text, pieces, buffer);
                    assert!(
                        stream == reference,
                        "{kind:?} with {workers} workers, writes of {pieces:?} bytes beneath a buffer of {buffer:?}: the compressed bytes differ from one write's"
                    );
                }
            }
        }
    }

    /// A `flush` call inside the stream closes a deflate block (gzip) or a BGZF
    /// block where it lands, so the compressed bytes follow such calls and the
    /// decompressed bytes do not. With a flush after every 4,096-byte write, and
    /// with one flush halfway, each encoder's stream differs from the unflushed
    /// one and still decompresses to the text: the gzip stream as one member, the
    /// BGZF stream as blocks closed by one end-of-file member.
    #[test]
    fn a_flush_inside_a_compressed_stream_leaves_the_decompressed_bytes_as_they_are() {
        let text = rows(5_000);
        for (kind, workers) in ENCODERS {
            let reference = compress(kind, workers, &text);
            for chunk in [4_096, text.len() / 2 + 1] {
                let sink = Sink::default();
                let (mut writer, output) = kind.open(Box::new(sink.clone()), workers);
                for piece in text.chunks(chunk) {
                    writer.write_all(piece).unwrap();
                    writer.flush().unwrap();
                }
                drop(writer);
                output.finish().unwrap();
                let stream = sink.0.lock().unwrap().clone();
                let pattern =
                    format!("{kind:?} with {workers} workers, a flush every {chunk} bytes");
                assert!(
                    stream != reference,
                    "{pattern}: a flush inside the stream closes a block there"
                );
                let mut back = Vec::new();
                flate2::read::MultiGzDecoder::new(&stream[..])
                    .read_to_end(&mut back)
                    .unwrap();
                assert!(back == text, "{pattern}: the decompressed bytes");
                match kind {
                    OutputCompression::Gzip => {
                        let mut member = Vec::new();
                        flate2::read::GzDecoder::new(&stream[..])
                            .read_to_end(&mut member)
                            .unwrap();
                        assert!(member == text, "{pattern}: one member");
                    }
                    OutputCompression::Bgzip => {
                        let sizes = bgzf_block_sizes(&stream);
                        assert_eq!(sizes.iter().sum::<usize>(), text.len(), "{pattern}");
                        assert_eq!(
                            sizes.iter().filter(|&&size| size == 0).count(),
                            1,
                            "{pattern}: one end-of-file member"
                        );
                        assert_eq!(&stream[stream.len() - 28..], &BGZF_EOF, "{pattern}");
                    }
                }
            }
        }
    }

    /// A finished output refuses further bytes, so a late write is an error and
    /// not a silent loss, at every worker count.
    #[test]
    fn writes_after_finish_fail() {
        for (kind, workers) in [
            (OutputCompression::Gzip, 1),
            (OutputCompression::Bgzip, 1),
            (OutputCompression::Bgzip, 4),
        ] {
            let sink = Sink::default();
            let (mut writer, output) = kind.open(Box::new(sink), workers);
            writer.write_all(b"x\n").unwrap();
            output.finish().unwrap();
            assert!(writer.write_all(b"y\n").is_err(), "{kind:?} {workers}");
            assert!(writer.flush().is_ok(), "{kind:?} {workers}");
        }
    }

    /// A writer that fails after `limit` bytes, optionally recording accepted bytes.
    struct Failing {
        written: usize,
        limit: usize,
        sink: Option<Sink>,
    }

    impl Write for Failing {
        fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
            if self.written + buf.len() > self.limit {
                return Err(io::Error::new(io::ErrorKind::StorageFull, "no space left"));
            }
            if let Some(sink) = &self.sink {
                sink.0.lock().unwrap().extend_from_slice(buf);
            }
            self.written += buf.len();
            Ok(buf.len())
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    /// Once the output beneath has failed, the encoder reports the failure to the
    /// writer that meets it, and every later write repeats that failure, kind and
    /// text, while a flush and the finish report nothing further: the pipeline
    /// completes its output after a failed write, retrying the bytes its buffer
    /// holds, and the encoder has been closed by then.
    #[test]
    fn a_failed_write_closes_the_encoder_and_later_writes_repeat_it() {
        let text = rows(20_000);
        for (kind, workers) in [
            (OutputCompression::Gzip, 1),
            (OutputCompression::Bgzip, 1),
            (OutputCompression::Bgzip, 4),
        ] {
            let failing = Failing {
                written: 0,
                limit: 1_000,
                sink: None,
            };
            let (mut writer, output) = kind.open(Box::new(failing), workers);
            let failed = text
                .chunks(4_096)
                .find_map(|piece| writer.write_all(piece).err())
                .or_else(|| writer.flush().err())
                .unwrap_or_else(|| {
                    panic!("{kind:?} {workers}: the failing output was not reported")
                });
            assert_eq!(
                failed.kind(),
                io::ErrorKind::StorageFull,
                "{kind:?} {workers}"
            );
            for _ in 0..2 {
                let again = writer
                    .write_all(b"x")
                    .expect_err("a write after the failure");
                assert_eq!(again.kind(), failed.kind(), "{kind:?} {workers}");
                assert_eq!(again.to_string(), failed.to_string(), "{kind:?} {workers}");
            }
            assert!(writer.flush().is_ok(), "{kind:?} {workers}");
            assert!(output.finish().is_ok(), "{kind:?} {workers}");
        }
    }

    #[test]
    fn parse_names_the_two_encoders() {
        assert_eq!(
            OutputCompression::parse("gzip"),
            Some(OutputCompression::Gzip)
        );
        assert_eq!(
            OutputCompression::parse("bgzip"),
            Some(OutputCompression::Bgzip)
        );
        assert_eq!(OutputCompression::parse("zip"), None);
    }

    /// `FastBgzfWriter` produces byte-identical BGZF streams across single- and
    /// multi-threaded worker counts (spanning multiple parallel batches) and
    /// across small, medium, and single-shot write sizes; dropping an
    /// unfinished handle still flushes buffered bytes and writes `BGZF_EOF`.
    #[test]
    fn fast_bgzf_writer_is_byte_identical_across_workers_and_write_sizes() {
        // ~2.6 MiB of text spans multiple 16-block (`workers = 4`) and 32-block
        // (`workers = 8`) parallel batches as well as ~40 single-block batches.
        let text = rows(35_000);
        let reference = compress(OutputCompression::Bgzip, 1, &text);
        let mut back = Vec::new();
        bgzf::io::Reader::new(&reference[..])
            .read_to_end(&mut back)
            .unwrap();
        assert_eq!(back, text);

        for workers in [1, 4, 8] {
            for chunk in [13, 100 * 1024, text.len()] {
                let bgzip = compress_in_chunks(OutputCompression::Bgzip, workers, &text, chunk);
                assert!(
                    bgzip == reference,
                    "{workers} workers, {chunk}-byte writes: compressed bytes differ"
                );
            }
        }

        // Dropping an unfinished handle flushes buffered bytes and appends BGZF_EOF.
        for workers in [1, 4] {
            let drop_sink = Sink::default();
            {
                let (mut w, _h) =
                    OutputCompression::Bgzip.open(Box::new(drop_sink.clone()), workers);
                w.write_all(b"dropped cleanly\n").unwrap();
            }
            let dropped = drop_sink.0.lock().unwrap().clone();
            assert_eq!(&dropped[dropped.len() - 28..], &BGZF_EOF);
            let mut back = Vec::new();
            bgzf::io::Reader::new(&dropped[..])
                .read_to_end(&mut back)
                .unwrap();
            assert_eq!(back, b"dropped cleanly\n", "{workers} workers");
        }
    }

    /// `compress_bgzf_into` and `FastBgzfWriter` handle empty inputs and
    /// incompressible 65,280-byte payloads (exercising the level-0 stored
    /// deflate fallback).
    #[test]
    fn compress_bgzf_into_handles_empty_and_incompressible_payloads() {
        let mut empty_dst = Vec::new();
        compress_bgzf_into(b"", &mut empty_dst);
        assert!(empty_dst.is_empty());

        // Incompressible 65,280-byte payload exercises the level-0 fallback.
        let mut state: u64 = 0x9e37_79b9_7f4a_7c15;
        let incompressible: Vec<u8> = (0..BGZF_BLOCK_SIZE)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                state as u8
            })
            .collect();
        let mut encoded = Vec::new();
        compress_bgzf_into(&incompressible, &mut encoded);
        encoded.extend_from_slice(&BGZF_EOF);
        let mut back = Vec::new();
        bgzf::io::Reader::new(&encoded[..])
            .read_to_end(&mut back)
            .unwrap();
        assert_eq!(back, incompressible);

        for workers in [1, 4] {
            let stream = compress(OutputCompression::Bgzip, workers, &incompressible);
            assert_eq!(stream, encoded, "{workers} workers");
        }
    }

    /// Deferred `finish()` errors are returned to the caller, and neither
    /// `finish()` nor an unfinished `Drop` appends `BGZF_EOF` when a buffered
    /// block fails with `StorageFull` (even when 28 bytes would still fit).
    #[test]
    fn failed_bgzf_block_reports_on_finish_and_omits_eof_on_finish_and_drop() {
        // ~20 KiB compresses to > 200 bytes: fits inside one BGZF block so
        // `write_all` buffers it without flushing, and fails under `limit = 50`
        // even though the 28-byte `BGZF_EOF` trailer alone would fit.
        let payload = rows(400);
        for workers in [1, 4] {
            let finish_sink = Sink::default();
            let failing = Failing {
                written: 0,
                limit: 50,
                sink: Some(finish_sink.clone()),
            };
            let (mut writer, output) = OutputCompression::Bgzip.open(Box::new(failing), workers);
            writer.write_all(&payload).unwrap();
            let err = output
                .finish()
                .expect_err("deferred block write error must surface on finish");
            assert_eq!(err.kind(), io::ErrorKind::StorageFull, "{workers} workers");
            assert!(
                finish_sink.0.lock().unwrap().is_empty(),
                "{workers} workers: finish must not append BGZF_EOF after failed block"
            );

            let drop_sink = Sink::default();
            let failing = Failing {
                written: 0,
                limit: 50,
                sink: Some(drop_sink.clone()),
            };
            {
                let (mut writer, _output) =
                    OutputCompression::Bgzip.open(Box::new(failing), workers);
                writer.write_all(&payload).unwrap();
            }
            assert!(
                drop_sink.0.lock().unwrap().is_empty(),
                "{workers} workers: drop must not append BGZF_EOF after failed block"
            );
        }
    }
}
