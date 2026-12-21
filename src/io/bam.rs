/// BAM output writer with noodles (streaming, unsorted)
use crate::error::Error;
use crate::genome::Genome;
use crate::io::bgzf_writer::BgzfWriter;
use crate::io::sam::HeaderKind;
use crate::params::Parameters;
use crate::quant::transcriptome::TranscriptomeIndex;
use byteorder::{LittleEndian, WriteBytesExt};
use noodles::sam::alignment::io::Write as SamWrite;
use noodles::sam::alignment::record_buf::RecordBuf;
use noodles::{bam, bgzf, sam};
use std::ffi::CString;
use std::fs::File;
use std::io::{BufReader, BufWriter, Write};
use std::path::Path;

/// Convert STAR's `--outBAMcompression` integer (-1..9) to a noodles level.
///
/// 0 = uncompressed, 1-9 = deflate levels. STAR's -1 compresses like level 1
/// (measured: 59,925 bytes against 59,924 at level 1 and 635,969 at level 0).
fn bgzf_compression(level: i32) -> bgzf::io::writer::CompressionLevel {
    use bgzf::io::writer::CompressionLevel;
    match level {
        0 => CompressionLevel::NONE,
        n if n < 0 => CompressionLevel::try_from(1).unwrap_or_default(),
        n if n >= 9 => CompressionLevel::BEST,
        n => CompressionLevel::try_from(n as u8).unwrap_or_default(),
    }
}

/// A `RecordBuf` that hands the BAM encoder its quality scores as a raw slice.
///
/// noodles' `RecordBuf` passes its sequence raw but its quality scores through
/// a boxed per-byte iterator; the raw path applies the same `<= 93` check and
/// writes the same bytes. Every other method delegates to the `RecordBuf`.
struct RawQual<'a>(&'a RecordBuf);

impl sam::alignment::Record for RawQual<'_> {
    fn name(&self) -> Option<&bstr::BStr> {
        sam::alignment::Record::name(self.0)
    }
    fn flags(&self) -> std::io::Result<sam::alignment::record::Flags> {
        sam::alignment::Record::flags(self.0)
    }
    fn reference_sequence_id<'r, 'h: 'r>(
        &'r self,
        header: &'h sam::Header,
    ) -> Option<std::io::Result<usize>> {
        sam::alignment::Record::reference_sequence_id(self.0, header)
    }
    fn alignment_start(&self) -> Option<std::io::Result<noodles::core::Position>> {
        sam::alignment::Record::alignment_start(self.0)
    }
    fn mapping_quality(&self) -> Option<std::io::Result<sam::alignment::record::MappingQuality>> {
        sam::alignment::Record::mapping_quality(self.0)
    }
    fn cigar(&self) -> Box<dyn sam::alignment::record::Cigar + '_> {
        sam::alignment::Record::cigar(self.0)
    }
    fn mate_reference_sequence_id<'r, 'h: 'r>(
        &'r self,
        header: &'h sam::Header,
    ) -> Option<std::io::Result<usize>> {
        sam::alignment::Record::mate_reference_sequence_id(self.0, header)
    }
    fn mate_alignment_start(&self) -> Option<std::io::Result<noodles::core::Position>> {
        sam::alignment::Record::mate_alignment_start(self.0)
    }
    fn template_length(&self) -> std::io::Result<i32> {
        sam::alignment::Record::template_length(self.0)
    }
    fn sequence(&self) -> Box<dyn sam::alignment::record::Sequence + '_> {
        sam::alignment::Record::sequence(self.0)
    }
    fn quality_scores(&self) -> Box<dyn sam::alignment::record::QualityScores + '_> {
        sam::alignment::Record::quality_scores(self.0)
    }
    fn data(&self) -> Box<dyn sam::alignment::record::Data<'_> + '_> {
        sam::alignment::Record::data(self.0)
    }
    fn sequence_ref(&self) -> sam::alignment::record::SequenceRef<'_> {
        sam::alignment::Record::sequence_ref(self.0)
    }
    fn quality_scores_ref(&self) -> sam::alignment::record::QualityScoresRef<'_> {
        sam::alignment::record::QualityScoresRef::Raw(self.0.quality_scores().as_ref())
    }
}

/// Create a BGZF writer with the given STAR compression level.
///
/// `threads > 1` compresses blocks on that many dedicated worker threads
/// (see [`BgzfWriter`]); the output bytes do not depend on `threads`.
fn make_bgzf_writer<W: Write + Send + 'static>(
    inner: W,
    compression: i32,
    threads: usize,
) -> Result<BgzfWriter<W>, Error> {
    Ok(BgzfWriter::new(
        inner,
        bgzf_compression(compression),
        threads,
    )?)
}

/// BGZF compression workers for a run: one per `--runThreadN`, like STAR,
/// which deflates its BAM output inside every alignment thread. The workers
/// only use CPU while there are blocks to compress.
fn bgzf_threads(params: &Parameters) -> usize {
    params.run_thread_n.get()
}

/// BAM file writer (streaming, unsorted)
///
/// This writer streams BAM records directly to disk as they're generated,
/// without buffering or sorting. The output is BGZF-compressed but unsorted.
/// Users can sort the output with `samtools sort` if needed.
pub struct BamWriter<W: Write + Send + 'static = BufWriter<File>> {
    writer: bam::io::Writer<BgzfWriter<W>>,
    header: sam::Header,
}

/// Sort key of one encoded record (`block_size` prefix included), read from
/// its `refID` and `pos` fields. Unmapped records (no reference or no position)
/// sort to the end, matching STAR.
fn raw_sort_key(raw: &[u8]) -> (usize, usize) {
    let ref_id = i32::from_le_bytes(raw[4..8].try_into().unwrap());
    let pos = i32::from_le_bytes(raw[8..12].try_into().unwrap());
    if ref_id >= 0 && pos >= 0 {
        (ref_id as usize, pos as usize + 1)
    } else {
        (usize::MAX, 0)
    }
}

/// The encoded record starting at `off` in `buf`, `block_size` prefix included.
fn raw_record(buf: &[u8], off: usize) -> &[u8] {
    let len = u32::from_le_bytes(buf[off..off + 4].try_into().unwrap()) as usize;
    &buf[off..off + 4 + len]
}

/// `(sort key, arena chunk, offset in chunk)` of one buffered record.
type SortEntry = ((usize, usize), u32, u32);

/// Bytes of sort index kept per buffered record.
const SORT_ENTRY_BYTES: u64 = std::mem::size_of::<SortEntry>() as u64;

/// Size of one arena chunk. Fixed-size chunks never reallocate, so the buffer
/// holds no doubling slack and leaves no abandoned smaller copies behind.
/// Tiny under test, so the sorter tests cross chunk boundaries and overflow
/// a chunk with a single record.
const ARENA_CHUNK: usize = if cfg!(test) { 100 } else { 4 << 20 };

/// Coordinate-sort RAM budget when `--limitBAMsortRAM` is 0.
///
/// `0` previously meant "unlimited", so the default configuration buffered the
/// entire output (measured: 723 B/record, i.e. ~116 GB for a 160 M-record human
/// sample). A fixed modest budget replaces that.
///
/// Deliberately *not* derived from the genome index size, even though that is
/// STAR's documented rule: scaling the buffer up with the genome enlarges it
/// exactly when RAM is tightest (a 32 GB human index on a 48 GB host would get a
/// multi-GB sort buffer on top). Spilling is measured to be free — 5.83 s with 13
/// spill runs versus 6.15 s unbounded for 1.2 M records — so there is nothing to
/// buy by sorting more in memory. Output is identical either way; only peak memory
/// and temp-file use change.
const DEFAULT_BAM_SORT_RAM: u64 = 512 << 20;

/// Maximum spill runs merged at once, bounding open file descriptors.
///
/// A small `--limitBAMsortRAM` on a large run produces thousands of runs, and
/// opening them all at once hits `EMFILE` (macOS defaults to 256 descriptors;
/// containers are often lower). Above this, runs are merged in balanced passes,
/// costing one extra read/write of the data per `log64(runs)` level.
const MAX_OPEN_RUNS: usize = 64;

/// BGZF level of spill runs: stored (0). Runs are scratch read back once, so
/// deflating them and inflating them again in the merge only costs CPU; the
/// final output keeps `--outBAMcompression`. Temp disk use grows ~3x.
const SPILL_COMPRESSION: i32 = 0;

fn resolve_bam_sort_ram(params: &Parameters) -> u64 {
    if params.limit_bam_sort_ram > 0 {
        params.limit_bam_sort_ram
    } else {
        DEFAULT_BAM_SORT_RAM
    }
}

/// Directory for coordinate-sort spill files.
///
/// Deliberately the output directory rather than the system temp dir: `/tmp` is
/// tmpfs on many Linux distributions, so spilling there would keep the records in
/// RAM and defeat the budget entirely. STAR likewise keeps its sort scratch
/// (`_STARtmp`) beside the output.
/// Where spill runs go. STAR puts its sort temporaries under `--outTmpDir` when
/// given (`Parameters.cpp:493-498`), so that is honoured. Otherwise they sit
/// beside the output rather than in STAR's `<prefix>_STARtmp/`; see
/// DIVERGENCE.md §4.3.
fn sort_temp_dir(params: &Parameters) -> std::path::PathBuf {
    if params.out_tmp_dir != "-" {
        return std::path::PathBuf::from(&params.out_tmp_dir);
    }
    let prefix = params.output_path("");
    // `Path::parent` of `out/sub/` is `out`, one level above the output.
    if params
        .out_file_name_prefix
        .ends_with(['/', std::path::MAIN_SEPARATOR])
    {
        return prefix;
    }
    match prefix.parent() {
        Some(parent) if !parent.as_os_str().is_empty() => parent.to_path_buf(),
        _ => std::path::PathBuf::from("."),
    }
}

/// External coordinate sorter with bounded memory.
///
/// Records accumulate in memory until the RAM budget is reached, at which point
/// the buffer is sorted and written to a spill run (a headerless BGZF stream of
/// BAM records) beside the output. `write_sorted` merges every run plus the
/// in-memory tail with a k-way merge, so peak memory is the budget rather than
/// the whole output.
///
/// Ordering is identical to a single in-memory sort: runs are created in input
/// order, `sort_by_key` is stable within a run, and the merge breaks ties on run
/// index, so records sharing a coordinate keep their input order.
struct CoordinateSorter {
    /// Buffered records, BAM-encoded back to back in fixed chunks
    /// (`block_size` prefix included, as in a run file): a fraction of the
    /// memory of `RecordBuf`s, and spills and output copy the bytes instead of
    /// re-encoding them. Chunks are kept across spills and refilled.
    chunks: Vec<Vec<u8>>,
    /// Chunk being filled.
    cur: usize,
    /// Encodes one record at a time before it is copied into a chunk.
    encoder: bam::io::Writer<Vec<u8>>,
    /// One entry per buffered record, in input order.
    keys: Vec<SortEntry>,
    runs: Vec<tempfile::TempPath>,
    header: sam::Header,
    header_text: Vec<u8>,
    compression: i32,
    threads: usize,
    ram_limit: u64,
    temp_dir: std::path::PathBuf,
    n_records: u64,
}

impl CoordinateSorter {
    fn new(header: sam::Header, header_text: Vec<u8>, params: &Parameters) -> Self {
        Self {
            header_text,
            chunks: Vec::new(),
            cur: 0,
            encoder: bam::io::Writer::from(Vec::new()),
            keys: Vec::new(),
            runs: Vec::new(),
            header,
            compression: params.out_bam_compression,
            threads: bgzf_threads(params),
            ram_limit: resolve_bam_sort_ram(params),
            temp_dir: sort_temp_dir(params),
            n_records: 0,
        }
    }

    fn push_batch(&mut self, batch: &[RecordBuf]) -> Result<(), Error> {
        self.keys.reserve(batch.len());
        for record in batch {
            self.encoder.get_mut().clear();
            self.encoder
                .write_alignment_record(&self.header, &RawQual(record))?;
            let raw = self.encoder.get_ref();
            // Fill chunks in order; a new chunk (or a reused one too small for
            // an oversized record) is sized to take the record whole.
            let fresh = || Vec::with_capacity(ARENA_CHUNK.max(raw.len()));
            loop {
                let Some(chunk) = self.chunks.get_mut(self.cur) else {
                    self.chunks.push(fresh());
                    break;
                };
                if chunk.capacity() - chunk.len() >= raw.len() {
                    break;
                }
                if chunk.is_empty() {
                    *chunk = fresh();
                    break;
                }
                self.cur += 1;
            }
            let chunk = &mut self.chunks[self.cur];
            let off = chunk.len();
            chunk.extend_from_slice(raw);
            self.keys
                .push((raw_sort_key(raw), self.cur as u32, off as u32));
        }
        self.n_records += batch.len() as u64;
        if self.buffered_bytes() >= self.ram_limit {
            self.spill()?;
        }
        Ok(())
    }

    fn buffered_bytes(&self) -> u64 {
        let filled: usize = self.chunks[..(self.cur + 1).min(self.chunks.len())]
            .iter()
            .map(Vec::len)
            .sum();
        filled as u64 + self.keys.len() as u64 * SORT_ENTRY_BYTES
    }

    /// The encoded record behind a sort entry.
    fn raw(&self, &(_, chunk, off): &SortEntry) -> &[u8] {
        raw_record(&self.chunks[chunk as usize], off as usize)
    }

    /// Create an empty spill-run file beside the output.
    fn new_run(&self) -> Result<tempfile::NamedTempFile, Error> {
        // Created on the first spill only, so a run that never spills leaves
        // no directory behind.
        std::fs::create_dir_all(&self.temp_dir)
            .map_err(|source| Error::io(source, &self.temp_dir))?;
        tempfile::Builder::new()
            .prefix("rustar-bamsort-")
            .suffix(".tmp")
            .tempfile_in(&self.temp_dir)
            .map_err(|source| Error::io(source, &self.temp_dir))
    }

    /// Sort the in-memory buffer and append it as a spill run.
    fn spill(&mut self) -> Result<(), Error> {
        if self.keys.is_empty() {
            return Ok(());
        }
        // Stable, so records sharing a coordinate keep their input order.
        self.keys.sort_by_key(|&(key, ..)| key);

        let temp = self.new_run()?;
        // Headerless: `Reader::read_record_buf` ignores the header entirely, so
        // runs carry only record blocks and never re-parse reference names.
        let mut writer = make_bgzf_writer(
            BufWriter::new(temp.as_file().try_clone()?),
            SPILL_COMPRESSION,
            self.threads,
        )?;
        for entry in &self.keys {
            writer.write_all(self.raw(entry))?;
        }
        // Finish and flush explicitly rather than on drop, so a failure to write
        // the run surfaces here instead of being swallowed and read back short.
        writer.finish()?.flush()?;
        log::debug!(
            "Coordinate sort: spilled run {} ({} records, ~{} MiB)",
            self.runs.len(),
            self.keys.len(),
            self.buffered_bytes() >> 20
        );
        self.runs.push(temp.into_temp_path());
        // Keep the capacity: it is the budget, so holding one stable allocation
        // for the whole run is both correct and cheaper than releasing it and
        // growing back from zero (which leaves a doubling series of abandoned
        // blocks behind on every spill).
        self.chunks.iter_mut().for_each(Vec::clear);
        self.cur = 0;
        self.keys.clear();
        Ok(())
    }

    /// Merge every spill run and the in-memory tail into `out` as a sorted BAM.
    ///
    /// `finalize`, when given, is applied to each record just before it is
    /// written to `out` (never to the intermediate runs).
    fn write_sorted<W: Write + Send + 'static>(
        &mut self,
        out: W,
        destination: &str,
        finalize: Option<&mut dyn FnMut(&mut RecordBuf)>,
    ) -> Result<(), Error> {
        let spilled_runs = self.runs.len();
        self.reduce_runs()?;
        self.keys.sort_by_key(|&(key, ..)| key);

        let mut bgzf = make_bgzf_writer(out, self.compression, self.threads)?;
        write_bam_header_lenient(&mut bgzf, &self.header, &self.header_text)?;
        let mut writer = bam::io::Writer::from(bgzf);

        let runs = std::mem::take(&mut self.runs);
        let written = self.merge(&runs, true, &mut writer, finalize)?;
        drop(runs);
        writer.get_mut().finish()?.flush()?;

        if written != self.n_records {
            return Err(Error::Alignment(format!(
                "BAM sort merge wrote {written} records but {} were buffered",
                self.n_records
            )));
        }
        log::info!(
            "Sorted BAM written to {destination} ({} records, {spilled_runs} spill run(s), \u{2264}{} MiB sort buffer)",
            self.n_records,
            self.ram_limit >> 20
        );
        Ok(())
    }

    /// Merge runs in balanced passes until at most `MAX_OPEN_RUNS` remain, so the
    /// final merge cannot exhaust the process's file descriptors.
    ///
    /// Each pass merges consecutive groups of `MAX_OPEN_RUNS` into one run and
    /// keeps the groups in order, so a lower run index still means "earlier in the
    /// input" and coordinate ties keep resolving to input order.
    fn reduce_runs(&mut self) -> Result<(), Error> {
        while self.runs.len() > MAX_OPEN_RUNS {
            let mut remaining = std::mem::take(&mut self.runs);
            let mut reduced = Vec::with_capacity(remaining.len().div_ceil(MAX_OPEN_RUNS));
            while !remaining.is_empty() {
                let group: Vec<_> = remaining
                    .drain(..MAX_OPEN_RUNS.min(remaining.len()))
                    .collect();
                if group.len() == 1 {
                    reduced.extend(group);
                    continue;
                }
                let temp = self.new_run()?;
                let mut writer = bam::io::Writer::from(make_bgzf_writer(
                    BufWriter::new(temp.as_file().try_clone()?),
                    SPILL_COMPRESSION,
                    self.threads,
                )?);
                self.merge(&group, false, &mut writer, None)?;
                writer.get_mut().finish()?.flush()?;
                // Dropping `group` here deletes the consumed runs, so scratch use
                // does not grow across passes.
                drop(group);
                reduced.push(temp.into_temp_path());
            }
            log::debug!(
                "Coordinate sort: reduced spill runs to {} (cap {MAX_OPEN_RUNS})",
                reduced.len()
            );
            self.runs = reduced;
        }
        Ok(())
    }

    /// K-way merge `runs` (and, with `with_tail`, the sorted in-memory buffer,
    /// which sorts last on ties) into `writer`. Returns the number of records
    /// written. Records are copied as encoded; only `finalize` decodes one.
    fn merge<W: Write + Send + 'static>(
        &self,
        runs: &[tempfile::TempPath],
        with_tail: bool,
        writer: &mut bam::io::Writer<BgzfWriter<W>>,
        mut finalize: Option<&mut dyn FnMut(&mut RecordBuf)>,
    ) -> Result<u64, Error> {
        use std::cmp::Reverse;
        use std::collections::BinaryHeap;

        let mut readers = Vec::with_capacity(runs.len());
        for path in runs {
            let file = File::open(path).map_err(|source| Error::io(source, path))?;
            readers.push(bgzf::io::Reader::new(BufReader::new(file)));
        }
        // The unspilled tail is the last run, so it keeps the highest run index
        // and therefore loses coordinate ties to everything written before it.
        let tail_run = readers.len();
        let mut tail = self.keys[..if with_tail { self.keys.len() } else { 0 }].iter();

        // The current record of each spill run; the tail's is in `tail_head`.
        let mut heads: Vec<Vec<u8>> = vec![Vec::new(); tail_run];
        let mut tail_head: Option<&SortEntry> = None;
        let mut heap: BinaryHeap<Reverse<((usize, usize), usize)>> = BinaryHeap::new();
        for (run, (reader, path)) in readers.iter_mut().zip(runs).enumerate() {
            if read_run_record(reader, path, &mut heads[run])? {
                heap.push(Reverse((raw_sort_key(&heads[run]), run)));
            }
        }
        if let Some(entry) = tail.next() {
            tail_head = Some(entry);
            heap.push(Reverse((entry.0, tail_run)));
        }

        let mut decoded = RecordBuf::default();
        let mut written = 0u64;
        while let Some(Reverse((_, run))) = heap.pop() {
            let raw = if run == tail_run {
                let entry = tail_head
                    .take()
                    .ok_or_else(|| Error::Alignment("BAM sort merge lost a record".to_string()))?;
                self.raw(entry)
            } else {
                &heads[run][..]
            };
            if let Some(finalize) = finalize.as_mut() {
                bam::io::Reader::from(raw)
                    .read_record_buf(&self.header, &mut decoded)
                    .map_err(|source| Error::Alignment(format!("BAM sort merge: {source}")))?;
                finalize(&mut decoded);
                writer.write_alignment_record(&self.header, &RawQual(&decoded))?;
            } else {
                writer.get_mut().write_all(raw)?;
            }
            written += 1;

            if run == tail_run {
                if let Some(entry) = tail.next() {
                    tail_head = Some(entry);
                    heap.push(Reverse((entry.0, run)));
                }
            } else if read_run_record(&mut readers[run], &runs[run], &mut heads[run])? {
                heap.push(Reverse((raw_sort_key(&heads[run]), run)));
            }
        }
        Ok(written)
    }
}

/// Read the next encoded record of a spill run into `buf` (`block_size` prefix
/// included). `false` at end of run.
fn read_run_record<R: std::io::Read>(
    reader: &mut R,
    path: &Path,
    buf: &mut Vec<u8>,
) -> Result<bool, Error> {
    let mut size = [0u8; 4];
    match reader.read_exact(&mut size) {
        Ok(()) => {}
        Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => return Ok(false),
        Err(source) => return Err(Error::io(source, path)),
    }
    let len = u32::from_le_bytes(size) as usize;
    buf.clear();
    buf.extend_from_slice(&size);
    buf.resize(4 + len, 0);
    reader
        .read_exact(&mut buf[4..])
        .map_err(|source| Error::io(source, path))?;
    Ok(true)
}

/// BAM file writer that sorts records by coordinate with bounded memory,
/// spilling sorted runs beside the output and merging them on `finish()`.
///
/// The header emits `SO:coordinate`. Unmapped records sort to the end.
pub struct SortedBamWriter {
    sorter: CoordinateSorter,
    /// `None`: stdout. A file is only created by `finish`.
    output_path: Option<std::path::PathBuf>,
}

impl<W: Write + Send + 'static> BamWriter<W> {
    /// Create a BAM writer on `out` with the given prepared header.
    ///
    /// Uses a lenient header writer that bypasses noodles' SAM-spec
    /// reference-name validator. STAR accepts `(` / `)` in reference names
    /// (yeast tRNA transcripts like `tP(UGG)A`), which noodles' strict
    /// validator rejects. Writing the SAM text portion of the BAM header
    /// manually sidesteps that validation while preserving every other byte.
    fn with_header(
        out: W,
        header: sam::Header,
        header_text: &[u8],
        compression: i32,
        threads: usize,
    ) -> Result<Self, Error> {
        let mut bgzf = make_bgzf_writer(out, compression, threads)?;
        write_bam_header_lenient(&mut bgzf, &header, header_text)?;
        let writer = bam::io::Writer::from(bgzf);
        Ok(Self { writer, header })
    }

    /// Create a BAM writer on `out`, with header from genome index.
    pub fn with_output(out: W, genome: &Genome, params: &Parameters) -> Result<Self, Error> {
        let header = crate::io::sam::build_sam_header(genome, params)?;
        let text = crate::io::sam::render_header_text(&header, params, HeaderKind::Main)?;
        Self::with_header(
            out,
            header,
            &text,
            params.out_bam_compression,
            bgzf_threads(params),
        )
    }

    /// Write batch of buffered records (for parallel processing)
    ///
    /// # Arguments
    /// * `batch` - Slice of records to write
    pub fn write_batch(&mut self, batch: &[RecordBuf]) -> Result<(), Error> {
        for record in batch {
            self.writer
                .write_alignment_record(&self.header, &RawQual(record))?;
        }
        Ok(())
    }

    /// Flush and close BAM file
    pub fn finish(&mut self) -> Result<(), Error> {
        self.writer.get_mut().finish()?;
        log::info!("BAM file written successfully");
        Ok(())
    }
}

impl BamWriter {
    /// Create a new BAM file writer with header from genome index.
    pub fn create(output_path: &Path, genome: &Genome, params: &Parameters) -> Result<Self, Error> {
        Self::with_output(BufWriter::new(File::create(output_path)?), genome, params)
    }

    /// Create a BAM writer whose @SQ header lists the transcripts (not
    /// chromosomes) from `tr_idx`.  Used for
    /// `Aligned.toTranscriptome.out.bam`.
    pub fn create_transcriptome(
        output_path: &Path,
        tr_idx: &TranscriptomeIndex,
        params: &Parameters,
    ) -> Result<Self, Error> {
        let refs = tr_idx
            .tr_ids
            .iter()
            .zip(tr_idx.tr_length.iter())
            .map(|(id, len)| (id.as_str(), *len as usize));
        let header = crate::io::sam::build_sam_header_from_refs(refs, params)?;
        let text = crate::io::sam::render_header_text(&header, params, HeaderKind::Transcriptome)?;
        Self::with_header(
            BufWriter::new(File::create(output_path)?),
            header,
            &text,
            params.out_bam_compression,
            bgzf_threads(params),
        )
    }
}

impl SortedBamWriter {
    /// Create a sorted BAM writer. Records are buffered up to the
    /// `--limitBAMsortRAM` budget and spilled to sorted runs beyond it.
    pub fn create(
        output_path: &Path,
        genome: &crate::genome::Genome,
        params: &Parameters,
    ) -> Result<Self, Error> {
        Self::with_output(Some(output_path.to_path_buf()), genome, params)
    }

    /// [`create`](Self::create) writing to stdout on `finish`.
    pub fn create_stdout(
        genome: &crate::genome::Genome,
        params: &Parameters,
    ) -> Result<Self, Error> {
        Self::with_output(None, genome, params)
    }

    fn with_output(
        output_path: Option<std::path::PathBuf>,
        genome: &crate::genome::Genome,
        params: &Parameters,
    ) -> Result<Self, Error> {
        let header = crate::io::sam::build_sam_header(genome, params)?;
        let text = crate::io::sam::render_header_text(&header, params, HeaderKind::MainSorted)?;
        Ok(Self {
            sorter: CoordinateSorter::new(header, text, params),
            output_path,
        })
    }

    /// Buffer records, spilling a sorted run when the RAM budget is reached.
    pub fn write_batch(&mut self, batch: &[RecordBuf]) -> Result<(), Error> {
        self.sorter.push_batch(batch)
    }

    /// Merge every run plus the in-memory tail into a coordinate-sorted BAM.
    pub fn finish(&mut self) -> Result<(), Error> {
        self.write_file(None)
    }

    /// [`finish`](Self::finish), passing each record through `finalize` as it
    /// leaves the merge. STARsolo's `CB`/`UB` tags are only known after the
    /// counting pass, so they are filled here rather than when the record is
    /// built; STAR likewise adds them while writing the sorted bins.
    pub fn finish_with(&mut self, finalize: &mut dyn FnMut(&mut RecordBuf)) -> Result<(), Error> {
        self.write_file(Some(finalize))
    }

    fn write_file(
        &mut self,
        finalize: Option<&mut dyn FnMut(&mut RecordBuf)>,
    ) -> Result<(), Error> {
        let Some(path) = &self.output_path else {
            return self
                .sorter
                .write_sorted(BufWriter::new(std::io::stdout()), "stdout", finalize);
        };
        let file = File::create(path).map_err(|source| Error::io(source, path))?;
        self.sorter
            .write_sorted(BufWriter::new(file), &path.display().to_string(), finalize)
    }
}

/// Write a BAM header that tolerates reference sequence names STAR emits
/// (e.g. `tP(UGG)A`) but that noodles' SAM-spec validator rejects.
///
/// Replicates `noodles_bam::io::writer::header::write_header` byte-for-byte
/// for compliant headers; the only divergence is that the SAM text block
/// between `BAM\x01` and the binary reference list is produced via a local
/// formatter instead of `sam::io::Writer::write_header`, so forbidden-char
/// names pass through unchanged.
///
/// Binary reference list (after the text block) uses `CString::new` — the
/// only constraint there is "no interior nul", which is enforced upstream
/// via the usual UTF-8 input.
///
/// `text`: the SAM header text, from `io::sam::render_header_text`.
fn write_bam_header_lenient<W: Write>(
    writer: &mut W,
    header: &sam::Header,
    text: &[u8],
) -> Result<(), Error> {
    const MAGIC: &[u8; 4] = b"BAM\x01";

    writer.write_all(MAGIC)?;

    // The SAM text block is rendered by `io::sam::render_header_text` in STAR's
    // line order, without noodles' name validator.
    let l_text = i32::try_from(text.len()).map_err(|_| {
        Error::Index(format!(
            "BAM SAM-text header exceeds i32::MAX bytes: {} bytes",
            text.len()
        ))
    })?;
    writer.write_i32::<LittleEndian>(l_text)?;
    writer.write_all(text)?;

    // Binary reference list: n_ref then (l_name, name\0, l_ref) per ref.
    let refs = header.reference_sequences();
    let n_ref = i32::try_from(refs.len())
        .map_err(|_| Error::Index("BAM reference count exceeds i32::MAX".into()))?;
    writer.write_i32::<LittleEndian>(n_ref)?;
    for (name, rs) in refs {
        let c_name = CString::new(name.to_vec())
            .map_err(|e| Error::Index(format!("reference name contains interior NUL byte: {e}")))?;
        let name_bytes = c_name.as_bytes_with_nul();
        let l_name = u32::try_from(name_bytes.len()).map_err(|_| {
            Error::Index(format!(
                "reference name longer than u32::MAX: {} bytes",
                name_bytes.len()
            ))
        })?;
        writer.write_u32::<LittleEndian>(l_name)?;
        writer.write_all(name_bytes)?;
        let l_ref = i32::try_from(usize::from(rs.length()))
            .map_err(|_| Error::Index("reference length exceeds i32::MAX".into()))?;
        writer.write_i32::<LittleEndian>(l_ref)?;
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::transcript::{Exon, Transcript};
    use noodles::sam::alignment::record::cigar;
    use tempfile::NamedTempFile;

    #[test]
    fn minus_one_compresses_like_level_one_and_zero_does_not() {
        assert_eq!(bgzf_compression(-1), bgzf_compression(1));
        assert_ne!(bgzf_compression(0), bgzf_compression(1));
    }

    #[test]
    fn spill_files_stay_inside_a_directory_prefix() {
        let args =
            |prefix: &'static str| ["x", "--readFilesIn", "r.fq", "--outFileNamePrefix", prefix];
        let dir = |prefix| sort_temp_dir(&Parameters::parse_from(args(prefix)));
        assert_eq!(dir("/data/run1/"), std::path::Path::new("/data/run1/"));
        assert_eq!(dir("/data/run1/s_"), std::path::Path::new("/data/run1"));
        assert_eq!(dir("s_"), std::path::Path::new("."));
    }

    fn create_test_genome() -> Genome {
        Genome {
            transform_blocks: None,
            sequence: vec![0, 1, 2, 3, 0, 1, 2, 3].into(), // ACGTACGT
            n_genome: 8,
            n_genome_real: 8,
            n_chr_real: 1,
            chr_name: vec!["chr1".to_string()],
            chr_length: vec![8],
            chr_start: vec![0, 8],
        }
    }

    fn default_params() -> Parameters {
        Parameters::parse_from(["rustar-aligner", "--readFilesIn", "test.fq"])
    }

    #[test]
    fn test_bam_writer_creation() {
        let genome = create_test_genome();
        let params = default_params();
        let temp_file = NamedTempFile::new().unwrap();

        let writer = BamWriter::create(temp_file.path(), &genome, &params);
        assert!(writer.is_ok(), "BAM writer creation should succeed");
    }

    #[test]
    fn test_bam_unmapped_write() {
        let genome = create_test_genome();
        let params = default_params();
        let temp_file = NamedTempFile::new().unwrap();

        let mut writer = BamWriter::create(temp_file.path(), &genome, &params).unwrap();

        let read_name = "read1";
        let read_seq = vec![0, 1, 2, 3]; // ACGT
        let read_qual = vec![30, 30, 30, 30];

        // Build record using SAM builder
        let record = crate::io::sam::SamWriter::build_unmapped_record(
            read_name,
            &read_seq,
            &read_qual,
            &params,
            crate::stats::UnmappedReason::Other,
            crate::stats::BestTr::default(),
        )
        .unwrap();

        let result = writer.write_batch(&[record]);
        assert!(result.is_ok(), "Writing unmapped read should succeed");

        // Finish the file
        let result = writer.finish();
        assert!(result.is_ok(), "Finishing BAM file should succeed");
    }

    #[test]
    fn test_bam_missing_quality_is_encoded_as_absent() {
        let genome = create_test_genome();
        let params = default_params();
        let temp_file = NamedTempFile::new().unwrap();

        let record = crate::io::sam::SamWriter::build_unmapped_record(
            "read1",
            &[0, 1, 2, 3],
            &[],
            &params,
            crate::stats::UnmappedReason::Other,
            crate::stats::BestTr::default(),
        )
        .unwrap();
        let mut writer = BamWriter::create(temp_file.path(), &genome, &params).unwrap();
        writer.write_batch(&[record]).unwrap();
        writer.finish().unwrap();
        drop(writer);

        let mut reader = bam::io::Reader::new(File::open(temp_file.path()).unwrap());
        reader.read_header().unwrap();
        let record = reader.records().next().unwrap().unwrap();
        assert_eq!(record.sequence().len(), 4);
        assert!(record.quality_scores().is_empty());
    }

    #[test]
    fn test_bam_alignment_write() {
        use cigar::op::{Kind, Op};

        let genome = create_test_genome();
        let params = default_params();
        let temp_file = NamedTempFile::new().unwrap();

        let mut writer = BamWriter::create(temp_file.path(), &genome, &params).unwrap();

        // Create a simple transcript
        let transcript = Transcript {
            annot_del: (0, 0),
            output_rank: 0,
            chr_idx: 0,
            genome_start: 100,
            genome_end: 104,
            is_reverse: false,
            exons: vec![Exon {
                genome_start: 100,
                genome_end: 104,
                read_start: 0,
                read_end: 4,
                i_frag: 0,
            }],
            cigar: vec![Op::new(Kind::Match, 4)],
            score: 0,
            n_mismatch: 0,
            n_gap: 0,
            n_junction: 0,
            junction_motifs: vec![],
            junction_annotated: vec![],
            junction_strand: vec![],
        };

        let read_name = "read1";
        let read_seq = vec![0, 1, 2, 3]; // ACGT
        let read_qual = vec![30, 30, 30, 30];

        // Build records using SAM builder
        let records = crate::io::sam::SamWriter::build_alignment_records(
            read_name,
            &read_seq,
            &read_qual,
            0,
            0,
            &[transcript],
            &genome,
            &params,
            1,
        )
        .unwrap();

        let result = writer.write_batch(&records);
        assert!(result.is_ok(), "Writing alignment should succeed");

        let result = writer.finish();
        assert!(result.is_ok(), "Finishing BAM file should succeed");
    }

    #[test]
    fn test_bam_transcriptome_writer_creation() {
        use crate::junction::gtf::GtfRecord;
        use crate::quant::transcriptome::TranscriptomeIndex;
        use std::collections::HashMap;

        let genome = create_test_genome();
        // Stretch genome / exon to fit the tiny test chromosome.
        let mut attrs = HashMap::new();
        attrs.insert("gene_id".to_string(), "G1".to_string());
        attrs.insert("transcript_id".to_string(), "T1".to_string());
        let exons = vec![GtfRecord {
            seqname: "chr1".to_string(),
            feature: "exon".to_string(),
            start: 1,
            end: 8,
            strand: '+',
            attributes: attrs,
        }];
        let tr_idx = TranscriptomeIndex::from_gtf_exons(&exons, &genome).unwrap();
        assert_eq!(tr_idx.n_transcripts(), 1);

        let params = default_params();
        let temp_file = NamedTempFile::new().unwrap();
        let writer = BamWriter::create_transcriptome(temp_file.path(), &tr_idx, &params);
        assert!(
            writer.is_ok(),
            "transcriptome BAM writer creation should succeed"
        );

        // Header should contain exactly 1 @SQ entry (matching n_transcripts).
        let writer = writer.unwrap();
        assert_eq!(writer.header.reference_sequences().len(), 1);
    }

    #[test]
    fn test_bam_batch_write() {
        let genome = create_test_genome();
        let params = default_params();
        let temp_file = NamedTempFile::new().unwrap();

        let mut writer = BamWriter::create(temp_file.path(), &genome, &params).unwrap();

        // Create a batch of unmapped records
        let records = vec![
            crate::io::sam::SamWriter::build_unmapped_record(
                "read1",
                &[0, 1, 2, 3],
                &[30, 30, 30, 30],
                &params,
                crate::stats::UnmappedReason::Other,
                crate::stats::BestTr::default(),
            )
            .unwrap(),
            crate::io::sam::SamWriter::build_unmapped_record(
                "read2",
                &[0, 1, 2, 3],
                &[30, 30, 30, 30],
                &params,
                crate::stats::UnmappedReason::Other,
                crate::stats::BestTr::default(),
            )
            .unwrap(),
        ];

        let result = writer.write_batch(&records);
        assert!(result.is_ok(), "Writing batch should succeed");

        let result = writer.finish();
        assert!(result.is_ok(), "Finishing BAM file should succeed");
    }

    #[test]
    fn test_bam_compression_level_zero() {
        let genome = create_test_genome();
        let mut params = default_params();
        params.out_bam_compression = 0;
        let temp_file = NamedTempFile::new().unwrap();
        let writer = BamWriter::create(temp_file.path(), &genome, &params);
        assert!(
            writer.is_ok(),
            "BAM writer with compression=0 should succeed"
        );
    }

    /// A record at `(chr, pos)` named `name`; `None` position means unmapped.
    fn placed_record(name: &str, chr: Option<usize>, pos: Option<usize>) -> RecordBuf {
        let mut record = RecordBuf::default();
        *record.name_mut() = Some(name.into());
        *record.reference_sequence_id_mut() = chr;
        *record.alignment_start_mut() = pos.map(|pos| pos.try_into().unwrap());
        record
    }

    /// `(name, reference_sequence_id, alignment_start)` of a decoded record.
    type DecodedRecord = (String, Option<usize>, Option<usize>);

    /// Decode a sorted BAM into `(name, reference_sequence_id, alignment_start)`.
    fn read_sorted(path: &Path) -> Vec<DecodedRecord> {
        let mut reader = bam::io::Reader::new(File::open(path).unwrap());
        reader.read_header().unwrap();
        let mut out = Vec::new();
        let mut record = RecordBuf::default();
        let header = sam::Header::default();
        while reader.read_record_buf(&header, &mut record).unwrap() != 0 {
            out.push((
                String::from_utf8(record.name().unwrap().to_vec()).unwrap(),
                record.reference_sequence_id(),
                record.alignment_start().map(|p| p.get()),
            ));
        }
        out
    }

    /// A two-chromosome genome, so cross-reference ordering is exercised too.
    ///
    /// References are long enough to contain every position the fixtures use —
    /// records past `LN` would make an out-of-spec BAM that only round-trips
    /// because noodles does not validate position against reference length.
    fn two_chr_genome() -> Genome {
        Genome {
            transform_blocks: None,
            sequence: vec![0u8; 400].into(),
            n_genome: 400,
            n_genome_real: 400,
            n_chr_real: 2,
            chr_name: vec!["chr1".to_string(), "chr2".to_string()],
            chr_length: vec![200, 200],
            chr_start: vec![0, 200, 400],
        }
    }

    /// Records in deliberately unsorted input order, spanning two references,
    /// including coordinate ties (so tie-order is observable) and unmapped
    /// records (which must sort last).
    fn shuffled_records() -> Vec<RecordBuf> {
        let mut records = Vec::new();
        for i in 0..200usize {
            // Positions cycle so input order and sorted order disagree, and every
            // (chr, pos) is hit twice to create ties.
            let pos = (i * 37) % 100 + 1;
            records.push(placed_record(&format!("r{i}"), Some(i % 2), Some(pos)));
        }
        for i in 0..10usize {
            records.push(placed_record(&format!("u{i}"), None, None));
        }
        records
    }

    /// Write `records` in batches of `batch` through a `SortedBamWriter` whose
    /// sort budget is `ram_limit`, returning the decoded output.
    fn sorted_output(
        records: &[RecordBuf],
        ram_limit: u64,
        batch: usize,
    ) -> (Vec<DecodedRecord>, usize) {
        let genome = two_chr_genome();
        let dir = tempfile::tempdir().unwrap();
        let mut params = default_params();
        params.limit_bam_sort_ram = ram_limit;
        params.out_file_name_prefix = format!("{}/", dir.path().display());

        let out = dir.path().join("Aligned.sortedByCoord.out.bam");
        let mut writer = SortedBamWriter::create(&out, &genome, &params).unwrap();
        for chunk in records.chunks(batch) {
            writer.write_batch(chunk).unwrap();
        }
        // Captured before `finish()`, which consumes and deletes the runs.
        let spill_runs = writer.sorter.runs.len();
        writer.finish().unwrap();

        let decoded = read_sorted(&out);
        // Spill files must not outlive the merge.
        let leftover = std::fs::read_dir(dir.path())
            .unwrap()
            .filter_map(Result::ok)
            .filter(|entry| {
                entry
                    .file_name()
                    .to_string_lossy()
                    .starts_with("rustar-bamsort-")
            })
            .count();
        assert_eq!(leftover, 0, "spill files must be cleaned up");
        (decoded, spill_runs)
    }

    #[test]
    fn test_sorted_bam_spill_merge_matches_in_memory_sort() {
        let records = shuffled_records();

        // A budget far above the data never spills — the previous behavior.
        let (in_memory, in_memory_runs) = sorted_output(&records, 1 << 30, 64);
        assert_eq!(in_memory_runs, 0);
        assert_eq!(in_memory.len(), records.len());

        // Tiny budgets force a spill per batch; output must be unchanged.
        for batch in [1usize, 7, 64] {
            let (spilled, runs) = sorted_output(&records, 1, batch);
            assert!(
                runs >= records.len() / batch,
                "expected a spill run per batch (batch={batch}, runs={runs})"
            );
            assert_eq!(
                spilled, in_memory,
                "spill+merge output must equal the in-memory sort (batch={batch})"
            );
        }
    }

    #[test]
    fn test_sorted_bam_coordinate_ties_keep_input_order_across_runs() {
        // Every record shares one coordinate, so the only thing under test is
        // whether the merge preserves input order across spill runs.
        let records: Vec<_> = (0..64)
            .map(|i| placed_record(&format!("r{i:03}"), Some(0), Some(1)))
            .collect();
        let expected: Vec<_> = records
            .iter()
            .map(|r| String::from_utf8(r.name().unwrap().to_vec()).unwrap())
            .collect();

        for batch in [1usize, 3, 16] {
            let (decoded, runs) = sorted_output(&records, 1, batch);
            assert!(runs > 1, "batch={batch} should produce several runs");
            let names: Vec<_> = decoded.into_iter().map(|(name, ..)| name).collect();
            assert_eq!(
                names, expected,
                "tie order must be input order (batch={batch})"
            );
        }
    }

    /// More runs than `MAX_OPEN_RUNS` must merge in passes rather than opening
    /// every run at once — opening them all hits `EMFILE` where the descriptor
    /// limit is low (macOS defaults to 256), and a small `--limitBAMsortRAM` on a
    /// large run produces thousands of runs.
    #[test]
    fn test_sorted_bam_merges_more_runs_than_the_descriptor_cap() {
        // One record per batch with a 1-byte budget => one spill run each.
        let records: Vec<_> = (0..(MAX_OPEN_RUNS * 5 + 3))
            .map(|i| placed_record(&format!("r{i:05}"), Some(i % 2), Some(i % 150 + 1)))
            .collect();
        let expected = {
            let (decoded, runs) = sorted_output(&records, 1 << 30, records.len());
            assert_eq!(runs, 0);
            decoded
        };

        let (decoded, runs) = sorted_output(&records, 1, 1);
        assert!(
            runs > MAX_OPEN_RUNS,
            "fixture must exceed the cap to exercise the reduction pass: {runs}"
        );
        assert_eq!(
            decoded, expected,
            "multi-pass merge must match the in-memory sort exactly"
        );
    }

    #[test]
    fn test_sorted_bam_empty_output_is_a_valid_bam() {
        let (decoded, runs) = sorted_output(&[], 1 << 30, 64);
        assert_eq!(runs, 0);
        assert_eq!(decoded, []);
    }

    #[test]
    fn test_sorted_bam_records_larger_than_an_arena_chunk() {
        // Every third record has a 150 bp SEQ+QUAL, larger than the test
        // `ARENA_CHUNK` on its own; the rest share chunks.
        let records: Vec<_> = (0..60usize)
            .map(|i| {
                let mut r = placed_record(&format!("r{i:02}"), Some(i % 2), Some((i * 7) % 20 + 1));
                if i % 3 == 0 {
                    *r.sequence_mut() =
                        noodles::sam::alignment::record_buf::Sequence::from(vec![b'A'; 150]);
                    *r.quality_scores_mut() =
                        noodles::sam::alignment::record_buf::QualityScores::from(vec![30u8; 150]);
                }
                r
            })
            .collect();
        let mut expected: Vec<_> = records
            .iter()
            .map(|r| {
                let name = String::from_utf8(r.name().unwrap().to_vec()).unwrap();
                (
                    name,
                    r.reference_sequence_id(),
                    r.alignment_start().map(|p| p.get()),
                )
            })
            .collect();
        expected.sort_by_key(|(_, chr, pos)| (chr.unwrap(), pos.unwrap()));
        for (ram_limit, batch) in [(1 << 30, 60), (1, 1), (700, 5)] {
            let (decoded, _) = sorted_output(&records, ram_limit, batch);
            assert_eq!(decoded, expected, "ram_limit={ram_limit} batch={batch}");
        }
    }

    #[test]
    fn test_bam_sort_ram_default_is_bounded() {
        // `--limitBAMsortRAM 0` must resolve to a fixed budget, never "unlimited",
        // and must not scale with the genome (which would enlarge the buffer
        // exactly when RAM is tightest).
        let mut params = default_params();
        params.limit_bam_sort_ram = 0;
        assert_eq!(resolve_bam_sort_ram(&params), DEFAULT_BAM_SORT_RAM);
        params.genome_dir = std::path::PathBuf::from("/nonexistent/huge/index");
        assert_eq!(resolve_bam_sort_ram(&params), DEFAULT_BAM_SORT_RAM);

        params.limit_bam_sort_ram = 12345;
        assert_eq!(resolve_bam_sort_ram(&params), 12345);
    }

    #[test]
    fn sorted_header_appends_so_after_the_user_hd_fields() {
        let genome = create_test_genome();
        let render = |extra: &[&str]| {
            let mut args = vec!["rustar-aligner", "--readFilesIn", "test.fq"];
            args.extend_from_slice(extra);
            let params = Parameters::parse_from(args);
            let header = crate::io::sam::build_sam_header(&genome, &params).unwrap();
            let text = crate::io::sam::render_header_text(&header, &params, HeaderKind::MainSorted)
                .unwrap();
            String::from_utf8(text)
                .unwrap()
                .lines()
                .next()
                .unwrap()
                .to_string()
        };
        // STAR: samHeaderHD + "\tSO:coordinate" (samHeaders.cpp:100).
        assert_eq!(render(&[]), "@HD\tVN:1.4\tSO:coordinate");
        assert_eq!(
            render(&["--outSAMheaderHD", "@HD", "VN:1.6", "GO:query"]),
            "@HD\tVN:1.6\tGO:query\tSO:coordinate"
        );
    }

    #[test]
    fn header_text_follows_stars_layout() {
        let genome = create_test_genome();
        let dir = std::env::temp_dir().join(format!("hdr_text_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let com = dir.join("com.txt");
        std::fs::write(&com, "@CO\tfirst\n\n  \n@CO\tsecond\n").unwrap();
        let com = com.to_str().unwrap().to_string();
        let params = Parameters::parse_from([
            "rustar-aligner",
            "--readFilesIn",
            "test.fq",
            "--outSAMattrRGline",
            "ID:x",
            "SM:y z",
            "--outSAMheaderPG",
            "@PG",
            "ID:foo",
            "--outSAMheaderCommentFile",
            &com,
            "--outSAMheaderHD",
            "@HD",
            "SO:foo",
        ]);
        let header = crate::io::sam::build_sam_header(&genome, &params).unwrap();
        let text = |k| {
            String::from_utf8(crate::io::sam::render_header_text(&header, &params, k).unwrap())
                .unwrap()
        };
        let main = text(HeaderKind::Main);
        let tags: Vec<&str> = main.lines().map(|l| &l[..3]).collect();
        // User @HD verbatim (no VN), @SQ, user @PG, @PG, comments, @RG, @CO.
        assert_eq!(main.lines().next().unwrap(), "@HD\tSO:foo");
        let pos = |t: &str| tags.iter().position(|x| *x == t).unwrap();
        assert!(pos("@SQ") < pos("@PG") && pos("@PG") < pos("@RG") && pos("@RG") < tags.len() - 1);
        assert_eq!(
            main.lines().nth(tags.len() - 1).unwrap()[..21].to_string(),
            "@CO\tuser command line"
        );
        assert!(main.contains("@PG\tID:foo\n"));
        // Comment file lines are copied as they are, blank lines skipped.
        assert!(main.contains("\n@CO\tfirst\n@CO\tsecond\n@RG"));
        assert!(!main.contains("@CO\t@CO"));
        // The transcriptome BAM header has no @HD, @PG or @CO.
        let tr = text(HeaderKind::Transcriptome);
        assert!(
            tr.lines()
                .all(|l| l.starts_with("@SQ") || l.starts_with("@RG"))
        );
        assert!(tr.contains("@RG\tID:x"));
        std::fs::remove_dir_all(&dir).ok();
    }
}
