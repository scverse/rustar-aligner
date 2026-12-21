/// FASTQ reader with base encoding and decompression support
use crate::error::Error;
use noodles::fastq;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::process::{Child, ChildStdout, Command, Stdio};

/// Writer for unmapped reads in FASTQ format (`--outReadsUnmapped Fastx`).
pub struct UnmappedFastqWriter {
    writer: BufWriter<File>,
}

impl UnmappedFastqWriter {
    pub fn create(path: &Path) -> Result<Self, Error> {
        if let Some(parent) = path.parent() {
            std::fs::create_dir_all(parent).map_err(|e| Error::io(e, parent))?;
        }
        let file = File::create(path).map_err(|e| Error::io(e, path))?;
        Ok(Self {
            writer: BufWriter::new(file),
        })
    }

    /// Write one FASTQ record. `letters` are the read's bases as text
    /// ([`EncodedRead::letters`]), `qual` raw FASTQ quality bytes.
    pub fn write_record(&mut self, name: &str, letters: &[u8], qual: &[u8]) -> Result<(), Error> {
        // A FASTA input read (no quality) stays FASTA, as STAR writes it.
        let marker: &[u8] = if qual.is_empty() { b">" } else { b"@" };
        self.writer.write_all(marker).map_err(Error::from)?;
        self.writer
            .write_all(name.as_bytes())
            .map_err(Error::from)?;
        self.writer.write_all(b"\n").map_err(Error::from)?;
        self.writer.write_all(letters).map_err(Error::from)?;
        if qual.is_empty() {
            return self.writer.write_all(b"\n").map_err(Error::from);
        }
        self.writer.write_all(b"\n+\n").map_err(Error::from)?;
        self.writer.write_all(qual).map_err(Error::from)?;
        self.writer.write_all(b"\n").map_err(Error::from)
    }

    pub fn flush(&mut self) -> Result<(), Error> {
        self.writer.flush().map_err(Error::from)
    }
}

/// The name of an `Unmapped.out.mate*` record, without its `@` or `>`: the read
/// name, the 0-based mate, the filter flag, then `status`
/// (`ReadAlign_outputAlignments.cpp:259-266`). `status` is `""` for single-end
/// reads, and for pairs a space and whether each mate of the primary alignment
/// mapped (` 10`). STAR sets those only when it writes the read as mapped
/// (`:209-210`), so an unmapped pair, or one over `--outFilterMultimapNmax`, is
/// ` 00`. STAR writes `readNameExtra` after `: `, which is always empty here: it
/// drops the rest of the name line when it loads FASTQ reads, and copies mate 1's
/// name to both mates (`ReadAlignChunk_processChunks.cpp:132-140`).
pub fn unmapped_name(name: &str, mate: u8, filter_flag: u8, status: &str) -> String {
    format!("{name} {mate}:{}: {status}", filter_flag as char)
}

/// `Y` when the first word of a FASTQ description has `:Y:` from its second byte,
/// STAR's Illumina filter flag (`ReadAlignChunk_processChunks.cpp:121-127`). It goes
/// into the `Unmapped.out.mate*` names and sets SAM flag 0x200.
fn filter_flag(description: &[u8]) -> u8 {
    let field = description
        .split(u8::is_ascii_whitespace)
        .next()
        .unwrap_or(&[]);
    if field.get(1..4) == Some(b":Y:") {
        b'Y'
    } else {
        b'N'
    }
}

/// A read from a FASTQ file with encoded bases
#[derive(Debug, Clone)]
pub struct EncodedRead {
    /// Read identifier
    pub name: String,
    /// Base sequence encoded as 0=A, 1=C, 2=G, 3=T, 4=N
    pub sequence: Vec<u8>,
    /// FASTQ ASCII quality bytes (Phred+33 encoded) - subtract 33 before
    /// writing to BAM binary QUAL.
    pub quality: Vec<u8>,
    /// Index of the `--readFilesIn` file this read came from (STAR
    /// `readFilesIndex`); selects the read group.
    pub file_index: u32,
    /// `Y` when the second field of a FASTQ name line reads `n:Y:...`, else `N`.
    pub filter_flag: u8,
    /// The bases as written in the FASTQ, kept only when they are not all
    /// `ACGTN` (lowercase, other IUPAC codes): STAR writes them as they are.
    pub raw_letters: Option<Vec<u8>>,
}

impl EncodedRead {
    /// The bases as text, as STAR writes them in SEQ and `Unmapped.out.mate*`
    /// (its `Read0`).
    pub fn letters(&self) -> Vec<u8> {
        match &self.raw_letters {
            Some(raw) => raw.clone(),
            None => self.sequence.iter().map(|&b| decode_base(b)).collect(),
        }
    }
}

/// A paired-end read from two FASTQ files
#[derive(Debug, Clone)]
pub struct PairedRead {
    /// Mate 1's read name, which both mates' records carry
    pub name: String,
    /// First mate in pair
    pub mate1: EncodedRead,
    /// Second mate in pair
    pub mate2: EncodedRead,
}

/// Output of a `--readFilesCommand` process.
///
/// The end of the output only means the process stopped writing, so its exit
/// status decides whether that was the end of the reads. A reader dropped
/// before the end (`--readMapNumber`) kills the process, as STAR does in
/// `Parameters::closeReadsFiles`.
struct CommandOutput {
    child: Child,
    stdout: ChildStdout,
    command: String,
}

impl Read for CommandOutput {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = self.stdout.read(buf)?;
        if n == 0 && !buf.is_empty() {
            let status = self.child.wait()?;
            if !status.success() {
                return Err(std::io::Error::other(format!(
                    "--readFilesCommand '{}' failed ({status}), its output may be incomplete",
                    self.command
                )));
            }
        }
        Ok(n)
    }
}

impl Drop for CommandOutput {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}

/// `--readFilesCommand` and the shell that runs it (`--sysShell`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ReadFilesCommand {
    /// The command line, its values joined with three spaces as STAR joins them.
    pub command: String,
    /// `--sysShell`; `-` means `/bin/sh` (`sh` from `PATH` on Windows).
    pub shell: String,
}

/// FASTQ reader that handles decompression and base encoding
pub struct FastqReader {
    inner: fastq::io::Reader<Box<dyn BufRead + Send>>,
    /// Record buffer reused across reads, so its Vecs keep their capacity.
    rec: fastq::Record,
    /// Signed shift applied to every input quality byte so the rest of the
    /// pipeline always sees Phred+33.
    ///
    /// `--readQualityScoreBase 64` contributes `-31`, converting Solexa/Illumina
    /// 1.3 input. `--outQSconversionAdd` contributes its own value, which STAR
    /// documents as an output conversion; applying it here rather than at the
    /// writer means it also reaches anything else that reads qualities. That is
    /// only observable when both it and STARsolo are in use, which STAR itself
    /// does not support either.
    qual_shift: i32,
    /// Characters that terminate a read name (`--readNameSeparator`). Empty
    /// means keep the whole name.
    name_separators: Vec<u8>,
    /// Files still to read after the current one (several files per mate).
    pending: std::collections::VecDeque<PathBuf>,
    decompress_cmd: Option<ReadFilesCommand>,
    /// Index of the file `inner` is reading.
    file_index: u32,
    /// Path of the file `inner` is reading, for error messages.
    path: PathBuf,
}

impl FastqReader {
    /// Open a list of FASTQ files read one after another (STAR's comma-separated
    /// `--readFilesIn` list for one mate), each through `decompress_cmd` if given.
    pub fn open_files(
        paths: &[PathBuf],
        decompress_cmd: Option<&ReadFilesCommand>,
    ) -> Result<Self, Error> {
        let (first, rest) = paths.split_first().ok_or_else(|| {
            Error::from(std::io::Error::new(
                std::io::ErrorKind::InvalidInput,
                "no read files given",
            ))
        })?;
        let mut reader = Self::open(first, decompress_cmd)?;
        reader.pending = rest.iter().cloned().collect();
        Ok(reader)
    }

    /// Open a FASTQ file, plain or compressed (format detected by magic bytes)
    ///
    /// # Arguments
    /// * `path` - Path to FASTQ file
    /// * `decompress_cmd` - Optional shell command (e.g., "zcat" for .gz files)
    ///
    /// # Returns
    /// A FastqReader that iterates over encoded reads
    pub fn open(path: &Path, decompress_cmd: Option<&ReadFilesCommand>) -> Result<Self, Error> {
        let reader: Box<dyn BufRead + Send> = if let Some(cmd) = decompress_cmd {
            // Use external decompression command
            Self::open_with_command(path, cmd)?
        } else {
            // Detect compression from the magic bytes, not the file name, and
            // stack the matching decoder (gzip always; bzip2/zstd/xz when their
            // Cargo feature is on). See `io::compression`.
            let file = File::open(path).map_err(|e| Error::io(e, path))?;
            let (reader, format) =
                crate::io::compression::open_decoded(file).map_err(|e| Error::io(e, path))?;
            log::debug!("reading {} as {format} input", path.display());
            reader
        };

        let fastq_reader = fastq::io::Reader::new(reader);

        Ok(Self {
            inner: fastq_reader,
            rec: fastq::Record::default(),
            qual_shift: 0,
            name_separators: vec![b'/'],
            pending: std::collections::VecDeque::new(),
            decompress_cmd: decompress_cmd.cloned(),
            file_index: 0,
            path: path.to_path_buf(),
        })
    }

    /// Apply the read-input knobs: `--readQualityScoreBase`,
    /// `--outQSconversionAdd` and `--readNameSeparator`.
    #[must_use]
    pub fn with_params(mut self, params: &crate::params::Parameters) -> Self {
        let base = if params.read_quality_score_base == 0 {
            33
        } else {
            params.read_quality_score_base
        };
        self.qual_shift = (33 - base) + params.out_qs_conversion_add;
        self.name_separators = params
            .read_name_separator
            .iter()
            .filter(|s| s.as_str() != "-")
            .filter_map(|s| s.as_bytes().first().copied())
            .collect();
        self
    }

    /// Open FASTQ file through `--readFilesCommand`, run by the shell with the
    /// file name after it, as the script `Parameters_openReadsFiles.cpp` writes.
    /// That script has the name inside double quotes, so a `$` in it would expand;
    /// here it stays literal, whatever the name holds (`DIVERGENCE.md` 4.7). The
    /// script starts with `#!` and `--sysShell` when one is given (`:45-47`).
    fn open_with_command(
        path: &Path,
        read_command: &ReadFilesCommand,
    ) -> Result<Box<dyn BufRead + Send>, Error> {
        let cmd = read_command.command.as_str();
        let shell = match read_command.shell.as_str() {
            "-" if cfg!(windows) => "sh",
            "-" => "/bin/sh",
            shell => shell,
        };
        let mut child = Command::new(shell)
            .arg("-c")
            .arg(format!("{cmd}   \"$RUSTAR_READ_FILE\""))
            .env("RUSTAR_READ_FILE", path)
            .stdout(Stdio::piped())
            .spawn()
            .map_err(|e| {
                Error::from(std::io::Error::other(format!(
                    "could not start {shell} for --readFilesCommand '{cmd}': {e}"
                )))
            })?;

        let stdout = child.stdout.take().ok_or_else(|| {
            Error::from(std::io::Error::other(
                "failed to capture stdout from decompression command",
            ))
        })?;

        Ok(Box::new(BufReader::with_capacity(
            1 << 19,
            CommandOutput {
                child,
                stdout,
                command: cmd.to_owned(),
            },
        )))
    }

    /// Get next read with encoded bases
    pub fn next_encoded(&mut self) -> Result<Option<EncodedRead>, Error> {
        loop {
            if let Some(read) = self.next_in_current_file()? {
                return Ok(Some(read));
            }
            // Current file exhausted: continue with the next one, if any.
            let Some(next) = self.pending.pop_front() else {
                return Ok(None);
            };
            let next_reader = Self::open(&next, self.decompress_cmd.as_ref())?;
            self.inner = next_reader.inner;
            self.path = next_reader.path;
            self.file_index += 1;
        }
    }

    fn next_in_current_file(&mut self) -> Result<Option<EncodedRead>, Error> {
        match self.peek_first_byte()? {
            None => return Ok(None),
            Some(b'>') => return self.next_fasta().map(Some),
            Some(b'\n' | b'\r' | b' ') => {
                self.expect_only_blank_lines()?;
                return Ok(None);
            }
            Some(_) => {}
        }
        match self.inner.read_record(&mut self.rec) {
            Ok(0) => Ok(None),
            Ok(_) => {
                let record = &self.rec;
                // STAR's check (`readLoad.cpp`). It is also what catches plain
                // text cut in the quality line, which the parser accepts.
                if record.sequence().len() != record.quality_scores().len() {
                    return Err(Error::io(
                        std::io::Error::new(
                            std::io::ErrorKind::InvalidData,
                            format!(
                                "read {}: quality string length is not equal to sequence \
                                 length; the input is corrupt or was cut short",
                                String::from_utf8_lossy(record.name())
                            ),
                        ),
                        &self.path,
                    ));
                }

                let name = self.read_name(record.name())?;
                self.check_not_empty(record.sequence(), &name)?;
                // One pass: encode each base and OR in RAW_LETTER for any byte outside "ACGTN".
                let mut flags = 0u8;
                let sequence = record
                    .sequence()
                    .iter()
                    .map(|&b| {
                        let e = BASE_TABLE[b as usize];
                        flags |= e;
                        e & BASE_CODE_MASK
                    })
                    .collect();
                let raw_letters = (flags & RAW_LETTER != 0).then(|| record.sequence().to_vec());

                let quality = if self.qual_shift == 0 {
                    record.quality_scores().to_vec()
                } else {
                    record
                        .quality_scores()
                        .iter()
                        .map(|&b| (b as i32 + self.qual_shift).clamp(33, 126) as u8)
                        .collect()
                };

                Ok(Some(EncodedRead {
                    name,
                    sequence,
                    quality,
                    file_index: self.file_index,
                    filter_flag: filter_flag(record.description()),
                    raw_letters,
                }))
            }
            Err(e) => Err(Error::io(e, &self.path)),
        }
    }

    /// The next byte of the current file, not consumed; `None` at its end.
    fn peek_first_byte(&mut self) -> Result<Option<u8>, Error> {
        let buf = self
            .inner
            .get_mut()
            .fill_buf()
            .map_err(|e| Error::io(e, &self.path))?;
        Ok(buf.first().copied())
    }

    /// A read name as the rest of the run sees it, cut at `--readNameSeparator`.
    fn read_name(&self, raw: &[u8]) -> Result<String, Error> {
        let name = std::str::from_utf8(raw).map_err(|e| {
            Error::from(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                format!("invalid UTF-8 in read name: {e}"),
            ))
        })?;
        let cut = self
            .name_separators
            .iter()
            .filter_map(|&sep| name.as_bytes().iter().position(|&b| b == sep))
            .min()
            .unwrap_or(name.len());
        Ok(name[..cut].to_string())
    }

    /// STAR stops on a read with no bases (`readLoad.cpp`, exit 104).
    fn check_not_empty(&self, sequence: &[u8], name: &str) -> Result<(), Error> {
        if !sequence.is_empty() {
            return Ok(());
        }
        Err(Error::io(
            std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                format!("read {name}: short read sequence line: 0"),
            ),
            &self.path,
        ))
    }

    /// One FASTA read: a `>name` line, then its sequence over any number of lines.
    /// Quality stays empty, which the SAM and BAM writers output as `*`, as STAR does.
    fn next_fasta(&mut self) -> Result<EncodedRead, Error> {
        let mut line = Vec::new();
        self.inner
            .get_mut()
            .read_until(b'\n', &mut line)
            .map_err(|e| Error::io(e, &self.path))?;
        let header = line[1..].trim_ascii_end();
        let raw_name = header.split(u8::is_ascii_whitespace).next().unwrap_or(&[]);
        let name = self.read_name(raw_name)?;

        let mut letters = Vec::new();
        while let Some(first) = self.peek_first_byte()? {
            if matches!(first, b'>' | b'@' | b'\n' | b'\r' | b' ') {
                break;
            }
            line.clear();
            self.inner
                .get_mut()
                .read_until(b'\n', &mut line)
                .map_err(|e| Error::io(e, &self.path))?;
            letters.extend_from_slice(line.trim_ascii_end());
        }
        self.check_not_empty(&letters, &name)?;
        let sequence = letters.iter().map(|&b| encode_base(b)).collect();
        let raw_letters = letters
            .iter()
            .any(|b| !b"ACGTN".contains(b))
            .then_some(letters);
        Ok(EncodedRead {
            name,
            sequence,
            quality: Vec::new(),
            file_index: self.file_index,
            filter_flag: b'N',
            raw_letters,
        })
    }

    /// Blank lines are fine at the end of a file. STAR stops at the first one and
    /// exits 0 even with reads after it; those would be lost, so that is an error
    /// here (`DIVERGENCE.md` 4.8).
    fn expect_only_blank_lines(&mut self) -> Result<(), Error> {
        let mut line = Vec::new();
        loop {
            line.clear();
            let n = self
                .inner
                .get_mut()
                .read_until(b'\n', &mut line)
                .map_err(|e| Error::io(e, &self.path))?;
            if n == 0 {
                return Ok(());
            }
            if !line.trim_ascii().is_empty() {
                return Err(Error::io(
                    std::io::Error::new(
                        std::io::ErrorKind::InvalidData,
                        "data after a blank line; remove the blank line, or reads after \
                         it would be lost",
                    ),
                    &self.path,
                ));
            }
        }
    }

    /// Read a batch of encoded reads for parallel processing
    ///
    /// # Arguments
    /// * `batch_size` - Maximum number of reads to return
    ///
    /// # Returns
    /// Vector of encoded reads (may be shorter than batch_size at end of file)
    pub fn read_batch(&mut self, batch_size: usize) -> Result<Vec<EncodedRead>, Error> {
        let mut batch = Vec::with_capacity(batch_size);
        for _ in 0..batch_size {
            match self.next_encoded()? {
                Some(read) => batch.push(read),
                None => break,
            }
        }
        Ok(batch)
    }
}

/// Paired-end FASTQ reader that reads from two files synchronously
pub struct PairedFastqReader {
    reader1: FastqReader,
    reader2: FastqReader,
}

impl PairedFastqReader {
    /// Open two FASTQ files for paired-end reading
    ///
    /// # Arguments
    /// * `path1` - Path to first mate FASTQ file
    /// * `path2` - Path to second mate FASTQ file
    /// * `decompress_cmd` - Optional decompression command
    ///
    /// # Returns
    /// A PairedFastqReader that iterates over paired reads with name validation
    pub fn open(
        path1: &Path,
        path2: &Path,
        decompress_cmd: Option<&ReadFilesCommand>,
    ) -> Result<Self, Error> {
        let reader1 = FastqReader::open(path1, decompress_cmd)?;
        let reader2 = FastqReader::open(path2, decompress_cmd)?;

        Ok(Self { reader1, reader2 })
    }

    /// Open the file lists of both mates (several comma-separated files per mate).
    pub fn open_files(
        paths1: &[PathBuf],
        paths2: &[PathBuf],
        decompress_cmd: Option<&ReadFilesCommand>,
    ) -> Result<Self, Error> {
        Ok(Self {
            reader1: FastqReader::open_files(paths1, decompress_cmd)?,
            reader2: FastqReader::open_files(paths2, decompress_cmd)?,
        })
    }

    /// Apply the read-input knobs to both mates. See
    /// [`FastqReader::with_params`].
    #[must_use]
    pub fn with_params(mut self, params: &crate::params::Parameters) -> Self {
        self.reader1 = self.reader1.with_params(params);
        self.reader2 = self.reader2.with_params(params);
        self
    }

    /// Get next paired read with name validation
    ///
    /// # Returns
    /// - Ok(Some(PairedRead)) if both mates available and names match
    /// - Ok(None) if both files are exhausted
    /// - Err if only one file exhausted or names don't match
    pub fn next_paired(&mut self) -> Result<Option<PairedRead>, Error> {
        let read1_opt = self.reader1.next_encoded()?;
        let read2_opt = self.reader2.next_encoded()?;

        match (read1_opt, read2_opt) {
            (Some(read1), Some(read2)) => {
                // Strip mate suffixes for comparison
                let name1_base = strip_mate_suffix(&read1.name);
                let name2_base = strip_mate_suffix(&read2.name);

                if name1_base != name2_base {
                    return Err(Error::from(std::io::Error::new(
                        std::io::ErrorKind::InvalidData,
                        format!(
                            "Paired FASTQ read names do not match: '{}' vs '{}'",
                            read1.name, read2.name
                        ),
                    )));
                }

                Ok(Some(PairedRead {
                    // STAR's QNAME is mate 1's name; the suffix only matters above.
                    name: read1.name.clone(),
                    mate1: read1,
                    mate2: read2,
                }))
            }
            (None, None) => Ok(None),
            (Some(_), None) => Err(Error::from(std::io::Error::new(
                std::io::ErrorKind::UnexpectedEof,
                "Paired FASTQ files have different lengths: mate1 file has more reads",
            ))),
            (None, Some(_)) => Err(Error::from(std::io::Error::new(
                std::io::ErrorKind::UnexpectedEof,
                "Paired FASTQ files have different lengths: mate2 file has more reads",
            ))),
        }
    }

    /// Read a batch of paired reads for parallel processing
    ///
    /// # Arguments
    /// * `batch_size` - Maximum number of pairs to return
    ///
    /// # Returns
    /// Vector of paired reads (may be shorter than batch_size at end of file)
    pub fn read_paired_batch(&mut self, batch_size: usize) -> Result<Vec<PairedRead>, Error> {
        let mut batch = Vec::with_capacity(batch_size);
        for _ in 0..batch_size {
            match self.next_paired()? {
                Some(paired) => batch.push(paired),
                None => break,
            }
        }
        Ok(batch)
    }
}

/// Strip mate suffix from read name for pairing
///
/// Removes common paired-end suffixes:
/// - /1 or /2 (Illumina convention)
/// - .R1 or .R2 (alternative convention)
/// - _1 or _2 (another convention)
/// - .1 or .2 after a read number (`SRR1.5.1`)
/// - space and everything after (e.g., "READ_NAME 1:N:0:0" -> "READ_NAME")
///
/// # Arguments
/// * `name` - Original read name from FASTQ
///
/// # Returns
/// Base name with mate suffix removed
#[allow(clippy::case_sensitive_file_extension_comparisons)] // false positive
pub fn strip_mate_suffix(name: &str) -> String {
    // First, strip space and everything after (Illumina format)
    let name = if let Some(pos) = name.find(' ') {
        &name[..pos]
    } else {
        name
    };

    // Strip common mate suffixes
    if name.ends_with("/1") || name.ends_with("/2") {
        name[..name.len() - 2].to_string()
    } else if name.ends_with(".R1") || name.ends_with(".R2") {
        name[..name.len() - 3].to_string()
    } else if name.ends_with("_1") || name.ends_with("_2") {
        name[..name.len() - 2].to_string()
    } else if (name.ends_with(".1") || name.ends_with(".2")) && name[..name.len() - 2].contains('.')
    {
        // `SRR1.5.1`. Not `SRR1.1`: there `.1` is the spot number, and stripping it
        // would hide mates that are out of step.
        name[..name.len() - 2].to_string()
    } else {
        name.to_string()
    }
}

/// Convert FASTQ base character to genome encoding
///
/// # Arguments
/// * `base` - ASCII base character (A, C, G, T, N, or lowercase variants)
///
/// # Returns
/// Encoded base: 0=A, 1=C, 2=G, 3=T, 4=N (or any ambiguous base)
pub fn encode_base(base: u8) -> u8 {
    BASE_TABLE[base as usize] & BASE_CODE_MASK
}

const BASE_CODE_MASK: u8 = 0b0111;
/// Set in `BASE_TABLE` for every byte other than uppercase `ACGTN`.
const RAW_LETTER: u8 = 0b1000;

/// Per byte: its nucleotide code (0=A, 1=C, 2=G, 3=T, 4=N or any ambiguous base,
/// case-insensitive) in the low bits, plus `RAW_LETTER`.
const BASE_TABLE: [u8; 256] = {
    let mut t = [4 | RAW_LETTER; 256];
    let mut i = 0;
    while i < 256 {
        let code = match (i as u8).to_ascii_uppercase() {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => 4, // N or any ambiguous base (R, Y, S, W, K, M, etc.)
        };
        let raw = if matches!(i as u8, b'A' | b'C' | b'G' | b'T' | b'N') {
            0
        } else {
            RAW_LETTER
        };
        t[i] = code | raw;
        i += 1;
    }
    t
};

/// Decode genome encoding to ASCII base character
///
/// # Arguments
/// * `encoded` - Encoded base (0-4)
///
/// # Returns
/// ASCII base character (A, C, G, T, or N)
pub fn decode_base(encoded: u8) -> u8 {
    match encoded {
        0 => b'A',
        1 => b'C',
        2 => b'G',
        3 => b'T',
        _ => b'N',
    }
}

/// Reverse complement of read text as STAR's `revComplementNucleotides`
/// (`SequenceFuns.cpp:16-54`): case and IUPAC codes kept, other bytes unchanged.
pub fn revcomp_letters(letters: &[u8]) -> Vec<u8> {
    letters
        .iter()
        .rev()
        .map(|&b| {
            let c = match b.to_ascii_uppercase() {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                b'R' => b'Y',
                b'Y' => b'R',
                b'K' => b'M',
                b'M' => b'K',
                b'B' => b'V',
                b'D' => b'H',
                b'V' => b'B',
                b'H' => b'D',
                b'N' | b'S' | b'W' => b.to_ascii_uppercase(),
                _ => return b,
            };
            if b.is_ascii_lowercase() {
                c.to_ascii_lowercase()
            } else {
                c
            }
        })
        .collect()
}

/// Complement an encoded base (A=0↔T=3, C=1↔G=2, N=4→N=4).
pub fn complement_base(encoded: u8) -> u8 {
    match encoded {
        0 => 3,       // A -> T
        1 => 2,       // C -> G
        2 => 1,       // G -> C
        3 => 0,       // T -> A
        _ => encoded, // N -> N
    }
}

/// Apply read clipping from 5' and 3' ends
///
/// # Arguments
/// * `seq` - Original sequence
/// * `qual` - Original quality scores
/// * `clip5p` - Number of bases to clip from 5' end
/// * `clip3p` - Number of bases to clip from 3' end
///
/// # Returns
/// Tuple of (clipped_sequence, clipped_quality)
pub fn clip_read(seq: &[u8], qual: &[u8], clip5p: usize, clip3p: usize) -> (Vec<u8>, Vec<u8>) {
    let len = seq.len();

    // Handle edge cases
    if clip5p + clip3p >= len {
        // Clipping removes entire read
        return (Vec::new(), Vec::new());
    }

    let start = clip5p;
    let end = len - clip3p;

    // FASTA reads have no quality.
    let clipped_qual = qual.get(start..end).unwrap_or_default().to_vec();
    (seq[start..end].to_vec(), clipped_qual)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use tempfile::NamedTempFile;

    /// `--sysShell` runs the command: here a shell that leaves a mark and then
    /// hands over to `/bin/sh`.
    #[cfg(unix)]
    #[test]
    fn read_files_command_runs_in_the_sys_shell() {
        use std::os::unix::fs::PermissionsExt;
        let dir = tempfile::tempdir().unwrap();
        let mark = dir.path().join("mark");
        let shell = dir.path().join("shell");
        std::fs::write(
            &shell,
            format!(
                "#!/bin/sh\ntouch '{}'\nexec /bin/sh \"$@\"\n",
                mark.display()
            ),
        )
        .unwrap();
        std::fs::set_permissions(&shell, std::fs::Permissions::from_mode(0o755)).unwrap();
        let reads = dir.path().join("r.fq");
        std::fs::write(&reads, "@r1\nACGT\n+\nIIII\n").unwrap();

        let command = ReadFilesCommand {
            command: "cat".to_string(),
            shell: shell.to_string_lossy().into_owned(),
        };
        let mut reader = FastqReader::open(&reads, Some(&command)).unwrap();
        assert_eq!(reader.next_encoded().unwrap().unwrap().name, "r1");
        assert!(mark.exists(), "the command did not run in --sysShell");
    }

    #[test]
    fn base_table_matches_match_and_raw_scan() {
        for b in 0..=255u8 {
            let code = match b.to_ascii_uppercase() {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => 4,
            };
            assert_eq!(encode_base(b), code, "byte {b}");
            let raw = BASE_TABLE[b as usize] & RAW_LETTER != 0;
            assert_eq!(raw, !b"ACGTN".contains(&b), "byte {b}");
        }
    }

    #[test]
    fn test_encode_base() {
        assert_eq!(encode_base(b'A'), 0);
        assert_eq!(encode_base(b'a'), 0);
        assert_eq!(encode_base(b'C'), 1);
        assert_eq!(encode_base(b'c'), 1);
        assert_eq!(encode_base(b'G'), 2);
        assert_eq!(encode_base(b'g'), 2);
        assert_eq!(encode_base(b'T'), 3);
        assert_eq!(encode_base(b't'), 3);
        assert_eq!(encode_base(b'N'), 4);
        assert_eq!(encode_base(b'n'), 4);
        // Ambiguous bases
        assert_eq!(encode_base(b'R'), 4);
        assert_eq!(encode_base(b'Y'), 4);
        assert_eq!(encode_base(b'S'), 4);
    }

    /// STAR's `revComplementNucleotides` table (`SequenceFuns.cpp:16-54`).
    #[test]
    fn revcomp_letters_as_star() {
        assert_eq!(
            revcomp_letters(b"ACGTNRYKMSWBDVHacgtnrykmswbdvh.X"),
            b"X.dbhvwskmrynacgtDBHVWSKMRYNACGT".to_vec()
        );
    }

    #[test]
    fn test_decode_base() {
        assert_eq!(decode_base(0), b'A');
        assert_eq!(decode_base(1), b'C');
        assert_eq!(decode_base(2), b'G');
        assert_eq!(decode_base(3), b'T');
        assert_eq!(decode_base(4), b'N');
        assert_eq!(decode_base(5), b'N'); // Invalid -> N
    }

    #[test]
    fn test_clip_read_none() {
        let seq = vec![0, 1, 2, 3, 0]; // ACGTA
        let qual = vec![30, 30, 30, 30, 30];

        let (clipped_seq, clipped_qual) = clip_read(&seq, &qual, 0, 0);
        assert_eq!(clipped_seq, seq);
        assert_eq!(clipped_qual, qual);
    }

    #[test]
    fn test_clip_read_5p() {
        let seq = vec![0, 1, 2, 3, 0]; // ACGTA
        let qual = vec![30, 30, 30, 30, 30];

        let (clipped_seq, clipped_qual) = clip_read(&seq, &qual, 2, 0);
        assert_eq!(clipped_seq, vec![2, 3, 0]); // GTA
        assert_eq!(clipped_qual, vec![30, 30, 30]);
    }

    #[test]
    fn test_clip_read_3p() {
        let seq = vec![0, 1, 2, 3, 0]; // ACGTA
        let qual = vec![30, 30, 30, 30, 30];

        let (clipped_seq, clipped_qual) = clip_read(&seq, &qual, 0, 2);
        assert_eq!(clipped_seq, vec![0, 1, 2]); // ACG
        assert_eq!(clipped_qual, vec![30, 30, 30]);
    }

    #[test]
    fn test_clip_read_both() {
        let seq = vec![0, 1, 2, 3, 0]; // ACGTA
        let qual = vec![30, 30, 30, 30, 30];

        let (clipped_seq, clipped_qual) = clip_read(&seq, &qual, 1, 1);
        assert_eq!(clipped_seq, vec![1, 2, 3]); // CGT
        assert_eq!(clipped_qual, vec![30, 30, 30]);
    }

    #[test]
    fn test_clip_read_entire() {
        let seq = vec![0, 1, 2, 3, 0]; // ACGTA
        let qual = vec![30, 30, 30, 30, 30];

        let (clipped_seq, clipped_qual) = clip_read(&seq, &qual, 3, 3);
        assert_eq!(clipped_seq, Vec::<u8>::new());
        assert_eq!(clipped_qual, Vec::<u8>::new());
    }

    #[test]
    fn test_fastq_reader_plain() {
        let mut tmpfile = NamedTempFile::new().unwrap();
        writeln!(tmpfile, "@read1").unwrap();
        writeln!(tmpfile, "ACGTN").unwrap();
        writeln!(tmpfile, "+").unwrap();
        writeln!(tmpfile, "IIIII").unwrap();
        writeln!(tmpfile, "@read2").unwrap();
        writeln!(tmpfile, "TGCA").unwrap();
        writeln!(tmpfile, "+").unwrap();
        writeln!(tmpfile, "HHHH").unwrap();
        tmpfile.flush().unwrap();

        let mut reader = FastqReader::open(tmpfile.path(), None).unwrap();

        let read1 = reader.next_encoded().unwrap().unwrap();
        assert_eq!(read1.name, "read1");
        assert_eq!(read1.sequence, vec![0, 1, 2, 3, 4]); // ACGTN
        assert_eq!(read1.quality.len(), 5);

        let read2 = reader.next_encoded().unwrap().unwrap();
        assert_eq!(read2.name, "read2");
        assert_eq!(read2.sequence, vec![3, 2, 1, 0]); // TGCA

        let read3 = reader.next_encoded().unwrap();
        assert!(read3.is_none());
    }

    #[test]
    fn test_fastq_reader_gzip() {
        use flate2::Compression;
        use flate2::write::GzEncoder;

        let tmpfile = tempfile::Builder::new()
            .suffix(".fastq.gz")
            .tempfile()
            .unwrap();
        let mut encoder = GzEncoder::new(tmpfile.as_file(), Compression::default());
        writeln!(encoder, "@read1").unwrap();
        writeln!(encoder, "ACGT").unwrap();
        writeln!(encoder, "+").unwrap();
        writeln!(encoder, "IIII").unwrap();
        encoder.finish().unwrap();

        let mut reader = FastqReader::open(tmpfile.path(), None).unwrap();

        let read1 = reader.next_encoded().unwrap().unwrap();
        assert_eq!(read1.name, "read1");
        assert_eq!(read1.sequence, vec![0, 1, 2, 3]); // ACGT
        assert_eq!(read1.quality.len(), 4);
    }

    /// Write `bytes` to a temp file named `name_suffix`, open it with
    /// `FastqReader`, and return every read name.
    fn read_names_from(bytes: &[u8], name_suffix: &str) -> Vec<String> {
        let mut tmpfile = tempfile::Builder::new()
            .suffix(name_suffix)
            .tempfile()
            .unwrap();
        tmpfile.write_all(bytes).unwrap();
        tmpfile.flush().unwrap();
        let mut reader = FastqReader::open(tmpfile.path(), None).unwrap();
        let mut names = Vec::new();
        while let Some(r) = reader.next_encoded().unwrap() {
            names.push(r.name);
        }
        names
    }

    const TWO_READS: &[u8] = b"@read1\nACGT\n+\nIIII\n@read2\nTGCA\n+\nHHHH\n";

    fn gzip_bytes(data: &[u8]) -> Vec<u8> {
        use flate2::Compression;
        use flate2::write::GzEncoder;
        let mut e = GzEncoder::new(Vec::new(), Compression::default());
        e.write_all(data).unwrap();
        e.finish().unwrap()
    }

    /// Compression is detected by content: the file name is irrelevant, and a
    /// `.gz` made of several members (bcl2fastq, `cat a.gz b.gz`) is read whole.
    #[test]
    fn test_fastq_reader_detects_by_content_and_reads_all_gzip_members() {
        let (a, b) = TWO_READS.split_at(19);
        let mut multi = gzip_bytes(a);
        multi.extend(gzip_bytes(b));
        assert_eq!(read_names_from(&multi, ".fastq"), ["read1", "read2"]);
        assert_eq!(read_names_from(&multi, ".fq.gz"), ["read1", "read2"]);
        // A plain file with a misleading extension is still plain.
        assert_eq!(read_names_from(TWO_READS, ".fq.gz"), ["read1", "read2"]);
    }

    #[cfg(feature = "bz2")]
    #[test]
    fn test_fastq_reader_bzip2() {
        let mut e = bzip2::write::BzEncoder::new(Vec::new(), bzip2::Compression::default());
        e.write_all(TWO_READS).unwrap();
        let bytes = e.finish().unwrap();
        assert_eq!(read_names_from(&bytes, ".fq.bz2"), ["read1", "read2"]);
    }

    #[cfg(feature = "zstd")]
    #[test]
    fn test_fastq_reader_zstd() {
        let bytes = ruzstd::encoding::compress_to_vec(
            TWO_READS,
            ruzstd::encoding::CompressionLevel::Fastest,
        );
        assert_eq!(read_names_from(&bytes, ".fq.zst"), ["read1", "read2"]);
    }

    #[cfg(feature = "xz")]
    #[test]
    fn test_fastq_reader_xz() {
        let mut w =
            lzma_rust2::XzWriter::new(Vec::new(), lzma_rust2::XzOptions::with_preset(6)).unwrap();
        w.write_all(TWO_READS).unwrap();
        let bytes = w.finish().unwrap();
        assert_eq!(read_names_from(&bytes, ".fq.xz"), ["read1", "read2"]);
    }

    /// A `.gz` written as several concatenated gzip members — what `bcl2fastq`
    /// emits, what `cat a.fq.gz b.fq.gz` produces, and what every BGZF file is.
    /// `flate2::read::GzDecoder` stops after the first member and reports EOF,
    /// so reading such a file used to drop reads with no error at all.
    #[test]
    fn test_fastq_reader_gzip_multi_member() {
        use flate2::Compression;
        use flate2::write::GzEncoder;

        let mut tmpfile = tempfile::Builder::new()
            .suffix(".fastq.gz")
            .tempfile()
            .unwrap();

        // Member 1: read1. Each `finish()` closes a complete gzip stream, so
        // the next encoder appends a second member rather than continuing.
        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        writeln!(encoder, "@read1").unwrap();
        writeln!(encoder, "ACGT").unwrap();
        writeln!(encoder, "+").unwrap();
        writeln!(encoder, "IIII").unwrap();
        tmpfile.write_all(&encoder.finish().unwrap()).unwrap();

        // Member 2: read2.
        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        writeln!(encoder, "@read2").unwrap();
        writeln!(encoder, "TGCA").unwrap();
        writeln!(encoder, "+").unwrap();
        writeln!(encoder, "HHHH").unwrap();
        tmpfile.write_all(&encoder.finish().unwrap()).unwrap();
        tmpfile.flush().unwrap();

        let mut reader = FastqReader::open(tmpfile.path(), None).unwrap();

        let read1 = reader.next_encoded().unwrap().unwrap();
        assert_eq!(read1.name, "read1");
        assert_eq!(read1.sequence, vec![0, 1, 2, 3]); // ACGT

        let read2 = reader
            .next_encoded()
            .unwrap()
            .expect("second gzip member must be decoded, not silently truncated");
        assert_eq!(read2.name, "read2");
        assert_eq!(read2.sequence, vec![3, 2, 1, 0]); // TGCA

        assert!(reader.next_encoded().unwrap().is_none());
    }

    fn reader_over(contents: &str) -> FastqReader {
        let mut f = NamedTempFile::new().unwrap();
        f.write_all(contents.as_bytes()).unwrap();
        FastqReader::open(f.path(), None).unwrap()
    }

    /// Expected flags are STAR's on the same name lines.
    #[test]
    fn filter_flag_needs_y_as_the_second_colon_field_of_a_one_byte_first_field() {
        for (description, flag) in [
            (&b"1:Y:0:ACGT"[..], b'Y'),
            (b"2:Y:18:GG", b'Y'),
            (b"1:Y:0 2:N:0", b'Y'),
            (b"1:N:0:ACGT", b'N'),
            (b"Y", b'N'),
            (b":Y:", b'N'),
            (b"1:Y", b'N'),
            (b"ab:Y:", b'N'),
            (b"1:y:0", b'N'),
            (b"x\ty:Y:z", b'N'),
            (b"", b'N'),
        ] {
            assert_eq!(filter_flag(description), flag, "{description:?}");
        }
    }

    #[test]
    fn fasta_reads_have_empty_quality_and_may_span_lines() {
        let mut r = reader_over(">f1 desc\nAC\nGT\n>f2/1\nTT\n@q3\nAA\n+\nII\n>f4\nCC");
        let f1 = r.next_encoded().unwrap().unwrap();
        assert_eq!(
            (f1.name.as_str(), f1.sequence, f1.quality),
            ("f1", vec![0, 1, 2, 3], vec![])
        );
        assert_eq!(r.next_encoded().unwrap().unwrap().name, "f2");
        assert_eq!(r.next_encoded().unwrap().unwrap().quality, b"II");
        assert_eq!(r.next_encoded().unwrap().unwrap().sequence, vec![1, 1]);
        assert!(r.next_encoded().unwrap().is_none());
    }

    /// A FASTA read keeps its letters across lines, as STAR's `Read0` does.
    #[test]
    fn fasta_read_keeps_its_letters() {
        let mut r = reader_over(">f1\nacgR\nTTn\n>f2\nAC\nGT\n");
        let f1 = r.next_encoded().unwrap().unwrap();
        assert_eq!(f1.letters(), b"acgRTTn");
        assert_eq!(f1.sequence, vec![0, 1, 2, 4, 3, 3, 4]);
        assert_eq!(r.next_encoded().unwrap().unwrap().raw_letters, None);
    }

    /// STAR exits 104 on a read with no bases, FASTA or FASTQ.
    #[test]
    fn a_read_with_no_bases_is_an_error() {
        let mut r = reader_over(">e0\nACGT\n>e1\n>e2\nAC\n");
        assert_eq!(r.next_encoded().unwrap().unwrap().name, "e0");
        let err = r.next_encoded().unwrap_err().to_string();
        assert!(err.contains("e1: short read sequence line: 0"), "{err}");
        let err = reader_over("@q\n\n+\n\n")
            .next_encoded()
            .unwrap_err()
            .to_string();
        assert!(err.contains("short read sequence line: 0"), "{err}");
    }

    #[test]
    fn blank_lines_end_a_file_but_not_before_more_reads() {
        let mut r = reader_over("@a\nAC\n+\nII\n\n \n\r\n");
        assert!(r.next_encoded().unwrap().is_some());
        assert!(r.next_encoded().unwrap().is_none());

        let mut r = reader_over("@a\nAC\n+\nII\n\n@b\nAC\n+\nII\n");
        assert!(r.next_encoded().unwrap().is_some());
        let err = r.next_encoded().unwrap_err().to_string();
        assert!(err.contains("blank line"), "{err}");
    }

    #[test]
    fn clip_read_of_a_fasta_read_has_no_quality() {
        let (seq, qual) = clip_read(&[0, 1, 2, 3], &[], 1, 1);
        assert_eq!((seq, qual), (vec![1, 2], vec![]));
    }

    #[test]
    fn dotted_mate_suffix_needs_a_read_number_before_it() {
        assert_eq!(strip_mate_suffix("SRR1.5.1"), "SRR1.5");
        assert_eq!(strip_mate_suffix("SRR1.5.2"), "SRR1.5");
        // Here `.1` and `.2` are spot numbers: mates out of step must still differ.
        assert_eq!(strip_mate_suffix("SRR1.1"), "SRR1.1");
        assert_ne!(strip_mate_suffix("SRR1.1"), strip_mate_suffix("SRR1.2"));
    }

    #[test]
    fn pair_is_named_after_mate1_as_star_does() {
        let mut f1 = NamedTempFile::new().unwrap();
        let mut f2 = NamedTempFile::new().unwrap();
        f1.write_all(b"@p_1\nAC\n+\nII\n").unwrap();
        f2.write_all(b"@p_2\nAC\n+\nII\n").unwrap();
        let mut r = PairedFastqReader::open(f1.path(), f2.path(), None).unwrap();
        assert_eq!(r.next_paired().unwrap().unwrap().name, "p_1");
    }

    #[test]
    fn test_strip_mate_suffix_slash() {
        assert_eq!(strip_mate_suffix("read123/1"), "read123");
        assert_eq!(strip_mate_suffix("read123/2"), "read123");
    }

    #[test]
    fn test_strip_mate_suffix_dot() {
        assert_eq!(strip_mate_suffix("read123.R1"), "read123");
        assert_eq!(strip_mate_suffix("read123.R2"), "read123");
    }

    #[test]
    fn test_strip_mate_suffix_underscore() {
        assert_eq!(strip_mate_suffix("read123_1"), "read123");
        assert_eq!(strip_mate_suffix("read123_2"), "read123");
    }

    #[test]
    fn test_strip_mate_suffix_with_space() {
        assert_eq!(strip_mate_suffix("read123 1:N:0:AGCT"), "read123");
        assert_eq!(strip_mate_suffix("read123/1 1:N:0:AGCT"), "read123");
    }

    #[test]
    fn test_strip_mate_suffix_no_suffix() {
        assert_eq!(strip_mate_suffix("read123"), "read123");
    }

    #[test]
    fn test_paired_reader_matching_names() {
        let mut tmpfile1 = NamedTempFile::new().unwrap();
        writeln!(tmpfile1, "@read1/1").unwrap();
        writeln!(tmpfile1, "ACGT").unwrap();
        writeln!(tmpfile1, "+").unwrap();
        writeln!(tmpfile1, "IIII").unwrap();
        writeln!(tmpfile1, "@read2/1").unwrap();
        writeln!(tmpfile1, "TGCA").unwrap();
        writeln!(tmpfile1, "+").unwrap();
        writeln!(tmpfile1, "HHHH").unwrap();
        tmpfile1.flush().unwrap();

        let mut tmpfile2 = NamedTempFile::new().unwrap();
        writeln!(tmpfile2, "@read1/2").unwrap();
        writeln!(tmpfile2, "GGCC").unwrap();
        writeln!(tmpfile2, "+").unwrap();
        writeln!(tmpfile2, "JJJJ").unwrap();
        writeln!(tmpfile2, "@read2/2").unwrap();
        writeln!(tmpfile2, "AATT").unwrap();
        writeln!(tmpfile2, "+").unwrap();
        writeln!(tmpfile2, "KKKK").unwrap();
        tmpfile2.flush().unwrap();

        let mut reader = PairedFastqReader::open(tmpfile1.path(), tmpfile2.path(), None).unwrap();

        let pair1 = reader.next_paired().unwrap().unwrap();
        assert_eq!(pair1.name, "read1");
        // Read names are cut at `/`, STAR's default --readNameSeparator, so
        // both mates report the shared name rather than the /1 and /2 forms.
        assert_eq!(pair1.mate1.name, "read1");
        assert_eq!(pair1.mate1.sequence, vec![0, 1, 2, 3]); // ACGT
        assert_eq!(pair1.mate2.name, "read1");
        assert_eq!(pair1.mate2.sequence, vec![2, 2, 1, 1]); // GGCC

        let pair2 = reader.next_paired().unwrap().unwrap();
        assert_eq!(pair2.name, "read2");

        let pair3 = reader.next_paired().unwrap();
        assert!(pair3.is_none());
    }

    #[test]
    fn test_paired_reader_name_mismatch() {
        let mut tmpfile1 = NamedTempFile::new().unwrap();
        writeln!(tmpfile1, "@read1/1").unwrap();
        writeln!(tmpfile1, "ACGT").unwrap();
        writeln!(tmpfile1, "+").unwrap();
        writeln!(tmpfile1, "IIII").unwrap();
        tmpfile1.flush().unwrap();

        let mut tmpfile2 = NamedTempFile::new().unwrap();
        writeln!(tmpfile2, "@read2/2").unwrap();
        writeln!(tmpfile2, "GGCC").unwrap();
        writeln!(tmpfile2, "+").unwrap();
        writeln!(tmpfile2, "JJJJ").unwrap();
        tmpfile2.flush().unwrap();

        let mut reader = PairedFastqReader::open(tmpfile1.path(), tmpfile2.path(), None).unwrap();

        let result = reader.next_paired();
        assert!(result.is_err());
        assert!(
            result
                .unwrap_err()
                .to_string()
                .contains("read names do not match")
        );
    }

    #[test]
    fn test_paired_reader_length_mismatch_mate1_longer() {
        let mut tmpfile1 = NamedTempFile::new().unwrap();
        writeln!(tmpfile1, "@read1/1").unwrap();
        writeln!(tmpfile1, "ACGT").unwrap();
        writeln!(tmpfile1, "+").unwrap();
        writeln!(tmpfile1, "IIII").unwrap();
        writeln!(tmpfile1, "@read2/1").unwrap();
        writeln!(tmpfile1, "TGCA").unwrap();
        writeln!(tmpfile1, "+").unwrap();
        writeln!(tmpfile1, "HHHH").unwrap();
        tmpfile1.flush().unwrap();

        let mut tmpfile2 = NamedTempFile::new().unwrap();
        writeln!(tmpfile2, "@read1/2").unwrap();
        writeln!(tmpfile2, "GGCC").unwrap();
        writeln!(tmpfile2, "+").unwrap();
        writeln!(tmpfile2, "JJJJ").unwrap();
        tmpfile2.flush().unwrap();

        let mut reader = PairedFastqReader::open(tmpfile1.path(), tmpfile2.path(), None).unwrap();

        // First pair succeeds
        let _ = reader.next_paired().unwrap().unwrap();

        // Second pair fails (mate1 has read but mate2 doesn't)
        let result = reader.next_paired();
        assert!(result.is_err());
        assert!(
            result
                .unwrap_err()
                .to_string()
                .contains("different lengths")
        );
    }

    #[test]
    fn test_paired_reader_length_mismatch_mate2_longer() {
        let mut tmpfile1 = NamedTempFile::new().unwrap();
        writeln!(tmpfile1, "@read1/1").unwrap();
        writeln!(tmpfile1, "ACGT").unwrap();
        writeln!(tmpfile1, "+").unwrap();
        writeln!(tmpfile1, "IIII").unwrap();
        tmpfile1.flush().unwrap();

        let mut tmpfile2 = NamedTempFile::new().unwrap();
        writeln!(tmpfile2, "@read1/2").unwrap();
        writeln!(tmpfile2, "GGCC").unwrap();
        writeln!(tmpfile2, "+").unwrap();
        writeln!(tmpfile2, "JJJJ").unwrap();
        writeln!(tmpfile2, "@read2/2").unwrap();
        writeln!(tmpfile2, "AATT").unwrap();
        writeln!(tmpfile2, "+").unwrap();
        writeln!(tmpfile2, "KKKK").unwrap();
        tmpfile2.flush().unwrap();

        let mut reader = PairedFastqReader::open(tmpfile1.path(), tmpfile2.path(), None).unwrap();

        // First pair succeeds
        let _ = reader.next_paired().unwrap().unwrap();

        // Second pair fails (mate2 has read but mate1 doesn't)
        let result = reader.next_paired();
        assert!(result.is_err());
        assert!(
            result
                .unwrap_err()
                .to_string()
                .contains("different lengths")
        );
    }

    #[test]
    fn test_paired_batch_reading() {
        let mut tmpfile1 = NamedTempFile::new().unwrap();
        for i in 1..=5 {
            writeln!(tmpfile1, "@read{i}/1").unwrap();
            writeln!(tmpfile1, "ACGT").unwrap();
            writeln!(tmpfile1, "+").unwrap();
            writeln!(tmpfile1, "IIII").unwrap();
        }
        tmpfile1.flush().unwrap();

        let mut tmpfile2 = NamedTempFile::new().unwrap();
        for i in 1..=5 {
            writeln!(tmpfile2, "@read{i}/2").unwrap();
            writeln!(tmpfile2, "GGCC").unwrap();
            writeln!(tmpfile2, "+").unwrap();
            writeln!(tmpfile2, "JJJJ").unwrap();
        }
        tmpfile2.flush().unwrap();

        let mut reader = PairedFastqReader::open(tmpfile1.path(), tmpfile2.path(), None).unwrap();

        // Read batch of 3
        let batch1 = reader.read_paired_batch(3).unwrap();
        assert_eq!(batch1.len(), 3);
        assert_eq!(batch1[0].name, "read1");
        assert_eq!(batch1[2].name, "read3");

        // Read remaining batch (should be 2)
        let batch2 = reader.read_paired_batch(3).unwrap();
        assert_eq!(batch2.len(), 2);
        assert_eq!(batch2[0].name, "read4");
        assert_eq!(batch2[1].name, "read5");

        // EOF batch
        let batch3 = reader.read_paired_batch(3).unwrap();
        assert_eq!(batch3.len(), 0);
    }

    #[test]
    fn test_cut_in_quality_line_is_an_error_naming_file_and_read() {
        let mut f = NamedTempFile::new().unwrap();
        write!(f, "@r1\nACGT\n+\nIIII\n@r2\nACGT\n+\nII").unwrap();
        f.flush().unwrap();
        let mut reader = FastqReader::open(f.path(), None).unwrap();
        assert!(reader.next_encoded().unwrap().is_some());
        let err = reader.next_encoded().unwrap_err().to_string();
        assert!(err.contains("read r2"), "{err}");
        assert!(err.contains(&*f.path().to_string_lossy()), "{err}");
    }

    #[test]
    fn test_open_files_chains_files_and_tracks_index() {
        let mut f1 = NamedTempFile::new().unwrap();
        writeln!(f1, "@r1\nACGT\n+\nIIII").unwrap();
        f1.flush().unwrap();
        let mut f2 = NamedTempFile::new().unwrap();
        writeln!(f2, "@r2\nTTTT\n+\nIIII\n@r3\nGGGG\n+\nIIII").unwrap();
        f2.flush().unwrap();
        let paths = vec![f1.path().to_path_buf(), f2.path().to_path_buf()];
        let mut reader = FastqReader::open_files(&paths, None).unwrap();
        let got: Vec<(String, u32)> = std::iter::from_fn(|| reader.next_encoded().unwrap())
            .map(|r| (r.name, r.file_index))
            .collect();
        assert_eq!(
            got,
            vec![("r1".into(), 0), ("r2".into(), 1), ("r3".into(), 1)]
        );
    }
}
