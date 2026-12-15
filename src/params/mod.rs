use std::ffi::OsString;
use std::num::NonZeroUsize;
use std::path::{Path, PathBuf};

use clap::Parser;

/// Parse a memory string into bytes. Accepts plain integers or a suffix:
/// K/k = ×1024, M/m = ×1024², G/g = ×1024³, T/t = ×1024⁴.
/// Examples: `31000000000`, `64G`, `512M`, `1T`.
fn parse_mem_bytes(s: &str) -> Result<u64, String> {
    let s = s.trim();
    let (digits, shift) = match s.chars().last() {
        Some('K' | 'k') => (&s[..s.len() - 1], 10),
        Some('M' | 'm') => (&s[..s.len() - 1], 20),
        Some('G' | 'g') => (&s[..s.len() - 1], 30),
        Some('T' | 't') => (&s[..s.len() - 1], 40),
        _ => (s, 0),
    };
    let base: u64 = digits.trim().parse().map_err(|_| {
        format!("invalid memory value '{s}' — expected a number with optional K/M/G/T suffix")
    })?;
    base.checked_shl(shift)
        .ok_or_else(|| format!("memory value '{s}' overflows u64"))
}

mod sam;

pub use sam::{OutSamFormat, OutSamType, OutSamUnmapped, SamAttr, SamAttributes};

// ---------------------------------------------------------------------------
// Run mode enum
// ---------------------------------------------------------------------------

/// STAR's `--runMode` values.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum RunMode {
    AlignReads,
    GenomeGenerate,
    InputAlignmentsFromBAM,
    LiftOver,
    /// Cell-call an existing raw count matrix, without aligning anything.
    SoloCellFiltering,
}

impl std::str::FromStr for RunMode {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "alignReads" => Ok(Self::AlignReads),
            "genomeGenerate" => Ok(Self::GenomeGenerate),
            "inputAlignmentsFromBAM" => Ok(Self::InputAlignmentsFromBAM),
            "liftOver" => Ok(Self::LiftOver),
            "soloCellFiltering" => Ok(Self::SoloCellFiltering),
            _ => Err(format!(
                "unknown runMode '{s}'; expected 'alignReads', 'genomeGenerate', \
                 'inputAlignmentsFromBAM', 'liftOver', or 'soloCellFiltering'"
            )),
        }
    }
}

impl std::fmt::Display for RunMode {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::AlignReads => write!(f, "alignReads"),
            Self::GenomeGenerate => write!(f, "genomeGenerate"),
            Self::InputAlignmentsFromBAM => write!(f, "inputAlignmentsFromBAM"),
            Self::LiftOver => write!(f, "liftOver"),
            Self::SoloCellFiltering => write!(f, "soloCellFiltering"),
        }
    }
}

// ---------------------------------------------------------------------------
// Junction motif filter enum
// ---------------------------------------------------------------------------

/// Filter mode for splice junction motifs (outFilterIntronMotifs)
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum IntronMotifFilter {
    /// Accept all junction motifs (no filtering)
    None,
    /// Remove alignments with non-canonical junctions (STAR default for RNA-seq)
    RemoveNoncanonical,
    /// Remove non-canonical junctions only if unannotated
    RemoveNoncanonicalUnannotated,
}

impl std::str::FromStr for IntronMotifFilter {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "None" => Ok(Self::None),
            "RemoveNoncanonical" => Ok(Self::RemoveNoncanonical),
            "RemoveNoncanonicalUnannotated" => Ok(Self::RemoveNoncanonicalUnannotated),
            _ => Err(format!(
                "unknown outFilterIntronMotifs '{s}'; expected 'None', 'RemoveNoncanonical', or 'RemoveNoncanonicalUnannotated'"
            )),
        }
    }
}

impl std::fmt::Display for IntronMotifFilter {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::None => write!(f, "None"),
            Self::RemoveNoncanonical => write!(f, "RemoveNoncanonical"),
            Self::RemoveNoncanonicalUnannotated => write!(f, "RemoveNoncanonicalUnannotated"),
        }
    }
}

// ---------------------------------------------------------------------------
// Read-end alignment type (alignEndsType)
// ---------------------------------------------------------------------------

/// Read-end extension policy (`--alignEndsType`). Mirrors STAR's
/// `alignEndsType.ext[iMate][iEnd]` boolean matrix, where `iEnd == 0` is the
/// read 5' end and `iEnd == 1` the 3' end. `true` forces full end-to-end
/// extension of that end (no terminal soft-clip); `false` is local alignment.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AlignEndsType {
    /// `ext[iMate][iEnd]`: force full extension of mate `iMate`'s `iEnd` end.
    pub ext: [[bool; 2]; 2],
}

impl Default for AlignEndsType {
    /// `Local` — no forced extension on any end.
    fn default() -> Self {
        Self {
            ext: [[false; 2]; 2],
        }
    }
}

impl std::str::FromStr for AlignEndsType {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        // STAR Parameters.cpp: ext[iMate][iEnd], iEnd 0 = 5', 1 = 3'.
        let mut ext = [[false; 2]; 2];
        match s {
            "Local" => {}
            "EndToEnd" => ext = [[true, true], [true, true]],
            "Extend5pOfRead1" => ext[0][0] = true,
            "Extend5pOfReads12" => {
                ext[0][0] = true;
                ext[1][0] = true;
            }
            "Extend3pOfRead1" => ext[0][1] = true,
            other => {
                return Err(format!(
                    "unknown/unimplemented value for --alignEndsType: '{other}'; expected \
                     'Local', 'EndToEnd', 'Extend5pOfRead1', 'Extend5pOfReads12', or 'Extend3pOfRead1'"
                ));
            }
        }
        Ok(Self { ext })
    }
}

// ---------------------------------------------------------------------------
// Intron strand filter enum
// ---------------------------------------------------------------------------

/// Filter mode for intron strand consistency (outFilterIntronStrands)
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum IntronStrandFilter {
    /// Accept all alignments regardless of strand consistency
    None,
    /// Remove alignments where junction motifs imply conflicting transcript strands
    RemoveInconsistentStrands,
}

impl std::str::FromStr for IntronStrandFilter {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "None" => Ok(Self::None),
            "RemoveInconsistentStrands" => Ok(Self::RemoveInconsistentStrands),
            _ => Err(format!(
                "unknown outFilterIntronStrands '{s}'; expected 'None' or 'RemoveInconsistentStrands'"
            )),
        }
    }
}

// ---------------------------------------------------------------------------
// Multimapper output order / primary selection
// ---------------------------------------------------------------------------

/// STAR's `--outMultimapperOrder` — the order in which multi-mapping alignments
/// are reported and how the primary is chosen among equal-scoring loci.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub enum MultimapperOrder {
    /// STAR default. Alignments are reported in a deterministic order and the
    /// primary is `trBest` (max score → smaller genomic length → earliest
    /// discovered). No RNG is used for primary selection.
    #[default]
    Old24,
    /// Multimappers are shuffled with a per-read RNG and a best-scoring
    /// alignment is marked primary. Deterministic per read (thread-count
    /// invariant), unlike STAR's per-thread RNG.
    Random,
}

impl std::str::FromStr for MultimapperOrder {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "Old_2.4" => Ok(Self::Old24),
            "Random" => Ok(Self::Random),
            _ => Err(format!(
                "unknown outMultimapperOrder value: '{s}'; expected 'Old_2.4' or 'Random'"
            )),
        }
    }
}

impl std::fmt::Display for MultimapperOrder {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Old24 => write!(f, "Old_2.4"),
            Self::Random => write!(f, "Random"),
        }
    }
}

// ---------------------------------------------------------------------------
// Standard output streaming
// ---------------------------------------------------------------------------

/// STAR's `--outStd` — route primary alignment output to stdout.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub enum OutStd {
    #[default]
    None,
    Sam,
    BamUnsorted,
    BamSortedByCoordinate,
}

impl std::str::FromStr for OutStd {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "None" => Ok(Self::None),
            "SAM" => Ok(Self::Sam),
            "BAM_Unsorted" => Ok(Self::BamUnsorted),
            "BAM_SortedByCoordinate" => Ok(Self::BamSortedByCoordinate),
            _ => Err(format!(
                "unknown outStd value: '{s}'; expected None, SAM, BAM_Unsorted, or BAM_SortedByCoordinate"
            )),
        }
    }
}

// ---------------------------------------------------------------------------
// Unmapped reads FASTQ output
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub enum OutReadsUnmapped {
    #[default]
    None,
    Fastx,
}

impl std::str::FromStr for OutReadsUnmapped {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "None" => Ok(Self::None),
            "Fastx" => Ok(Self::Fastx),
            _ => Err(format!(
                "unknown outReadsUnmapped value: '{s}'; expected 'None' or 'Fastx'"
            )),
        }
    }
}

// ---------------------------------------------------------------------------
// Output filter type
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub enum OutFilterType {
    #[default]
    Normal,
    BySJout,
}

impl std::str::FromStr for OutFilterType {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "Normal" => Ok(Self::Normal),
            "BySJout" => Ok(Self::BySJout),
            _ => Err(format!("unknown outFilterType value: '{s}'")),
        }
    }
}

// ---------------------------------------------------------------------------
// SAM primary-flag assignment
// ---------------------------------------------------------------------------

/// Which alignment(s) get the SAM primary flag (`--outSAMprimaryFlag`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum OutSamPrimaryFlag {
    /// Only the single best-tie-broken alignment is primary (STAR default).
    #[default]
    OneBestScore,
    /// Every alignment tied for the best score is marked primary.
    AllBestScore,
}

impl std::str::FromStr for OutSamPrimaryFlag {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "OneBestScore" => Ok(Self::OneBestScore),
            "AllBestScore" => Ok(Self::AllBestScore),
            _ => Err(format!(
                "unknown outSAMprimaryFlag value: '{s}'; expected 'OneBestScore' or 'AllBestScore'"
            )),
        }
    }
}

// ---------------------------------------------------------------------------
// SAM read-ID naming
// ---------------------------------------------------------------------------

/// QNAME source for SAM/FASTX output (`--outSAMreadID`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum OutSamReadId {
    /// Use the FASTQ read name as-is (default).
    #[default]
    Standard,
    /// Replace the QNAME with the read's 1-based input index, uniformly across every record
    /// (mapped, unmapped, FASTX) the read emits.
    Number,
}

impl std::str::FromStr for OutSamReadId {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "Standard" => Ok(Self::Standard),
            "Number" => Ok(Self::Number),
            _ => Err(format!(
                "unknown outSAMreadID value: '{s}'; expected 'Standard' or 'Number'"
            )),
        }
    }
}

// ---------------------------------------------------------------------------
// Two-pass mode
// ---------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub enum TwopassMode {
    #[default]
    None,
    Basic,
}

impl std::str::FromStr for TwopassMode {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "None" => Ok(Self::None),
            "Basic" => Ok(Self::Basic),
            _ => Err(format!("unknown twopassMode value: '{s}'")),
        }
    }
}

/// STAR's `--waspOutputMode`: WASP allele-specific-mapping filter output.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub enum WaspOutputMode {
    #[default]
    None,
    /// Emit the `vW` SAM tag (and `vA`/`vG` when requested in `--outSAMattributes`).
    SAMtag,
}

impl std::str::FromStr for WaspOutputMode {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "None" => Ok(Self::None),
            "SAMtag" => Ok(Self::SAMtag),
            _ => Err(format!("unknown waspOutputMode value: '{s}'")),
        }
    }
}

// ---------------------------------------------------------------------------
// STARsolo (single-cell) type
// ---------------------------------------------------------------------------

/// STAR's `--soloType` — selects the single-cell barcode geometry.
///
/// Mirrors STAR's `ParametersSolo::typeStr` values. Only `None` and
/// `CB_UMI_Simple` (droplet 10x-style) are functional in Phase 14.1; the
/// remaining variants are parsed so the CLI accepts them and later sub-phases
/// can fill in behavior.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub enum SoloType {
    /// Not a single-cell run (default).
    #[default]
    None,
    /// One cell barcode + one UMI at fixed positions in the barcode read
    /// (10x Chromium, Drop-seq, inDrops-simple, etc.). STAR alias: `Droplet`.
    CbUmiSimple,
    /// Multi-segment cell barcode and/or UMI, optionally adapter-anchored.
    CbUmiComplex,
    /// Barcodes passed through as SAM tags only (no collapsing).
    CbSamTagOut,
    /// Plate-based Smart-seq: one cell per read-group, no UMI.
    SmartSeq,
}

impl std::str::FromStr for SoloType {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "None" => Ok(Self::None),
            // STAR accepts both the descriptive name and the `Droplet` alias.
            "CB_UMI_Simple" | "Droplet" => Ok(Self::CbUmiSimple),
            "CB_UMI_Complex" => Ok(Self::CbUmiComplex),
            "CB_samTagOut" => Ok(Self::CbSamTagOut),
            "SmartSeq" => Ok(Self::SmartSeq),
            _ => Err(format!(
                "unknown soloType '{s}'; expected None, CB_UMI_Simple, CB_UMI_Complex, CB_samTagOut, or SmartSeq"
            )),
        }
    }
}

impl std::fmt::Display for SoloType {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let s = match self {
            Self::None => "None",
            Self::CbUmiSimple => "CB_UMI_Simple",
            Self::CbUmiComplex => "CB_UMI_Complex",
            Self::CbSamTagOut => "CB_samTagOut",
            Self::SmartSeq => "SmartSeq",
        };
        write!(f, "{s}")
    }
}

// ---------------------------------------------------------------------------
// Parameters struct
// ---------------------------------------------------------------------------

/// rustar-aligner command-line parameters, matching STAR's `--camelCase` argument names.
///
/// Only the ~40 most important parameters are included; more will be added
/// incrementally as later phases need them.
#[derive(Debug, Clone, Parser)]
#[command(
    name = "rustar-aligner",
    about = "RNA-seq aligner (Rust reimplementation of STAR)",
    version,
    long_version = concat!(env!("CARGO_PKG_VERSION"), "\n", env!("VERSION_BODY")),
)]
pub struct Parameters {
    // ── Run ─────────────────────────────────────────────────────────────
    /// Run mode, plus its arguments. `--runMode soloCellFiltering` takes two
    /// more tokens: the raw count-matrix directory and the output prefix
    /// (STAR `SoloFeature_loadRawMatrix.cpp`).
    #[arg(long = "runMode", num_args = 1.., default_values_t = vec!["alignReads".to_string()])]
    pub run_mode_in: Vec<String>,

    /// Number of threads
    #[arg(long = "runThreadN", default_value_t = NonZeroUsize::new(1).unwrap())]
    pub run_thread_n: NonZeroUsize,

    /// Random number generator seed for tie-breaking among equal-scoring alignments
    #[arg(long = "runRNGseed", default_value_t = 777)]
    pub run_rng_seed: u64,

    /// Temporary directory for large external-memory index-construction files
    #[arg(long = "tempDir")]
    pub temp_dir: Option<PathBuf>,

    // ── Genome ──────────────────────────────────────────────────────────
    /// Path to genome index directory
    #[arg(long = "genomeDir", default_value = "./GenomeDir")]
    pub genome_dir: PathBuf,

    /// FASTA file(s) with genome reference sequences (for genomeGenerate)
    #[arg(long = "genomeFastaFiles", num_args = 1..)]
    pub genome_fasta_files: Vec<PathBuf>,

    /// UCSC chain file(s) for `--runMode liftOver`. Only the first is ever
    /// used (matches STAR's `Chain` dispatch, whose loop over chain files
    /// unconditionally exits after the first iteration).
    #[arg(long = "genomeChainFiles", num_args = 1..)]
    pub genome_chain_files: Vec<PathBuf>,

    /// Length of SA pre-indexing string (log2-based)
    #[arg(long = "genomeSAindexNbases", default_value_t = 14)]
    pub genome_sa_index_nbases: u32,

    /// Log2(chromosome bin size) for genome storage
    #[arg(long = "genomeChrBinNbits", default_value_t = 18)]
    pub genome_chr_bin_nbits: u32,

    /// Suffix array sparsity (larger = less RAM, slower mapping)
    #[arg(long = "genomeSAsparseD", default_value_t = 1)]
    pub genome_sa_sparse_d: u32,

    /// Substitute VCF alleles into the genome at genomeGenerate (`None`,
    /// `Haploid`, or `Diploid`). Requires `--genomeTransformVCF`; incompatible
    /// with `--sjdbGTFfile`. `Diploid` is genotype-aware and duplicates the
    /// genome into `_h1`/`_h2` haplotype chromosomes (see `Parameters::validate`)
    #[arg(long = "genomeTransformType", default_value = "None")]
    pub genome_transform_type: String,

    /// VCF of variants for `--genomeTransformType`
    #[arg(long = "genomeTransformVCF")]
    pub genome_transform_vcf: Option<PathBuf>,

    // ── Read files ──────────────────────────────────────────────────────
    /// Input read file(s): mate 1, then mate 2 for paired-end. Several files
    /// per mate are comma-separated (`a_1.fq,b_1.fq a_2.fq,b_2.fq`). A solo
    /// run adds the barcode read as the last file
    /// (`cDNA_read [cDNA_read2] barcode_read`).
    #[arg(long = "readFilesIn", num_args = 1..=3)]
    pub read_files_in: Vec<PathBuf>,

    /// Shell command run on each read file, which writes FASTQ to stdout: `zcat`,
    /// `gunzip -c` or `'gzip -dc'`. `-` (or nothing) means no command. Several
    /// values are joined into one command, see `join_read_files_command`.
    #[arg(long = "readFilesCommand")]
    pub read_files_command: Option<String>,

    /// Shell that runs `--readFilesCommand`; `-` means `/bin/sh` (`sh` from
    /// `PATH` on Windows). STAR's `sysShell`.
    #[arg(long = "sysShell", default_value = "-")]
    pub sys_shell: String,

    /// Files of `name value...` lines read before the command line, which
    /// overrides them (`Parameters.cpp:418-432`). `-` means none. See
    /// `expand_parameters_files`.
    #[arg(long = "parametersFiles", num_args = 1.., default_value = "-")]
    pub parameters_files: Vec<String>,

    /// Prefix prepended to every path in `--readFilesIn`.
    #[arg(long = "readFilesPrefix", default_value = "")]
    pub read_files_prefix: String,

    /// Input format: `Fastx` (default, FASTA/FASTQ).
    #[arg(long = "readFilesType", num_args = 1..=2, default_values_t = vec!["Fastx".to_string()])]
    pub read_files_type: Vec<String>,

    /// SAM tag holding the barcode sequence when reading aligned input.
    #[arg(long = "soloInputSAMattrBarcodeSeq", num_args = 1.., default_values_t = vec!["-".to_string()])]
    pub solo_input_sam_attr_barcode_seq: Vec<String>,

    /// SAM tag holding the barcode qualities when reading aligned input.
    #[arg(long = "soloInputSAMattrBarcodeQual", num_args = 1.., default_values_t = vec!["-".to_string()])]
    pub solo_input_sam_attr_barcode_qual: Vec<String>,

    /// SAM attributes to carry over when reading aligned input.
    #[arg(long = "readFilesSAMattrKeep", num_args = 1.., default_values_t = vec!["All".to_string()])]
    pub read_files_sam_attr_keep: Vec<String>,

    /// Characters that terminate a read name. Everything from the first
    /// occurrence of any of these is dropped. `-` keeps the whole name.
    #[arg(long = "readNameSeparator", num_args = 1.., default_values_t = vec!["/".to_string()])]
    pub read_name_separator: Vec<String>,

    /// Phred offset of the input quality strings (33 or 64). 0 selects 33.
    #[arg(long = "readQualityScoreBase", default_value_t = 33)]
    pub read_quality_score_base: i32,

    /// Read lengths declared up front, when they are not to be taken from the
    /// input.
    #[arg(long = "readMatesLengthsIn", default_value = "NotEqual")]
    pub read_mates_lengths_in: String,

    /// `--soloType SmartSeq` manifest: a TSV with `read1 <TAB> read2 <TAB> cellID`
    /// per line (`read2` = `-` for single-end). Each line is one plate-well cell;
    /// reads are counted per gene with no UMI.
    #[arg(long = "readFilesManifest")]
    pub read_files_manifest: Option<PathBuf>,

    /// Number of reads to map; -1 = all
    #[arg(long = "readMapNumber", default_value_t = -1, allow_hyphen_values = true)]
    pub read_map_number: i64,

    /// Bases to clip from the 5' end of each mate. One value applies to both
    /// mates; two values are per-mate (mate 1, then mate 2).
    #[arg(long = "clip5pNbases", num_args = 1..=2, default_values_t = vec![0u32])]
    pub clip5p_nbases: Vec<u32>,

    /// Bases to clip from the 3' end of each mate. One value applies to both
    /// mates; two values are per-mate (mate 1, then mate 2).
    #[arg(long = "clip3pNbases", num_args = 1..=2, default_values_t = vec![0u32])]
    pub clip3p_nbases: Vec<u32>,

    /// Adapter clipping type applied to the cDNA read: `Hamming` (default,
    /// adapter-sequence based, no-op when no adapter is configured) or
    /// `CellRanger4` (clip the 10x TSO from the 5' end and trim the 3' polyA
    /// tail, to match CellRanger ≥ 4.0).
    #[arg(long = "clipAdapterType", default_value = "Hamming")]
    pub clip_adapter_type: String,

    /// 3' adapter sequence to clip (Hamming scan), `-` = none. One value
    /// applies to both mates; two values are per-mate (mate 1, then mate 2).
    #[arg(long = "clip3pAdapterSeq", num_args = 1..=2, default_values_t = vec![String::from("-")])]
    pub clip3p_adapter_seq: Vec<String>,

    /// Max mismatch proportion for the 3' adapter clip, one or two values as
    /// for `--clip3pAdapterSeq`
    #[arg(long = "clip3pAdapterMMp", num_args = 1..=2, default_values_t = vec![0.1])]
    pub clip3p_adapter_mmp: Vec<f64>,

    /// Extra bases to clip from the 3' end after the adapter, one or two
    /// values as for `--clip3pAdapterSeq`
    #[arg(long = "clip3pAfterAdapterNbases", num_args = 1..=2, default_values_t = vec![0u32])]
    pub clip3p_after_adapter_nbases: Vec<u32>,

    /// Extra bases to clip from the 5' end after `clip5pNbases`
    #[arg(long = "clip5pAfterAdapterNbases", default_value_t = 0)]
    pub clip5p_after_adapter_nbases: u32,

    /// Coverage signal output: `None` (default) or `bedGraph`. `wiggle` and a 2nd
    /// word (`read1_5p`/`read2`) are rejected (see `Parameters::validate`). Needs
    /// `--outSAMtype BAM SortedByCoordinate`: the signal is read from that BAM.
    #[arg(long = "outWigType", num_args = 1.., default_values_t = vec![String::from("None")])]
    pub out_wig_type: Vec<String>,

    /// Coverage-signal normalization: `RPM` (default) or `None` (raw counts)
    #[arg(long = "outWigNorm", default_value = "RPM")]
    pub out_wig_norm: String,

    /// Coverage-signal strandedness: `Stranded` (default). `Unstranded` is
    /// rejected (see `Parameters::validate`)
    #[arg(long = "outWigStrand", default_value = "Stranded")]
    pub out_wig_strand: String,

    // ── Output ──────────────────────────────────────────────────────────
    /// Output file name prefix (including path)
    #[arg(long = "outFileNamePrefix", default_value = "./")]
    pub out_file_name_prefix: String,

    /// (`--runMode inputAlignmentsFromBAM`) the input BAM to re-process
    #[arg(long = "inputBAMfile", default_value = "-")]
    pub input_bam_file: String,

    /// (`--runMode inputAlignmentsFromBAM`) mark PCR duplicates in the input BAM: `-` = off,
    /// `UniqueIdentical` (marks multimappers too) or `UniqueIdenticalNotMulti` (leaves them unmarked)
    #[arg(long = "bamRemoveDuplicatesType", default_value = "-")]
    pub bam_remove_duplicates_type: String,

    /// Compare this many mate-2 SEQ bases when deduplicating (RAMPAGE); 0 = don't compare SEQ
    #[arg(
        long = "bamRemoveDuplicatesMate2basesN",
        default_value_t = 0,
        allow_hyphen_values = true
    )]
    pub bam_remove_duplicates_mate2_bases_n: i64,

    #[command(flatten)]
    pub out_sam_type: OutSamType,

    /// BAM compression level: -1 = uncompressed, 1 (default) to 9 (maximum)
    #[arg(
        long = "outBAMcompression",
        default_value_t = 1,
        allow_hyphen_values = true
    )]
    pub out_bam_compression: i32,

    /// Memory budget for the coordinate sort. Accepts bytes or a suffix: 8G, 512M, 1T.
    /// Records beyond it spill to sorted runs beside the output and are merged, so the
    /// output does not depend on it. 0 = 512 MiB (STAR: genome + SA size; see DIVERGENCE.md §4.3).
    #[arg(long = "limitBAMsortRAM", default_value = "0", value_parser = parse_mem_bytes)]
    pub limit_bam_sort_ram: u64,

    /// Maximum RAM for genome generation. Accepts bytes or a suffix: 64G, 512M, 1T.
    #[arg(long = "limitGenomeGenerateRAM", default_value = "31G", value_parser = parse_mem_bytes)]
    pub limit_genome_generate_ram: u64,

    /// Size of the I/O buffers, as input and output byte counts.
    #[arg(long = "limitIObufferSize", num_args = 1..=2,
          default_values_t = vec![30_000_000u64, 50_000_000u64])]
    pub limit_io_buffer_size: Vec<u64>,

    /// Soft limit on the number of reads processed.
    #[arg(long = "limitNreadsSoft", default_value_t = -1i64, allow_hyphen_values = true)]
    pub limit_nreads_soft: i64,

    /// Maximum size in bytes of the SAM records emitted for one read.
    #[arg(long = "limitOutSAMoneReadBytes", default_value_t = 100_000u64)]
    pub limit_out_sam_one_read_bytes: u64,

    /// Maximum number of collapsed junctions.
    #[arg(long = "limitOutSJcollapsed", default_value_t = 1_000_000u64)]
    pub limit_out_sj_collapsed: u64,

    /// Maximum number of junctions recorded for one read.
    #[arg(long = "limitOutSJoneRead", default_value_t = 1_000u64)]
    pub limit_out_sj_one_read: u64,

    /// Maximum number of junctions inserted on the fly.
    #[arg(long = "limitSjdbInsertNsj", default_value_t = 1_000_000u64)]
    pub limit_sjdb_insert_nsj: u64,

    /// Permissions for directories created by the run.
    #[arg(long = "runDirPerm", default_value = "User_RWX")]
    pub run_dir_perm: String,

    /// Declared sizes of the genome files.
    #[arg(long = "genomeFileSizes", num_args = 1.., default_values_t = vec![0u64])]
    pub genome_file_sizes: Vec<u64>,

    /// Route primary alignment output to stdout instead of a file.
    /// Values: None (default), SAM, BAM_Unsorted, BAM_SortedByCoordinate.
    #[arg(long = "outStd", default_value = "None")]
    pub out_std: OutStd,

    /// Alignment output mode: `Full` (default), `NoQS` (omit quality strings)
    /// or `None` (no alignment output at all).
    #[arg(long = "outSAMmode", default_value = "Full")]
    pub out_sam_mode: String,

    /// Post-alignment record filter. Only the default (no filtering) is
    /// supported; the added-reference modes need align-time reference
    /// insertion, which this aligner does not do.
    #[arg(long = "outSAMfilter", num_args = 1.., default_values_t = vec!["None".to_string()])]
    pub out_sam_filter: Vec<String>,

    /// `@HD` header line, given as its tab-separated fields.
    #[arg(long = "outSAMheaderHD", num_args = 1..)]
    pub out_sam_header_hd: Vec<String>,

    /// Extra `@PG` header line, given as its tab-separated fields.
    #[arg(long = "outSAMheaderPG", num_args = 1..)]
    pub out_sam_header_pg: Vec<String>,

    /// File whose lines are emitted as `@CO` header comments.
    #[arg(long = "outSAMheaderCommentFile", default_value = "-")]
    pub out_sam_header_comment_file: String,

    /// Added to every output quality score. Use -31 to convert Phred+64 input
    /// to Phred+33 output.
    #[arg(
        long = "outQSconversionAdd",
        default_value_t = 0,
        allow_hyphen_values = true
    )]
    pub out_qs_conversion_add: i32,

    /// Splice-junction output: `Standard` (default) writes SJ.out.tab, `None`
    /// suppresses it.
    #[arg(long = "outSJtype", default_value = "Standard")]
    pub out_sj_type: String,

    /// Which reads contribute to SJ.out.tab: `All` (default) or `Unique`.
    #[arg(long = "outSJfilterReads", default_value = "All")]
    pub out_sj_filter_reads: String,

    /// Prefix for reference names in signal output.
    #[arg(long = "outWigReferencesPrefix", default_value = "-")]
    pub out_wig_references_prefix: String,

    /// Directory for intermediate files (coordinate-sort spill runs). `-` puts
    /// them beside the output.
    #[arg(long = "outTmpDir", default_value = "-")]
    pub out_tmp_dir: String,

    /// Keep intermediate files after the run.
    #[arg(long = "outTmpKeep", default_value = "None")]
    pub out_tmp_keep: String,

    /// Number of bins used when sorting BAM by coordinate.
    #[arg(long = "outBAMsortingBinsN", default_value_t = 50)]
    pub out_bam_sorting_bins_n: usize,

    /// Threads used for BAM sorting. 0 selects `--runThreadN`.
    #[arg(long = "outBAMsortingThreadN", default_value_t = 0)]
    pub out_bam_sorting_thread_n: usize,

    /// gzip level for the transcriptome BAM, -1 to 10.
    #[arg(
        long = "quantTranscriptomeBAMcompression",
        default_value_t = 1,
        allow_hyphen_values = true
    )]
    pub quant_transcriptome_bam_compression: i32,

    /// Strand field: None or intronMotif
    #[arg(long = "outSAMstrandField", default_value = "None")]
    pub out_sam_strand_field: String,

    /// SAM output order: `Paired` (default) or `PairedKeepInputOrder`. rustar-aligner
    /// always emits records in input (FASTQ) order regardless of thread count, so both
    /// values behave identically; the flag is accepted for STAR/pipeline compatibility.
    #[arg(long = "outSAMorder", default_value = "Paired")]
    pub out_sam_order: String,

    /// SAM optional-tag set (`Standard`, `All`, `None`, or any combination
    /// of NH HI AS NM nM MD jM jI XS RG). Parsed into a bitflags struct.
    #[command(flatten)]
    pub out_sam_attributes: SamAttributes,

    /// Read group line(s) for the `@RG` SAM header. Space-separated fields;
    /// a bare `,` separates multiple RG blocks. Each block must start with `ID:`.
    /// Default `-` means no `@RG` line (matches STAR).
    #[arg(long = "outSAMattrRGline", num_args = 1.., default_values_t = vec!["-".to_string()])]
    pub out_sam_attr_rg_line: Vec<String>,

    #[command(flatten)]
    pub out_sam_unmapped: OutSamUnmapped,

    /// Output unmapped reads to FASTQ file(s): None or Fastx
    #[arg(long = "outReadsUnmapped", default_value = "None")]
    pub out_reads_unmapped: OutReadsUnmapped,

    /// MAPQ value for unique mappers
    #[arg(long = "outSAMmapqUnique", default_value_t = 255)]
    pub out_sam_mapq_unique: u8,

    /// Max number of multiple alignments per read in SAM output (-1 = all)
    #[arg(long = "outSAMmultNmax", default_value_t = -1, allow_hyphen_values = true)]
    pub out_sam_mult_nmax: i32,

    /// Bits OR-ed into every mapped record's FLAG (`--outSAMflagOR`, default 0)
    #[arg(long = "outSAMflagOR", default_value_t = 0)]
    pub out_sam_flag_or: u32,

    /// Bits AND-ed into every mapped record's FLAG (`--outSAMflagAND`, default 65535 = keep all)
    #[arg(long = "outSAMflagAND", default_value_t = 65535)]
    pub out_sam_flag_and: u32,

    /// Which alignment(s) get the SAM primary flag: `OneBestScore` (default) or `AllBestScore`
    #[arg(long = "outSAMprimaryFlag", default_value = "OneBestScore")]
    pub out_sam_primary_flag: OutSamPrimaryFlag,

    /// Start value of the `HI` SAM attribute (STAR default 1; CellRanger convention uses 0)
    #[arg(long = "outSAMattrIHstart", default_value_t = 1)]
    pub out_sam_attr_ih_start: u32,

    /// QNAME source for SAM/FASTX output: `Standard` (default, the FASTQ read name) or
    /// `Number` (the read's 1-based input index)
    #[arg(long = "outSAMreadID", default_value = "Standard")]
    pub out_sam_read_id: OutSamReadId,

    /// TLEN calculation: 1 (default, whole combined-transcript span) or 2 (per-mate span,
    /// signed by whichever mate is genomically leftmost)
    #[arg(long = "outSAMtlen", default_value_t = 1)]
    pub out_sam_tlen: u8,

    /// Output filter type: Normal or BySJout
    #[arg(long = "outFilterType", default_value = "Normal")]
    pub out_filter_type: OutFilterType,

    /// Max multimap loci (reads mapping to more loci are unmapped)
    #[arg(long = "outFilterMultimapNmax", default_value_t = 10)]
    pub out_filter_multimap_nmax: u32,

    /// Score range for multi-mapping (keep alignments within this range of best score)
    #[arg(long = "outFilterMultimapScoreRange", default_value_t = 1)]
    pub out_filter_multimap_score_range: i32,

    /// Max mismatches per pair
    #[arg(long = "outFilterMismatchNmax", default_value_t = 10)]
    pub out_filter_mismatch_nmax: u32,

    /// Max ratio of mismatches to mapped length
    #[arg(long = "outFilterMismatchNoverLmax", default_value_t = 0.3)]
    pub out_filter_mismatch_nover_lmax: f64,

    /// Max ratio of mismatches to read length (both mates)
    #[arg(long = "outFilterMismatchNoverReadLmax", default_value_t = 1.0)]
    pub out_filter_mismatch_nover_read_lmax: f64,

    /// Min alignment score (absolute)
    #[arg(long = "outFilterScoreMin", default_value_t = 0)]
    pub out_filter_score_min: i32,

    /// Min alignment score normalized to read length
    #[arg(long = "outFilterScoreMinOverLread", default_value_t = 0.66)]
    pub out_filter_score_min_over_lread: f64,

    /// Min matched bases (absolute)
    #[arg(long = "outFilterMatchNmin", default_value_t = 0)]
    pub out_filter_match_nmin: u32,

    /// Min matched bases normalized to read length
    #[arg(long = "outFilterMatchNminOverLread", default_value_t = 0.66)]
    pub out_filter_match_nmin_over_lread: f64,

    /// Order of multi-mapping alignments / primary selection
    #[arg(long = "outMultimapperOrder", default_value = "Old_2.4")]
    pub out_multimapper_order: MultimapperOrder,

    /// Filter alignments based on junction motifs
    #[arg(long = "outFilterIntronMotifs", default_value = "None")]
    pub out_filter_intron_motifs: IntronMotifFilter,

    /// Filter alignments with inconsistent intron strand motifs
    #[arg(
        long = "outFilterIntronStrands",
        default_value = "RemoveInconsistentStrands"
    )]
    pub out_filter_intron_strands: IntronStrandFilter,

    /// SJ filter: min overhang per motif category [noncanon, GT/AG, GC/AG, AT/AC]
    #[arg(long = "outSJfilterOverhangMin", num_args = 4,
          default_values_t = vec![30, 12, 12, 12])]
    pub out_sj_filter_overhang_min: Vec<i32>,

    /// SJ filter: min unique-mapping reads per motif category [noncanon, GT/AG, GC/AG, AT/AC]
    #[arg(long = "outSJfilterCountUniqueMin", num_args = 4,
          default_values_t = vec![3, 1, 1, 1])]
    pub out_sj_filter_count_unique_min: Vec<i32>,

    /// SJ filter: min total (unique+multi) reads per motif category [noncanon, GT/AG, GC/AG, AT/AC]
    #[arg(long = "outSJfilterCountTotalMin", num_args = 4,
          default_values_t = vec![3, 1, 1, 1])]
    pub out_sj_filter_count_total_min: Vec<i32>,

    /// SJ filter: min distance to other SJs per motif category [noncanon, GT/AG, GC/AG, AT/AC]
    #[arg(long = "outSJfilterDistToOtherSJmin", num_args = 4,
          default_values_t = vec![10, 0, 5, 10])]
    pub out_sj_filter_dist_to_other_sjmin: Vec<i32>,

    /// SJ filter: max intron length vs supporting read count
    /// [1_read, 2_reads, 3+_reads] — junctions with intron > threshold for their read count are filtered
    #[arg(long = "outSJfilterIntronMaxVsReadN", num_args = 3,
          default_values_t = vec![50000, 100000, 200000])]
    pub out_sj_filter_intron_max_vs_read_n: Vec<i64>,

    // ── Alignment scoring ───────────────────────────────────────────────
    /// Min intron size (smaller gaps are deletions)
    #[arg(long = "alignIntronMin", default_value_t = 21)]
    pub align_intron_min: u32,

    /// Max intron size; 0 = auto
    #[arg(long = "alignIntronMax", default_value_t = 0)]
    pub align_intron_max: u32,

    /// Max genomic distance between mates; 0 = auto
    #[arg(long = "alignMatesGapMax", default_value_t = 0)]
    pub align_mates_gap_max: u32,

    /// Read-end alignment mode: `Local` (default, soft-clip allowed),
    /// `EndToEnd` (force full extension, no soft-clip), `Extend5pOfRead1`,
    /// `Extend5pOfReads12`, or `Extend3pOfRead1`.
    #[arg(long = "alignEndsType", default_value = "Local")]
    pub align_ends_type: String,

    /// Min overlap (bases) between mates required to trigger merge-and-realign; 0 = off
    #[arg(long = "peOverlapNbasesMin", default_value_t = 0)]
    pub pe_overlap_nbases_min: u64,

    /// Max proportion of mismatches allowed in the mate-overlap region
    #[arg(long = "peOverlapMMp", default_value_t = 0.01)]
    pub pe_overlap_mmp: f64,

    /// Min mapped length of spliced mates (absolute, default 0 = off)
    #[arg(long = "alignSplicedMateMapLmin", default_value_t = 0)]
    pub align_spliced_mate_map_lmin: u32,

    /// Min mapped length of spliced mates as fraction of read length (default 0.66)
    #[arg(long = "alignSplicedMateMapLminOverLmate", default_value_t = 0.66)]
    pub align_spliced_mate_map_lmin_over_lmate: f64,

    /// Min overhang for novel spliced alignments
    #[arg(long = "alignSJoverhangMin", default_value_t = 5)]
    pub align_sj_overhang_min: u32,

    /// Min overhang for annotated splice junctions
    #[arg(long = "alignSJDBoverhangMin", default_value_t = 3)]
    pub align_sjdb_overhang_min: u32,

    /// Max mismatches for stitching SJs (4 ints: noncanonical, GC/AG, AT/AC, noncanonical)
    #[arg(long = "alignSJstitchMismatchNmax", num_args = 4,
          default_values_t = vec![0, -1, 0, 0], allow_hyphen_values = true)]
    pub align_sj_stitch_mismatch_nmax: Vec<i32>,

    /// Splice junction penalty (canonical)
    #[arg(long = "scoreGap", default_value_t = 0)]
    pub score_gap: i32,

    /// Non-canonical junction penalty
    #[arg(long = "scoreGapNoncan", default_value_t = -8, allow_hyphen_values = true)]
    pub score_gap_noncan: i32,

    /// GC/AG junction penalty
    #[arg(long = "scoreGapGCAG", default_value_t = -4, allow_hyphen_values = true)]
    pub score_gap_gcag: i32,

    /// AT/AC junction penalty
    #[arg(long = "scoreGapATAC", default_value_t = -8, allow_hyphen_values = true)]
    pub score_gap_atac: i32,

    /// Deletion open penalty
    #[arg(long = "scoreDelOpen", default_value_t = -2, allow_hyphen_values = true)]
    pub score_del_open: i32,

    /// Deletion extension penalty per base
    #[arg(long = "scoreDelBase", default_value_t = -2, allow_hyphen_values = true)]
    pub score_del_base: i32,

    /// Insertion open penalty
    #[arg(long = "scoreInsOpen", default_value_t = -2, allow_hyphen_values = true)]
    pub score_ins_open: i32,

    /// Insertion extension penalty per base
    #[arg(long = "scoreInsBase", default_value_t = -2, allow_hyphen_values = true)]
    pub score_ins_base: i32,

    /// Max score reduction for SJ stitching shift
    #[arg(long = "scoreStitchSJshift", default_value_t = 1)]
    pub score_stitch_sj_shift: i32,

    /// Extra score log-scaled with genomic length: scoreGenomicLengthLog2scale*log2(genomicLength)
    #[arg(long = "scoreGenomicLengthLog2scale", default_value_t = -0.25, allow_hyphen_values = true)]
    pub score_genomic_length_log2_scale: f64,

    // ── Seed and anchor parameters ──────────────────────────────────────
    /// Min read coverage for a window (relative to read length)
    #[arg(long = "winReadCoverageRelativeMin", default_value_t = 0.5)]
    pub win_read_coverage_relative_min: f64,

    /// Log2 of window bin size for seed clustering
    #[arg(long = "winBinNbits", default_value_t = 16)]
    pub win_bin_nbits: u32,

    /// Max number of bins for seed anchor distance
    #[arg(long = "winAnchorDistNbins", default_value_t = 9)]
    pub win_anchor_dist_nbins: u32,

    /// Number of bins to extend each alignment window by on each side
    #[arg(long = "winFlankNbins", default_value_t = 4)]
    pub win_flank_nbins: u32,

    /// Max number of loci a seed can map to (seeds with more loci are discarded)
    #[arg(long = "seedMultimapNmax", default_value_t = 10000)]
    pub seed_multimap_nmax: usize,

    /// Max number of seeds per read
    #[arg(long = "seedPerReadNmax", default_value_t = 1000)]
    pub seed_per_read_nmax: usize,

    /// Max number of seeds per window
    #[arg(long = "seedPerWindowNmax", default_value_t = 50)]
    pub seed_per_window_nmax: usize,

    /// Max distance between seed search start positions (defines Nstart = readLen/seedSearchStartLmax + 1)
    #[arg(long = "seedSearchStartLmax", default_value_t = 50)]
    pub seed_search_start_lmax: usize,

    /// seedSearchStartLmax normalized by read length (effective = min(seedSearchStartLmax, this * (readLen-1)))
    #[arg(long = "seedSearchStartLmaxOverLread", default_value_t = 1.0)]
    pub seed_search_start_lmax_over_lread: f64,

    /// Max seed length; 0 = unlimited (default)
    #[arg(long = "seedSearchLmax", default_value_t = 0)]
    pub seed_search_lmax: usize,

    /// Min mappable length for seed search while-loop termination (STAR default: 5)
    #[arg(long = "seedMapMin", default_value_t = 5)]
    pub seed_map_min: usize,

    /// Min length of a run of ACGT bases for the seed search to consider it
    /// (STAR default: 12). Reads are split on `N` first, and shorter pieces
    /// are skipped entirely.
    #[arg(long = "seedSplitMin", default_value_t = 12)]
    pub seed_split_min: usize,

    /// Max number of loci anchors are allowed to map to
    #[arg(long = "winAnchorMultimapNmax", default_value_t = 50)]
    pub win_anchor_multimap_nmax: usize,

    /// Max number of alignment windows per read
    #[arg(long = "alignWindowsPerReadNmax", default_value_t = 10000)]
    pub align_windows_per_read_nmax: usize,

    /// Max number of transcripts per window
    #[arg(long = "alignTranscriptsPerWindowNmax", default_value_t = 100)]
    pub align_transcripts_per_window_nmax: usize,

    // ── Splice junction database ────────────────────────────────────────
    /// GTF file for splice junction annotations
    #[arg(long = "sjdbGTFfile")]
    pub sjdb_gtf_file: Option<PathBuf>,

    /// TSV file(s) of `chr start end [strand]` junctions (1-based intron first/last base) to
    /// insert into the sjdb, unioned with any `--sjdbGTFfile` junctions
    #[arg(long = "sjdbFileChrStartEnd", num_args = 1..)]
    pub sjdb_file_chr_start_end: Vec<PathBuf>,

    /// Prefix to add to chromosome names from GTF file (e.g. "chr" when GTF uses bare numbers)
    #[arg(long = "sjdbGTFchrPrefix", default_value = "")]
    pub sjdb_gtf_chr_prefix: String,

    /// Feature type in GTF file to be used as exons for transcript annotation
    #[arg(long = "sjdbGTFfeatureExon", default_value = "exon")]
    pub sjdb_gtf_feature_exon: String,

    /// GTF attribute name for parent transcript ID of exon features
    #[arg(
        long = "sjdbGTFtagExonParentTranscript",
        default_value = "transcript_id"
    )]
    pub sjdb_gtf_tag_exon_parent_transcript: String,

    /// GTF attribute name for parent gene ID of exon features
    #[arg(long = "sjdbGTFtagExonParentGene", default_value = "gene_id")]
    pub sjdb_gtf_tag_exon_parent_gene: String,

    /// GTF attribute name(s) for parent gene name of exon features; when several are given and
    /// several match, the last one in the list wins
    #[arg(long = "sjdbGTFtagExonParentGeneName", default_values_t = vec!["gene_name".to_string()], num_args = 1..)]
    pub sjdb_gtf_tag_exon_parent_gene_name: Vec<String>,

    /// GTF attribute name(s) for parent gene type of exon features; when several are given and
    /// several match, the last one in the list wins
    #[arg(
        long = "sjdbGTFtagExonParentGeneType",
        default_values_t = vec!["gene_type".to_string(), "gene_biotype".to_string()],
        num_args = 1..
    )]
    pub sjdb_gtf_tag_exon_parent_gene_type: Vec<String>,

    /// Overhang length for splice junction database
    #[arg(long = "sjdbOverhang", default_value_t = 100)]
    pub sjdb_overhang: u32,

    /// What to save of the genome after junctions are inserted at mapping:
    /// `Basic` (junction and annotation tables) or `All` (also Genome, SA,
    /// SAindex), written to `<prefix>_STARgenome/`. As in STAR, any value other
    /// than `All` behaves as `Basic` (`sjdbInsertJunctions.cpp:69`).
    #[arg(long = "sjdbInsertSave", default_value = "Basic")]
    pub sjdb_insert_save: String,

    /// Extra score for alignments crossing annotated junctions
    #[arg(long = "sjdbScore", default_value_t = 2)]
    pub sjdb_score: i32,

    // ── Quantification ──────────────────────────────────────────────────
    /// Quantification mode(s): GeneCounts, TranscriptomeSAM, or empty for none.
    /// Space-separated, e.g. `--quantMode GeneCounts`.
    #[arg(long = "quantMode", num_args = 0..)]
    pub quant_mode: Vec<String>,

    /// Output format variants for `--quantMode TranscriptomeSAM`:
    ///   * `BanSingleEnd_BanIndels_ExtendSoftclip` (default, RSEM-compatible)
    ///   * `BanSingleEnd` — keep indels and soft-clips
    ///   * `BanSingleEnd_ExtendSoftclip` — keep indels, extend soft-clips
    #[arg(
        long = "quantTranscriptomeSAMoutput",
        default_value = "BanSingleEnd_BanIndels_ExtendSoftclip"
    )]
    pub quant_transcriptome_sam_output: crate::quant::transcriptome::QuantTranscriptomeSAMoutput,

    /// rustar-aligner extension (not in STAR), for `--quantMode
    /// TranscriptomeSAM` on total RNA-seq: add one unspliced target per gene,
    /// named `<gene_id>-I`, after the annotated transcripts.
    ///   * `None` (default): STAR behaviour, annotated transcripts only
    ///   * `Intron`: the gene's merged annotated introns plus flanks
    ///   * `PreMRNA`: the whole gene body
    ///
    /// Unspliced reads and pairs are projected onto every compatible target,
    /// spliced and unspliced; fragments crossing a junction only onto
    /// spliced ones.
    #[arg(long = "quantTranscriptomeUnspliced", default_value = "None")]
    pub quant_transcriptome_unspliced: crate::quant::transcriptome::QuantTranscriptomeUnspliced,

    /// Flank (bases) added on each side of every merged intron for
    /// `--quantTranscriptomeUnspliced Intron`; -1 (default) uses the index's
    /// sjdbOverhang, i.e. read length - 1 by STAR's convention.
    #[arg(
        long = "quantTranscriptomeUnsplicedFlank",
        default_value_t = -1,
        allow_hyphen_values = true
    )]
    pub quant_transcriptome_unspliced_flank: i64,

    /// rustar-aligner extension: `Yes` also writes the unspliced target
    /// sequences to `Aligned.toTranscriptome.unspliced.fa` (Salmon's alignment
    /// mode needs them next to the transcript FASTA). `No` by default, as
    /// the file is of the order of the genome size.
    #[arg(long = "quantTranscriptomeUnsplicedFasta", default_value = "No")]
    pub quant_transcriptome_unspliced_fasta: String,

    /// rustar-aligner extension (not in STAR): `Yes` writes per-gene spliced /
    /// unspliced / ambiguous counts for bulk data
    /// (`ReadsPerGeneSplicing.out.tab` and `.summary.tsv`), using STARsolo's
    /// spliced / unspliced rules. Needs a GTF-aware index.
    #[arg(long = "quantGeneSplicing", default_value = "No")]
    pub quant_gene_splicing: String,

    /// rustar-aligner extension (not in STAR): `Yes` adds an `sp:A` tag to the
    /// genomic SAM/BAM records with the alignment's splicing status against
    /// the annotation (S spliced, U unspliced, A ambiguous). Needs a
    /// GTF-aware index. Kept out of `--outSAMattributes` so that STAR's
    /// parameter keeps STAR's meaning.
    #[arg(long = "outSAMsplicingStatus", default_value = "No")]
    pub out_sam_splicing_status: String,

    /// rustar-aligner extension (not in STAR): `Yes` writes
    /// `<feature>/CellRanger.summary.csv` for the `Gene` and `GeneFull`
    /// features: the fractions of all reads that map uniquely in exonic,
    /// intronic or intergenic regions, or antisense to a gene, under
    /// CellRanger's metric names. Needs both features.
    #[arg(long = "soloCellRangerSummary", default_value = "No")]
    pub solo_cellranger_summary: String,

    // ── DegNorm (rustar-aligner extension, not STAR) ────────────────────
    /// `Yes` writes per-gene, per-exonic-base coverage to
    /// `GeneCoverage.out.bin` for the DegNorm merge (`--degNormCoverageFiles`).
    /// Uses the GeneCounts gene model and its unique-read rule.
    #[arg(long = "quantGeneCoverage", default_value = "No")]
    pub quant_gene_coverage: String,

    /// Sample name recorded in `GeneCoverage.out.bin`
    /// (`--quantGeneCoverage Yes`). Defaults to the basename of
    /// `--outFileNamePrefix`.
    #[arg(long = "degNormSampleId", default_value = "")]
    pub deg_norm_sample_id: String,

    /// `GeneCoverage.out.bin` files, one per sample. Giving them runs the
    /// DegNorm merge instead of an alignment. At least two are required: a
    /// degradation index is defined across samples, not within one.
    #[arg(long = "degNormCoverageFiles", num_args = 0.., value_name = "FILE")]
    pub deg_norm_coverage_files: Vec<PathBuf>,

    /// Outer DegNorm iterations (DegNorm's `--iter`).
    #[arg(long = "degNormIter", default_value_t = 5)]
    pub deg_norm_iter: usize,

    /// NMF-OA iterations per gene per outer iteration (DegNorm's `--nmf-iter`).
    #[arg(long = "degNormNmfIter", default_value_t = 100)]
    pub deg_norm_nmf_iter: usize,

    /// Systematic "take every" downsample rate over transcript positions
    /// (DegNorm's `--downsample-rate`); 1 = no downsampling.
    #[arg(long = "degNormDownsampleRate", default_value_t = 1)]
    pub deg_norm_downsample_rate: usize,

    /// A gene enters the DegNorm fit only if its largest coverage over all
    /// samples reaches this value (DegNorm's `--minimax-coverage`).
    #[arg(long = "degNormMinimaxCoverage", default_value_t = 0)]
    pub deg_norm_minimax_coverage: u32,

    /// Skip baseline selection: faster, less accurate DI scores.
    #[arg(long = "degNormSkipBaselineSelection", default_value_t = false)]
    pub deg_norm_skip_baseline_selection: bool,

    /// Number of bins used by baseline selection.
    #[arg(long = "degNormBins", default_value_t = 20)]
    pub deg_norm_bins: usize,

    /// Minimum number of high-coverage transcript positions required before a
    /// gene is sent through baseline selection.
    #[arg(long = "degNormMinHighCoverage", default_value_t = 50)]
    pub deg_norm_min_high_coverage: usize,

    // ── Two-pass ────────────────────────────────────────────────────────
    /// Two-pass mode: None or Basic
    #[arg(long = "twopassMode", default_value = "None")]
    pub twopass_mode: TwopassMode,

    /// Reads to process in first pass; -1 = all
    #[arg(long = "twopass1readsN", default_value_t = -1, allow_hyphen_values = true)]
    pub twopass1_reads_n: i64,

    // ── WASP allele-specific filtering ──────────────────────────────────
    /// WASP output mode: None or SAMtag (emit the vW tag)
    #[arg(long = "waspOutputMode", default_value = "None")]
    pub wasp_output_mode: WaspOutputMode,

    /// VCF of heterozygous SNVs for WASP filtering (required with --waspOutputMode SAMtag)
    #[arg(long = "varVCFfile")]
    pub var_vcf_file: Option<PathBuf>,

    // ── Chimeric ────────────────────────────────────────────────────────
    // ── Debug ───────────────────────────────────────────────────────
    /// Filter for debug logging: only log detailed alignment info for reads matching this name
    #[arg(long = "readNameFilter", default_value = "")]
    pub read_name_filter: String,

    // ── Chimeric ────────────────────────────────────────────────────────
    /// Min chimeric segment length; 0 = disable chimeric detection
    #[arg(long = "chimSegmentMin", default_value_t = 0)]
    pub chim_segment_min: u32,

    /// Min total chimeric score
    #[arg(long = "chimScoreMin", default_value_t = 0)]
    pub chim_score_min: i32,

    /// Max drop in chimeric score vs read length (chimericDetectionOld)
    #[arg(long = "chimScoreDropMax", default_value_t = 20)]
    pub chim_score_drop_max: i32,

    /// Min score separation for unique chimeric alignment
    #[arg(long = "chimScoreSeparation", default_value_t = 10)]
    pub chim_score_separation: i32,

    /// Post-detection filters for chimeric junctions. `banGenomicN` (the
    /// default) rejects a junction whose flanking genomic bases include an `N`;
    /// `None` disables filtering.
    #[arg(long = "chimFilter", num_args = 1.., default_values_t = vec!["banGenomicN".to_string()])]
    pub chim_filter: Vec<String>,

    /// Report up to this many chimeric alignments per read. 0 (the default)
    /// keeps STAR's old single-best behaviour.
    #[arg(long = "chimMultimapNmax", default_value_t = 0)]
    pub chim_multimap_nmax: usize,

    /// Score range below the best chimeric score within which multimapping
    /// chimeras are reported.
    #[arg(long = "chimMultimapScoreRange", default_value_t = 1)]
    pub chim_multimap_score_range: i32,

    /// Minimum drop of the best non-chimeric alignment score below the read
    /// length required before a chimera is considered.
    #[arg(long = "chimNonchimScoreDropMin", default_value_t = 20)]
    pub chim_nonchim_score_drop_min: i32,

    /// Max multimapping of main chimeric segment
    #[arg(long = "chimMainSegmentMultNmax", default_value_t = 10)]
    pub chim_main_segment_mult_nmax: u32,

    /// Max read gap between chimeric segments
    #[arg(long = "chimSegmentReadGapMax", default_value_t = 0)]
    pub chim_segment_read_gap_max: u32,

    /// Min overhang at chimeric junction
    #[arg(long = "chimJunctionOverhangMin", default_value_t = 20)]
    pub chim_junction_overhang_min: u32,

    /// Score penalty for non-GT/AG chimeric junction
    #[arg(long = "chimScoreJunctionNonGTAG", default_value_t = -1, allow_hyphen_values = true)]
    pub chim_score_junction_non_gtag: i32,

    /// Chimeric output type
    #[arg(long = "chimOutType", num_args = 1.., default_values_t = vec!["Junctions".to_string()])]
    pub chim_out_type: Vec<String>,

    // ── STARsolo (single-cell) ──────────────────────────────────────────
    /// Single-cell barcode geometry; `None` disables solo processing.
    #[arg(long = "soloType", default_value = "None")]
    pub solo_type: SoloType,

    /// Cell-barcode whitelist file (one barcode per line, plain or gzipped).
    /// The literal `None` means "no whitelist" (all observed barcodes kept).
    /// Multiple files are allowed for `CB_UMI_Complex` (one per CB segment).
    #[arg(long = "soloCBwhitelist", num_args = 1.., default_values_t = vec!["None".to_string()])]
    pub solo_cb_whitelist: Vec<String>,

    /// How cell barcodes are represented: `Sequence` (2-bit packed ACGT, the
    /// default).
    #[arg(long = "soloCBtype", default_value = "Sequence")]
    pub solo_cb_type: String,

    /// 1-based start position of the cell barcode in the barcode read.
    #[arg(long = "soloCBstart", default_value_t = 1)]
    pub solo_cb_start: u32,

    /// Length of the cell barcode in bases.
    #[arg(long = "soloCBlen", default_value_t = 16)]
    pub solo_cb_len: u32,

    /// 1-based start position of the UMI in the barcode read.
    #[arg(long = "soloUMIstart", default_value_t = 17)]
    pub solo_umi_start: u32,

    /// Length of the UMI in bases (10x v2 = 10, v3 = 12).
    #[arg(long = "soloUMIlen", default_value_t = 10)]
    pub solo_umi_len: u32,

    /// Which mate carries the barcode (CB+UMI): 0 = a separate barcode read
    /// (default, 3' 10x); 1 = the barcode is a prefix of mate 1, which also
    /// carries cDNA (5' 10x, paired-end — both mates are aligned). 2 is not yet
    /// supported.
    #[arg(long = "soloBarcodeMate", default_value_t = 0)]
    pub solo_barcode_mate: u32,

    /// Barcode-read length check: 1 = require the barcode read length to equal
    /// soloCBlen + soloUMIlen; 0 = do not check (needed when the barcode read is
    /// longer, e.g. the 5' mate-1 read that continues into cDNA).
    #[arg(long = "soloBarcodeReadLength", default_value_t = 1)]
    pub solo_barcode_read_length: i64,

    /// Accepted for STAR-command compatibility; rustar always mmaps the index, so
    /// STAR's shared-memory genome-loading modes are a no-op here.
    #[arg(long = "genomeLoad", default_value = "NoSharedMemory")]
    pub genome_load: String,

    /// Adapter sequence that `--soloCBposition` / `--soloUMIposition` anchor
    /// codes 2 and 3 are measured from. `-` (the default) means no adapter, so
    /// only the read-start and read-end anchors are usable.
    #[arg(long = "soloAdapterSequence", default_value = "-")]
    pub solo_adapter_sequence: String,

    /// Mismatches tolerated when locating `--soloAdapterSequence` in the
    /// barcode read.
    #[arg(long = "soloAdapterMismatchesNmax", default_value_t = 1)]
    pub solo_adapter_mismatches_nmax: usize,

    /// `CB_UMI_Complex` cell-barcode segment positions, one per segment, as
    /// `startAnchor_startDist_endAnchor_endDist`. Only read-start anchoring
    /// (`anchor = 0`, fixed positions) is supported, e.g. `0_0_0_7 0_8_0_15`.
    #[arg(long = "soloCBposition", num_args = 0..)]
    pub solo_cb_position: Vec<String>,

    /// `CB_UMI_Complex` UMI position as `startAnchor_startDist_endAnchor_endDist`
    /// (read-start anchoring only), e.g. `0_16_0_25`.
    #[arg(long = "soloUMIposition", default_value = "")]
    pub solo_umi_position: String,

    /// Genomic features to quantify per cell: Gene, GeneFull, SJ, Velocyto, …
    #[arg(long = "soloFeatures", num_args = 1.., default_values_t = vec!["Gene".to_string()])]
    pub solo_features: Vec<String>,

    /// UMI collapsing strategy: 1MM_All, 1MM_Directional, 1MM_Directional_UMItools,
    /// Exact, or NoDedup.
    #[arg(long = "soloUMIdedup", num_args = 1.., default_values_t = vec!["1MM_All".to_string()])]
    pub solo_umi_dedup: Vec<String>,

    /// Cell-barcode-to-whitelist matching: Exact, 1MM, 1MM_multi,
    /// 1MM_multi_pseudocounts, 1MM_multi_Nbase_pseudocounts.
    #[arg(long = "soloCBmatchWLtype", default_value = "1MM_multi")]
    pub solo_cb_match_wl_type: String,

    /// `Standard`: write `Solo.out/<feature>/CellReads.stats` (Gene, GeneFull), a per-cell-barcode
    /// summary of what happened to the reads carrying it. `None` (the default)
    /// writes nothing.
    #[arg(long = "soloCellReadStats", default_value = "None")]
    pub solo_cell_read_stats: String,

    /// Chromosome names treated as mitochondrial, for the `mito` column of
    /// `CellReads.stats`. `-` (the default) names none.
    #[arg(long = "genomeChrSetMitochondrial", num_args = 1.., default_values_t = vec!["-".to_string()])]
    pub genome_chr_set_mitochondrial: Vec<String>,
    /// Two-column `CB cluster` file assigning cells to clusters, for
    /// `--soloFeatures Transcript3p`.
    #[arg(long = "soloClusterCBfile")]
    pub solo_cluster_cb_file: Option<PathBuf>,

    /// Cell-calling / matrix filtering: None, CellRanger2.2, EmptyDrops_CR, TopCells.
    #[arg(long = "soloCellFilter", num_args = 1.., default_values_t = vec!["CellRanger2.2".to_string(), "3000".to_string(), "0.99".to_string(), "10".to_string()])]
    pub solo_cell_filter: Vec<String>,

    /// Counting method for reads mapping to multiple genes: Unique (default,
    /// drop), Uniform, Rescue, PropUnique, EM. Non-Unique methods additionally
    /// write `UniqueAndMult-<method>.mtx` (real-valued) per Gene/GeneFull feature.
    #[arg(long = "soloMultiMappers", num_args = 1.., default_values_t = vec!["Unique".to_string()])]
    pub solo_multi_mappers: Vec<String>,

    /// Third column of `features.tsv`. STAR's default is `Gene Expression`;
    /// the sentinel `-` suppresses the column entirely.
    #[arg(
        long = "soloOutFormatFeaturesGeneField3",
        default_value = "Gene Expression"
    )]
    pub solo_out_format_features_gene_field3: String,

    /// Output directory name for solo matrices (relative to `--outFileNamePrefix`).
    #[arg(long = "soloOutFileNames", num_args = 1.., default_values_t = vec!["Solo.out/".to_string(), "features.tsv".to_string(), "barcodes.tsv".to_string(), "matrix.mtx".to_string()])]
    pub solo_out_file_names: Vec<String>,

    /// Gzip the solo `matrix.mtx` / `barcodes.tsv` / `features.tsv` and append a
    /// `.gz` suffix (CellRanger-style output). Default `no` keeps the plain files
    /// that STARsolo writes (so the byte-for-byte STARsolo comparison still holds).
    #[arg(long = "soloOutGzip", default_value = "no")]
    pub solo_out_gzip: String,

    /// Strand of the read relative to the gene for counting: Forward, Reverse, Unstranded.
    #[arg(long = "soloStrand", default_value = "Forward")]
    pub solo_strand: String,

    /// UMI filtering of multi-gene UMIs: `-`/`None` (default, no filtering),
    /// `MultiGeneUMI`, `MultiGeneUMI_CR`, or `MultiGeneUMI_All`. The `_CR`
    /// variant matches CellRanger > 3.0.
    #[arg(long = "soloUMIfiltering", num_args = 1.., default_values_t = vec!["-".to_string()])]
    pub solo_umi_filtering: Vec<String>,
    /// `Chimeric.out.junction` format: `0` (plain, default) or `1` (append a STAR-Fusion-style
    /// comment header with the command line and read counts)
    #[arg(long = "chimOutJunctionFormat", default_value_t = 0)]
    pub chim_out_junction_format: u8,

    /// Full command line as invoked, embedded in the BAM `@PG` `CL:` field.
    #[arg(skip)]
    pub command_line: Option<String>,

    /// The command line as STAR records it (`Parameters.cpp`, `commandLine`):
    /// the arguments joined by single spaces, a value argument containing
    /// white space wrapped in double quotes. Written to the `@CO` header line.
    #[arg(skip)]
    pub star_command_line: Option<String>,

    /// Per-mate list of read files after splitting each `--readFilesIn` entry on
    /// commas and prepending `--readFilesPrefix` (STAR `readFilesNames`). Filled
    /// by `parse_from`; all mates have the same number of files.
    #[arg(skip)]
    pub read_files_names: Vec<Vec<PathBuf>>,
}

/// The value of a per-mate option for `mate` (0 or 1): a single value applies
/// to both mates.
fn per_mate<T>(v: &[T], mate: usize) -> &T {
    &v[mate.min(v.len() - 1)]
}

/// Join the values of `--readFilesCommand` into one argument for clap, as
/// `Parameters_readFilesInit.cpp` joins them with three spaces. As in STAR
/// (`Parameters::inputParameters`), only a word starting with `--` ends the
/// values, so `--readFilesCommand gunzip -c --readFilesIn r.fq.gz` has two.
/// clap cannot say that: `allow_hyphen_values` on an open-ended option would
/// take `--readFilesIn` as a value too.
fn join_read_files_command(args: &[OsString]) -> Vec<OsString> {
    let mut joined = Vec::with_capacity(args.len());
    let mut rest = args.iter().peekable();
    while let Some(arg) = rest.next() {
        let mut arg = arg.clone();
        let bare = arg == "--readFilesCommand";
        if bare || arg.as_encoded_bytes().starts_with(b"--readFilesCommand=") {
            let mut separator = if bare { "=" } else { "   " };
            while let Some(value) = rest.next_if(|a| !a.as_encoded_bytes().starts_with(b"--")) {
                arg.push(separator);
                arg.push(value);
                separator = "   ";
            }
        }
        joined.push(arg);
    }
    joined
}

/// Parameters STAR takes only from the command line (`inputLevelAllowed` 2,
/// `Parameters.cpp:27,89-92`); a parameter file that sets one is an error.
const COMMAND_LINE_ONLY: [&str; 5] = [
    "parametersFiles",
    "outFileNamePrefix",
    "outTmpDir",
    "outTmpKeep",
    "outStd",
];

/// The words of a parameter-file line after its name, as STAR's
/// `inputOneValue<string>` reads them (`ParameterInfo.h:31-42`): a value that
/// starts with `"` runs to the next `"` and may hold spaces.
fn parameter_file_values(rest: &str) -> Vec<String> {
    let mut values = Vec::new();
    let mut rest = rest.trim_start();
    while !rest.is_empty() {
        if let Some(quoted) = rest.strip_prefix('"') {
            let end = quoted.find('"').unwrap_or(quoted.len());
            values.push(quoted[..end].to_string());
            rest = quoted.get(end + 1..).unwrap_or("");
        } else {
            let end = rest.find(char::is_whitespace).unwrap_or(rest.len());
            values.push(rest[..end].to_string());
            rest = &rest[end..];
        }
        rest = rest.trim_start();
    }
    values
}

/// Put the parameters of `--parametersFiles` before the command line's, as STAR
/// reads them (`Parameters.cpp:418-439`, `Parameters::scanOneLine`):
///
/// - A blank line, or one whose first word starts with `#` or `//`, is skipped.
/// - A name with no value, a name this build does not know, a command-line-only
///   parameter, or a name given twice in one file is an error.
/// - A later file overrides an earlier one, and the command line overrides the
///   files. A parameter given on the command line is left out of the file side,
///   so clap neither appends to a multi-value parameter nor refuses a repeat.
///
/// Each value is passed to clap, as on the command line, so `drop_extra_values`
/// sees file lines too.
fn expand_parameters_files(
    args: &[OsString],
    command: &clap::Command,
) -> Result<Vec<OsString>, clap::Error> {
    use clap::error::ErrorKind;

    let words: Vec<String> = args
        .iter()
        .map(|a| a.to_string_lossy().into_owned())
        .collect();
    // The command line's parameter names, `--name` or `--name=value`.
    let given: std::collections::HashSet<&str> = words
        .iter()
        .skip(1)
        .filter_map(|w| w.strip_prefix("--"))
        .map(|w| w.split_once('=').map_or(w, |(name, _)| name))
        .collect();
    // The values of `--parametersFiles`, up to the next `--` word as in STAR.
    let mut files = Vec::new();
    for (i, w) in words.iter().enumerate() {
        if let Some(v) = w.strip_prefix("--parametersFiles=") {
            files.push(v.to_string());
        } else if w == "--parametersFiles" {
            files.extend(
                words[i + 1..]
                    .iter()
                    .take_while(|v| !v.starts_with("--"))
                    .cloned(),
            );
        }
    }
    // STAR looks only at the first value for `-` (`Parameters.cpp:418`).
    if files.first().is_none_or(|f| f == "-") {
        return Ok(args.to_vec());
    }

    let known: std::collections::HashSet<&str> = command
        .get_arguments()
        .filter_map(|a| a.get_long())
        .collect();
    let error = |msg: String| command.clone().error(ErrorKind::InvalidValue, msg);
    // (name, values), in file order; a later file replaces an earlier entry.
    let mut entries: Vec<(String, Vec<String>)> = Vec::new();
    for file in &files {
        let text = std::fs::read_to_string(file).map_err(|e| {
            error(format!(
                "could not open user-defined parameters file {file}: {e}"
            ))
        })?;
        let mut in_this_file = std::collections::HashSet::new();
        for (n, line) in text.lines().enumerate() {
            let at = format!("in {file}, line {}", n + 1);
            let line = line.trim_start();
            let (name, rest) = line.split_once(char::is_whitespace).unwrap_or((line, ""));
            if name.is_empty() || name.starts_with('#') || name.starts_with("//") {
                continue;
            }
            let values = parameter_file_values(rest);
            if values.is_empty() {
                return Err(error(format!("empty value for parameter \"{name}\" {at}")));
            }
            if !known.contains(name) {
                return Err(error(format!(
                    "unrecognized parameter name \"{name}\" {at}"
                )));
            }
            if COMMAND_LINE_ONLY.contains(&name) {
                return Err(error(format!(
                    "parameter \"{name}\" can only be given on the command line, not {at}"
                )));
            }
            if !in_this_file.insert(name.to_string()) {
                return Err(error(format!("duplicate parameter \"{name}\" {at}")));
            }
            entries.retain(|(e, _)| e != name);
            entries.push((name.to_string(), values));
        }
    }

    let mut out = Vec::with_capacity(args.len() + 2 * entries.len());
    out.extend(args.first().cloned());
    for (name, values) in entries {
        if !given.contains(name.as_str()) {
            out.push(OsString::from(format!("--{name}")));
            out.extend(values.into_iter().map(OsString::from));
        }
    }
    out.extend(args.iter().skip(1).cloned());
    Ok(out)
}

/// Leave out the words after a parameter beyond the most it takes, as STAR
/// reads only the values it needs and ignores the rest of the line
/// (`ParameterInfo.h:24-29, 70-72`, `Parameters.cpp:1205-1268`): with
/// `--outFilterMismatchNmax 3 4` STAR runs with 3. As in STAR, a parameter's
/// words run to the next word starting with `--`. Returns the arguments to
/// parse and, for each parameter that had extra words, its name and those
/// words, which the caller reports as a warning.
fn drop_extra_values(
    args: &[OsString],
    command: &clap::Command,
) -> (Vec<OsString>, Vec<(String, Vec<String>)>) {
    let mut command = command.clone();
    command.build();
    let most_values = |name: &str| {
        command
            .get_arguments()
            .find(|a| a.get_long() == Some(name))
            .and_then(clap::Arg::get_num_args)
            .map(|r| r.max_values())
    };
    let mut kept = Vec::with_capacity(args.len());
    let mut dropped = Vec::new();
    let mut rest = args.iter().peekable();
    kept.extend(rest.next().cloned());
    while let Some(arg) = rest.next() {
        kept.push(arg.clone());
        let word = arg.to_string_lossy();
        let Some(name) = word.strip_prefix("--") else {
            continue;
        };
        let (name, taken) = name.split_once('=').map_or((name, 0), |(n, _)| (n, 1));
        let Some(most) = most_values(name) else {
            continue;
        };
        let mut extra = Vec::new();
        let mut n = taken;
        while let Some(value) = rest.next_if(|a| !a.as_encoded_bytes().starts_with(b"--")) {
            if n < most {
                kept.push(value.clone());
            } else {
                extra.push(value.to_string_lossy().into_owned());
            }
            n += 1;
        }
        if !extra.is_empty() {
            dropped.push((name.to_string(), extra));
        }
    }
    (kept, dropped)
}

/// Whether a read file cannot be opened a second time from its start: a FIFO,
/// a pipe or a socket, or anything under `/dev/`. `/dev/stdin` and `/dev/fd/N`
/// can stat as a regular file when redirected from one, and on macOS opening
/// them again keeps the current offset. Only stats the path, which neither
/// blocks on a FIFO nor consumes any of the stream.
fn is_read_once(path: &Path) -> bool {
    path.starts_with("/dev/") || std::fs::metadata(path).is_ok_and(|m| !m.is_file() && !m.is_dir())
}

impl Parameters {
    /// The run mode. Validation guarantees it parses, so this cannot fail
    /// after `validate()`; before it, an unknown mode reads as `alignReads`
    /// and validation is what rejects it.
    pub fn run_mode(&self) -> RunMode {
        self.run_mode_in
            .first()
            .and_then(|m| m.parse().ok())
            .unwrap_or(RunMode::AlignReads)
    }

    /// Build an output path by concatenating `suffix` onto `out_file_name_prefix`.
    pub fn output_path(&self, suffix: &str) -> PathBuf {
        PathBuf::from(format!("{}{suffix}", self.out_file_name_prefix))
    }

    /// Whether the run produces per-read alignment records (SAM/BAM). False only
    /// for `--outSAMtype None` (STAR writes nothing to `--outStd` then either): the alignment
    /// loops then skip building SAM records entirely, which is a large saving for
    /// solo / quant-only runs that only need the count matrix.
    pub fn emits_alignments(&self) -> bool {
        self.out_sam_type.format != OutSamFormat::None
    }

    /// Whether the run writes BAM: STAR's `outBAMunsorted || outBAMcoord`,
    /// set by `--outSAMtype` alone (`--outStd` only redirects one of them).
    /// STAR emits the STARsolo tags in BAM records only.
    pub fn bam_output(&self) -> bool {
        self.out_sam_type.format == OutSamFormat::Bam
    }

    /// Whether a coordinate-sorted BAM is produced, STAR's `outBAMcoord`.
    /// `CB`/`UB` can only be written there, since both are known only after
    /// the solo counting pass.
    pub fn bam_sorted_output(&self) -> bool {
        self.bam_output() && self.out_sam_type.bam_sorted
    }

    /// The STARsolo tags this run actually emits: those requested via
    /// `--outSAMattributes` that reach a BAM record. Empty for SAM text output,
    /// which STAR never decorates with them.
    pub fn solo_sam_tags(&self) -> SamAttributes {
        if self.bam_output() {
            self.out_sam_attributes & SamAttributes::SOLO_TAGS
        } else {
            SamAttributes::empty()
        }
    }

    /// Whether the run has to track STAR's readInfo, the per-read (cell,
    /// corrected UMI) pair that UMI collapsing fills and the sorted-BAM writer
    /// turns into `CB`/`UB`. `CB_samTagOut` corrects the barcode inline instead,
    /// and does no collapsing at all.
    pub fn solo_read_info_needed(&self) -> bool {
        self.solo_type != SoloType::CbSamTagOut
            && self
                .solo_sam_tags()
                .intersects(SamAttributes::CB | SamAttributes::UB)
    }

    /// Whether the whole barcode read has to be kept around (the `sS`/`sQ` tags
    /// are the only consumers).
    pub fn solo_keeps_barcode_read(&self) -> bool {
        self.solo_sam_tags()
            .intersects(SamAttributes::SS | SamAttributes::SQ)
    }

    /// Whether `--chimOutType` includes `Junctions` (write Chimeric.out.junction).
    pub fn chim_out_junctions(&self) -> bool {
        self.chim_out_type.iter().any(|s| s == "Junctions")
    }

    /// Whether `--chimOutType` includes `WithinBAM` (write supplementary BAM records).
    pub fn chim_out_within_bam(&self) -> bool {
        self.chim_out_type.iter().any(|s| s == "WithinBAM")
    }

    /// `--chimOutType ... HardClip|SoftClip`: whether the supplementary chimeric
    /// segment is hard-clipped. STAR reads the values in order, so the last of
    /// the two wins; hard clipping is the default (`ParametersChimeric_initialize.cpp:10-30`).
    pub fn chim_out_bam_hard_clip(&self) -> bool {
        self.chim_out_type
            .iter()
            .rev()
            .find_map(|s| match s.as_str() {
                "HardClip" => Some(true),
                "SoftClip" => Some(false),
                _ => None,
            })
            .unwrap_or(true)
    }

    /// Split each `--readFilesIn` entry on commas and prepend
    /// `--readFilesPrefix` (`-` means none), as `Parameters_readFilesInit.cpp`:
    /// a trailing comma is dropped and every mate must list the same number of
    /// files.
    pub fn build_read_files_names(&self) -> Result<Vec<Vec<PathBuf>>, String> {
        let prefix = if self.read_files_prefix == "-" {
            ""
        } else {
            self.read_files_prefix.as_str()
        };
        let mut names: Vec<Vec<PathBuf>> = Vec::with_capacity(self.read_files_in.len());
        for (imate, entry) in self.read_files_in.iter().enumerate() {
            let entry = entry.to_string_lossy();
            let mut parts: Vec<&str> = entry.split(',').collect();
            if parts.len() > 1 && parts.last().is_some_and(|p| p.is_empty()) {
                parts.pop();
            }
            if let Some(prev) = names.last()
                && prev.len() != parts.len()
            {
                // STAR's text, including its `imate-1` for the previous mate
                // (`Parameters_readFilesInit.cpp`).
                return Err(format!(
                    "EXITING: because of fatal INPUT ERROR: number of input files for mate{}={} \
                     is not equal to that for mate{}={}\n\
                     Make sure that the number of files in --readFilesIn is the same for both mates",
                    imate + 1,
                    parts.len(),
                    imate - 1,
                    prev.len()
                ));
            }
            names.push(
                parts
                    .iter()
                    .map(|f| PathBuf::from(format!("{prefix}{f}")))
                    .collect(),
            );
        }
        Ok(names)
    }

    /// The files pass 1 of `--twopassMode Basic` reads, and pass 2 reads again.
    /// A solo run aligns only the cDNA read in pass 1 (`run_pass1`).
    fn pass1_read_files(&self) -> impl Iterator<Item = &PathBuf> {
        let mates = if self.solo_enabled() {
            1
        } else {
            self.read_files_names.len()
        };
        self.read_files_names.iter().take(mates).flatten()
    }

    /// Number of read files per mate (STAR `readFilesN`); 0 when none given.
    pub fn read_files_n(&self) -> usize {
        self.read_files_names.first().map_or(0, Vec::len)
    }

    /// Files of mate `imate` (empty slice if absent).
    pub fn mate_files(&self, imate: usize) -> &[PathBuf] {
        self.read_files_names.get(imate).map_or(&[], Vec::as_slice)
    }

    /// Read group ID for each read file index (`outSAMattrRG`); empty without an
    /// RG line.
    pub fn rg_id_per_file(&self) -> Vec<String> {
        self.rg_ids().unwrap_or_default()
    }

    /// True if the user provided a non-default `--outSAMattrRGline`.
    pub fn rg_line_set(&self) -> bool {
        !self.out_sam_attr_rg_line.is_empty() && self.out_sam_attr_rg_line[0] != "-"
    }

    /// Parse `--outSAMattrRGline` into one tab-joined body per `@RG` block.
    ///
    /// Mirrors `Parameters_readFilesInit.cpp:65-82`: tokens are split on bare
    /// `,` separators, and each resulting block's first token must begin with
    /// `ID:`. An empty block (adjacent commas or a trailing comma) is an error.
    pub fn parsed_rg_lines(&self) -> Result<Vec<String>, crate::error::Error> {
        if !self.rg_line_set() {
            return Ok(Vec::new());
        }
        self.out_sam_attr_rg_line
            .split(|tok| tok == ",")
            .map(|block| {
                let first = block.first().ok_or_else(|| {
                    crate::error::Error::Parameter(
                        "--outSAMattrRGline: empty RG block".into(),
                    )
                })?;
                if !first.starts_with("ID:") {
                    return Err(crate::error::Error::Parameter(format!(
                        "--outSAMattrRGline: first field of each RG line must start with 'ID:', got '{first}'"
                    )));
                }
                Ok(block.join("\t"))
            })
            .collect()
    }

    /// STAR's per-read `outFilterMismatchNmaxTotal` (`ReadAlign_oneRead.cpp:78`):
    /// `outFilterMismatchNmax` capped by `outFilterMismatchNoverReadLmax` times the
    /// read length, both mates after clipping.
    pub fn mismatch_nmax_total(&self, read_len: usize) -> u32 {
        let by_len = (self.out_filter_mismatch_nover_read_lmax * read_len as f64) as u32;
        self.out_filter_mismatch_nmax.min(by_len)
    }

    /// Read group ID emitted on SAM records (the first RG line's `ID:` value).
    /// Returns `None` when no RG line is configured.
    pub fn primary_rg_id(&self) -> Result<Option<String>, crate::error::Error> {
        Ok(self.parsed_rg_lines()?.first().and_then(|body| {
            body.split('\t')
                .next()?
                .strip_prefix("ID:")
                .map(str::to_owned)
        }))
    }

    /// Per-file read group ID, replicated from a single RG line if needed.
    /// Returns empty vec when no RG line is set.
    pub fn rg_ids(&self) -> Result<Vec<String>, crate::error::Error> {
        let lines = self.parsed_rg_lines()?;
        if lines.is_empty() {
            return Ok(Vec::new());
        }
        let ids: Vec<String> = lines
            .iter()
            .map(|body| {
                let first = body.split('\t').next().unwrap_or("");
                first.trim_start_matches("ID:").to_string()
            })
            .collect();
        let n_files = self.read_files_n().max(1);
        if ids.len() > 1 && ids.len() != n_files {
            return Err(crate::error::Error::Parameter(format!(
                "EXITING: because of fatal INPUT ERROR: number of input read files: {} does not \
                 agree with number of read group RG entries: {}\n\
                 Make sure that the number of RG lines in --outSAMattrRGline is equal to either 1, \
                 or the number of input read files in --readFilesIn",
                n_files,
                ids.len()
            )));
        }
        if ids.len() == 1 {
            Ok(vec![ids[0].clone(); n_files])
        } else {
            Ok(ids)
        }
    }

    /// The window distance: 2^winBinNbits * winAnchorDistNbins.
    pub fn win_bin_window_dist(&self) -> u64 {
        (1u64 << self.win_bin_nbits) * self.win_anchor_dist_nbins as u64
    }

    /// Redefine window parameters based on genome size and intron/gap limits,
    /// as STAR reports doing after loading the genome (its `Log.out`).
    ///
    /// `genome_chr_bin_nbits` must already hold the index's value. Windows are not
    /// widened beyond it, including with alignIntronMax = alignMatesGapMax = 0: bins
    /// wider than the padding between contigs would mix contigs in one window.
    pub fn redefine_window_params(&mut self, n_genome: u64) {
        let intron_max = self.align_intron_max as u64;
        let gap_max = self.align_mates_gap_max as u64;
        let redefine = intron_max > 0 || gap_max > 0;

        if redefine {
            // STAR: max(max(4, alignIntronMax), alignMatesGapMax==0 ? 1000 : alignMatesGapMax)
            let max_span = std::cmp::max(
                std::cmp::max(4u64, intron_max),
                if gap_max == 0 { 1000 } else { gap_max },
            );

            // Integer divisions: --alignIntronMax 1450 gives winBinNbits=8 in STAR's
            // Log.out, where 1450/4 = 362.5 would round to 9.
            self.win_bin_nbits = (((max_span / 4) as f64).log2() + 0.5).floor() as u32;
            let genome_based = (((n_genome / 40000 + 1) as f64).log2() + 0.5).floor() as u32;
            self.win_bin_nbits = self.win_bin_nbits.max(genome_based);
        }

        self.win_bin_nbits = self.win_bin_nbits.min(self.genome_chr_bin_nbits);

        if redefine {
            let max_gap = std::cmp::max(intron_max, gap_max);
            self.win_flank_nbins = (max_gap / (1u64 << self.win_bin_nbits) + 1) as u32;
            self.win_anchor_dist_nbins = 2 * self.win_flank_nbins;
        }

        log::info!(
            "Window params: winBinNbits={}, winFlankNbins={}, winAnchorDistNbins={}, \
             max window span (2^winBinNbits)*winAnchorDistNbins={}",
            self.win_bin_nbits,
            self.win_flank_nbins,
            self.win_anchor_dist_nbins,
            self.win_bin_window_dist()
        );
    }

    /// Parse and validate parameter combinations.
    pub fn parse() -> Self {
        Self::parse_from(std::env::args_os())
    }

    /// Parse and validate parameter combinations from args.
    pub fn parse_from<T: Into<std::ffi::OsString> + Clone>(
        args: impl IntoIterator<Item = T>,
    ) -> Self {
        Self::try_parse_from(args).unwrap_or_else(|e| {
            // Tests panic with the message instead of exiting the process.
            #[cfg(test)]
            panic!("{e}");
            #[cfg(not(test))]
            e.format(&mut <Self as clap::CommandFactory>::command())
                .exit();
        })
    }

    /// Parse and validate parameter combinations.
    pub fn try_parse() -> Result<Self, clap::Error> {
        Self::try_parse_from(std::env::args_os())
    }

    /// Parse and validate parameter combinations from args.
    pub fn try_parse_from<T: Into<std::ffi::OsString> + Clone>(
        args: impl IntoIterator<Item = T>,
    ) -> Result<Self, clap::Error> {
        use clap::error::ErrorKind;

        let args: Vec<_> = args.into_iter().map(Into::into).collect();

        let mut command = <Self as clap::CommandFactory>::command();
        let expanded = expand_parameters_files(&args, &command)?;
        // After the join, so the words of `--readFilesCommand` are one value.
        let (expanded, dropped) = drop_extra_values(&join_read_files_command(&expanded), &command);
        for (name, extra) in &dropped {
            log::warn!(
                "--{name} takes fewer values than were given; ignoring {} as STAR does",
                extra.join(" ")
            );
        }
        let matches = command.clone().get_matches_from(expanded);
        let mut params = <Self as clap::FromArgMatches>::from_arg_matches(&matches)?;

        // A first value of `-` means no command, whatever follows it
        // (`Parameters_readFilesInit.cpp`).
        params
            .read_files_command
            .take_if(|c| c == "-" || c.starts_with("-   "));

        params.star_command_line = Some(
            args.iter()
                .enumerate()
                .map(|(i, a)| {
                    let a = a.to_string_lossy();
                    if i > 0 && !a.starts_with("--") && a.contains([' ', '\t']) {
                        format!("\"{a}\"")
                    } else {
                        a.into_owned()
                    }
                })
                .collect::<Vec<_>>()
                .join(" "),
        );
        params.command_line = {
            let args: Vec<_> = args.iter().map(|s| s.to_string_lossy()).collect();
            shlex::try_join(args.iter().map(AsRef::as_ref)).ok()
        };

        // The run mode itself must be one this build knows: an unrecognised
        // one would otherwise fall through to alignReads and silently do
        // something the user did not ask for.
        if let Some(mode) = params.run_mode_in.first()
            && mode.parse::<RunMode>().is_err()
        {
            return Err(command.error(
                ErrorKind::InvalidValue,
                mode.parse::<RunMode>().unwrap_err(),
            ));
        }

        // `--runMode soloCellFiltering <raw dir> <output prefix>`.
        if params.run_mode() == RunMode::SoloCellFiltering && params.run_mode_in.len() < 3 {
            return Err(command.error(
                ErrorKind::WrongNumberOfValues,
                "--runMode soloCellFiltering needs the raw count-matrix directory and the \
                 output prefix: --runMode soloCellFiltering /path/to/raw/ /path/to/out/prefix",
            ));
        }

        // genomeGenerate requires FASTA files
        if params.run_mode() == RunMode::GenomeGenerate && params.genome_fasta_files.is_empty() {
            return Err(command.error(
                ErrorKind::MissingRequiredArgument,
                "--genomeFastaFiles is required when --runMode genomeGenerate",
            ));
        }

        // Sparse suffix array stride must be >= 1 (1 = dense, STAR default).
        if params.genome_sa_sparse_d == 0 {
            return Err(command.error(
                ErrorKind::ValueValidation,
                "--genomeSAsparseD must be >= 1 (1 = dense suffix array)",
            ));
        }

        // alignReads requires read files — except SmartSeq, which gets its reads
        // from --readFilesManifest instead.
        if params.run_mode() == RunMode::AlignReads
            && params.read_files_in.is_empty()
            && params.solo_type != SoloType::SmartSeq
            && params.deg_norm_coverage_files.is_empty()
        {
            return Err(command.error(
                ErrorKind::MissingRequiredArgument,
                "--readFilesIn is required when --runMode alignReads",
            ));
        }

        // A third read file only means anything to a solo run, where it is the
        // barcode read (`Parameters.cpp:831-836`).
        if params.read_files_in.len() > 2 && !params.solo_enabled() {
            return Err(command.error(
                ErrorKind::InvalidValue,
                format!(
                    "EXITING: because of fatal input ERROR: number of read mates files > 2: {}\n\
                     SOLUTION:specify only one or two files in the --readFilesIn option. If file \
                     names contain spaces, use quotes: \"file name\"",
                    params.read_files_in.len()
                ),
            ));
        }

        // --genomeTransformType: Haploid and Diploid are implemented. Both require
        // a VCF, and are incompatible with a GTF (STAR itself doesn't combine
        // genomeTransform with sjdb annotation at genomeGenerate).
        if !params.genome_transform_type.eq_ignore_ascii_case("None") {
            if !params.genome_transform_type.eq_ignore_ascii_case("Haploid")
                && !params.genome_transform_type.eq_ignore_ascii_case("Diploid")
            {
                return Err(command.error(
                    ErrorKind::InvalidValue,
                    "--genomeTransformType must be None, Haploid, or Diploid",
                ));
            }
            if params.genome_transform_vcf.is_none() {
                return Err(command.error(
                    ErrorKind::MissingRequiredArgument,
                    "--genomeTransformType Haploid/Diploid requires --genomeTransformVCF",
                ));
            }
            if params.sjdb_gtf_file.is_some() {
                return Err(command.error(
                    ErrorKind::InvalidValue,
                    "--genomeTransformType is incompatible with --sjdbGTFfile",
                ));
            }
        }

        // inputAlignmentsFromBAM: only --bamRemoveDuplicatesType is implemented so far
        if params.run_mode() == RunMode::InputAlignmentsFromBAM {
            let dedup = params.bam_remove_duplicates_type.as_str();
            if dedup == "-" {
                return Err(command.error(
                    ErrorKind::MissingRequiredArgument,
                    "--runMode inputAlignmentsFromBAM requires --bamRemoveDuplicatesType \
                     (UniqueIdentical or UniqueIdenticalNotMulti)",
                ));
            }
            if !dedup.eq_ignore_ascii_case("UniqueIdentical")
                && !dedup.eq_ignore_ascii_case("UniqueIdenticalNotMulti")
            {
                return Err(command.error(
                    ErrorKind::InvalidValue,
                    format!(
                        "unknown --bamRemoveDuplicatesType {dedup}; expected UniqueIdentical or \
                         UniqueIdenticalNotMulti"
                    ),
                ));
            }
        }

        // liftOver requires a chain file and a GTF to lift
        if params.run_mode() == RunMode::LiftOver {
            if params.genome_chain_files.is_empty() {
                return Err(command.error(
                    ErrorKind::MissingRequiredArgument,
                    "--genomeChainFiles is required when --runMode liftOver",
                ));
            }
            if params.sjdb_gtf_file.is_none() {
                return Err(command.error(
                    ErrorKind::MissingRequiredArgument,
                    "--sjdbGTFfile is required when --runMode liftOver",
                ));
            }
        }

        // --degNormCoverageFiles runs the DegNorm merge of per-sample
        // GeneCoverage files instead of an alignment. A degradation index is
        // defined across samples, so one file is never enough.
        if !params.deg_norm_coverage_files.is_empty() {
            if params.deg_norm_coverage_files.len() < 2 {
                return Err(command.error(
                    ErrorKind::MissingRequiredArgument,
                    "--degNormCoverageFiles needs at least 2 files (one per sample); \
                     a degradation index is defined across samples, not within one",
                ));
            }
            if params.run_mode() != RunMode::AlignReads || !params.read_files_in.is_empty() {
                return Err(command.error(
                    ErrorKind::ArgumentConflict,
                    "--degNormCoverageFiles runs the DegNorm merge on its own; \
                     it cannot be combined with --runMode or --readFilesIn",
                ));
            }
        }

        // --outWigType at alignReads: only `bedGraph` (stranded, full-length) is
        // implemented. `wiggle`, `--outWigStrand Unstranded`, and the 2nd word
        // (`read1_5p`/`read2`) are STAR features of `--runMode
        // inputAlignmentsFromBAM`, which rustar-aligner doesn't have; reject them
        // loudly rather than silently emitting bedGraph / stranded / full-length
        // tracks instead.
        if params
            .out_wig_type
            .iter()
            .any(|t| !t.eq_ignore_ascii_case("None"))
        {
            if params
                .out_wig_type
                .iter()
                .any(|t| t.eq_ignore_ascii_case("wiggle"))
            {
                return Err(command.error(
                    ErrorKind::InvalidValue,
                    "--outWigType wiggle is not implemented; use --outWigType bedGraph",
                ));
            }
            if params.out_wig_strand.eq_ignore_ascii_case("Unstranded") {
                return Err(command.error(
                    ErrorKind::InvalidValue,
                    "--outWigStrand Unstranded is not implemented; use --outWigStrand Stranded",
                ));
            }
            if params.out_wig_type.len() > 1 {
                return Err(command.error(
                    ErrorKind::InvalidValue,
                    "the --outWigType 2nd word (read1_5p / read2) is not implemented; omit it",
                ));
            }
            // STAR `Parameters.cpp:685`: the signal is read from the sorted BAM.
            if params.run_mode() == RunMode::AlignReads && !params.bam_sorted_output() {
                return Err(command.error(
                    ErrorKind::ArgumentConflict,
                    "EXITING because of fatal PARAMETER error: generating signal with \
                     --outWigType requires sorted BAM\n\
                     SOLUTION: re-run with --outSAMtype BAM SortedByCoordinate, or, \
                     if you also need unsorted BAM, with --outSAMtype BAM SortedByCoordinate \
                     Unsorted",
                ));
            }
        }

        // --chimOutType (`ParametersChimeric_initialize.cpp`): unknown values are
        // fatal. SeparateSAMold is a STAR value this build does not write, so it
        // is refused rather than silently ignored.
        if params.chim_segment_min > 0 {
            for t in &params.chim_out_type {
                match t.as_str() {
                    "Junctions" | "WithinBAM" | "HardClip" | "SoftClip" => {}
                    "SeparateSAMold" => {
                        return Err(command.error(
                            ErrorKind::InvalidValue,
                            "--chimOutType SeparateSAMold is not supported; use Junctions and/or WithinBAM",
                        ));
                    }
                    other => {
                        return Err(command.error(
                            ErrorKind::InvalidValue,
                            format!(
                                "unknown --chimOutType value '{other}'; allowed: Junctions, \
                                 WithinBAM, HardClip, SoftClip"
                            ),
                        ));
                    }
                }
            }
            if params.chim_out_within_bam() && params.out_sam_type.format != OutSamFormat::Bam {
                // WithinBAM needs BAM output (`:76-81`).
                return Err(command.error(
                    ErrorKind::InvalidValue,
                    "--chimOutType WithinBAM requires BAM output: use --outSAMtype BAM Unsorted \
                     or SortedByCoordinate",
                ));
            }
        }

        // Unknown --quantMode values are fatal, as in STAR
        // (`Parameters.cpp:898-936`: "unrecognized option in --quantMode"); a
        // leading "-" means none.
        if params.quant_mode.first().is_some_and(|m| m != "-")
            && let Some(bad) = params
                .quant_mode
                .iter()
                .find(|m| !matches!(m.as_str(), "TranscriptomeSAM" | "GeneCounts"))
        {
            return Err(command.error(
                ErrorKind::InvalidValue,
                format!(
                    "unrecognized --quantMode value '{bad}'; allowed: TranscriptomeSAM, \
                     GeneCounts, or -"
                ),
            ));
        }

        // quantMode GeneCounts (and --quantGeneCoverage) need a gene model:
        // --sjdbGTFfile here, or the annotation tables of a GTF-built index
        // (checked when the index is loaded, as STAR's Transcriptome
        // constructor does).

        // Split every --readFilesIn entry on commas (STAR `readFilesNames`) and
        // prepend --readFilesPrefix to each file name (plain string concatenation,
        // Parameters_readFilesInit.cpp).
        match params.build_read_files_names() {
            Ok(names) => params.read_files_names = names,
            Err(e) => return Err(command.error(ErrorKind::InvalidValue, e)),
        }

        // Pass 1 would consume a stream and pass 2 would find it empty or block
        // on it forever, so refuse before anything is read (DIVERGENCE.md 4.6).
        if params.twopass_mode == TwopassMode::Basic
            && let Some(stream) = params.pass1_read_files().find(|p| is_read_once(p))
        {
            return Err(command.error(
                ErrorKind::InvalidValue,
                format!(
                    "EXITING because of fatal PARAMETER error: --twopassMode Basic reads the \
                     input twice, but {} is a stream, which can only be read once\n\
                     SOLUTION: save the reads to a regular file first, or use --twopassMode None",
                    stream.display()
                ),
            ));
        }

        // --clipAdapterType, as `ParametersClip_initialize.cpp:11-30`.
        if !matches!(params.clip_adapter_type.as_str(), "Hamming" | "CellRanger4") {
            return Err(command.error(
                ErrorKind::InvalidValue,
                format!(
                    "EXITING because of fatal PARAMETER error: --clipAdapterType = {} is not a \
                     valid option\nSOLUTION: use valid --clipAdapterType options: Hamming OR \
                     CellRanger4",
                    params.clip_adapter_type
                ),
            ));
        }
        if params.clip_adapter_type == "CellRanger4" {
            if params.clip3p_adapter_seq.iter().any(|a| a != "-") {
                return Err(command.error(
                    ErrorKind::ArgumentConflict,
                    "EXITING because of fatal PARAMETER error: --clipAdapterType CellRanger4 uses \
                     fixed sequences for 3' polyA adapters.\nSOLUTION: Do not use \
                     --clip5pAdapter* options.",
                ));
            }
            // CellRanger4 sets one 5' adapter (the TSO), so STAR's per-mate count
            // check fails for two mates (`ParametersClip_initialize.cpp:56-61`).
            // A separate barcode read is the last file and not a mate
            // (`ParametersSolo.cpp:130`).
            let n_files = params.read_files_in.len();
            let read_nmates = if params.solo_enabled() && params.solo_barcode_mate == 0 {
                n_files.saturating_sub(1).max(1)
            } else {
                n_files
            };
            if read_nmates == 2 {
                return Err(command.error(
                    ErrorKind::ArgumentConflict,
                    "EXITING because of fatal PARAMETER error: --clip5pAdapterSeq has to contain 2 \
                     values to match the number of mates.\nSOLUTION: specify 2values in \
                     --clip5pAdapterSeq , for no clipping use -",
                ));
            }
        }

        // Read group: `RG` in outSAMattributes without an RG line is a fatal
        // error (STAR: Parameters_samAttributes.cpp:206). STAR's "All" preset
        // does NOT include RG, so only match a literal user-supplied RG flag.
        if params.out_sam_attributes.contains(SamAttributes::RG) && !params.rg_line_set() {
            return Err(command.error(
                ErrorKind::MissingRequiredArgument,
                "--outSAMattributes contains RG tag, but --outSAMattrRGline is not set",
            ));
        }
        params
            .rg_ids()
            .map_err(|e| command.error(ErrorKind::InvalidValue, e))?;

        // Fold runtime-derived bits into out_sam_attributes so writers can read
        // it directly without re-computing. Mirrors STAR Parameters_samAttributes.cpp.
        if params.rg_line_set() {
            params.out_sam_attributes |= SamAttributes::RG;
        }
        // Parameters_samAttributes.cpp: an explicit XS turns on
        // --outSAMstrandField intronMotif (which also drops spliced
        // alignments with an undefined strand); intronMotif appends XS when it
        // is not listed.
        if params.out_sam_attributes.contains(SamAttributes::XS) {
            if params.out_sam_strand_field != "intronMotif" {
                log::info!(
                    "--outSAMattributes contains XS, therefore rustar-aligner will use --outSAMstrandField intronMotif"
                );
                params.out_sam_strand_field = "intronMotif".into();
            }
        } else if params.out_sam_strand_field == "intronMotif" {
            log::info!(
                "--outSAMstrandField=intronMotif, therefore rustar-aligner will output XS attribute"
            );
            params.out_sam_attributes |= SamAttributes::XS;
        }

        // --alignEndsType: reject unknown/unimplemented values up front.
        if let Err(msg) = params.align_ends_type.parse::<AlignEndsType>() {
            return Err(command.error(ErrorKind::InvalidValue, msg));
        }

        // --outSAMorder: rustar-aligner always preserves input order, so both STAR
        // values are accepted and behave identically. Reject anything else.
        if params.out_sam_order != "Paired" && params.out_sam_order != "PairedKeepInputOrder" {
            return Err(command.error(
                ErrorKind::InvalidValue,
                format!(
                    "unknown --outSAMorder '{}'; expected 'Paired' or 'PairedKeepInputOrder'",
                    params.out_sam_order
                ),
            ));
        }

        // quantMode TranscriptomeSAM requires transcript annotations —
        // either via --sjdbGTFfile or pre-generated transcriptInfo.tab
        // et al in --genomeDir (persisted at genomeGenerate time). At
        // validation time we can only enforce the genomeGenerate rule;
        // for alignReads, GenomeIndex::load checks for the on-disk files
        // and surfaces a clear error if neither source is available.
        if params.run_mode() == RunMode::GenomeGenerate
            && params.quant_transcriptome_sam()
            && params.sjdb_gtf_file.is_none()
        {
            return Err(command.error(
                ErrorKind::MissingRequiredArgument,
                "--quantMode TranscriptomeSAM requires --sjdbGTFfile at genomeGenerate",
            ));
        }

        for (flag, value) in [
            ("--quantGeneSplicing", &params.quant_gene_splicing),
            ("--outSAMsplicingStatus", &params.out_sam_splicing_status),
            ("--quantGeneCoverage", &params.quant_gene_coverage),
            ("--soloCellRangerSummary", &params.solo_cellranger_summary),
        ] {
            if !matches!(value.as_str(), "Yes" | "No") {
                return Err(command.error(
                    ErrorKind::InvalidValue,
                    format!("{flag} must be Yes or No, got '{value}'"),
                ));
            }
        }

        // --quantTranscriptomeUnspliced* only make sense with TranscriptomeSAM.
        if !matches!(
            params.quant_transcriptome_unspliced_fasta.as_str(),
            "Yes" | "No"
        ) {
            return Err(command.error(
                ErrorKind::InvalidValue,
                "--quantTranscriptomeUnsplicedFasta must be Yes or No",
            ));
        }
        if params.quant_transcriptome_unspliced
            != crate::quant::transcriptome::QuantTranscriptomeUnspliced::None
            && !params.quant_transcriptome_sam()
        {
            return Err(command.error(
                ErrorKind::MissingRequiredArgument,
                "--quantTranscriptomeUnspliced requires --quantMode TranscriptomeSAM",
            ));
        }

        // Validate --outSAMmode.
        if !matches!(params.out_sam_mode.as_str(), "Full" | "NoQS" | "None") {
            return Err(command.error(
                ErrorKind::InvalidValue,
                format!(
                    "unknown --outSAMmode '{}'; expected Full, NoQS, or None",
                    params.out_sam_mode
                ),
            ));
        }
        // Validate --outSJtype.
        if !matches!(params.out_sj_type.as_str(), "Standard" | "None") {
            return Err(command.error(
                ErrorKind::InvalidValue,
                format!(
                    "unknown --outSJtype '{}'; expected Standard or None",
                    params.out_sj_type
                ),
            ));
        }
        // Validate --outSJfilterReads.
        if !matches!(params.out_sj_filter_reads.as_str(), "All" | "Unique") {
            return Err(command.error(
                ErrorKind::InvalidValue,
                format!(
                    "unknown --outSJfilterReads '{}'; expected All or Unique",
                    params.out_sj_filter_reads
                ),
            ));
        }
        // Validate --readQualityScoreBase.
        if !matches!(params.read_quality_score_base, 0 | 33 | 64) {
            return Err(command.error(
                ErrorKind::InvalidValue,
                format!(
                    "unsupported --readQualityScoreBase {}; expected 33 or 64",
                    params.read_quality_score_base
                ),
            ));
        }
        // --outSAMfilter: the added-reference modes require inserting
        // --genomeFastaFiles references at alignment time, which this aligner
        // does not do. Reject them loudly rather than accept and ignore.
        for f in &params.out_sam_filter {
            if f.as_str() != "None" {
                return Err(command.error(
                    ErrorKind::InvalidValue,
                    format!(
                        "--outSAMfilter {f} is not supported: it requires inserting \
                         --genomeFastaFiles references at alignment time"
                    ),
                ));
            }
        }
        // --readFilesType: only Fastx is supported. Reading pre-aligned SAM
        // input is separate work; refuse rather than silently treating a SAM
        // file as FASTQ.
        {
            let kind = params
                .read_files_type
                .first()
                .map_or("Fastx", String::as_str);
            if kind != "Fastx" {
                return Err(command.error(
                    ErrorKind::InvalidValue,
                    format!("--readFilesType {kind} is not supported; expected Fastx"),
                ));
            }
        }
        // Validate --chimFilter.
        for f in &params.chim_filter {
            if !matches!(f.as_str(), "banGenomicN" | "None") {
                return Err(command.error(
                    ErrorKind::InvalidValue,
                    format!("unknown --chimFilter '{f}'; expected banGenomicN or None"),
                ));
            }
        }

        // --soloCBtype: only 2-bit packed ACGT barcodes are supported. `String`
        // needs a different whitelist representation entirely, so refuse rather
        // than silently pack a non-ACGT barcode into nonsense.
        if params.solo_cb_type != "Sequence" {
            return Err(command.error(
                ErrorKind::InvalidValue,
                format!(
                    "--soloCBtype {} is not supported; expected Sequence",
                    params.solo_cb_type
                ),
            ));
        }

        // ── STARsolo validation ─────────────────────────────────────────
        if params.run_mode() == RunMode::AlignReads && params.solo_enabled() {
            // CB_UMI_Complex needs one CB position + whitelist per segment.
            if params.solo_type == SoloType::CbUmiComplex {
                if params.solo_cb_position.is_empty() {
                    return Err(command.error(
                        ErrorKind::MissingRequiredArgument,
                        "--soloType CB_UMI_Complex requires --soloCBposition (one per CB segment)",
                    ));
                }
                if params.solo_cb_whitelist.len() != params.solo_cb_position.len() {
                    return Err(command.error(
                        ErrorKind::InvalidValue,
                        format!(
                            "--soloType CB_UMI_Complex: {} --soloCBposition segments but {} --soloCBwhitelist files (must match)",
                            params.solo_cb_position.len(),
                            params.solo_cb_whitelist.len()
                        ),
                    ));
                }
            }
            // SmartSeq is plate-based (one library per manifest cell, no barcodes).
            if params.solo_type == SoloType::SmartSeq && params.read_files_manifest.is_none() {
                return Err(command.error(
                    ErrorKind::MissingRequiredArgument,
                    "--soloType SmartSeq requires --readFilesManifest (a TSV of read1<TAB>read2<TAB>cellID per cell)",
                ));
            }
            // Barcode-read chemistries take `cDNA_read [cDNA_read2] barcode_read`:
            // two files single-end, three when the cDNA is paired-end.
            // `--soloBarcodeMate 1` is the exception (barcode on mate 1, two cDNA
            // files, no barcode file), handled below.
            if matches!(
                params.solo_type,
                SoloType::CbUmiSimple | SoloType::CbUmiComplex | SoloType::CbSamTagOut
            ) && params.solo_barcode_mate == 0
                && !matches!(params.read_files_in.len(), 2 | 3)
            {
                // `ParametersSolo.cpp:125-129`; more than three files is refused
                // by the argument parser.
                return Err(command.error(
                    ErrorKind::InvalidValue,
                    "EXITING because of fatal PARAMETERS error: --soloType (except SmartSeq) with \
                     --soloBarcodeMate 0 (default) require 2 reads or 3 reads, where the last read \
                     is the barcode read.\n\
                     SOLUTION: if barcode is in a separate mate, specify it as the last file in \
                     --readFilesIn. If barcode sequence is a part of one of the mates, specify that \
                     mate with --soloBarcodeMate 1 (or 2 or 3)",
                ));
            }
            // soloBarcodeMate: 0 (separate barcode read) or 1 (barcode on mate 1,
            // 5' paired-end). Mate 2 is not yet supported.
            match params.solo_barcode_mate {
                0 => {}
                1 => {
                    if params.solo_type != SoloType::CbUmiSimple {
                        return Err(command.error(
                            ErrorKind::InvalidValue,
                            "--soloBarcodeMate 1 is only supported with --soloType CB_UMI_Simple",
                        ));
                    }
                    if params.read_files_in.len() != 2 {
                        return Err(command.error(
                            ErrorKind::InvalidValue,
                            format!(
                                "--soloBarcodeMate 1 requires exactly two --readFilesIn cDNA mate files; got {}",
                                params.read_files_in.len()
                            ),
                        ));
                    }
                    // The barcode region of that mate is not cDNA, and nothing
                    // else says how many bases it spans, so STAR refuses the
                    // run unless the mate is clipped
                    // (`ParametersSolo.cpp:145-150`). Without this the CB+UMI
                    // prefix is aligned as if it were sequence: 28 bases of it
                    // for 10x v3, with no error anywhere in the run.
                    let mate = 0; // --soloBarcodeMate 1 is mate 1
                    if params.clip5p(mate) == 0 && params.clip3p(mate) == 0 {
                        return Err(command.error(
                            ErrorKind::InvalidValue,
                            "--soloBarcodeMate 1 puts the barcode inside mate 1, which requires \
                             clipping the barcode off that mate\n\
                             SOLUTION: clip it from 5' and/or 3' with --clip5pNbases and/or \
                             --clip3pNbases; give a value per mate, using 0 for no clipping",
                        ));
                    }
                }
                other => {
                    return Err(command.error(
                        ErrorKind::InvalidValue,
                        format!(
                            "--soloBarcodeMate {other} not supported (only 0 = separate barcode read, or 1 = barcode on mate 1)"
                        ),
                    ));
                }
            }
            // Gene / GeneFull / SJ / Velocyto / Transcript3p are implemented.
            for f in &params.solo_features {
                if !matches!(f.as_str(), "SJ" | "Velocyto" | "Transcript3p")
                    && f.parse::<crate::solo::SoloFeature>().is_err()
                {
                    return Err(command.error(
                        ErrorKind::InvalidValue,
                        format!(
                            "unsupported --soloFeatures '{f}'; supported: Gene, GeneFull, SJ, Velocyto, Transcript3p"
                        ),
                    ));
                }
            }
            let velocyto = params.solo_features.iter().any(|f| f == "Velocyto");
            if velocyto && params.solo_type == SoloType::SmartSeq {
                // `ParametersSolo.cpp:238-241`.
                return Err(command.error(
                    ErrorKind::InvalidValue,
                    "EXITING because of fatal PARAMETERS error: --soloFeatures Velocyto is \
                     presently not compatible with --soloType SmartSeq .\n\
                     SOLUTION: re-run without --soloFeatures Velocyto .",
                ));
            }
            // Velocyto takes its cells and UMIs from the Gene feature's readInfo
            // (`SoloFeature_countVelocyto.cpp:33-34`). STAR does not check that
            // Gene is listed and crashes without it; refused here instead.
            if velocyto && !params.solo_features.iter().any(|f| f == "Gene") {
                return Err(command.error(
                    ErrorKind::InvalidValue,
                    "--soloFeatures Velocyto requires Gene in --soloFeatures: Velocyto takes \
                     its cells and UMIs from the Gene feature (STAR crashes without it)",
                ));
            }
            // In STAR's order: the whitelist match type (`init_CBmatchWL`,
            // `ParametersSolo.cpp:672-683`), then CB/UB (`:403-435`), then the
            // multimappers (`:478-484`). STAR's default match type, 1MM_multi,
            // is refused here, so `CB_samTagOut` always needs Exact or 1MM.
            if params.solo_type == SoloType::CbSamTagOut
                && !matches!(params.solo_cb_match_wl_type.as_str(), "Exact" | "1MM")
            {
                return Err(command.error(
                    ErrorKind::InvalidValue,
                    format!(
                        "EXITING because of fatal PARAMETERS error: --soloCBmatchWLtype {} \
                         does not work with --soloType CB_samTagOut\n\
                         SOLUTION: use allowed option: use --soloCBmatchWLtype Exact (exact \
                         matches only) OR 1MM (one match with 1 mismatched base)",
                        params.solo_cb_match_wl_type
                    ),
                ));
            }
            // CB / UB SAM tags (ParametersSolo.cpp:403-435). `CB_samTagOut`
            // corrects the barcode as the read is processed, so it needs neither
            // a sorted BAM nor a gene feature, but it has no UMI collapsing,
            // hence no UB.
            let cb_ub = params
                .out_sam_attributes
                .intersects(SamAttributes::CB | SamAttributes::UB);
            if params.solo_type == SoloType::CbSamTagOut {
                if params.out_sam_attributes.contains(SamAttributes::UB) {
                    return Err(command.error(
                        ErrorKind::InvalidValue,
                        "EXITING because of fatal PARAMETERS error: UB attribute (corrected UMI) \
                         in --outSAMattributes cannot be used with --soloType CB_samTagOut \n\
                         SOLUTION: instead, use UR (uncorrected UMI) in --outSAMattributes",
                    ));
                }
            } else if cb_ub {
                if !params.bam_sorted_output() {
                    return Err(command.error(
                        ErrorKind::InvalidValue,
                        "EXITING because of fatal PARAMETERS error: CB and/or UB attributes in \
                         --outSAMattributes can only be output in the sorted BAM file.\n\
                         SOLUTION: re-run STAR with --outSAMtype BAM SortedByCoordinate ...",
                    ));
                }
                // STAR fills readInfo from the FIRST feature on the --soloFeatures
                // list, which therefore has to be a gene-level one.
                let first_feature = params.solo_features.first().map(String::as_str);
                if !matches!(
                    first_feature,
                    Some("Gene" | "GeneFull" | "GeneFull_Ex50pAS" | "GeneFull_ExonOverIntron")
                ) {
                    return Err(command.error(
                        ErrorKind::InvalidValue,
                        "EXITING because of fatal PARAMETERS error: CB and/or UB attributes in \
                         --outSAMattributes require --soloFeatures Gene OR/AND GeneFull OR/AND \
                         GeneFull_Ex50pAS.\n\
                         SOLUTION: re-run STAR adding Gene AND/OR GeneFull OR/AND GeneFull_Ex50pAS \
                         OR/AND GeneFull_ExonOverIntron to --soloFeatures",
                    ));
                }
            }
            // `CB_samTagOut` has no counting to spread multi-gene reads over
            // (`ParametersSolo.cpp:480-483`).
            if params.solo_type == SoloType::CbSamTagOut
                && params.solo_multi_mappers.iter().any(|m| m != "Unique")
            {
                return Err(command.error(
                    ErrorKind::InvalidValue,
                    "EXITING because of fatal PARAMETERS error: multimapping options do not \
                     work for --soloType CB_samTagOut\n\
                     SOLUTION: use default option --soloMultiMappers Unique",
                ));
            }
            // soloMultiMappers values.
            for m in &params.solo_multi_mappers {
                if !matches!(
                    m.as_str(),
                    "Unique" | "Uniform" | "Rescue" | "PropUnique" | "EM"
                ) {
                    return Err(command.error(
                        ErrorKind::InvalidValue,
                        format!(
                            "unsupported --soloMultiMappers '{m}'; expected Unique, Uniform, Rescue, PropUnique, or EM"
                        ),
                    ));
                }
            }
            // Gene-level features need a gene model (SJ does not), from
            // --sjdbGTFfile or the index tables; checked when the index is loaded.
            // `CB_samTagOut` counts nothing (`Solo.cpp:13`: no SoloFeature is
            // even constructed), so it needs no gene model.
            // CB length / UMI length sanity.
            if params.solo_type == SoloType::CbUmiSimple
                && (params.solo_cb_len == 0 || params.solo_umi_len == 0)
            {
                return Err(command.error(
                    ErrorKind::InvalidValue,
                    "--soloCBlen and --soloUMIlen must be > 0 for soloType CB_UMI_Simple",
                ));
            }
            // Cell barcode cannot exceed a u64 packing (32 bases).
            if params.solo_cb_len as usize > crate::solo::whitelist::CB_LEN_MAX {
                return Err(command.error(
                    ErrorKind::InvalidValue,
                    format!(
                        "--soloCBlen {} exceeds the maximum of {}",
                        params.solo_cb_len,
                        crate::solo::whitelist::CB_LEN_MAX
                    ),
                ));
            }
            // Validate --soloCBmatchWLtype.
            if params
                .solo_cb_match_wl_type
                .parse::<crate::solo::whitelist::CbMatchType>()
                .is_err()
            {
                return Err(command.error(
                    ErrorKind::InvalidValue,
                    format!(
                        "unknown --soloCBmatchWLtype '{}'; expected Exact, 1MM, 1MM_multi, 1MM_multi_pseudocounts, or 1MM_multi_Nbase_pseudocounts",
                        params.solo_cb_match_wl_type
                    ),
                ));
            }
            // Validate --soloUMIdedup (each method string).
            for m in &params.solo_umi_dedup {
                if m.parse::<crate::solo::UmiDedup>().is_err() {
                    return Err(command.error(
                        ErrorKind::InvalidValue,
                        format!(
                            "unknown --soloUMIdedup '{m}'; expected Exact, NoDedup, 1MM_All, 1MM_Directional, or 1MM_Directional_UMItools"
                        ),
                    ));
                }
            }
            // Validate --soloUMIfiltering (each method string).
            for f in &params.solo_umi_filtering {
                if f.parse::<crate::solo::UmiFiltering>().is_err() {
                    return Err(command.error(
                        ErrorKind::InvalidValue,
                        format!(
                            "unknown --soloUMIfiltering '{f}'; expected -, None, MultiGeneUMI, MultiGeneUMI_CR, or MultiGeneUMI_All"
                        ),
                    ));
                }
            }
            // STAR refuses `MultiGeneUMI_CR` unless the dedup is exactly
            // `1MM_CR` — one value, that value (`ParametersSolo.cpp:463-468`).
            // The rule exists because the filter decides ownership from the
            // corrected-UMI map, which only the CellRanger dedup builds.
            if params
                .solo_umi_filtering
                .iter()
                .any(|f| f == "MultiGeneUMI_CR")
                && (params.solo_umi_dedup.len() > 1
                    || params.solo_umi_dedup.first().map(String::as_str) != Some("1MM_CR"))
            {
                return Err(command.error(
                    ErrorKind::InvalidValue,
                    "--soloUMIfiltering MultiGeneUMI_CR only works with --soloUMIdedup 1MM_CR\n\
                     SOLUTION: rerun with --soloUMIfiltering MultiGeneUMI_CR --soloUMIdedup 1MM_CR",
                ));
            }
            // --soloCellReadStats: STAR takes `None` or `Standard` (`ParametersSolo.cpp:441-453`).
            if !matches!(params.solo_cell_read_stats.as_str(), "Standard" | "None") {
                return Err(command.error(
                    ErrorKind::InvalidValue,
                    format!(
                        "unrecognized option in --soloCellReadStats={}\n\
                         SOLUTION: use allowed options: None OR Standard",
                        params.solo_cell_read_stats
                    ),
                ));
            }
            // Transcript3p quantifies per cluster, so it needs the clustering.
            if params.solo_features.iter().any(|f| f == "Transcript3p")
                && params.solo_cluster_cb_file.is_none()
            {
                return Err(command.error(
                    ErrorKind::MissingRequiredArgument,
                    "--soloFeatures Transcript3p requires --soloClusterCBfile: the EM runs \
                     per cluster of cells, since one cell has too few UMIs to resolve isoforms",
                ));
            }
            // Validate --soloStrand.
            if params
                .solo_strand
                .parse::<crate::solo::SoloStrand>()
                .is_err()
            {
                return Err(command.error(
                    ErrorKind::InvalidValue,
                    format!(
                        "unknown --soloStrand '{}'; expected Forward, Reverse, or Unstranded",
                        params.solo_strand
                    ),
                ));
            }
            // A whitelist is required for any correction beyond None (SmartSeq
            // has no cell barcodes at all, so the rule does not apply).
            if params.solo_type != SoloType::SmartSeq
                && params.solo_cb_whitelist_none()
                && params.solo_cb_match_wl_type != "Exact"
            {
                return Err(command.error(
                    ErrorKind::InvalidValue,
                    "--soloCBwhitelist None requires --soloCBmatchWLtype Exact (no correction possible without a whitelist)",
                ));
            }
        }

        // WASP SAMtag mode requires a VCF of heterozygous SNVs; fold the vW bit
        // into out_sam_attributes so the writer emits it (vA/vG stay opt-in).
        if params.wasp_output_mode == WaspOutputMode::SAMtag {
            if params.var_vcf_file.is_none() {
                return Err(command.error(
                    ErrorKind::MissingRequiredArgument,
                    "--waspOutputMode SAMtag requires --varVCFfile",
                ));
            }
            // `Parameters.cpp:882-887`.
            if params.out_sam_type.format != OutSamFormat::Bam {
                return Err(command.error(
                    ErrorKind::InvalidValue,
                    "--waspOutputMode requires output to BAM file: re-run with \
                     --outSAMtype BAM ...",
                ));
            }
            params.out_sam_attributes |= SamAttributes::VW;
        }

        // `Parameters_samAttributes.cpp:187-199`: vA/vG need the VCF, vW the WASP mode.
        if params.var_vcf_file.is_none()
            && params
                .out_sam_attributes
                .intersects(SamAttributes::VA | SamAttributes::VG)
        {
            return Err(command.error(
                ErrorKind::MissingRequiredArgument,
                "--outSAMattributes contains vA and/or vG tag(s), but --varVCFfile is not set",
            ));
        }
        if params.wasp_output_mode != WaspOutputMode::SAMtag
            && params.out_sam_attributes.contains(SamAttributes::VW)
        {
            return Err(command.error(
                ErrorKind::MissingRequiredArgument,
                "--outSAMattributes contains vW tag, but --waspOutputMode is not set",
            ));
        }

        // STAR's samAttrRequiresBAM (`Parameters_samAttributes.cpp:225-242,251-259`):
        // these tags exist only in BAM output, checked in STAR's order.
        if params.run_mode() == RunMode::AlignReads
            && params.out_sam_type.format != OutSamFormat::Bam
        {
            // `sF` is tested through the `sS` flag (`:235`), so it never fails on
            // its own, and `gx`/`gn` are not tested at all.
            for (attr, name) in [
                (SamAttributes::CH, "ch"),
                (SamAttributes::CR, "CR"),
                (SamAttributes::CY, "CY"),
                (SamAttributes::UR, "UR"),
                (SamAttributes::UY, "UY"),
                (SamAttributes::CB, "CB"),
                (SamAttributes::UB, "UB"),
                (SamAttributes::SM, "sM"),
                (SamAttributes::SS, "sS"),
                (SamAttributes::SQ, "sQ"),
                (SamAttributes::VG, "vG"),
                (SamAttributes::VA, "vA"),
                (SamAttributes::VW, "vW"),
                (SamAttributes::GX, "GX"),
                (SamAttributes::GN, "GN"),
            ] {
                if params.out_sam_attributes.contains(attr) {
                    return Err(command.error(
                        ErrorKind::InvalidValue,
                        format!(
                            "EXITING because of fatal PARAMETER error: --outSAMattributes contains \
                             {name} tag, which requires BAM output.\n\
                             SOLUTION: re-run STAR with --outSAMtype BAM Unsorted (and/or) \
                             SortedByCoordinate option, or without {name} tag in --outSAMattributes"
                        ),
                    ));
                }
            }
            // STAR has no such check for `gx`, `gn` and `sF`, but its SAM writer
            // has no case for them either (`ReadAlign_outputTranscriptSAM.cpp`),
            // so the run dies at the first mapped read with "unknown/unimplemented
            // SAM atrribute (tag)". Refused here instead, before any work; with
            // `--outSAMtype None` there is no SAM record to stop at.
            let sam_text = params.out_sam_type.format == OutSamFormat::Sam;
            for (attr, name) in [
                (SamAttributes::GXM, "gx"),
                (SamAttributes::GNM, "gn"),
                (SamAttributes::SF, "sF"),
            ] {
                if sam_text && params.out_sam_attributes.contains(attr) {
                    return Err(command.error(
                        ErrorKind::InvalidValue,
                        format!(
                            "--outSAMattributes contains {name} tag, which can only be written \
                             to BAM output (STAR stops at the first SAM record with it). Re-run \
                             with --outSAMtype BAM Unsorted (and/or) SortedByCoordinate, or \
                             without {name} tag in --outSAMattributes"
                        ),
                    ));
                }
            }
        }

        // WithinBAM adds the NM attribute that the SA tag reads
        // (`ParametersChimeric_initialize.cpp:99-102`). STAR does it in
        // `pCh.initialize` (`STAR.cpp:188`), after RG, XS and vW are appended,
        // so NM comes after them.
        // With `--chimSegmentMin 0` the chimeric parameters are not read at all
        // (`ParametersChimeric_initialize.cpp:13-14`).
        if params.chim_segment_min > 0 && params.chim_out_within_bam() {
            params.out_sam_attributes |= SamAttributes::NM;
        }

        Ok(params)
    }

    /// `--readFilesCommand` with the shell `--sysShell` names, or `None` when
    /// there is no command.
    pub fn read_command(&self) -> Option<crate::io::fastq::ReadFilesCommand> {
        self.read_files_command
            .clone()
            .map(|command| crate::io::fastq::ReadFilesCommand {
                command,
                shell: self.sys_shell.clone(),
            })
    }

    /// Returns true if `--quantMode GeneCounts` was requested.
    pub fn quant_gene_counts(&self) -> bool {
        self.quant_mode.iter().any(|m| m == "GeneCounts")
    }

    /// Returns true if `--quantGeneCoverage Yes` (rustar-aligner extension:
    /// per-gene exonic coverage for the DegNorm merge) was requested.
    pub fn quant_gene_coverage(&self) -> bool {
        self.quant_gene_coverage == "Yes"
    }

    /// Sample id recorded in `GeneCoverage.out.bin`: `--degNormSampleId` when
    /// set, otherwise the basename of `--outFileNamePrefix`, otherwise
    /// `sample`.
    pub fn deg_norm_sample_id_or_default(&self) -> String {
        if !self.deg_norm_sample_id.is_empty() {
            return self.deg_norm_sample_id.clone();
        }
        let trimmed = self.out_file_name_prefix.trim_end_matches('/');
        let base = trimmed.rsplit('/').next().unwrap_or("");
        let base = base.trim_end_matches(['.', '_']);
        if base.is_empty() {
            "sample".to_string()
        } else {
            base.to_string()
        }
    }

    /// Returns true if `--quantMode TranscriptomeSAM` was requested.
    pub fn quant_transcriptome_sam(&self) -> bool {
        self.quant_mode.iter().any(|m| m == "TranscriptomeSAM")
    }

    /// `--soloCellRangerSummary Yes` (rustar-aligner extension).
    pub fn solo_cellranger_summary(&self) -> bool {
        self.solo_cellranger_summary == "Yes"
    }

    /// Returns true if `--quantGeneSplicing Yes` (rustar-aligner extension:
    /// bulk spliced / unspliced / ambiguous gene counts) was requested.
    pub fn quant_gene_splicing(&self) -> bool {
        self.quant_gene_splicing == "Yes"
    }

    /// Returns true if `--outSAMsplicingStatus Yes` (rustar-aligner extension:
    /// `sp:A` splicing-status tag on genomic records) was requested.
    pub fn out_sam_splicing_status(&self) -> bool {
        self.out_sam_splicing_status == "Yes"
    }

    /// True when a single-cell run is requested (`--soloType` != None).
    pub fn solo_enabled(&self) -> bool {
        self.solo_type != SoloType::None
    }

    /// Path to the cDNA (transcript) read file. For solo runs this is the
    /// FIRST `--readFilesIn` file (STAR convention: `cDNA_read barcode_read`).
    /// Returns `None` if no read files are configured.
    pub fn cdna_read_file(&self) -> Option<&[PathBuf]> {
        self.read_files_names.first().map(Vec::as_slice)
    }

    /// Files of the barcode (CB+UMI) read: the LAST `--readFilesIn` entry
    /// when solo is enabled (`cDNA_read [cDNA_read2] barcode_read`,
    /// `ParametersSolo.cpp:130-131`). `None` if absent, or when the barcode
    /// sits on mate 1 instead.
    pub fn barcode_read_file(&self) -> Option<&[PathBuf]> {
        if self.solo_enabled() && !self.solo_barcode_on_mate1() && self.read_files_names.len() >= 2
        {
            self.read_files_names.last().map(Vec::as_slice)
        } else {
            None
        }
    }

    /// True for a 5' paired-end solo run (`--soloBarcodeMate 1`): the barcode is a
    /// prefix of mate 1 and both `--readFilesIn` files are cDNA mates.
    pub fn solo_barcode_on_mate1(&self) -> bool {
        self.solo_enabled() && self.solo_barcode_mate == 1
    }

    /// True when the solo run aligns a cDNA mate PAIR: either the barcode is on
    /// mate 1 (`--soloBarcodeMate 1`, two files) or a third `--readFilesIn` file
    /// carries the barcode read (STAR's `cDNA_read1 cDNA_read2 barcode_read`).
    pub fn solo_paired_cdna(&self) -> bool {
        self.solo_barcode_on_mate1() || (self.solo_enabled() && self.read_files_in.len() == 3)
    }

    /// The two cDNA mate files (mate 1, mate 2) for a `--soloBarcodeMate 1` run.
    pub fn solo_cdna_mate_files(&self) -> Option<(&[PathBuf], &[PathBuf])> {
        match (self.read_files_names.first(), self.read_files_names.get(1)) {
            (Some(m1), Some(m2)) => Some((m1.as_slice(), m2.as_slice())),
            _ => None,
        }
    }

    /// Bases to clip from the 5' end of `mate` (0 or 1). A single configured
    /// value applies to both mates.
    pub fn clip5p(&self, mate: usize) -> usize {
        *per_mate(&self.clip5p_nbases, mate) as usize
    }

    /// Bases to clip from the 3' end of `mate` (0 or 1). A single configured
    /// value applies to both mates.
    pub fn clip3p(&self, mate: usize) -> usize {
        *per_mate(&self.clip3p_nbases, mate) as usize
    }

    /// `--clip3pAdapterSeq` of `mate` (0 or 1); one value applies to both mates.
    pub fn clip3p_adapter(&self, mate: usize) -> &str {
        per_mate(&self.clip3p_adapter_seq, mate).as_str()
    }

    /// `--clip3pAdapterMMp` of `mate` (0 or 1); one value applies to both mates.
    pub fn clip3p_adapter_mmp(&self, mate: usize) -> f64 {
        *per_mate(&self.clip3p_adapter_mmp, mate)
    }

    /// `--clip3pAfterAdapterNbases` of `mate` (0 or 1); one value applies to both mates.
    pub fn clip3p_after_adapter(&self, mate: usize) -> usize {
        *per_mate(&self.clip3p_after_adapter_nbases, mate) as usize
    }

    /// Returns true if `--outWigType bedGraph` was requested.
    pub fn out_wig_bedgraph(&self) -> bool {
        self.out_wig_type
            .iter()
            .any(|t| t.eq_ignore_ascii_case("bedGraph"))
    }

    /// Returns true unless `--outWigNorm None` was requested (RPM is the default).
    pub fn out_wig_rpm(&self) -> bool {
        !self.out_wig_norm.eq_ignore_ascii_case("None")
    }

    /// True when the literal `None` whitelist was given (keep all barcodes).
    pub fn solo_cb_whitelist_none(&self) -> bool {
        self.solo_cb_whitelist.len() == 1 && self.solo_cb_whitelist[0] == "None"
    }

    /// Path to the (first) cell-barcode whitelist file, or `None` for the
    /// literal `None` whitelist.
    pub fn solo_cb_whitelist_path(&self) -> Option<PathBuf> {
        if self.solo_cb_whitelist_none() {
            None
        } else {
            self.solo_cb_whitelist.first().map(PathBuf::from)
        }
    }

    /// Parsed `--soloCBmatchWLtype` flags. Falls back to the `1MM_multi`
    /// default if somehow unset (validation rejects invalid strings).
    pub fn solo_cb_match_type(&self) -> crate::solo::whitelist::CbMatchType {
        self.solo_cb_match_wl_type
            .parse()
            .unwrap_or(crate::solo::whitelist::CbMatchType {
                mm1: true,
                mm1_multi: true,
                mm1_multi_nbase: false,
                pseudocounts: false,
            })
    }
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    /// Helper: parse a STAR-style command line (without program name).
    fn try_parse(args: &[&str]) -> Result<Parameters, clap::Error> {
        let mut full = vec!["rustar-aligner"];
        full.extend_from_slice(args);
        Parameters::try_parse_from(&full)
    }

    // ── --parametersFiles ────────────────────────────────────────────────

    fn write_param_file(dir: &std::path::Path, name: &str, body: &str) -> String {
        let path = dir.join(name);
        std::fs::write(&path, body).unwrap();
        path.to_string_lossy().into_owned()
    }

    #[test]
    fn parameters_file_sets_values_and_skips_comments() {
        let dir = tempfile::tempdir().unwrap();
        let f = write_param_file(
            dir.path(),
            "p.txt",
            "# a comment\n// another comment\n\n   \noutFilterMismatchNmax 3\n\
             runThreadN 4\noutSAMattributes NH HI AS nM\n\
             soloOutFormatFeaturesGeneField3 \"Gene Expression\"\n",
        );
        let p = try_parse(&["--readFilesIn", "r.fq", "--parametersFiles", &f]).unwrap();
        assert_eq!(p.out_filter_mismatch_nmax, 3);
        assert_eq!(p.run_thread_n, NonZeroUsize::new(4).unwrap());
        assert_eq!(p.solo_out_format_features_gene_field3, "Gene Expression");
        // `--parametersFiles=` and a multi-word command, as on the command line.
        let g = write_param_file(dir.path(), "g.txt", "readFilesCommand gunzip -c\n");
        let p = try_parse(&["--readFilesIn", "r.fq", &format!("--parametersFiles={g}")]).unwrap();
        assert_eq!(p.read_files_command.as_deref(), Some("gunzip   -c"));
    }

    #[test]
    fn parameters_file_is_overridden_by_the_command_line_and_later_files() {
        let dir = tempfile::tempdir().unwrap();
        let a = write_param_file(
            dir.path(),
            "a.txt",
            "outFilterMismatchNmax 3\nreadFilesIn a.fq b.fq\nrunThreadN 2\n",
        );
        let b = write_param_file(dir.path(), "b.txt", "runThreadN 5\n");
        let p = try_parse(&[
            "--parametersFiles",
            &a,
            &b,
            "--outFilterMismatchNmax=7",
            "--readFilesIn",
            "c.fq",
        ])
        .unwrap();
        assert_eq!(p.out_filter_mismatch_nmax, 7);
        // Replaced, not appended to.
        assert_eq!(p.read_files_in, vec![PathBuf::from("c.fq")]);
        assert_eq!(p.run_thread_n, NonZeroUsize::new(5).unwrap());
    }

    #[test]
    fn parameters_file_dash_means_none() {
        let p = try_parse(&["--readFilesIn", "r.fq", "--parametersFiles", "-"]).unwrap();
        assert_eq!(p.parameters_files, vec!["-".to_string()]);
    }

    /// Words beyond what a parameter takes are ignored, as STAR reads only the
    /// values it needs, and reported so the caller can warn.
    #[test]
    fn extra_values_are_ignored_as_star() {
        let p = try_parse(&[
            "--readFilesIn",
            "r.fq",
            "--outFilterMismatchNmax",
            "3",
            "4",
            "--clip3pNbases",
            "1",
            "2",
            "5",
            "--outSJfilterOverhangMin",
            "30",
            "12",
            "12",
            "12",
            "99",
            "--readFilesCommand",
            "gunzip",
            "-c",
        ])
        .unwrap();
        assert_eq!(p.out_filter_mismatch_nmax, 3);
        assert_eq!(p.clip3p_nbases, vec![1, 2]);
        assert_eq!(p.out_sj_filter_overhang_min, vec![30, 12, 12, 12]);
        assert_eq!(p.read_files_command.as_deref(), Some("gunzip   -c"));

        let command = <Parameters as clap::CommandFactory>::command();
        let args: Vec<OsString> = [
            "prog",
            "--outFilterMismatchNmax",
            "3",
            "4",
            "x",
            "--runThreadN=2",
            "9",
        ]
        .into_iter()
        .map(OsString::from)
        .collect();
        let (kept, dropped) = drop_extra_values(&args, &command);
        assert_eq!(
            kept,
            &args[..3]
                .iter()
                .chain(&args[5..6])
                .cloned()
                .collect::<Vec<_>>()[..]
        );
        assert_eq!(
            dropped,
            vec![
                (
                    "outFilterMismatchNmax".to_string(),
                    vec!["4".to_string(), "x".to_string()]
                ),
                ("runThreadN".to_string(), vec!["9".to_string()]),
            ]
        );

        // A parameter-file line with a trailing comment, as STAR reads it.
        let dir = tempfile::tempdir().unwrap();
        let f = write_param_file(
            dir.path(),
            "p.txt",
            "outFilterMismatchNmax 6 // max mismatches\n",
        );
        let p = try_parse(&["--readFilesIn", "r.fq", "--parametersFiles", &f]).unwrap();
        assert_eq!(p.out_filter_mismatch_nmax, 6);
    }

    /// The errors of STAR's `Parameters::scanOneLine` and the missing file of
    /// `Parameters.cpp:426-430`.
    #[test]
    fn parameters_file_errors_as_star() {
        let dir = tempfile::tempdir().unwrap();
        for (body, expected) in [
            (
                "notAParameter 1\n",
                "unrecognized parameter name \"notAParameter\"",
            ),
            (
                "outFilterMismatchNmax\n",
                "empty value for parameter \"outFilterMismatchNmax\"",
            ),
            (
                "parametersFiles other.txt\n",
                "can only be given on the command line",
            ),
            (
                "outFileNamePrefix out/\n",
                "can only be given on the command line",
            ),
            (
                "runThreadN 2\nrunThreadN 3\n",
                "duplicate parameter \"runThreadN\"",
            ),
        ] {
            let f = write_param_file(dir.path(), "p.txt", body);
            let err = try_parse(&["--readFilesIn", "r.fq", "--parametersFiles", &f])
                .unwrap_err()
                .to_string();
            assert!(err.contains(expected), "{body:?}: {err}");
            assert!(err.contains("p.txt, line"), "{body:?}: {err}");
        }
        let err = try_parse(&[
            "--readFilesIn",
            "r.fq",
            "--parametersFiles",
            "/no/such/p.txt",
        ])
        .unwrap_err()
        .to_string();
        assert!(err.contains("/no/such/p.txt"), "{err}");
    }

    #[test]
    fn read_files_command_forms_as_star() {
        let parse = |args: &[&str]| {
            let mut full = vec!["--genomeDir", "/idx", "--readFilesCommand"];
            full.extend_from_slice(args);
            full.extend_from_slice(&["--readFilesIn", "r.fq"]);
            let p = try_parse(&full).unwrap();
            assert_eq!(p.read_files_in, vec![PathBuf::from("r.fq")]);
            p.read_files_command
        };
        assert_eq!(parse(&["zcat"]).as_deref(), Some("zcat"));
        assert_eq!(parse(&["gzip -dc"]).as_deref(), Some("gzip -dc"));
        assert_eq!(parse(&["gunzip", "-c"]).as_deref(), Some("gunzip   -c"));
        assert_eq!(parse(&["-c", "cat"]).as_deref(), Some("-c   cat"));
        assert_eq!(parse(&["cat", "-"]).as_deref(), Some("cat   -"));
        assert_eq!(parse(&["-"]), None);
        assert_eq!(parse(&["-", "zcat"]), None);

        let p = try_parse(&[
            "--genomeDir=/idx",
            "--readFilesIn=r.fq",
            "--readFilesCommand=gunzip",
            "-c",
        ]);
        let command = p.unwrap().read_files_command;
        assert_eq!(command.as_deref(), Some("gunzip   -c"));
    }

    #[test]
    fn gene_coverage_is_its_own_flag() {
        let p = try_parse(&["--readFilesIn", "r.fq", "--quantGeneCoverage", "Yes"]).unwrap();
        assert!(p.quant_gene_coverage());
        assert!(!p.quant_gene_counts());
        assert!(
            !try_parse(&["--readFilesIn", "r.fq"])
                .unwrap()
                .quant_gene_coverage()
        );
        // Not a value of STAR's --quantMode.
        assert!(try_parse(&["--readFilesIn", "r.fq", "--quantMode", "GeneCoverage"]).is_err());
        assert!(try_parse(&["--readFilesIn", "r.fq", "--quantGeneCoverage", "yes"]).is_err());
    }

    #[test]
    fn deg_norm_sample_id_falls_back_to_output_prefix() {
        let p = try_parse(&[
            "--readFilesIn",
            "r.fq",
            "--outFileNamePrefix",
            "out/sampleA_",
        ])
        .unwrap();
        assert_eq!(p.deg_norm_sample_id_or_default(), "sampleA");
        let p = try_parse(&[
            "--readFilesIn",
            "r.fq",
            "--outFileNamePrefix",
            "out/sampleA_",
            "--degNormSampleId",
            "explicit",
        ])
        .unwrap();
        assert_eq!(p.deg_norm_sample_id_or_default(), "explicit");
    }

    /// `--clipAdapterType` as STAR (`ParametersClip_initialize.cpp`): only
    /// Hamming and CellRanger4, and CellRanger4 neither with a 3' adapter nor
    /// with two mates.
    #[test]
    fn clip_adapter_type_follows_star() {
        assert!(try_parse(&["--readFilesIn", "r.fq", "--clipAdapterType", "CellRanger4"]).is_ok());
        assert!(try_parse(&["--readFilesIn", "r.fq", "--clipAdapterType", "None"]).is_err());
        assert!(
            try_parse(&[
                "--readFilesIn",
                "r.fq",
                "--clipAdapterType",
                "CellRanger4",
                "--clip3pAdapterSeq",
                "AAAA"
            ])
            .is_err()
        );
        let e = try_parse(&[
            "--readFilesIn",
            "r1.fq",
            "r2.fq",
            "--clipAdapterType",
            "CellRanger4",
        ])
        .unwrap_err();
        assert!(
            e.to_string()
                .contains("--clip5pAdapterSeq has to contain 2 values")
        );
    }

    #[test]
    fn degnorm_merge_parses_and_validates() {
        let p = try_parse(&["--degNormCoverageFiles", "a.bin", "b.bin"]).unwrap();
        assert_eq!(p.deg_norm_coverage_files.len(), 2);
        assert_eq!(p.deg_norm_iter, 5);
        assert_eq!(p.deg_norm_nmf_iter, 100);
        assert_eq!(p.deg_norm_bins, 20);
        assert_eq!(p.deg_norm_min_high_coverage, 50);
        assert_eq!(p.deg_norm_downsample_rate, 1);
    }

    #[test]
    fn degnorm_merge_needs_two_files_and_no_other_run() {
        assert!(try_parse(&["--degNormCoverageFiles", "a.bin"]).is_err());
        assert!(
            try_parse(&[
                "--degNormCoverageFiles",
                "a.bin",
                "b.bin",
                "--readFilesIn",
                "r.fq"
            ])
            .is_err()
        );
        assert!(
            try_parse(&[
                "--degNormCoverageFiles",
                "a.bin",
                "b.bin",
                "--runMode",
                "genomeGenerate"
            ])
            .is_err()
        );
        // Not a value of STAR's --runMode.
        assert!(try_parse(&["--runMode", "degNorm"]).is_err());
    }

    #[test]
    fn read_files_comma_lists_and_prefix() {
        let p = try_parse(&[
            "--readFilesIn",
            "a1.fq,b1.fq",
            "a2.fq,b2.fq",
            "--readFilesPrefix",
            "dir_",
        ])
        .unwrap();
        assert_eq!(p.read_files_n(), 2);
        assert_eq!(
            p.read_files_names,
            vec![
                vec![PathBuf::from("dir_a1.fq"), PathBuf::from("dir_b1.fq")],
                vec![PathBuf::from("dir_a2.fq"), PathBuf::from("dir_b2.fq")],
            ]
        );
        // Trailing comma is dropped.
        let p = try_parse(&["--readFilesIn", "a.fq,b.fq,"]).unwrap();
        assert_eq!(p.mate_files(0).len(), 2);
    }

    #[test]
    fn read_files_mate_count_mismatch_is_error() {
        let e = try_parse(&["--readFilesIn", "a1.fq,b1.fq", "a2.fq"]).unwrap_err();
        assert!(e.to_string().contains("number of input files for mate2"));
    }

    #[test]
    fn rg_line_count_must_match_file_count() {
        let p = try_parse(&[
            "--readFilesIn",
            "a.fq,b.fq",
            "--outSAMattrRGline",
            "ID:x",
            ",",
            "ID:y",
        ])
        .unwrap();
        assert_eq!(p.rg_ids().unwrap(), vec!["x", "y"]);
        let p = try_parse(&["--readFilesIn", "a.fq,b.fq", "--outSAMattrRGline", "ID:x"]).unwrap();
        assert_eq!(p.rg_ids().unwrap(), vec!["x", "x"]);
        assert!(
            try_parse(&[
                "--readFilesIn",
                "a.fq,b.fq,c.fq",
                "--outSAMattrRGline",
                "ID:x",
                ",",
                "ID:y",
            ])
            .is_err()
        );
    }

    #[test]
    fn defaults() {
        let p = try_parse(&["--readFilesIn", "reads.fq"]).unwrap();
        assert_eq!(p.run_mode(), RunMode::AlignReads);
        assert_eq!(p.run_thread_n, NonZeroUsize::new(1).unwrap());
        assert_eq!(p.run_rng_seed, 777);
        assert_eq!(p.genome_dir, PathBuf::from("./GenomeDir"));
        assert_eq!(p.genome_sa_index_nbases, 14);
        assert_eq!(p.genome_chr_bin_nbits, 18);
        assert_eq!(p.genome_sa_sparse_d, 1);
        assert_eq!(p.read_map_number, -1);
        assert_eq!(p.clip5p(0), 0);
        assert_eq!(p.clip3p(0), 0);
        assert_eq!(p.out_file_name_prefix, "./");
        assert_eq!(p.out_sam_type, OutSamType::default());
        assert_eq!(p.out_sam_strand_field, "None");
        assert_eq!(p.out_sam_attributes, SamAttributes::STANDARD);
        assert_eq!(p.out_sam_unmapped, OutSamUnmapped::None);
        assert_eq!(p.out_sam_mapq_unique, 255);
        assert_eq!(p.out_sam_mult_nmax, -1);
        assert_eq!(p.out_filter_type, OutFilterType::Normal);
        assert_eq!(p.out_filter_multimap_nmax, 10);
        assert_eq!(p.out_filter_mismatch_nmax, 10);
        assert!((p.out_filter_mismatch_nover_lmax - 0.3).abs() < f64::EPSILON);
        assert_eq!(p.out_filter_score_min, 0);
        assert!((p.out_filter_score_min_over_lread - 0.66).abs() < f64::EPSILON);
        assert_eq!(p.out_filter_match_nmin, 0);
        assert!((p.out_filter_match_nmin_over_lread - 0.66).abs() < f64::EPSILON);
        assert_eq!(p.align_intron_min, 21);
        assert_eq!(p.align_intron_max, 0);
        assert_eq!(p.align_mates_gap_max, 0);
        assert_eq!(p.align_sj_overhang_min, 5);
        assert_eq!(p.align_sjdb_overhang_min, 3);
        assert_eq!(p.align_sj_stitch_mismatch_nmax, vec![0, -1, 0, 0]);
        assert_eq!(p.score_gap, 0);
        assert_eq!(p.score_gap_noncan, -8);
        assert_eq!(p.score_gap_gcag, -4);
        assert_eq!(p.score_gap_atac, -8);
        assert_eq!(p.score_del_open, -2);
        assert_eq!(p.score_del_base, -2);
        assert_eq!(p.score_ins_open, -2);
        assert_eq!(p.score_ins_base, -2);
        assert_eq!(p.score_stitch_sj_shift, 1);
        assert_eq!(p.seed_multimap_nmax, 10000);
        assert_eq!(p.seed_per_read_nmax, 1000);
        assert_eq!(p.seed_per_window_nmax, 50);
        assert_eq!(p.seed_search_start_lmax, 50);
        assert!((p.seed_search_start_lmax_over_lread - 1.0).abs() < f64::EPSILON);
        assert_eq!(p.seed_search_lmax, 0);
        assert_eq!(p.seed_map_min, 5);
        assert_eq!(p.win_anchor_multimap_nmax, 50);
        assert_eq!(p.align_windows_per_read_nmax, 10000);
        assert_eq!(p.align_transcripts_per_window_nmax, 100);
        assert!((p.win_read_coverage_relative_min - 0.5).abs() < f64::EPSILON);
        assert_eq!(p.win_bin_nbits, 16);
        assert_eq!(p.win_anchor_dist_nbins, 9);
        assert_eq!(p.win_flank_nbins, 4);
        assert!(p.sjdb_gtf_file.is_none());
        assert_eq!(p.sjdb_overhang, 100);
        assert_eq!(p.sjdb_score, 2);
        assert_eq!(p.twopass_mode, TwopassMode::None);
        assert_eq!(p.twopass1_reads_n, -1);
        assert_eq!(p.chim_segment_min, 0);
        assert_eq!(p.chim_score_min, 0);
        assert_eq!(p.chim_out_type, vec!["Junctions".to_string()]);
        assert_eq!(
            p.out_filter_intron_strands,
            IntronStrandFilter::RemoveInconsistentStrands
        );
        assert_eq!(p.out_sj_filter_overhang_min, vec![30, 12, 12, 12]);
        assert_eq!(p.out_sj_filter_count_unique_min, vec![3, 1, 1, 1]);
        assert_eq!(p.out_sj_filter_count_total_min, vec![3, 1, 1, 1]);
        assert_eq!(p.out_sj_filter_dist_to_other_sjmin, vec![10, 0, 5, 10]);
        assert_eq!(
            p.out_sj_filter_intron_max_vs_read_n,
            vec![50_000, 100_000, 200_000]
        );
    }

    #[test]
    fn genome_generate_mode() {
        let p = try_parse(&[
            "--runMode",
            "genomeGenerate",
            "--genomeDir",
            "/data/genome",
            "--genomeFastaFiles",
            "chr1.fa",
            "chr2.fa",
            "--runThreadN",
            "8",
            "--tempDir",
            "/scratch2/tmp",
            "--genomeSAindexNbases",
            "11",
        ])
        .unwrap();
        assert_eq!(p.run_mode(), RunMode::GenomeGenerate);
        assert_eq!(p.genome_dir, PathBuf::from("/data/genome"));
        assert_eq!(
            p.genome_fasta_files,
            vec![PathBuf::from("chr1.fa"), PathBuf::from("chr2.fa")]
        );
        assert_eq!(p.run_thread_n, NonZeroUsize::new(8).unwrap());
        assert_eq!(p.temp_dir, Some(PathBuf::from("/scratch2/tmp")));
        assert_eq!(p.genome_sa_index_nbases, 11);
    }

    #[test]
    fn typical_align_command() {
        let p = try_parse(&[
            "--runMode",
            "alignReads",
            "--genomeDir",
            "/idx/hg38",
            "--readFilesIn",
            "R1.fq.gz",
            "R2.fq.gz",
            "--readFilesCommand",
            "zcat",
            "--runThreadN",
            "16",
            "--outSAMtype",
            "BAM",
            "SortedByCoordinate",
            "--outFileNamePrefix",
            "/out/sample1_",
            "--outFilterMultimapNmax",
            "20",
            "--alignIntronMax",
            "1000000",
            "--sjdbGTFfile",
            "gencode.gtf",
            "--twopassMode",
            "Basic",
        ])
        .unwrap();
        assert_eq!(p.run_mode(), RunMode::AlignReads);
        assert_eq!(p.genome_dir, PathBuf::from("/idx/hg38"));
        assert_eq!(
            p.read_files_in,
            vec![PathBuf::from("R1.fq.gz"), PathBuf::from("R2.fq.gz")]
        );
        assert_eq!(p.read_files_command, Some("zcat".to_string()));
        assert_eq!(p.run_thread_n, NonZeroUsize::new(16).unwrap());
        assert_eq!(p.out_sam_type.format, OutSamFormat::Bam);
        assert!(p.out_sam_type.bam_sorted && !p.out_sam_type.bam_unsorted);
        assert_eq!(p.out_file_name_prefix, "/out/sample1_");
        assert_eq!(p.out_filter_multimap_nmax, 20);
        assert_eq!(p.align_intron_max, 1_000_000);
        assert_eq!(p.sjdb_gtf_file, Some(PathBuf::from("gencode.gtf")));
        assert_eq!(p.twopass_mode, TwopassMode::Basic);
    }

    #[test]
    fn clip_nbases_per_mate() {
        // A single value applies to both mates.
        let p = try_parse(&["--readFilesIn", "r1.fq", "r2.fq", "--clip5pNbases", "7"]).unwrap();
        assert_eq!(p.clip5p(0), 7);
        assert_eq!(p.clip5p(1), 7);
        // Two values are per-mate (mate 1, mate 2).
        let p = try_parse(&[
            "--readFilesIn",
            "r1.fq",
            "r2.fq",
            "--clip5pNbases",
            "39",
            "0",
            "--clip3pNbases",
            "1",
            "2",
        ])
        .unwrap();
        assert_eq!((p.clip5p(0), p.clip5p(1)), (39, 0));
        assert_eq!((p.clip3p(0), p.clip3p(1)), (1, 2));
    }

    #[test]
    fn solo_barcode_mate_validation() {
        let with_mate_and_clip = |mate: &str, clip: Option<(&str, &str)>| {
            let mut args = vec![
                "--readFilesIn",
                "R1.fq",
                "R2.fq",
                "--soloType",
                "CB_UMI_Simple",
                "--soloCBwhitelist",
                "None",
                "--soloCBmatchWLtype",
                "Exact",
                "--sjdbGTFfile",
                "g.gtf",
                "--soloFeatures",
                "Gene",
                "--soloBarcodeMate",
                mate,
            ];
            if let Some((flag, value)) = clip {
                args.push(flag);
                args.push(value);
                args.push("0");
            }
            try_parse(&args)
        };
        let with_mate = |mate: &str| with_mate_and_clip(mate, Some(("--clip5pNbases", "28")));

        // Mate 1 (5' paired-end) with the barcode clipped off: accepted, and
        // the helper reports it.
        let p = with_mate("1").unwrap();
        assert!(p.solo_barcode_on_mate1());
        // Mate 0 (default) is the standard SE-solo path; no clip is needed
        // because the barcode has its own read.
        assert!(
            !with_mate_and_clip("0", None)
                .unwrap()
                .solo_barcode_on_mate1()
        );
        // Mate 2 is rejected with a clear message.
        let err = with_mate("2").unwrap_err().to_string();
        assert!(err.contains("soloBarcodeMate"), "unexpected error: {err}");
    }

    /// STAR refuses `--soloBarcodeMate 1` unless the barcode is clipped off
    /// that mate (`ParametersSolo.cpp:145-150`): the barcode region is not
    /// cDNA, and nothing else says how long it is. Without the check the CB+UMI
    /// prefix is aligned as sequence and the run reports nothing.
    #[test]
    fn solo_barcode_mate_1_requires_clipping_that_mate() {
        let with_clip = |extra: &[&str]| {
            let mut args = vec![
                "--readFilesIn",
                "R1.fq",
                "R2.fq",
                "--soloType",
                "CB_UMI_Simple",
                "--soloCBwhitelist",
                "None",
                "--soloCBmatchWLtype",
                "Exact",
                "--sjdbGTFfile",
                "g.gtf",
                "--soloFeatures",
                "Gene",
                "--soloBarcodeMate",
                "1",
            ];
            args.extend_from_slice(extra);
            try_parse(&args)
        };

        // No clip at all: refused, and the message says what to do.
        let err = with_clip(&[]).unwrap_err().to_string();
        assert!(
            err.contains("clip5pNbases"),
            "the error should name the fix: {err}"
        );

        // A clip on mate 2 only leaves mate 1's barcode in place, so it is
        // still refused.
        assert!(with_clip(&["--clip5pNbases", "0", "28"]).is_err());

        // 5' clip on mate 1: accepted.
        assert!(with_clip(&["--clip5pNbases", "28", "0"]).is_ok());
        // 3' clip on mate 1: also accepted, for a barcode at the other end.
        assert!(with_clip(&["--clip3pNbases", "28", "0"]).is_ok());
        // A single value applies to both mates, which covers mate 1.
        assert!(with_clip(&["--clip5pNbases", "28"]).is_ok());
    }

    #[test]
    fn scoring_overrides() {
        let p = try_parse(&[
            "--readFilesIn",
            "reads.fq",
            "--scoreGap",
            "0",
            "--scoreGapNoncan",
            "-12",
            "--scoreGapGCAG",
            "-6",
            "--scoreGapATAC",
            "-10",
            "--scoreDelOpen",
            "-3",
            "--scoreDelBase",
            "-1",
            "--scoreInsOpen",
            "-3",
            "--scoreInsBase",
            "-1",
        ])
        .unwrap();
        assert_eq!(p.score_gap, 0);
        assert_eq!(p.score_gap_noncan, -12);
        assert_eq!(p.score_gap_gcag, -6);
        assert_eq!(p.score_gap_atac, -10);
        assert_eq!(p.score_del_open, -3);
        assert_eq!(p.score_del_base, -1);
        assert_eq!(p.score_ins_open, -3);
        assert_eq!(p.score_ins_base, -1);
    }

    #[test]
    fn validate_genome_generate_needs_fasta() {
        let err = try_parse(&["--runMode", "genomeGenerate"]).unwrap_err();
        assert!(err.to_string().contains("genomeFastaFiles"));
    }

    #[test]
    fn validate_align_needs_reads() {
        let err = try_parse(&["--runMode", "alignReads"]).unwrap_err();
        assert!(err.to_string().contains("readFilesIn"));
    }

    #[test]
    fn out_sam_type_parsing() {
        let p = try_parse(&["--readFilesIn", "r.fq", "--outSAMtype", "SAM"]).unwrap();
        assert_eq!(p.out_sam_type.format, OutSamFormat::Sam);
        assert!(!p.out_sam_type.bam_sorted && !p.out_sam_type.bam_unsorted);

        let p = try_parse(&["--readFilesIn", "r.fq", "--outSAMtype", "BAM", "Unsorted"]).unwrap();
        assert_eq!(p.out_sam_type.format, OutSamFormat::Bam);
        assert!(p.out_sam_type.bam_unsorted && !p.out_sam_type.bam_sorted);

        for order in [
            ["Unsorted", "SortedByCoordinate"],
            ["SortedByCoordinate", "Unsorted"],
        ] {
            let p = try_parse(&[
                "--readFilesIn",
                "r.fq",
                "--outSAMtype",
                "BAM",
                order[0],
                order[1],
            ])
            .unwrap();
            assert_eq!(p.out_sam_type.format, OutSamFormat::Bam);
            assert!(p.out_sam_type.bam_unsorted && p.out_sam_type.bam_sorted);
        }
        assert!(try_parse(&["--readFilesIn", "r.fq", "--outSAMtype", "BAM", "Bogus"]).is_err());
        assert!(try_parse(&["--readFilesIn", "r.fq", "--outSAMtype", "SAM", "Unsorted"]).is_err());

        let p = try_parse(&["--readFilesIn", "r.fq", "--outSAMtype", "None"]).unwrap();
        assert_eq!(p.out_sam_type.format, OutSamFormat::None);

        assert!(try_parse(&["--readFilesIn", "r.fq", "--outSAMtype", "BOGUS"]).is_err());
        assert!(try_parse(&["--readFilesIn", "r.fq", "--outSAMtype", "BAM"]).is_err());
    }

    #[test]
    fn out_wig_type_needs_sorted_bam() {
        let wig = ["--readFilesIn", "r.fq", "--outWigType", "bedGraph"];
        assert!(try_parse(&wig).is_err());
        assert!(try_parse(&[&wig[..], &["--outSAMtype", "BAM", "Unsorted"]].concat()).is_err());
        assert!(
            try_parse(&[&wig[..], &["--outSAMtype", "BAM", "SortedByCoordinate"]].concat()).is_ok()
        );
    }

    #[test]
    fn out_sam_unmapped_parsing() {
        let p = try_parse(&["--readFilesIn", "r.fq"]).unwrap();
        assert_eq!(p.out_sam_unmapped, OutSamUnmapped::None);

        let p = try_parse(&["--readFilesIn", "r.fq", "--outSAMunmapped", "None"]).unwrap();
        assert_eq!(p.out_sam_unmapped, OutSamUnmapped::None);

        let p = try_parse(&["--readFilesIn", "r.fq", "--outSAMunmapped", "Within"]).unwrap();
        assert_eq!(p.out_sam_unmapped, OutSamUnmapped::Within);

        let p = try_parse(&[
            "--readFilesIn",
            "r.fq",
            "--outSAMunmapped",
            "Within",
            "KeepPairs",
        ])
        .unwrap();
        assert_eq!(p.out_sam_unmapped, OutSamUnmapped::WithinKeepPairs);

        assert!(try_parse(&["--readFilesIn", "r.fq", "--outSAMunmapped", "Bogus"]).is_err());
        assert!(
            try_parse(&[
                "--readFilesIn",
                "r.fq",
                "--outSAMunmapped",
                "Within",
                "Bogus"
            ])
            .is_err()
        );
    }

    /// Expected values are those in STAR 2.7.11b's `Log.out` for the same options.
    #[test]
    fn window_params_follow_star_log() {
        let run = |chr_bin: u32, n_genome: u64, extra: &[&str]| {
            let mut args = vec!["rustar-aligner", "--readFilesIn", "r.fq"];
            args.extend_from_slice(extra);
            let mut p = Parameters::parse_from(args);
            p.genome_chr_bin_nbits = chr_bin;
            p.redefine_window_params(n_genome);
            (p.win_bin_nbits, p.win_flank_nbins, p.win_anchor_dist_nbins)
        };
        let n = 1_619_968;
        // No intron or gap limit: only the cap applies.
        assert_eq!(run(11, n, &[]), (11, 4, 9));
        assert_eq!(run(18, n, &[]), (16, 4, 9));
        assert_eq!(run(11, n, &["--winBinNbits", "5"]), (5, 4, 9));
        // Capped before the flanks are derived.
        assert_eq!(run(11, n, &["--alignIntronMax", "100000"]), (11, 49, 98));
        // 1450 / 4 is 362, not 362.5.
        assert_eq!(run(11, n, &["--alignIntronMax", "1450"]), (8, 6, 12));
        assert_eq!(run(11, n, &["--alignMatesGapMax", "1450"]), (8, 6, 12));
        // 14450688 / 40000 is 361, not 361.27.
        assert_eq!(
            run(12, 14_450_688, &["--alignIntronMax", "1000"]),
            (8, 4, 8)
        );
    }

    #[test]
    fn chim_out_type_follows_star() {
        let base = ["--readFilesIn", "r.fq", "--chimSegmentMin", "12"];
        let with = |extra: &[&str]| {
            let mut a = base.to_vec();
            a.extend_from_slice(extra);
            try_parse(&a)
        };
        // WithinBAM needs BAM output, and adds NM.
        assert!(with(&["--chimOutType", "WithinBAM"]).is_err());
        let p = with(&[
            "--chimOutType",
            "WithinBAM",
            "--outSAMtype",
            "BAM",
            "Unsorted",
        ])
        .unwrap();
        assert!(p.out_sam_attributes.contains(SamAttributes::NM));
        assert!(p.chim_out_bam_hard_clip());
        // Three values, and the last of HardClip / SoftClip wins.
        let p = with(&[
            "--chimOutType",
            "Junctions",
            "WithinBAM",
            "SoftClip",
            "--outSAMtype",
            "BAM",
            "Unsorted",
        ])
        .unwrap();
        assert!(p.chim_out_junctions() && p.chim_out_within_bam());
        assert!(!p.chim_out_bam_hard_clip());
        // Unknown values, and the unimplemented SeparateSAMold, are errors.
        assert!(with(&["--chimOutType", "Junction"]).is_err());
        assert!(with(&["--chimOutType", "SeparateSAMold"]).is_err());
        // Without chimeric detection the value is not checked, as in STAR.
        assert!(try_parse(&["--readFilesIn", "r.fq", "--chimOutType", "WithinBAM"]).is_ok());
    }

    #[test]
    fn bam_only_tags_and_wasp_are_refused_with_sam_output() {
        // STAR: `Parameters.cpp:882-887` (WASP), `Parameters_samAttributes.cpp:187-199`
        // (vA/vG need the VCF, vW the WASP mode) and `:225-242` (BAM-only tags).
        let err = |args: &[&str]| try_parse(args).unwrap_err().to_string();
        let base = ["--readFilesIn", "r.fq"];
        let with = |extra: &[&'static str]| -> Vec<&str> {
            base.iter().copied().chain(extra.iter().copied()).collect()
        };
        assert!(
            err(&with(&[
                "--waspOutputMode",
                "SAMtag",
                "--varVCFfile",
                "v.vcf"
            ]))
            .contains("requires output to BAM")
        );
        assert!(err(&with(&["--outSAMattributes", "NH", "vA"])).contains("--varVCFfile"));
        assert!(err(&with(&["--outSAMattributes", "NH", "vW"])).contains("--waspOutputMode"));
        assert!(err(&with(&["--outSAMattributes", "NH", "GX"])).contains("GX tag"));
        assert!(
            try_parse(&with(&[
                "--outSAMattributes",
                "NH",
                "GX",
                "--outSAMtype",
                "BAM",
                "Unsorted"
            ]))
            .is_ok()
        );
    }

    #[test]
    fn within_bam_nm_comes_after_rg_xs_and_vw() {
        // STAR appends RG, XS and vW in samAttributes() and NM later, in
        // pCh.initialize (`STAR.cpp:188`).
        let p = Parameters::try_parse_from([
            "rustar-aligner",
            "--readFilesIn",
            "r.fq",
            "--outSAMtype",
            "BAM",
            "Unsorted",
            "--chimSegmentMin",
            "12",
            "--chimOutType",
            "WithinBAM",
            "--outSAMattrRGline",
            "ID:g1",
            "--outSAMstrandField",
            "intronMotif",
        ])
        .unwrap();
        let order: Vec<SamAttr> = p.out_sam_attributes.iter().collect();
        assert_eq!(
            order,
            [
                SamAttr::NH,
                SamAttr::HI,
                SamAttr::AS,
                SamAttr::NMM,
                SamAttr::RG,
                SamAttr::XS,
                SamAttr::NM
            ]
        );
    }

    #[test]
    fn chimeric_params() {
        let p = try_parse(&[
            "--readFilesIn",
            "r.fq",
            "--chimSegmentMin",
            "20",
            "--chimScoreMin",
            "10",
            "--chimOutType",
            "WithinBAM",
            "SoftClip",
            "--outSAMtype",
            "BAM",
            "Unsorted",
        ])
        .unwrap();
        assert_eq!(p.chim_segment_min, 20);
        assert_eq!(p.chim_score_min, 10);
        assert_eq!(
            p.chim_out_type,
            vec!["WithinBAM".to_string(), "SoftClip".to_string()]
        );
    }

    #[test]
    fn chimeric_params_extended() {
        let p = try_parse(&[
            "--readFilesIn",
            "r.fq",
            "--chimSegmentMin",
            "20",
            "--chimScoreDropMax",
            "30",
            "--chimScoreSeparation",
            "15",
            "--chimMainSegmentMultNmax",
            "5",
            "--chimSegmentReadGapMax",
            "3",
            "--chimJunctionOverhangMin",
            "12",
            "--chimScoreJunctionNonGTAG",
            "-2",
        ])
        .unwrap();
        assert_eq!(p.chim_score_drop_max, 30);
        assert_eq!(p.chim_score_separation, 15);
        assert_eq!(p.chim_main_segment_mult_nmax, 5);
        assert_eq!(p.chim_segment_read_gap_max, 3);
        assert_eq!(p.chim_junction_overhang_min, 12);
        assert_eq!(p.chim_score_junction_non_gtag, -2);
    }

    #[test]
    fn chimeric_params_defaults() {
        let p = try_parse(&["--readFilesIn", "r.fq"]).unwrap();
        assert_eq!(p.chim_score_drop_max, 20);
        assert_eq!(p.chim_score_separation, 10);
        assert_eq!(p.chim_main_segment_mult_nmax, 10);
        assert_eq!(p.chim_segment_read_gap_max, 0);
        assert_eq!(p.chim_junction_overhang_min, 20);
        assert_eq!(p.chim_score_junction_non_gtag, -1);
    }

    #[test]
    fn win_bin_window_dist_default() {
        let p = try_parse(&["--readFilesIn", "r.fq"]).unwrap();
        assert_eq!(p.win_bin_window_dist(), 589_824); // 2^16 * 9
    }

    #[test]
    fn win_bin_window_dist_custom() {
        let p = try_parse(&[
            "--readFilesIn",
            "r.fq",
            "--winBinNbits",
            "14",
            "--winAnchorDistNbins",
            "5",
        ])
        .unwrap();
        assert_eq!(p.win_bin_window_dist(), 81_920); // 2^14 * 5
    }

    #[test]
    fn rg_line_default_unset() {
        let p = try_parse(&["--readFilesIn", "r.fq"]).unwrap();
        assert!(!p.rg_line_set());
        assert_eq!(p.parsed_rg_lines().unwrap(), Vec::<String>::new());
        assert_eq!(p.rg_ids().unwrap(), Vec::<String>::new());
        assert!(!p.out_sam_attributes.contains(SamAttributes::RG));
    }

    #[test]
    fn rg_line_single() {
        let p = try_parse(&[
            "--readFilesIn",
            "r.fq",
            "--outSAMattrRGline",
            "ID:foo",
            "SM:bar",
            "LB:lib1",
        ])
        .unwrap();
        assert!(p.rg_line_set());
        assert_eq!(
            p.parsed_rg_lines().unwrap(),
            vec!["ID:foo\tSM:bar\tLB:lib1".to_string()]
        );
        assert_eq!(p.rg_ids().unwrap(), vec!["foo".to_string()]);
        assert!(p.out_sam_attributes.contains(SamAttributes::RG));
    }

    #[test]
    fn rg_line_multi() {
        let p = try_parse(&[
            "--readFilesIn",
            "r1.fq,r2.fq",
            "--outSAMattrRGline",
            "ID:a",
            "SM:a",
            ",",
            "ID:b",
            "LB:x",
        ])
        .unwrap();
        let lines = p.parsed_rg_lines().unwrap();
        assert_eq!(
            lines,
            vec!["ID:a\tSM:a".to_string(), "ID:b\tLB:x".to_string()]
        );
        assert_eq!(p.rg_ids().unwrap(), vec!["a".to_string(), "b".to_string()]);
    }

    #[test]
    fn rg_line_single_replicates_for_multi_file() {
        let p = try_parse(&[
            "--readFilesIn",
            "r1.fq,r2.fq",
            "--outSAMattrRGline",
            "ID:foo",
        ])
        .unwrap();
        assert_eq!(
            p.rg_ids().unwrap(),
            vec!["foo".to_string(), "foo".to_string()]
        );
    }

    #[test]
    fn rg_line_missing_id_prefix_errors() {
        let err =
            try_parse(&["--readFilesIn", "r.fq", "--outSAMattrRGline", "SM:oops"]).unwrap_err();
        assert!(err.to_string().contains("ID:"));
    }

    #[test]
    fn rg_line_count_mismatch_errors() {
        // 1 input file, 2 RG entries — mismatch (ids.len()>1 && != n_files).
        let err = try_parse(&[
            "--readFilesIn",
            "r1.fq",
            "--outSAMattrRGline",
            "ID:a",
            ",",
            "ID:b",
        ])
        .unwrap_err();
        assert!(err.to_string().contains(
            "number of input read files: 1 does not agree with number of read group RG entries: 2"
        ));
    }

    #[test]
    fn validate_rg_attr_without_line_errors() {
        let err =
            try_parse(&["--readFilesIn", "r.fq", "--outSAMattributes", "NH", "RG"]).unwrap_err();
        assert!(err.to_string().contains("RG"));
    }

    #[test]
    fn run_rng_seed_override() {
        let p = try_parse(&["--readFilesIn", "r.fq", "--runRNGseed", "42"]).unwrap();
        assert_eq!(p.run_rng_seed, 42);
    }

    #[test]
    fn quant_transcriptome_sam_default() {
        use crate::quant::transcriptome::QuantTranscriptomeSAMoutput;
        let p = try_parse(&["--readFilesIn", "r.fq"]).unwrap();
        assert!(!p.quant_transcriptome_sam());
        assert_eq!(
            p.quant_transcriptome_sam_output,
            QuantTranscriptomeSAMoutput::BanSingleEndBanIndelsExtendSoftclip
        );
    }

    #[test]
    fn unknown_quant_mode_is_rejected() {
        assert!(try_parse(&["--readFilesIn", "r.fq", "--quantMode", "GeneVelocyto"]).is_err());
        // Not a STAR value either (Parameters.cpp:898-936 allows only these two).
        assert!(try_parse(&["--readFilesIn", "r.fq", "--quantMode", "GeneSplicing"]).is_err());
        assert!(
            try_parse(&[
                "--readFilesIn",
                "r.fq",
                "--quantMode",
                "TranscriptomeSAM",
                "Genecounts"
            ])
            .is_err()
        );
        assert!(try_parse(&["--readFilesIn", "r.fq", "--quantMode", "-"]).is_ok());
        assert!(try_parse(&["--readFilesIn", "r.fq", "--quantMode", "TranscriptomeSAM"]).is_ok());
    }

    #[test]
    fn splicing_status_tag_is_opt_in() {
        let p = try_parse(&[
            "--readFilesIn",
            "r.fq",
            "--outSAMtype",
            "BAM",
            "Unsorted",
            "--outSAMattributes",
            "All",
        ])
        .unwrap();
        assert!(!p.out_sam_splicing_status());
        let p = try_parse(&["--readFilesIn", "r.fq", "--outSAMsplicingStatus", "Yes"]).unwrap();
        assert!(p.out_sam_splicing_status());
        assert!(p.out_sam_attributes.contains(SamAttributes::NH));
        // Not a value of STAR's --outSAMattributes.
        assert!(
            try_parse(&[
                "--readFilesIn",
                "r.fq",
                "--outSAMattributes",
                "Standard",
                "sp"
            ])
            .is_err()
        );
        assert!(try_parse(&["--readFilesIn", "r.fq", "--outSAMsplicingStatus", "yes"]).is_err());
    }

    #[test]
    fn quant_gene_splicing_is_opt_in() {
        let p = try_parse(&["--readFilesIn", "r.fq", "--quantMode", "TranscriptomeSAM"]).unwrap();
        assert!(!p.quant_gene_splicing());
        let p = try_parse(&[
            "--readFilesIn",
            "r.fq",
            "--quantMode",
            "TranscriptomeSAM",
            "--quantGeneSplicing",
            "Yes",
        ])
        .unwrap();
        assert!(p.quant_gene_splicing());
        assert!(p.quant_transcriptome_sam());
        assert!(try_parse(&["--readFilesIn", "r.fq", "--quantGeneSplicing", "1"]).is_err());
    }

    #[test]
    fn quant_transcriptome_sam_enabled() {
        let p = try_parse(&["--readFilesIn", "r.fq", "--quantMode", "TranscriptomeSAM"]).unwrap();
        assert!(p.quant_transcriptome_sam());
        assert!(!p.quant_gene_counts());
    }

    #[test]
    fn quant_transcriptome_sam_output_override() {
        use crate::quant::transcriptome::QuantTranscriptomeSAMoutput;
        let p = try_parse(&[
            "--readFilesIn",
            "r.fq",
            "--quantTranscriptomeSAMoutput",
            "BanSingleEnd",
        ])
        .unwrap();
        assert_eq!(
            p.quant_transcriptome_sam_output,
            QuantTranscriptomeSAMoutput::BanSingleEnd
        );

        let p = try_parse(&[
            "--readFilesIn",
            "r.fq",
            "--quantTranscriptomeSAMoutput",
            "BanSingleEnd_ExtendSoftclip",
        ])
        .unwrap();
        assert_eq!(
            p.quant_transcriptome_sam_output,
            QuantTranscriptomeSAMoutput::BanSingleEndExtendSoftclip
        );
    }

    #[test]
    fn validate_transcriptome_sam_at_genome_generate_needs_gtf() {
        let err = try_parse(&[
            "--runMode",
            "genomeGenerate",
            "--genomeFastaFiles",
            "g.fa",
            "--quantMode",
            "TranscriptomeSAM",
        ])
        .unwrap_err();
        assert!(err.to_string().contains("TranscriptomeSAM"));
        assert!(err.to_string().contains("sjdbGTFfile"));
    }

    #[test]
    fn validate_transcriptome_sam_at_align_reads_tolerates_no_gtf() {
        // alignReads: if --sjdbGTFfile is absent, the check is deferred to
        // GenomeIndex::load which will either find transcriptInfo.tab in
        // --genomeDir or surface a clear error at load time.
        try_parse(&["--readFilesIn", "r.fq", "--quantMode", "TranscriptomeSAM"]).unwrap();
    }

    #[test]
    fn validate_transcriptome_sam_with_gtf_ok() {
        try_parse(&[
            "--readFilesIn",
            "r.fq",
            "--quantMode",
            "TranscriptomeSAM",
            "--sjdbGTFfile",
            "genes.gtf",
        ])
        .unwrap();
    }

    #[test]
    fn sj_stitch_mismatch() {
        let p = try_parse(&[
            "--readFilesIn",
            "r.fq",
            "--alignSJstitchMismatchNmax",
            "1",
            "-1",
            "2",
            "3",
        ])
        .unwrap();
        assert_eq!(p.align_sj_stitch_mismatch_nmax, vec![1, -1, 2, 3]);
    }

    #[test]
    fn output_path_bare_dot_prefix() {
        let p = try_parse(&["--readFilesIn", "r.fq", "--outFileNamePrefix", "SAMPLE."]).unwrap();
        assert_eq!(p.out_file_name_prefix, "SAMPLE.");
        assert_eq!(
            p.output_path("Aligned.out.bam"),
            PathBuf::from("SAMPLE.Aligned.out.bam")
        );
        assert_eq!(
            p.output_path("Log.final.out"),
            PathBuf::from("SAMPLE.Log.final.out")
        );
    }

    #[test]
    fn output_path_trailing_slash_prefix() {
        let p = try_parse(&["--readFilesIn", "r.fq", "--outFileNamePrefix", "out/"]).unwrap();
        assert_eq!(
            p.output_path("Aligned.out.bam"),
            PathBuf::from("out/Aligned.out.bam")
        );
    }

    #[test]
    fn output_path_default_prefix() {
        let p = try_parse(&["--readFilesIn", "r.fq"]).unwrap();
        assert_eq!(
            p.output_path("Aligned.out.bam"),
            PathBuf::from("./Aligned.out.bam")
        );
    }

    #[test]
    fn output_path_path_with_underscore() {
        let p = try_parse(&[
            "--readFilesIn",
            "r.fq",
            "--outFileNamePrefix",
            "/out/sample1_",
        ])
        .unwrap();
        assert_eq!(
            p.output_path("Aligned.out.bam"),
            PathBuf::from("/out/sample1_Aligned.out.bam")
        );
    }

    #[test]
    fn test_parse_mem_bytes_raw() {
        assert_eq!(parse_mem_bytes("0").unwrap(), 0);
        assert_eq!(parse_mem_bytes("1024").unwrap(), 1024);
        assert_eq!(parse_mem_bytes("31000000000").unwrap(), 31_000_000_000);
    }

    #[test]
    fn test_parse_mem_bytes_suffixes() {
        assert_eq!(parse_mem_bytes("1K").unwrap(), 1024);
        assert_eq!(parse_mem_bytes("1k").unwrap(), 1024);
        assert_eq!(parse_mem_bytes("1M").unwrap(), 1024 * 1024);
        assert_eq!(parse_mem_bytes("1m").unwrap(), 1024 * 1024);
        assert_eq!(parse_mem_bytes("1G").unwrap(), 1024 * 1024 * 1024);
        assert_eq!(parse_mem_bytes("1g").unwrap(), 1024 * 1024 * 1024);
        assert_eq!(parse_mem_bytes("1T").unwrap(), 1024_u64.pow(4));
        assert_eq!(parse_mem_bytes("1t").unwrap(), 1024_u64.pow(4));
        assert_eq!(parse_mem_bytes("64G").unwrap(), 64 * 1024 * 1024 * 1024);
        assert_eq!(parse_mem_bytes("31G").unwrap(), 31 * 1024 * 1024 * 1024);
    }

    #[test]
    fn test_parse_mem_bytes_errors() {
        assert!(parse_mem_bytes("abc").is_err());
        assert!(parse_mem_bytes("1X").is_err());
        assert!(parse_mem_bytes("").is_err());
        assert!(parse_mem_bytes("-1G").is_err());
    }

    #[test]
    fn align_ends_type_parses_ext_matrix() {
        use std::str::FromStr;
        assert_eq!(
            AlignEndsType::from_str("Local").unwrap().ext,
            [[false; 2]; 2]
        );
        assert_eq!(
            AlignEndsType::from_str("EndToEnd").unwrap().ext,
            [[true, true], [true, true]]
        );
        assert_eq!(
            AlignEndsType::from_str("Extend5pOfRead1").unwrap().ext,
            [[true, false], [false, false]]
        );
        assert_eq!(
            AlignEndsType::from_str("Extend5pOfReads12").unwrap().ext,
            [[true, false], [true, false]]
        );
        assert_eq!(
            AlignEndsType::from_str("Extend3pOfRead1").unwrap().ext,
            [[false, true], [false, false]]
        );
        assert!(AlignEndsType::from_str("Bogus").is_err());
    }

    /// STAR refuses `MultiGeneUMI_CR` unless the dedup is exactly `1MM_CR`
    /// (`ParametersSolo.cpp:463-468`): the filter decides ownership from the
    /// corrected-UMI map, which only the CellRanger dedup builds. We accepted
    /// the combination silently and counted with an uncorrected map.
    #[test]
    fn multi_gene_umi_cr_requires_the_cellranger_dedup() {
        // The solo validation block only runs in solo mode, which is also the
        // only mode where these flags mean anything.
        let base = [
            "--readFilesIn",
            "cdna.fq",
            "bc.fq",
            "--soloType",
            "CB_UMI_Simple",
            "--sjdbGTFfile",
            "genes.gtf",
            "--soloCBwhitelist",
            "wl.txt",
            "--soloUMIfiltering",
            "MultiGeneUMI_CR",
        ];

        // Paired with 1MM_CR: accepted.
        let mut ok = base.to_vec();
        ok.extend_from_slice(&["--soloUMIdedup", "1MM_CR"]);
        assert!(try_parse(&ok).is_ok());

        // Default dedup (1MM_All) and any other single value: refused.
        assert!(try_parse(&base).is_err(), "default dedup should be refused");
        let mut wrong = base.to_vec();
        wrong.extend_from_slice(&["--soloUMIdedup", "Exact"]);
        assert!(try_parse(&wrong).is_err());

        // More than one dedup value is refused even when 1MM_CR is among them,
        // matching STAR's `typesIn.size()>1` half of the condition.
        let mut multi = base.to_vec();
        multi.extend_from_slice(&["--soloUMIdedup", "1MM_CR", "Exact"]);
        assert!(try_parse(&multi).is_err());

        // The pairing rule applies only to MultiGeneUMI_CR.
        assert!(
            try_parse(&[
                "--readFilesIn",
                "cdna.fq",
                "bc.fq",
                "--soloType",
                "CB_UMI_Simple",
                "--sjdbGTFfile",
                "genes.gtf",
                "--soloCBwhitelist",
                "wl.txt",
                "--soloUMIfiltering",
                "MultiGeneUMI"
            ])
            .is_ok()
        );
    }

    /// The STARsolo barcode tags parse into their own flags
    /// (`Parameters_samAttributes.cpp:111-165`).
    #[test]
    fn solo_sam_attributes_parse() {
        let p = try_parse(&[
            "--readFilesIn",
            "r.fq",
            "--outSAMtype",
            "BAM",
            "Unsorted",
            "--outSAMattributes",
            "NH",
            "HI",
            "CR",
            "CY",
            "UR",
            "UY",
            "sM",
            "sS",
            "sQ",
            "GX",
            "GN",
        ])
        .unwrap();
        let a = p.out_sam_attributes;
        for flag in [
            SamAttributes::CR,
            SamAttributes::CY,
            SamAttributes::UR,
            SamAttributes::UY,
            SamAttributes::SM,
            SamAttributes::SS,
            SamAttributes::SQ,
            SamAttributes::GX,
            SamAttributes::GN,
        ] {
            assert!(a.contains(flag), "missing {flag:?}");
        }
        // Not in the preset sets.
        assert!(!SamAttributes::ALL.intersects(SamAttributes::SOLO_TAGS));
        assert!(try_parse(&["--readFilesIn", "r.fq", "--outSAMattributes", "Cb"]).is_err());
    }

    /// `CB`/`UB` are filled when the sorted BAM is written, so STAR refuses them
    /// with any other output type, and refuses `UB` outright for `CB_samTagOut`
    /// (no UMI collapsing there). `ParametersSolo.cpp:403-435`.
    #[test]
    fn solo_attributes_require_bam_output() {
        for tag in ["CR", "UR", "CB", "sM", "sS", "GX", "GN"] {
            let err = try_parse(&["--readFilesIn", "r.fq", "--outSAMattributes", "NH", tag])
                .unwrap_err()
                .to_string();
            assert!(err.contains("requires BAM output"), "{tag}: {err}");
        }
        // gx/gn are not in STAR's samAttrRequiresBAM list.
        let unsorted = ["--outSAMtype", "BAM", "Unsorted"];
        let mut args = vec!["--readFilesIn", "r.fq", "--outSAMattributes", "NH", "GX"];
        args.extend_from_slice(&unsorted);
        assert!(try_parse(&args).is_ok());
    }

    #[test]
    fn cb_ub_attributes_require_a_sorted_bam_and_a_gene_feature() {
        let solo = [
            "--readFilesIn",
            "cdna.fq",
            "bc.fq",
            "--soloType",
            "CB_UMI_Simple",
            "--sjdbGTFfile",
            "genes.gtf",
            "--soloCBwhitelist",
            "wl.txt",
        ];
        let with = |extra: &[&str]| {
            let mut v = solo.to_vec();
            v.extend_from_slice(extra);
            try_parse(&v)
        };

        let sorted = ["--outSAMtype", "BAM", "SortedByCoordinate"];
        let mut ok = solo.to_vec();
        ok.extend_from_slice(&sorted);
        ok.extend_from_slice(&["--outSAMattributes", "NH", "CB", "UB"]);
        assert!(try_parse(&ok).is_ok());

        // SAM text and unsorted BAM: refused.
        assert!(with(&["--outSAMattributes", "NH", "CB"]).is_err());
        assert!(
            with(&[
                "--outSAMtype",
                "BAM",
                "Unsorted",
                "--outSAMattributes",
                "NH",
                "UB"
            ])
            .is_err()
        );

        // `--outStd SAM` means nothing to a BAM run (`Parameters.cpp:668-669`
        // reads it only under `--outSAMtype SAM`): the sorted BAM is still
        // written, so CB is accepted.
        let mut std_sam = solo.to_vec();
        std_sam.extend_from_slice(&sorted);
        std_sam.extend_from_slice(&["--outStd", "SAM", "--outSAMattributes", "NH", "CB"]);
        assert!(try_parse(&std_sam).is_ok());

        // Sorted BAM but a non-gene first feature: refused.
        let mut sj_first = solo.to_vec();
        sj_first.extend_from_slice(&sorted);
        sj_first.extend_from_slice(&[
            "--soloFeatures",
            "SJ",
            "Gene",
            "--outSAMattributes",
            "NH",
            "CB",
        ]);
        assert!(try_parse(&sj_first).is_err());

        // CB_samTagOut corrects the barcode inline: CB needs no sorted BAM, and
        // UB does not exist at all. (Its only allowed match types are Exact and
        // 1MM, so the 1MM_multi default has to be overridden.)
        let tag_out = [
            "--readFilesIn",
            "cdna.fq",
            "bc.fq",
            "--soloType",
            "CB_samTagOut",
            "--soloCBwhitelist",
            "wl.txt",
            "--soloCBmatchWLtype",
            "1MM",
            "--outSAMtype",
            "BAM",
            "Unsorted",
        ];
        let mut cb_only = tag_out.to_vec();
        cb_only.extend_from_slice(&["--outSAMattributes", "NH", "CB"]);
        assert!(try_parse(&cb_only).is_ok());
        let mut with_ub = tag_out.to_vec();
        with_ub.extend_from_slice(&["--outSAMattributes", "NH", "UB"]);
        assert!(try_parse(&with_ub).is_err());
    }

    /// Velocyto needs the Gene feature's readInfo, and STAR refuses it with
    /// SmartSeq (`ParametersSolo.cpp:238-241`).
    #[test]
    fn velocyto_refusals() {
        let base = |features: &[&'static str], solo_type: &'static str| {
            let mut v = vec![
                "--readFilesIn",
                "cdna.fq",
                "bc.fq",
                "--soloType",
                solo_type,
                "--soloCBwhitelist",
                "wl.txt",
                "--soloFeatures",
            ];
            v.extend_from_slice(features);
            v
        };
        assert!(try_parse(&base(&["Gene", "Velocyto"], "CB_UMI_Simple")).is_ok());
        let err = try_parse(&base(&["GeneFull", "Velocyto"], "CB_UMI_Simple")).unwrap_err();
        assert!(err.to_string().contains("requires Gene"), "{err}");
        let mut smart_seq = base(&["Gene", "Velocyto"], "SmartSeq");
        smart_seq.extend_from_slice(&["--readFilesManifest", "manifest.tsv"]);
        let err = try_parse(&smart_seq).unwrap_err();
        assert!(
            err.to_string()
                .contains("presently not compatible with --soloType SmartSeq"),
            "{err}"
        );
    }

    #[test]
    fn solo_cellranger_summary_is_yes_or_no() {
        let p = try_parse(&["--readFilesIn", "r.fq"]).unwrap();
        assert!(!p.solo_cellranger_summary());
        let p = try_parse(&["--readFilesIn", "r.fq", "--soloCellRangerSummary", "Yes"]).unwrap();
        assert!(p.solo_cellranger_summary());
        assert!(try_parse(&["--readFilesIn", "r.fq", "--soloCellRangerSummary", "yes"]).is_err());
    }

    #[test]
    fn out_sam_order_accepts_star_values_rejects_others() {
        assert!(try_parse(&["--readFilesIn", "r.fq", "--outSAMorder", "Paired"]).is_ok());
        assert!(
            try_parse(&[
                "--readFilesIn",
                "r.fq",
                "--outSAMorder",
                "PairedKeepInputOrder"
            ])
            .is_ok()
        );
        assert!(try_parse(&["--readFilesIn", "r.fq", "--outSAMorder", "Nope"]).is_err());
    }

    #[test]
    fn align_ends_type_rejected_at_cli() {
        assert!(try_parse(&["--readFilesIn", "r.fq", "--alignEndsType", "EndToEnd"]).is_ok());
        assert!(try_parse(&["--readFilesIn", "r.fq", "--alignEndsType", "Bogus"]).is_err());
    }

    #[test]
    fn xs_strand_field_intron_motif_adds_xs_to_attrs() {
        let p = try_parse(&[
            "--readFilesIn",
            "r.fq",
            "--outSAMstrandField",
            "intronMotif",
        ])
        .unwrap();
        assert!(p.out_sam_attributes.contains(SamAttributes::XS));
        assert_eq!(p.out_sam_strand_field, "intronMotif");
    }

    #[test]
    fn xs_without_intron_motif_enables_intron_motif() {
        // Explicit XS in attrs turns on intronMotif, as STAR.
        let p = try_parse(&[
            "--readFilesIn",
            "r.fq",
            "--outSAMattributes",
            "NH",
            "HI",
            "XS",
        ])
        .unwrap();
        assert_eq!(p.out_sam_strand_field, "intronMotif");
        assert!(p.out_sam_attributes.contains(SamAttributes::XS));
    }

    #[test]
    fn xs_absent_by_default() {
        let p = try_parse(&["--readFilesIn", "r.fq"]).unwrap();
        assert!(!p.out_sam_attributes.contains(SamAttributes::XS));
        assert_eq!(p.out_sam_strand_field, "None");
    }

    #[test]
    fn xs_stripped_from_all_preset_without_intron_motif() {
        // "All" includes XS but it is stripped unless intronMotif is also set.
        let p = try_parse(&[
            "--readFilesIn",
            "r.fq",
            "--outSAMattributes",
            "All",
            "--outSAMtype",
            "BAM",
            "Unsorted",
        ])
        .unwrap();
        assert_eq!(p.out_sam_strand_field, "None");
        assert!(!p.out_sam_attributes.contains(SamAttributes::XS));
    }

    #[test]
    fn solo_cb_type_string_is_refused_rather_than_mispacked() {
        let base = [
            "--readFilesIn",
            "cdna.fq",
            "bc.fq",
            "--soloType",
            "CB_UMI_Simple",
            "--soloCBwhitelist",
            "wl.txt",
            "--sjdbGTFfile",
            "genes.gtf",
            "--soloCBstart",
            "1",
            "--soloCBlen",
            "16",
            "--soloUMIstart",
            "17",
            "--soloUMIlen",
            "10",
        ];
        let with = |extra: &[&str]| {
            let mut a = base.to_vec();
            a.extend_from_slice(extra);
            try_parse(&a)
        };
        assert!(with(&["--soloCBtype", "Sequence"]).is_ok());
        // `String` needs a whitelist representation this does not have; packing
        // a non-ACGT barcode into 2 bits per base would produce nonsense.
        assert!(with(&["--soloCBtype", "String"]).is_err());
    }
}
