//! Cell-barcode whitelist loading and read-stage CB/UMI matching (Phase 14.2).
//!
//! Faithful port of STAR's `SoloReadBarcode_getCBandUMI.cpp` read stage:
//! barcodes are 2-bit packed (seq[0] in the high bits) into a `u64` and the
//! whitelist is a sorted array searched by binary search. Exact match,
//! single-N correction, and 1-mismatch (1MM / 1MM_multi) correction follow
//! STAR's enumeration exactly.
//!
//! The 1MM_multi *posterior* resolution (count + quality weighted) is a
//! collation-stage concern and is deferred to Phase 14.4 — here a multi-match
//! read records all candidate whitelist indices plus the mismatch-position
//! quality, exactly as STAR's `cbMatchString`.

use crate::error::Error;
use crate::io::fastq::{decode_base, encode_base};
use crate::stats::ShardedU64;
use flate2::read::MultiGzDecoder;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;
use std::str::FromStr;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Mutex, OnceLock};

/// Maximum barcode length representable in a `u64` (32 × 2-bit bases).
pub const CB_LEN_MAX: usize = 32;

// ---------------------------------------------------------------------------
// Barcode packing
// ---------------------------------------------------------------------------

/// Result of packing an encoded barcode into a `u64`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PackResult {
    /// No ambiguous bases; the packed value.
    NoN(u64),
    /// Exactly one `N`; `packed` has `A` (0) at the N position.
    OneN { packed: u64, pos: usize },
    /// More than one `N` — uncorrectable.
    ManyN,
}

/// 2-bit pack an encoded barcode (`0=A,1=C,2=G,3=T,4=N`) with `seq[0]` in the
/// high bits, matching STAR's `convertNuclStrToInt64`.
pub fn pack_barcode(seq: &[u8]) -> PackResult {
    let len = seq.len();
    let mut packed: u64 = 0;
    let mut n_pos: Option<usize> = None;
    let mut n_count = 0usize;
    for (i, &b) in seq.iter().enumerate() {
        let shift = 2 * (len - 1 - i);
        if b >= 4 {
            n_count += 1;
            if n_count > 1 {
                return PackResult::ManyN;
            }
            n_pos = Some(i);
            // leave 0 (A) at this position; correction substitutes all 4 bases
        } else {
            packed |= (b as u64) << shift;
        }
    }
    match n_pos {
        None => PackResult::NoN(packed),
        Some(pos) => PackResult::OneN { packed, pos },
    }
}

/// Unpack a `u64` of `len` 2-bit bases back to an ASCII `ACGT` string
/// (`seq[0]` from the high bits).
pub fn unpack_barcode(packed: u64, len: usize) -> String {
    (0..len)
        .map(|i| {
            let shift = 2 * (len - 1 - i);
            decode_base(((packed >> shift) & 0b11) as u8) as char
        })
        .collect()
}

/// Bit shift for the base at sequence index `pos` in a `len`-base packing.
#[inline]
fn shift_for(pos: usize, len: usize) -> u32 {
    (2 * (len - 1 - pos)) as u32
}

// ---------------------------------------------------------------------------
// Match-type configuration (--soloCBmatchWLtype)
// ---------------------------------------------------------------------------

/// Flags decoded from `--soloCBmatchWLtype`. Mirrors STAR's `CBmatchWL`
/// boolean fields one-for-one, so the multiple bools are intentional.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[allow(clippy::struct_excessive_bools)]
pub struct CbMatchType {
    /// Allow a single mismatch to the whitelist.
    pub mm1: bool,
    /// Keep multiple 1MM candidates for posterior resolution.
    pub mm1_multi: bool,
    /// Allow multiple matches for the N-substitution path.
    pub mm1_multi_nbase: bool,
    /// Add pseudocounts in posterior resolution (collation stage).
    pub pseudocounts: bool,
}

impl CbMatchType {
    /// STAR's `CBmatchWL.oneExact`: true for every match type except the
    /// pseudocount ones (`ParametersSolo.cpp`). A barcode corrected to a single
    /// whitelist entry then only counts if that entry was also seen exactly.
    pub fn one_exact(self) -> bool {
        !self.pseudocounts
    }
}

impl FromStr for CbMatchType {
    type Err = String;
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "Exact" => Ok(Self {
                mm1: false,
                mm1_multi: false,
                mm1_multi_nbase: false,
                pseudocounts: false,
            }),
            "1MM" => Ok(Self {
                mm1: true,
                mm1_multi: false,
                mm1_multi_nbase: false,
                pseudocounts: false,
            }),
            "1MM_multi" => Ok(Self {
                mm1: true,
                mm1_multi: true,
                mm1_multi_nbase: false,
                pseudocounts: false,
            }),
            "1MM_multi_pseudocounts" => Ok(Self {
                mm1: true,
                mm1_multi: true,
                mm1_multi_nbase: false,
                pseudocounts: true,
            }),
            "1MM_multi_Nbase_pseudocounts" => Ok(Self {
                mm1: true,
                mm1_multi: true,
                mm1_multi_nbase: true,
                pseudocounts: true,
            }),
            _ => Err(format!(
                "unknown soloCBmatchWLtype '{s}'; expected Exact, 1MM, 1MM_multi, 1MM_multi_pseudocounts, or 1MM_multi_Nbase_pseudocounts"
            )),
        }
    }
}

// ---------------------------------------------------------------------------
// Match result
// ---------------------------------------------------------------------------

/// One candidate whitelist barcode reachable by a single edit, plus the quality
/// of the mismatched base (for posterior resolution at collation).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CbCandidate {
    /// Index into the sorted whitelist.
    pub wl_index: u32,
    /// 0-based mismatch position in the read barcode.
    pub mismatch_pos: usize,
    /// Raw Phred+33 quality byte at the mismatch position.
    pub mismatch_qual: u8,
}

/// Outcome of matching one cell barcode to the whitelist. The negative STAR
/// `cbMatch` codes map to the rejection variants.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CbMatch {
    /// Exact whitelist hit (cbMatch=0); carries the sorted whitelist index.
    Exact(u32),
    /// Unambiguous single-edit correction (cbMatch=1).
    Corrected(u32),
    /// Multiple 1MM candidates kept for later posterior resolution (cbMatch>1).
    Multi(Vec<CbCandidate>),
    /// No whitelist match within one edit (cbMatch=-1).
    NoMatch,
    /// More than one `N` in the barcode (cbMatch=-2).
    NinCb,
    /// >1 whitelist match but `mm1_multi` not enabled (cbMatch=-3).
    MultMatchRejected,
}

impl CbMatch {
    /// STAR's `cbMatch` code for this outcome, as reported in the `sM` SAM tag
    /// (`SoloReadBarcode_getCBandUMI.cpp:9-90`). Multi-match carries the number
    /// of whitelist candidates.
    pub fn star_code(&self) -> i32 {
        match self {
            Self::Exact(_) => 0,
            Self::Corrected(_) => 1,
            Self::Multi(cands) => cands.len() as i32,
            Self::NoMatch => -1,
            Self::NinCb => -2,
            Self::MultMatchRejected => -3,
        }
    }

    /// Whitelist index when the barcode resolved to a single cell.
    pub fn resolved_index(&self) -> Option<u32> {
        match self {
            Self::Exact(i) | Self::Corrected(i) => Some(*i),
            _ => None,
        }
    }
}

impl UmiCheck {
    /// STAR's `umiCheck` code, which overwrites `cbMatch` (and so the `sM` tag)
    /// when the UMI is rejected. A valid UMI leaves the CB code in place.
    pub fn star_code(&self) -> Option<i32> {
        match self {
            Self::Ok(_) => None,
            Self::NinUmi => Some(-23),
            Self::Homopolymer => Some(-24),
        }
    }
}

// ---------------------------------------------------------------------------
// UMI validity (matches STAR umiCheck=-23 / -24)
// ---------------------------------------------------------------------------

/// Outcome of validating a UMI.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UmiCheck {
    /// Valid UMI; carries the packed value.
    Ok(u64),
    /// Contains an `N` (cbMatch=-23).
    NinUmi,
    /// Exact homopolymer, e.g. all-A (cbMatch=-24).
    Homopolymer,
}

/// Validate a UMI: reject any `N`, then reject exact homopolymers.
pub fn check_umi(umi_seq: &[u8]) -> UmiCheck {
    match pack_barcode(umi_seq) {
        PackResult::ManyN | PackResult::OneN { .. } => UmiCheck::NinUmi,
        PackResult::NoN(packed) => {
            if is_homopolymer(umi_seq) {
                UmiCheck::Homopolymer
            } else {
                UmiCheck::Ok(packed)
            }
        }
    }
}

fn is_homopolymer(seq: &[u8]) -> bool {
    match seq.first() {
        None => false,
        Some(&first) => seq.iter().all(|&b| b == first),
    }
}

// ---------------------------------------------------------------------------
// Whitelist
// ---------------------------------------------------------------------------

/// Cell-barcode whitelist. `List` is an explicit, sorted, de-duplicated set of
/// packed barcodes; `NoWhitelist` corresponds to `--soloCBwhitelist None`.
pub enum CbWhitelist {
    List {
        /// Sorted unique packed barcodes (binary-search target).
        sorted: Vec<u64>,
        /// `orig_index[k]` = line number of `sorted[k]` in the whitelist file,
        /// for `barcodes.tsv` column ordering (Phase 14.4).
        orig_index: Vec<u32>,
        /// Per-whitelist-index exact-match read counts (posterior prior).
        exact_counts: Vec<AtomicU64>,
        /// Barcode length in bases.
        len: usize,
    },
    /// `--soloCBwhitelist None`: every valid (N-free) barcode is a cell. A read's
    /// index is its barcode's position in `order` (first seen); each feature's
    /// output whitelist is built from its counted reads ([`Self::feature_list`]).
    NoWhitelist {
        len: usize,
        seen: dashmap::DashMap<u64, u32>,
        order: Mutex<Vec<u64>>,
        /// The barcodes `CB` tags are named from: the last feature's whitelist,
        /// STAR's `pSolo.cbWLstr` once every feature ran.
        tag_list: OnceLock<Vec<u64>>,
    },
}

impl CbWhitelist {
    /// `--soloCBwhitelist None` for barcodes of `len` bases.
    pub fn no_whitelist(len: usize) -> Self {
        Self::NoWhitelist {
            len,
            seen: dashmap::DashMap::new(),
            order: Mutex::new(Vec::new()),
            tag_list: OnceLock::new(),
        }
    }

    /// `--soloCBwhitelist None`: the whitelist of one feature, the barcodes of
    /// its counted reads (`cbs`, read indices) sorted (STAR rebuilds `cbWL` from
    /// the feature's `cbReadCountMap`, `SoloFeature_sumThreads.cpp:21-38`), and
    /// each read index's position in it (`u32::MAX` if absent). `None` for a
    /// real whitelist.
    pub fn feature_list(
        &self,
        cbs: impl IntoIterator<Item = u32>,
    ) -> Option<(CbWhitelist, Vec<u32>)> {
        let Self::NoWhitelist { len, order, .. } = self else {
            return None;
        };
        let order = order.lock().unwrap();
        let mut sorted: Vec<u64> = cbs.into_iter().map(|i| order[i as usize]).collect();
        sorted.sort_unstable();
        sorted.dedup();
        let index: Vec<u32> = order
            .iter()
            .map(|p| sorted.binary_search(p).map_or(u32::MAX, |i| i as u32))
            .collect();
        let list = Self::List {
            orig_index: (0..sorted.len() as u32).collect(),
            sorted,
            // No exact counts: nothing is corrected without a whitelist.
            exact_counts: Vec::new(),
            len: *len,
        };
        Some((list, index))
    }

    /// `--soloCBwhitelist None`: set the whitelist `CB` tags are named from
    /// (the first call wins).
    pub fn set_tag_list(&self, list: &CbWhitelist) {
        if let (Self::NoWhitelist { tag_list, .. }, Self::List { sorted, .. }) = (self, list) {
            let _ = tag_list.set(sorted.clone());
        }
    }

    /// Number of whitelist barcodes (0 for `NoWhitelist`).
    pub fn len(&self) -> usize {
        match self {
            Self::List { sorted, .. } => sorted.len(),
            Self::NoWhitelist { .. } => 0,
        }
    }

    /// True if the whitelist has no barcodes.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Barcode length in bases.
    pub fn barcode_len(&self) -> usize {
        match self {
            Self::List { len, .. } | Self::NoWhitelist { len, .. } => *len,
        }
    }

    /// Decode the whitelist barcode at sorted index `idx` to an ASCII string.
    pub fn barcode_string(&self, idx: u32) -> Option<String> {
        match self {
            Self::List { sorted, len, .. } => {
                sorted.get(idx as usize).map(|&p| unpack_barcode(p, *len))
            }
            Self::NoWhitelist { tag_list, len, .. } => tag_list
                .get()?
                .get(idx as usize)
                .map(|&p| unpack_barcode(p, *len)),
        }
    }

    /// Append the ASCII `ACGT` barcode at sorted index `idx` to `out` without
    /// allocating a `String` — used when writing the full whitelist to
    /// `barcodes.tsv` (millions of lines). Appends nothing for an out-of-range
    /// index or `NoWhitelist`.
    pub fn unpack_barcode_into(&self, idx: u32, out: &mut Vec<u8>) {
        if let Self::List { sorted, len, .. } = self
            && let Some(&packed) = sorted.get(idx as usize)
        {
            for i in 0..*len {
                let shift = 2 * (*len - 1 - i);
                out.push(decode_base(((packed >> shift) & 0b11) as u8));
            }
        }
    }

    /// Load a whitelist from a file (plain or gzip). One barcode per line;
    /// blank lines ignored. Barcodes are encoded, packed, sorted, de-duplicated.
    pub fn load(path: &Path) -> Result<Self, Error> {
        let (packed, len) = Self::load_packed(path)?;
        Ok(Self::from_packed_list(packed, len))
    }

    /// Build a `List` whitelist from packed barcodes (sort + dedup + index).
    pub fn from_packed_list(packed: Vec<u64>, len: usize) -> Self {
        let mut indexed: Vec<(u64, u32)> = packed
            .into_iter()
            .enumerate()
            .map(|(i, p)| (p, i as u32))
            .collect();
        indexed.sort_unstable_by_key(|&(p, _)| p);
        indexed.dedup_by_key(|&mut (p, _)| p);
        let sorted: Vec<u64> = indexed.iter().map(|&(p, _)| p).collect();
        let orig_index: Vec<u32> = indexed.iter().map(|&(_, i)| i).collect();
        let exact_counts = (0..sorted.len()).map(|_| AtomicU64::new(0)).collect();
        Self::List {
            sorted,
            orig_index,
            exact_counts,
            len,
        }
    }

    /// `CB_UMI_Complex`: combine per-segment whitelists into one whitelist of
    /// concatenated barcodes (the cartesian product, segment order = file order).
    /// Matching the assembled CB against this is equivalent to STARsolo's
    /// per-segment matching for both Exact and 1MM (a 1MM in the concatenation is
    /// a 1MM in exactly one segment). Errors if the combined length exceeds 32.
    pub fn load_complex(paths: &[std::path::PathBuf]) -> Result<Self, Error> {
        let segs: Vec<(Vec<u64>, usize)> = paths
            .iter()
            .map(|p| Self::load_packed(p))
            .collect::<Result<_, _>>()?;
        let total_len: usize = segs.iter().map(|(_, l)| l).sum();
        if total_len == 0 || total_len > CB_LEN_MAX {
            return Err(Error::from(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                format!("combined CB length {total_len} out of range (1..={CB_LEN_MAX})"),
            )));
        }
        let n_combos: usize = segs.iter().map(|(p, _)| p.len()).product();
        if n_combos > 100_000_000 {
            return Err(Error::from(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                format!("CB_UMI_Complex whitelist product is {n_combos} barcodes (too large)"),
            )));
        }
        let mut combined: Vec<u64> = vec![0];
        for (packed, len) in &segs {
            let mut next = Vec::with_capacity(combined.len() * packed.len());
            for &c in &combined {
                for &p in packed {
                    next.push((c << (2 * len)) | p);
                }
            }
            combined = next;
        }
        Ok(Self::from_packed_list(combined, total_len))
    }

    /// Read a whitelist file into raw packed barcodes + barcode length.
    fn load_packed(path: &Path) -> Result<(Vec<u64>, usize), Error> {
        let reader = open_maybe_gzip(path)?;
        let mut packed: Vec<u64> = Vec::new();
        let mut len: usize = 0;
        for (lineno, line) in reader.lines().enumerate() {
            let line = line.map_err(Error::from)?;
            let bc = line.trim();
            if bc.is_empty() {
                continue;
            }
            // STARsolo whitelists may carry a second column (e.g. translated
            // barcodes for multi-ome); take the first whitespace token.
            let bc = bc.split_whitespace().next().unwrap_or("");
            if bc.is_empty() {
                continue;
            }
            if len == 0 {
                len = bc.len();
                if len == 0 || len > CB_LEN_MAX {
                    return Err(Error::from(std::io::Error::new(
                        std::io::ErrorKind::InvalidData,
                        format!("whitelist barcode length {len} out of range (1..={CB_LEN_MAX})"),
                    )));
                }
            } else if bc.len() != len {
                return Err(Error::from(std::io::Error::new(
                    std::io::ErrorKind::InvalidData,
                    format!(
                        "whitelist barcode on line {} has length {} (expected {len})",
                        lineno + 1,
                        bc.len()
                    ),
                )));
            }
            let encoded: Vec<u8> = bc.bytes().map(encode_base).collect();
            match pack_barcode(&encoded) {
                PackResult::NoN(p) => packed.push(p),
                _ => {
                    return Err(Error::from(std::io::Error::new(
                        std::io::ErrorKind::InvalidData,
                        format!("whitelist barcode '{bc}' on line {} contains N", lineno + 1),
                    )));
                }
            }
        }
        if packed.is_empty() {
            return Err(Error::from(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                "whitelist is empty",
            )));
        }
        Ok((packed, len))
    }

    /// Binary-search the sorted whitelist for `packed`; returns the sorted index.
    fn search(&self, packed: u64) -> Option<u32> {
        match self {
            Self::List { sorted, .. } => sorted.binary_search(&packed).ok().map(|i| i as u32),
            Self::NoWhitelist { .. } => None,
        }
    }

    /// The whitelist position of an ASCII barcode, or `None` if it is not on
    /// the list. Used for files that name barcodes as text — the cluster
    /// assignment for `--soloFeatures Transcript3p`.
    pub fn index_of_barcode(&self, ascii: &[u8]) -> Option<u32> {
        let codes: Vec<u8> = ascii
            .iter()
            .map(|&b| crate::io::fastq::encode_base(b))
            .collect();
        match pack_barcode(&codes) {
            PackResult::NoN(packed) => self.search(packed),
            _ => None,
        }
    }

    /// Increment the exact-match count for sorted whitelist index `idx`.
    ///
    /// STAR counts a read here only when its final `cbMatch` is 0, i.e. the
    /// barcode matched exactly *and* the UMI passed
    /// (`SoloReadBarcode::addStats`, `SoloReadBarcode_getCBandUMI.cpp:93-100`;
    /// only a `MATCH_CellRanger` build also counts reads whose UMI fails), so
    /// the caller bumps it once the read's code is known. These counts feed
    /// `oneExact` and the 1MM_multi posterior.
    pub fn bump_exact(&self, idx: u32) {
        if let Self::List { exact_counts, .. } = self {
            exact_counts[idx as usize].fetch_add(1, Ordering::Relaxed);
        }
    }

    /// Snapshot of exact-match counts per sorted whitelist index (for the
    /// Phase 14.4 posterior). Empty for `NoWhitelist`.
    pub fn exact_count_snapshot(&self) -> Vec<u64> {
        match self {
            Self::List { exact_counts, .. } => exact_counts
                .iter()
                .map(|c| c.load(Ordering::Relaxed))
                .collect(),
            Self::NoWhitelist { .. } => Vec::new(),
        }
    }

    /// Match one cell barcode against the whitelist following STAR's read stage.
    ///
    /// `cb_seq` is encoded (`0..=4`); `cb_qual` is raw Phred+33 (parallel to
    /// `cb_seq`). On an exact hit the whitelist's exact-count is incremented.
    pub fn match_cb(&self, cb_seq: &[u8], cb_qual: &[u8], match_type: CbMatchType) -> CbMatch {
        let len = cb_seq.len();
        match self {
            // No whitelist: every N-free barcode is a cell, whatever the match
            // type (`SoloReadBarcode_getCBandUMI.cpp:18-28`).
            Self::NoWhitelist { seen, order, .. } => match pack_barcode(cb_seq) {
                PackResult::NoN(packed) => {
                    CbMatch::Exact(*seen.entry(packed).or_insert_with(|| {
                        let mut order = order.lock().unwrap();
                        order.push(packed);
                        (order.len() - 1) as u32
                    }))
                }
                _ => CbMatch::NinCb,
            },
            Self::List { .. } => match pack_barcode(cb_seq) {
                PackResult::ManyN => CbMatch::NinCb,
                PackResult::NoN(packed) => {
                    if let Some(idx) = self.search(packed) {
                        return CbMatch::Exact(idx);
                    }
                    if !match_type.mm1 {
                        return CbMatch::NoMatch;
                    }
                    // 1MM: every position × the 3 alternate bases.
                    let mut candidates: Vec<CbCandidate> = Vec::new();
                    for pos in 0..len {
                        let shift = shift_for(pos, len);
                        let orig = (packed >> shift) & 0b11;
                        for alt in 0u64..4 {
                            if alt == orig {
                                continue;
                            }
                            let cand = (packed & !(0b11 << shift)) | (alt << shift);
                            if let Some(idx) = self.search(cand) {
                                candidates.push(CbCandidate {
                                    wl_index: idx,
                                    mismatch_pos: pos,
                                    mismatch_qual: qual_at(cb_qual, pos),
                                });
                            }
                        }
                    }
                    Self::resolve(candidates, match_type.mm1_multi)
                }
                PackResult::OneN { packed, pos } => {
                    if !match_type.mm1 {
                        return CbMatch::NoMatch;
                    }
                    // Substitute all 4 bases at the single N position.
                    let shift = shift_for(pos, len);
                    let mut candidates: Vec<CbCandidate> = Vec::new();
                    for base in 0u64..4 {
                        let cand = (packed & !(0b11 << shift)) | (base << shift);
                        if let Some(idx) = self.search(cand) {
                            candidates.push(CbCandidate {
                                wl_index: idx,
                                mismatch_pos: pos,
                                mismatch_qual: qual_at(cb_qual, pos),
                            });
                        }
                    }
                    Self::resolve(candidates, match_type.mm1_multi_nbase)
                }
            },
        }
    }

    /// Turn a candidate list into a [`CbMatch`], honoring the multi flag.
    fn resolve(candidates: Vec<CbCandidate>, allow_multi: bool) -> CbMatch {
        match candidates.len() {
            0 => CbMatch::NoMatch,
            1 => CbMatch::Corrected(candidates[0].wl_index),
            _ => {
                if allow_multi {
                    CbMatch::Multi(candidates)
                } else {
                    CbMatch::MultMatchRejected
                }
            }
        }
    }
}

#[inline]
fn qual_at(qual: &[u8], pos: usize) -> u8 {
    qual.get(pos).copied().unwrap_or(b'!') // '!' = Phred 0
}

/// Open a file, transparently decompressing `.gz`.
fn open_maybe_gzip(path: &Path) -> Result<Box<dyn BufRead>, Error> {
    let file = File::open(path).map_err(|e| Error::io(e, path))?;
    let is_gz = path
        .extension()
        .is_some_and(|e| e.eq_ignore_ascii_case("gz"));
    if is_gz {
        Ok(Box::new(BufReader::new(MultiGzDecoder::new(file))))
    } else {
        Ok(Box::new(BufReader::new(file)))
    }
}

// ---------------------------------------------------------------------------
// Stats (STAR cbMatch categories)
// ---------------------------------------------------------------------------

/// STAR's `SoloReadBarcodeStats` (`SoloReadBarcodeStats.h`), written to
/// `Solo.out/Barcodes.stats`, plus the CB+UMI base-quality tally behind
/// `Summary.csv`'s "Q30 Bases in CB+UMI".
#[derive(Debug, Default)]
pub struct BarcodeStats {
    counts: [ShardedU64; BarcodeStats::NAMES.len()],
    q30_bases: ShardedU64,
    bases: ShardedU64,
}

impl BarcodeStats {
    /// STAR's names, in its order.
    pub const NAMES: [&'static str; 12] = [
        "noNoAdapter",
        "noNoUMI",
        "noNoCB",
        "noNinCB",
        "noNinUMI",
        "noUMIhomopolymer",
        "noNoWLmatch",
        "noTooManyMM",
        "noTooManyWLmatches",
        "yesWLmatchExact",
        "yesOneWLmatchWithMM",
        "yesMultWLmatchWithMM",
    ];
    const NO_NO_ADAPTER: usize = 0;
    const NO_NO_UMI: usize = 1;

    pub fn new() -> Self {
        Self::default()
    }

    /// Count one read by its final `cbMatch` code, STAR's
    /// `SoloReadBarcode::addStats` switch (`SoloReadBarcode_getCBandUMI.cpp:93-130`):
    /// a code it does not list falls to `default`, which counts as a
    /// multiple-match read.
    pub fn record(&self, code: i32) {
        let i = match code {
            0 => 9,
            1 => 10,
            -1 => 6,
            -2 => 3,
            -3 => 8,
            -11 => 2,
            -12 => 7,
            -23 => 4,
            -24 => 5,
            _ => 11,
        };
        self.counts[i].fetch_add(1, Ordering::Relaxed);
    }

    /// `CB_UMI_Complex` with no adapter within the mismatch budget: STAR counts
    /// it directly, outside `addStats` (`:340-343`).
    pub fn no_adapter(&self) {
        self.counts[Self::NO_NO_ADAPTER].fetch_add(1, Ordering::Relaxed);
    }

    /// `CB_UMI_Complex` with no extractable UMI (`:347-350`).
    pub fn no_umi(&self) {
        self.counts[Self::NO_NO_UMI].fetch_add(1, Ordering::Relaxed);
    }

    /// Add one read's CB+UMI `(Q30 bases, bases)` (`qualHist`, counted
    /// against `readQualityScoreBase + 30`).
    pub fn add_q30(&self, q30: u64, bases: u64) {
        self.q30_bases.fetch_add(q30, Ordering::Relaxed);
        self.bases.fetch_add(bases, Ordering::Relaxed);
    }

    /// The counts, in [`Self::NAMES`] order.
    pub fn values(&self) -> [u64; 12] {
        std::array::from_fn(|i| self.counts[i].load(Ordering::Relaxed))
    }

    /// STAR's `numInvalidBarcodes`: the first nine counts.
    pub fn invalid(&self) -> u64 {
        self.values()[..9].iter().sum()
    }

    /// `(Q30 bases, all bases)` of the CB+UMI qualities.
    pub fn q30(&self) -> (u64, u64) {
        (
            self.q30_bases.load(Ordering::Relaxed),
            self.bases.load(Ordering::Relaxed),
        )
    }
}

/// One line of a STAR stats file: the name right-aligned in 50 columns, the
/// value in 15 (`statsOut`: `setw(50) << name << setw(15) << value`).
pub fn stats_line(name: &str, value: u64) -> String {
    format!("{name:>50}{value:>15}\n")
}

#[cfg(test)]
mod tests {
    #[test]
    fn no_whitelist_feature_list_is_the_sorted_barcodes_of_its_reads() {
        let wl = CbWhitelist::no_whitelist(4);
        let m = |s: &str| {
            let seq: Vec<u8> = s.bytes().map(encode_base).collect();
            wl.match_cb(&seq, b"IIII", CbMatchType::from_str("1MM_multi").unwrap())
        };
        // First seen, first numbered; the match type does not matter.
        let (t, g, a) = (m("TTTT"), m("GGGG"), m("AAAA"));
        assert_eq!(
            (t, g, a),
            (CbMatch::Exact(0), CbMatch::Exact(1), CbMatch::Exact(2))
        );
        assert_eq!(m("GGGG"), CbMatch::Exact(1));
        assert_eq!(m("ANAA"), CbMatch::NinCb);
        // A feature that counted reads of TTTT and AAAA only.
        let (list, index) = wl.feature_list([0, 2, 0]).unwrap();
        assert_eq!(list.len(), 2);
        assert_eq!(list.barcode_string(0).unwrap(), "AAAA");
        assert_eq!(index, [1, u32::MAX, 0]);
        // CB tags are named from the list once set.
        assert_eq!(wl.barcode_string(0), None);
        wl.set_tag_list(&list);
        assert_eq!(wl.barcode_string(1).unwrap(), "TTTT");
    }

    use super::*;
    use std::io::Write;
    use tempfile::NamedTempFile;

    fn enc(s: &str) -> Vec<u8> {
        s.bytes().map(encode_base).collect()
    }

    fn write_wl(barcodes: &[&str]) -> NamedTempFile {
        let mut f = NamedTempFile::new().unwrap();
        for b in barcodes {
            writeln!(f, "{b}").unwrap();
        }
        f.flush().unwrap();
        f
    }

    #[test]
    fn pack_roundtrip() {
        let s = "ACGTACGT";
        match pack_barcode(&enc(s)) {
            PackResult::NoN(p) => assert_eq!(unpack_barcode(p, 8), s),
            _ => panic!("should pack cleanly"),
        }
    }

    #[test]
    fn pack_detects_one_and_many_n() {
        assert!(matches!(
            pack_barcode(&enc("ACNT")),
            PackResult::OneN { pos: 2, .. }
        ));
        assert_eq!(pack_barcode(&enc("ANNT")), PackResult::ManyN);
    }

    #[test]
    fn exact_match_and_count() {
        let f = write_wl(&["AAAA", "ACGT", "TTTT"]);
        let wl = CbWhitelist::load(f.path()).unwrap();
        let t = CbMatchType::from_str("1MM_multi").unwrap();
        let m = wl.match_cb(&enc("ACGT"), b"IIII", t);
        match m {
            CbMatch::Exact(idx) => assert_eq!(wl.barcode_string(idx).unwrap(), "ACGT"),
            other => panic!("expected exact, got {other:?}"),
        }
        // Matching does not count: STAR counts an exact read only once its
        // UMI has passed too, so the caller bumps it then.
        assert_eq!(wl.exact_count_snapshot().iter().sum::<u64>(), 0);
        if let CbMatch::Exact(idx) = m {
            wl.bump_exact(idx);
        }
        assert_eq!(wl.exact_count_snapshot().iter().sum::<u64>(), 1);
    }

    #[test]
    fn single_mismatch_correction() {
        let f = write_wl(&["AAAA", "ACGT", "TTTT"]);
        let wl = CbWhitelist::load(f.path()).unwrap();
        let t = CbMatchType::from_str("1MM").unwrap();
        // ACGA differs from ACGT at last position only.
        let m = wl.match_cb(&enc("ACGA"), b"IIII", t);
        match m {
            CbMatch::Corrected(idx) => assert_eq!(wl.barcode_string(idx).unwrap(), "ACGT"),
            other => panic!("expected corrected, got {other:?}"),
        }
    }

    #[test]
    fn ambiguous_multi_match_behavior() {
        // AAAA and CAAA both within 1MM of NAAA-ish read "GAAA"? Use TAAA read:
        // candidates AAAA (pos0 T->A) and CAAA (pos0 T->C). Both in WL.
        let f = write_wl(&["AAAA", "CAAA"]);
        let wl = CbWhitelist::load(f.path()).unwrap();

        // 1MM (no multi): rejected as ambiguous.
        let rej = wl.match_cb(&enc("TAAA"), b"IIII", CbMatchType::from_str("1MM").unwrap());
        assert_eq!(rej, CbMatch::MultMatchRejected);

        // 1MM_multi: both candidates kept for later resolution.
        let multi = wl.match_cb(
            &enc("TAAA"),
            b"IIII",
            CbMatchType::from_str("1MM_multi").unwrap(),
        );
        match multi {
            CbMatch::Multi(c) => assert_eq!(c.len(), 2),
            other => panic!("expected multi, got {other:?}"),
        }
    }

    #[test]
    fn no_match_when_too_far() {
        let f = write_wl(&["AAAA", "TTTT"]);
        let wl = CbWhitelist::load(f.path()).unwrap();
        let t = CbMatchType::from_str("1MM_multi").unwrap();
        // GGGG is >1 edit from both.
        assert_eq!(wl.match_cb(&enc("GGGG"), b"IIII", t), CbMatch::NoMatch);
    }

    #[test]
    fn n_correction_single() {
        let f = write_wl(&["AAAA", "ACGT"]);
        let wl = CbWhitelist::load(f.path()).unwrap();
        let t = CbMatchType::from_str("1MM_multi").unwrap();
        // ACGN → only ACGT matches among the 4 substitutions.
        let m = wl.match_cb(&enc("ACGN"), b"IIII", t);
        match m {
            CbMatch::Corrected(idx) => assert_eq!(wl.barcode_string(idx).unwrap(), "ACGT"),
            other => panic!("expected corrected, got {other:?}"),
        }
    }

    #[test]
    fn many_n_rejected() {
        let f = write_wl(&["AAAA"]);
        let wl = CbWhitelist::load(f.path()).unwrap();
        let t = CbMatchType::from_str("1MM_multi").unwrap();
        assert_eq!(wl.match_cb(&enc("NNAA"), b"IIII", t), CbMatch::NinCb);
    }

    #[test]
    fn exact_only_mode_no_correction() {
        let f = write_wl(&["ACGT"]);
        let wl = CbWhitelist::load(f.path()).unwrap();
        let t = CbMatchType::from_str("Exact").unwrap();
        assert_eq!(wl.match_cb(&enc("ACGA"), b"IIII", t), CbMatch::NoMatch);
    }

    #[test]
    fn umi_checks() {
        assert!(matches!(check_umi(&enc("ACGTAC")), UmiCheck::Ok(_)));
        assert_eq!(check_umi(&enc("ACGTNC")), UmiCheck::NinUmi);
        assert_eq!(check_umi(&enc("AAAAAA")), UmiCheck::Homopolymer);
        assert_eq!(check_umi(&enc("TTTTTT")), UmiCheck::Homopolymer);
    }

    #[test]
    fn whitelist_length_mismatch_errors() {
        let f = write_wl(&["AAAA", "TTT"]);
        assert!(CbWhitelist::load(f.path()).is_err());
    }

    #[test]
    fn whitelist_gzip_load() {
        use flate2::Compression;
        use flate2::write::GzEncoder;
        let f = tempfile::Builder::new().suffix(".gz").tempfile().unwrap();
        let mut enc = GzEncoder::new(f.as_file(), Compression::default());
        writeln!(enc, "AAAA\nACGT\nTTTT").unwrap();
        enc.finish().unwrap();
        let wl = CbWhitelist::load(f.path()).unwrap();
        assert_eq!(wl.len(), 3);
    }

    #[test]
    fn match_type_parsing() {
        assert!(!CbMatchType::from_str("Exact").unwrap().mm1);
        assert!(CbMatchType::from_str("1MM").unwrap().mm1);
        assert!(!CbMatchType::from_str("1MM").unwrap().mm1_multi);
        assert!(CbMatchType::from_str("1MM_multi").unwrap().mm1_multi);
        let n = CbMatchType::from_str("1MM_multi_Nbase_pseudocounts").unwrap();
        assert!(n.mm1_multi_nbase && n.pseudocounts);
        assert!(CbMatchType::from_str("bogus").is_err());
    }

    #[test]
    fn umi_valid_rejects_every_homopolymer() {
        // STAR has a quirk (`umiL = 0`) under which a non-A homopolymer UMI
        // slips through its filter. That is a defect, not a rule: a UMI of one
        // repeated base carries no information whichever base it is. All four
        // are rejected here, deliberately diverging from 2.7.11b.
        // Sequences are base codes: 0..=3 for ACGT, 4 for N.
        for (code, base) in [(0u8, 'A'), (1, 'C'), (2, 'G'), (3, 'T')] {
            let umi = vec![code; 10];
            assert!(
                matches!(check_umi(&umi), UmiCheck::Homopolymer),
                "poly-{base} should be rejected"
            );
        }

        // A UMI that merely starts with a run is fine.
        assert!(matches!(
            check_umi(&[0, 0, 0, 0, 0, 0, 0, 0, 0, 1]),
            UmiCheck::Ok(_)
        ));
        // N anywhere still fails on its own grounds.
        assert!(matches!(
            check_umi(&[0, 0, 0, 0, 4, 0, 0, 0, 0, 0]),
            UmiCheck::NinUmi
        ));
    }
}
